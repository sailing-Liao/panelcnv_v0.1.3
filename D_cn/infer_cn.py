#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""D · 基因级拷贝数推断（概率化）

每个配对样本输出三张表（+ 一张可选的 L0 敏感性表）：
  1) <pair>.cn_probabilities.csv   每基因、每个 CN 状态的概率（有先验 / 无先验）
  2) <pair>.rho_sensitivity.csv    纯度不确定时 CN 怎么变
  3) sample_summary.tsv            该样本的纯度信息与 CN 分布汇总
  4) <pair>.l0_sensitivity.tsv     平滑强度 L0 的影响（可选）

模型
  相对剂量模型（A 已做样本内中位数中心化）：

      2^r_g = [2(1-ρ) + ρ·C_g] / [2(1-ρ) + ρ·C_med]

  C_med 是"参考基线"（中位基因的 CN），不是肿瘤平均倍性。
  C_med = 2 时退化为经典形式  2^r = 1 + ρ(C−2)/2。

  HMM 沿基因顺序（按染色体分段），发射为 Normal(mu(ρ,C), σ_g)，
  转移 pc = 1 − clip(exp(−gap/L0))，gap 为基因间实际距离。

σ（v0.1.1 起）
  σ_g = max( sqrt(1/T_g + 1/N_g)/ln2 , sigma_floor )

  这是 Poisson 计数噪声在 log2 比值上的传播，**由该基因该样本的计数决定**，
  不是队列跨样本 sd。原因：跨样本 sd 会把"真实 CNV"算成噪声
  （例如 MTAP 在 27 例里 sd=0.446，因为部分样本确实缺失），
  用它当 σ 会把真信号抹平。

  队列级 sd（gene_sd_cohort*.csv）只用于 A 的 GC 拟合排除，不再进入 CN 推断。

不可靠基因
  不再整行删除。flag != 'ok' 的基因保留，σ 放大到至少 --unreliable-sigma，
  并标 call_status = low_confidence；它们不进入任何汇总统计。
"""
import argparse
import os
import numpy as np
import pandas as pd
from scipy.special import logsumexp

LN2 = np.log(2.0)


# ---------------------------------------------------------------- 模型
def mu(rho, c, c_med):
    """相对剂量期望。c_med=2 时 = log2(1 + rho*(c-2)/2)。"""
    return np.log2((2 * (1 - rho) + rho * c) / (2 * (1 - rho) + rho * c_med))


def poisson_sigma(count_t, count_n, floor):
    """log2(T/N) 的 Poisson 标准差，下限 floor。"""
    t = np.maximum(count_t, 1.0)
    n = np.maximum(count_n, 1.0)
    s = np.sqrt(1.0 / t + 1.0 / n) / LN2
    return np.maximum(s, floor)


def hmm(rho, c_med, r, sig, pri, gap, states, L0, trans_max, min_pc=1e-2):
    K = len(states)
    m = np.array([mu(rho, c, c_med) for c in states])
    e = (-0.5 * ((r[:, None] - m[None, :]) / sig[:, None]) ** 2
         - np.log(sig)[:, None] + np.log(np.maximum(pri, 1e-12)))
    n = len(r)
    # 距离衰减 + 下限：避免相邻基因被强制成同一状态（focal 事件会被抹掉）
    pc = min_pc + (1 - min_pc) * (1 - np.exp(-gap / L0))
    pc = np.clip(pc, min_pc, trans_max)
    off = np.log(pc / (K - 1))
    a = np.zeros((n, K)); a[0] = e[0]
    Ts = [None] * n
    for i in range(1, n):
        T = np.full((K, K), off[i]) - np.diag(np.full(K, off[i]))
        np.fill_diagonal(T, np.log(1 - pc[i]))
        Ts[i] = T
        a[i] = e[i] + logsumexp(a[i - 1][:, None] + T, axis=0)
    ll = logsumexp(a[-1])
    b = np.zeros((n, K))
    for i in range(n - 2, -1, -1):
        b[i] = logsumexp(Ts[i + 1] + (e[i + 1] + b[i + 1])[None, :], axis=1)
    po = a + b
    po -= logsumexp(po, axis=1, keepdims=True)
    return ll, np.exp(po)


# ---------------------------------------------------------------- 先验
def load_stad_prior(path, states):
    tab = pd.read_csv(path, sep='\t', index_col=0)
    med = tab.median(axis=0)
    dev = tab.round().sub(med.round(), axis=1)
    glob = np.array([(dev.values.round() == (c - 2)).sum() for c in states]) + 0.5
    glob = glob / glob.sum()
    prior = {}
    for g in dev.index:
        v = dev.loc[g].dropna().astype(int).values
        if len(v) == 0:
            continue
        h = np.array([(v == (c - 2)).sum() for c in states]) + 0.5
        prior[g] = h / h.sum()
    return prior, glob


NARROW_T, WIDE_T = 0.10, 0.25


def _grade(w):
    """宽度 → 分级；NaN → 空字符串。"""
    if w is None or not np.isfinite(w):
        return ''
    return 'narrow' if w < NARROW_T else ('moderate' if w < WIDE_T else 'wide')


def cn_or_na(p, states, usable, i=None):
    """后验 → 整数 CN；不可判读返回 pd.NA"""
    v = states[p.argmax()]
    return v if (i is None or usable[i]) else pd.NA


def apply_weight(p, w):
    if w == 1.0:
        return p
    q = np.maximum(p, 1e-12) ** w
    return q / q.sum()


# ---------------------------------------------------------------- 主流程
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--r', required=True)
    ap.add_argument('--rho', default=None)
    ap.add_argument('--stad-prior', default=None)
    ap.add_argument('--gene-baf', default=None, help='C2 的 gene_baf.tsv（可选，用于 LOH 列）')
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--states', default='0,1,2,3,4,5,6')
    ap.add_argument('--L0', type=float, default=5e6)
    ap.add_argument('--L0-list', default='', help='逗号分隔，出 L0 敏感性表；空=不出')
    ap.add_argument('--trans-max', type=float, default=0.5)
    ap.add_argument('--zgc-window', type=float, default=0.03)
    ap.add_argument('--zgc-min-controls', type=int, default=30)
    ap.add_argument('--min-pc', type=float, default=1e-2,
                    help='相邻基因的最小状态切换概率（默认 1e-2；0 会强制相邻基因同状态）')
    ap.add_argument('--sigma-floor', type=float, default=0.098)
    ap.add_argument('--unreliable-sigma', type=float, default=0.45)
    ap.add_argument('--c-med', type=float, default=2.0)
    ap.add_argument('--fallback-rho-grid', default='0.30,0.40,0.50,0.60,0.70')
    ap.add_argument('--prior-modes', default='none,stad')
    ap.add_argument('--weight-none', type=float, default=1.0)
    ap.add_argument('--weight-stad', type=float, default=1.0)
    a = ap.parse_args()

    states = np.array([int(x) for x in a.states.split(',')])
    K = len(states)
    prior_modes = [x.strip() for x in a.prior_modes.split(',') if x.strip()]
    os.makedirs(a.out_dir, exist_ok=True)

    r = pd.read_csv(a.r, sep='\t')
    r['usable'] = (r.flag == 'ok')
    r['sigma'] = poisson_sigma(r.count_T.values, r.count_N.values, a.sigma_floor)
    # 不可靠基因：保留，但把 σ 放大，结果会很弥散
    r.loc[~r.usable, 'sigma'] = np.maximum(r.loc[~r.usable, 'sigma'], a.unreliable_sigma)
    r['call_status'] = np.where(r.usable, 'callable', 'low_confidence')

    # 先验
    stad_prior, stad_glob = {}, np.ones(K) / K
    if 'stad' in prior_modes:
        if not a.stad_prior or not os.path.exists(a.stad_prior):
            raise SystemExit('prior_modes 含 stad，但 --stad-prior 不存在')
        stad_prior, stad_glob = load_stad_prior(a.stad_prior, states)
    priors = {}
    for mode in prior_modes:
        if mode == 'none':
            priors[mode] = ({}, np.ones(K) / K, a.weight_none)
        elif mode == 'stad':
            priors[mode] = (stad_prior, stad_glob, a.weight_stad)
        else:
            raise SystemExit(f'未知 prior_mode: {mode}')

    # LOH 注释
    loh_map = {}
    if a.gene_baf and os.path.exists(a.gene_baf):
        gb = pd.read_csv(a.gene_baf, sep='\t')
        for _, x in gb.iterrows():
            loh_map[(str(x.pair_id), x.gene)] = (x.loh_call, x.loh_frac, x.n_het)

    # ρ 情景
    rho_tab = {}
    if a.rho and os.path.exists(a.rho):
        rt = pd.read_csv(a.rho, sep='\t')
        for _, x in rt[rt.status == 'ok'].iterrows():
            lo = x.rho_ci_lo if np.isfinite(x.rho_ci_lo) else x.rho_baf
            hi = x.rho_ci_hi if np.isfinite(x.rho_ci_hi) else x.rho_baf
            _c1 = float(x.rho_c1) if 'rho_c1' in rt.columns else np.nan
            _c2 = float(x.rho_c2) if 'rho_c2' in rt.columns else np.nan
            _c3 = float(x.rho_c3) if 'rho_c3' in rt.columns else np.nan
            # 有效范围：优先用 C 写好的；否则用 (lo,hi) ∪ (c3,c1) 重建；都没有则 NaN
            if 'rho_lo_eff' in rt.columns and pd.notna(x.rho_lo_eff):
                _lo_eff = float(x.rho_lo_eff)
            elif np.isfinite(_c3):
                _lo_eff = min(float(lo), _c3)
            else:
                _lo_eff = np.nan
            if 'rho_hi_eff' in rt.columns and pd.notna(x.rho_hi_eff):
                _hi_eff = float(x.rho_hi_eff)
            elif np.isfinite(_c1):
                _hi_eff = max(float(hi), _c1)
            else:
                _hi_eff = np.nan
            _width = (float(x.rho_width) if ('rho_width' in rt.columns and pd.notna(x.rho_width))
                      else (_hi_eff - _lo_eff if np.isfinite(_lo_eff) and np.isfinite(_hi_eff) else np.nan))
            _unc = (str(x.rho_uncertainty) if ('rho_uncertainty' in rt.columns
                                               and pd.notna(x.rho_uncertainty)) else _grade(_width))
            rho_tab[str(x.pair_id)] = dict(est=float(x.rho_baf), lo=float(lo), hi=float(hi),
                                           n_sites=int(x.n_sites), frac_LOH=float(x.frac_LOH),
                                           c_loh=int(x.c_loh) if 'c_loh' in rt.columns else -1,
                                           c1=_c1, c2=_c2, c3=_c3,
                                           lo_eff=_lo_eff, hi_eff=_hi_eff,
                                           width=_width, unc=_unc,
                                           loh_dev=float(x.loh_peak_dev) if 'loh_peak_dev' in rt.columns else np.nan,
                                           source='C_purity')
    fallback = [float(x) for x in a.fallback_rho_grid.split(',')]
    l0_list = [float(x) for x in a.L0_list.split(',') if x.strip()]

    summary_rows = []
    for pid, g in r.groupby('pair_id', sort=False):
        pid = str(pid)
        g = g.sort_values(['chr', 'start']).reset_index(drop=True)
        if pid in rho_tab:
            info = rho_tab[pid]
            rho_ref = info['est']
            # 表3 的网格必须覆盖 (ρ,c) 退化跨度，而不是 0.01 宽的条件 CI
            _grid = {round(info['est'], 3)}
            for _k in ('c1', 'c3'):
                _v = info.get(_k)
                if _v is not None and np.isfinite(_v):
                    _grid.add(round(float(_v), 3))
            _fell_back = len(_grid) < 2      # 旧格式 rho 表（无 rho_c1/rho_c3）
            if _fell_back:
                _grid = set(fallback)
                print(f'[D] {pid}: rho 表缺 rho_c1/rho_c3，表3 退回 fallback 网格')
            rho_list = sorted(_grid)
            if _fell_back:
                rho_src = {round(x, 3): 'grid' for x in fallback}
            else:
                rho_src = {round(info['est'], 3): 'c=2'}
                if np.isfinite(info.get('c1', np.nan)):
                    rho_src[round(info['c1'], 3)] = 'c=1'
                if np.isfinite(info.get('c3', np.nan)):
                    rho_src[round(info['c3'], 3)] = 'c=3'
        else:
            _flo, _fhi = min(fallback), max(fallback)
            info = dict(est=float(np.median(fallback)), lo=_flo, hi=_fhi,
                        n_sites=0, frac_LOH=np.nan, c_loh=-1,
                        c1=np.nan, c2=np.nan, c3=np.nan,
                        lo_eff=_flo, hi_eff=_fhi,
                        width=round(_fhi - _flo, 3), unc=_grade(_fhi - _flo),
                        loh_dev=np.nan, source='fallback_grid')
            rho_ref = info['est']
            rho_list = fallback
            rho_src = {round(x, 3): 'grid' for x in fallback}   # 表3 里标 'grid' 而非空

        def run_all(rho, mode, L0=None):
            prior_map, glob_p, w = priors[mode]
            out = {}
            for ch, gg in g.groupby('chr', sort=False):
                gg = gg.reset_index(drop=True)
                pri = np.array([apply_weight(prior_map.get(gn, glob_p), w) for gn in gg.gene])
                gap = np.ones(len(gg))
                if len(gg) > 1:
                    gap[1:] = np.maximum(gg.start.values[1:] - gg.end.values[:-1], 1.0)
                _, po = hmm(rho, a.c_med, gg.r.values, gg.sigma.values, pri, gap,
                            states, L0 or a.L0, a.trans_max, a.min_pc)
                for i, gn in enumerate(gg.gene):
                    out[gn] = po[i]
            return out

        # ---- 表 1
        t1 = g[['pair_id', 'gene', 'chr', 'start', 'end', 'gc', 'r', 'count_T', 'count_N',
                'sigma', 'flag', 'usable', 'call_status', 'unstable']].copy()
        # ---- 模型无关量（不依赖 ρ / 先验 / c_med）
        # z_gc: 相对"同 GC 基因中位数"的偏离（稳健 MAD 归一化）
        _gc = g.gc.values
        _r = g.r.values
        _ok = g.usable.values & np.isfinite(_gc)
        zgc = np.full(len(g), np.nan)
        ngc = np.zeros(len(g), dtype=int)
        for i in range(len(g)):
            if not _ok[i]:
                continue
            m = _ok & (np.abs(_gc - _gc[i]) <= a.zgc_window)
            m[i] = False
            ngc[i] = int(m.sum())
            if m.sum() >= a.zgc_min_controls:
                c = _r[m]
                mu_ = np.median(c)
                sg_ = 1.4826 * np.median(np.abs(c - mu_))
                if sg_ > 1e-9:
                    zgc[i] = (_r[i] - mu_) / sg_
        t1['z_gc'] = np.round(zgc, 3)
        t1['n_gc_controls'] = ngc
        t1['detect_limit'] = np.round(3 * g.sigma.values, 3)

        t1['rho_used'] = rho_ref
        t1['c_med_used'] = a.c_med
        maps = {}
        for mode in prior_modes:
            po = run_all(rho_ref, mode)
            P = np.array([po[gn] for gn in t1.gene])
            for k, c in enumerate(states):
                t1[f'{mode}_P{c}'] = np.round(P[:, k], 5)
            mp = states[P.argmax(1)].astype(float)
            # 不可靠基因不给整数结论（σ 已被放大，MAP 仍可能看起来很确定）
            mp[~t1.usable.values] = np.nan
            t1[f'{mode}_MAP'] = pd.array(mp, dtype='Int64')
            t1[f'{mode}_P_le1'] = np.round(P[:, states <= 1].sum(1), 5)
            t1[f'{mode}_P_ge3'] = np.round(P[:, states >= 3].sum(1), 5)
            maps[mode] = states[P.argmax(1)]
        if len(prior_modes) == 2:
            chg = (maps[prior_modes[0]] != maps[prior_modes[1]]).astype(float)
            chg[~t1.usable.values] = np.nan      # 不可判读行与 MAP 的空值保持一致
            t1['prior_MAP_changed'] = pd.array(chg, dtype='Int64')
        # LOH 注释
        if loh_map:
            t1['LOH_call'] = [loh_map.get((pid, gn), ('no_data', np.nan, 0))[0] for gn in t1.gene]
            t1['LOH_frac'] = [loh_map.get((pid, gn), ('no_data', np.nan, 0))[1] for gn in t1.gene]
            t1['LOH_n_het'] = [loh_map.get((pid, gn), ('no_data', np.nan, 0))[2] for gn in t1.gene]
        t1.to_csv(f'{a.out_dir}/{pid}.cn_probabilities.csv', index=False)

        # ---- 表 3：ρ 敏感性
        rows3 = []
        usable = t1.usable.values
        for mode in prior_modes:
            for rho in rho_list:
                po = run_all(rho, mode)
                for i, gn in enumerate(t1.gene):
                    p = po[gn]
                    cs = 'callable' if usable[i] else 'low_confidence'
                    rows3.append(dict(pair_id=pid, gene=gn, prior=mode, rho=rho,
                                      rho_source=rho_src.get(round(rho, 3), ''),
                                      CN_MAP=cn_or_na(p, states, usable, i),
                                      P_le1=round(float(p[states <= 1].sum()), 4),
                                      P_ge3=round(float(p[states >= 3].sum()), 4),
                                      call_status=cs))
        pd.DataFrame(rows3).to_csv(f'{a.out_dir}/{pid}.rho_sensitivity.csv', index=False)

        # ---- 可选：L0 敏感性
        if l0_list:
            rows4 = []
            base_mode = 'none' if 'none' in prior_modes else prior_modes[0]
            for L0 in l0_list:
                po = run_all(rho_ref, base_mode, L0=L0)
                for i, gn in enumerate(t1.gene):
                    p = po[gn]
                    cs = 'callable' if usable[i] else 'low_confidence'
                    rows4.append(dict(pair_id=pid, gene=gn, prior=base_mode, L0=L0,
                                      CN_MAP=cn_or_na(p, states, usable, i),
                                      P_le1=round(float(p[states <= 1].sum()), 4),
                                      P_ge3=round(float(p[states >= 3].sum()), 4),
                                      call_status=cs))
            pd.DataFrame(rows4).to_csv(f'{a.out_dir}/{pid}.l0_sensitivity.tsv', sep='\t', index=False)

        # ---- 表 2
        row = dict(pair_id=pid, tumor_id=g.tumor_id.iloc[0], normal_id=g.normal_id.iloc[0],
                   n_genes=len(g), n_callable=int(g.usable.sum()),
                   n_baf_sites=info['n_sites'],
                   rho_est=round(rho_ref, 3),
                   rho_ci_lo_c2=round(info['lo'], 3),   # 条件在 c=2 下的统计 CI
                   rho_ci_hi_c2=round(info['hi'], 3),
                   rho_lo_eff=round(info.get('lo_eff', info['lo']), 3),
                   rho_hi_eff=round(info.get('hi_eff', info['hi']), 3),
                   rho_width=info.get('width', np.nan),
                   rho_uncertainty=info.get('unc', ''),
                   loh_peak_dev=info.get('loh_dev', np.nan),
                   frac_LOH=info['frac_LOH'],
                   c_loh=info['c_loh'], rho_c1=info.get('c1'), rho_c2=info.get('c2'),
                   rho_c3=info.get('c3'), rho_source=info['source'],
                   rho_grid=';'.join(f'{x:g}' for x in rho_list), c_med=a.c_med)
        for mode in prior_modes:
            mp = maps[mode][g.usable.values]      # 汇总只用可判读的
            for c in states:
                row[f'{mode}_n_CN{c}'] = int((mp == c).sum())
            row[f'{mode}_frac_CN2'] = round(float((mp == 2).mean()), 4) if len(mp) else np.nan
            row[f'{mode}_frac_CN_le1'] = round(float((mp <= 1).mean()), 4) if len(mp) else np.nan
            row[f'{mode}_frac_CN_ge3'] = round(float((mp >= 3).mean()), 4) if len(mp) else np.nan
        if len(prior_modes) == 2:
            u = g.usable.values
            row['n_MAP_changed'] = int((maps[prior_modes[0]][u] != maps[prior_modes[1]][u]).sum())
            row['frac_MAP_changed'] = round(float((maps[prior_modes[0]][u] != maps[prior_modes[1]][u]).mean()), 4) if u.sum() else np.nan
        summary_rows.append(row)
        print(f'[D] {pid}: {len(g)} 基因（可判读 {int(g.usable.sum())}）, ρ={rho_ref:.3f} ({info["source"]})')

    pd.DataFrame(summary_rows).to_csv(f'{a.out_dir}/sample_summary.tsv', sep='\t', index=False)
    print(f'\n[D] 完成。输出目录: {a.out_dir}')


if __name__ == '__main__':
    main()
