#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""D · 基因级拷贝数推断（概率化）

每个配对样本输出三张表（见 README）：
  1) <pair>.cn_probabilities.csv   每基因、每个 CN 状态的概率（有先验 / 无先验）
  2) <pair>.sample_summary.tsv     该样本的纯度信息与 CN 分布汇总
  3) <pair>.rho_sensitivity.csv    纯度不确定时 CN 怎么变（逐基因 × 每个 ρ）

模型
  相对剂量模型（A 已做样本内中位数中心化）：

      2^r_g = [2(1-ρ) + ρ·C_g] / [2(1-ρ) + ρ·C_med]

  C_med 是"参考基线"（中位基因的 CN），不是肿瘤平均倍性。
  C_med = 2 时退化为经典形式  2^r = 1 + ρ(C−2)/2。

  HMM 沿基因顺序（按染色体分段），发射为 Normal(mu(ρ,C), σ_g)，
  转移概率 pc = 1 − exp(−gap/L0)，gap 为基因间实际距离。

先验
  none : 平坦（等价于不做先验）
  stad : TCGA-STAD 每基因偏离 CN2 的分布

可识别性（重要）
  A 的中心化丢掉了全局剂量标尺，所以：
    - CN≈2 附近较稳定；
    - CN0/CN1、CN4/CN5 往往无法区分；
    - 因此本模块同时输出 P(CN≤1)、P(CN≥3) 与 ρ 敏感性表，
      而不是只给一个整数 CN。
"""
import argparse
import os
import numpy as np
import pandas as pd
from scipy.special import logsumexp


# ---------------------------------------------------------------- 模型
def mu(rho, c, c_med):
    """相对剂量期望。c_med=2 时 = log2(1 + rho*(c-2)/2)。"""
    return np.log2((2 * (1 - rho) + rho * c) / (2 * (1 - rho) + rho * c_med))


def hmm(rho, c_med, r, sig, pri, gap, states, L0, trans_max):
    K = len(states)
    m = np.array([mu(rho, c, c_med) for c in states])
    e = (-0.5 * ((r[:, None] - m[None, :]) / sig[:, None]) ** 2
         - np.log(sig)[:, None] + np.log(np.maximum(pri, 1e-12)))
    n = len(r)
    pc = np.clip(1 - np.exp(-gap / L0), 1e-4, trans_max)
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
    """把 STAD 的 CN 分布转成"偏离 CN2"的每基因先验。"""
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


def apply_weight(p, w):
    if w == 1.0:
        return p
    q = np.maximum(p, 1e-12) ** w
    return q / q.sum()


# ---------------------------------------------------------------- 主流程
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--r', required=True, help='A2 的 r_matrix.tsv')
    ap.add_argument('--rho', default=None, help='C2 的 rho_estimate.tsv（可选）')
    ap.add_argument('--stad-prior', default=None, help='TCGA-STAD 先验表（可选）')
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--states', default='0,1,2,3,4,5,6')
    ap.add_argument('--L0', type=float, default=5e6)
    ap.add_argument('--trans-max', type=float, default=0.5)
    ap.add_argument('--sigma-floor', type=float, default=0.098)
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
    r = r[r.flag == 'ok'].copy()
    r['sigma'] = np.maximum(np.nan_to_num(r.sd_excess.values, nan=a.sigma_floor), a.sigma_floor)

    # ---- 先验表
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

    # ---- ρ 情景
    rho_tab = {}
    if a.rho and os.path.exists(a.rho):
        rt = pd.read_csv(a.rho, sep='\t')
        for _, x in rt[rt.status == 'ok'].iterrows():
            lo = x.rho_ci_lo if np.isfinite(x.rho_ci_lo) else x.rho_baf
            hi = x.rho_ci_hi if np.isfinite(x.rho_ci_hi) else x.rho_baf
            rho_tab[x.pair_id] = dict(est=float(x.rho_baf), lo=float(lo), hi=float(hi),
                                      n_sites=int(x.n_sites), frac_LOH=float(x.frac_LOH),
                                      source='C_purity')
    fallback = [float(x) for x in a.fallback_rho_grid.split(',')]

    summary_rows = []
    for pid, g in r.groupby('pair_id', sort=False):
        g = g.sort_values(['chr', 'start']).reset_index(drop=True)
        if pid in rho_tab:
            info = rho_tab[pid]
            rho_ref = info['est']
            rho_list = sorted({round(info['lo'], 3), round(info['est'], 3), round(info['hi'], 3)})
            source = 'C_purity'
        else:
            info = dict(est=float(np.median(fallback)), lo=min(fallback), hi=max(fallback),
                        n_sites=0, frac_LOH=np.nan, source='fallback_grid')
            rho_ref = info['est']
            rho_list = fallback
            source = 'fallback_grid'

        # 逐染色体跑 HMM
        def run_all(rho, mode):
            prior_map, glob_p, w = priors[mode]
            out = {}
            llsum = 0.0
            for ch, gg in g.groupby('chr', sort=False):
                gg = gg.reset_index(drop=True)
                pri = np.array([apply_weight(prior_map.get(gn, glob_p), w) for gn in gg.gene])
                gap = np.ones(len(gg))
                if len(gg) > 1:
                    gap[1:] = np.maximum(gg.start.values[1:] - gg.end.values[:-1], 1.0)
                ll, po = hmm(rho, a.c_med, gg.r.values, gg.sigma.values, pri, gap,
                             states, a.L0, a.trans_max)
                llsum += ll
                for i, gn in enumerate(gg.gene):
                    out[gn] = po[i]
            return llsum, out

        # ---- 表 1：参考 ρ 下的概率
        t1 = g[['pair_id', 'gene', 'chr', 'start', 'end', 'gc', 'r', 'sigma', 'flag']].copy()
        t1['rho_used'] = rho_ref
        t1['c_med_used'] = a.c_med
        maps = {}
        for mode in prior_modes:
            _, po = run_all(rho_ref, mode)
            P = np.array([po[gn] for gn in t1.gene])
            for k, c in enumerate(states):
                t1[f'{mode}_P{c}'] = np.round(P[:, k], 5)
            t1[f'{mode}_MAP'] = states[P.argmax(1)]
            t1[f'{mode}_P_le1'] = np.round(P[:, states <= 1].sum(1), 5)
            t1[f'{mode}_P_ge3'] = np.round(P[:, states >= 3].sum(1), 5)
            maps[mode] = states[P.argmax(1)]
        if len(prior_modes) == 2:
            t1['prior_MAP_changed'] = maps[prior_modes[0]] != maps[prior_modes[1]]
        t1.to_csv(f'{a.out_dir}/{pid}.cn_probabilities.csv', index=False)

        # ---- 表 3：ρ 敏感性（长表）
        rows3 = []
        for mode in prior_modes:
            for rho in rho_list:
                _, po = run_all(rho, mode)
                for gn in t1.gene:
                    p = po[gn]
                    rows3.append(dict(pair_id=pid, gene=gn, prior=mode, rho=rho,
                                      CN_MAP=int(states[p.argmax()]),
                                      P_le1=round(float(p[states <= 1].sum()), 4),
                                      P_ge3=round(float(p[states >= 3].sum()), 4)))
        pd.DataFrame(rows3).to_csv(f'{a.out_dir}/{pid}.rho_sensitivity.csv', index=False)

        # ---- 表 2：样本汇总
        row = dict(pair_id=pid, tumor_id=g.tumor_id.iloc[0], normal_id=g.normal_id.iloc[0],
                   n_genes=len(g), n_baf_sites=info['n_sites'],
                   rho_est=round(rho_ref, 3), rho_ci_lo=round(info['lo'], 3),
                   rho_ci_hi=round(info['hi'], 3), frac_LOH=info['frac_LOH'],
                   rho_source=source, rho_grid=';'.join(f'{x:g}' for x in rho_list),
                   c_med=a.c_med)
        for mode in prior_modes:
            mp = maps[mode]
            for c in states:
                row[f'{mode}_n_CN{c}'] = int((mp == c).sum())
            row[f'{mode}_frac_CN2'] = round(float((mp == 2).mean()), 4)
            row[f'{mode}_frac_CN_le1'] = round(float((mp <= 1).mean()), 4)
            row[f'{mode}_frac_CN_ge3'] = round(float((mp >= 3).mean()), 4)
        if len(prior_modes) == 2:
            row['n_MAP_changed'] = int((maps[prior_modes[0]] != maps[prior_modes[1]]).sum())
            row['frac_MAP_changed'] = round(float((maps[prior_modes[0]] != maps[prior_modes[1]]).mean()), 4)
        summary_rows.append(row)
        print(f'[D] {pid}: {len(g)} 基因, ρ={rho_ref:.3f} ({source})')

    pd.DataFrame(summary_rows).to_csv(f'{a.out_dir}/sample_summary.tsv', sep='\t', index=False)
    print(f'\n[D] 完成。输出目录: {a.out_dir}')
    print('[D] 每对三张表: <pair>.cn_probabilities.csv, <pair>.rho_sensitivity.csv, sample_summary.tsv')


if __name__ == '__main__':
    main()
