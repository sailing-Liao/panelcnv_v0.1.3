#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""C2 · 只用 BAF 估肿瘤纯度 ρ，并给出每基因的 LOH 判定

原理
  杂合位点的 |BAF − 0.5| 是两类的混合：

    平衡（如 2/1）  : |BAF−0.5| ~ 半正态，峰在 0
    LOH（n/0）     : |BAF−0.5| ~ 折叠正态，峰在 d(n,ρ)

  其中 d(n,ρ) = nρ / [2(2 + ρ(n−2))]，n 是 LOH 后的总拷贝数：
      n=1 → ρ/(2(2−ρ))      n=2 → ρ/2（拷贝中性 LOH）
      n=3 → 3ρ/(2(2+ρ))

  **v0.1.1 起不再把 LOH 峰钉死在 ρ/2**（那只对 n=2 成立），
  而是把 n 作为一个离散参数一起估（c_loh ∈ {1,2,3}）。

  位点噪声由深度决定：σ_i = sqrt(0.25/depth_i) + 系统底。

输入
  --sites  <tsv>  extract_baf.sh 输出（gene chrom pos tumor_baf depth sample）

输出
  --out        rho_estimate.tsv     每样本一行
  --out-genes  gene_baf.tsv         每基因一行（LOH 判定）

rho_estimate.tsv 列
  pair_id, n_sites, rho_baf, rho_ci_lo, rho_ci_hi, frac_LOH, c_loh, logL,
  n_outside_grid, status,
  rho_c1, rho_c2, rho_c3,          # c=1/2/3 下的 ρ（同一解的重参数化）
  loh_peak_dev,                    # 真正被数据确定的量：LOH 峰位置 d
  rho_lo_eff, rho_hi_eff,          # 有效范围 = c 退化跨度 ∪ 条件 CI
  rho_width, rho_uncertainty       # narrow / moderate / wide

gene_baf.tsv 列
  pair_id, gene, n_het, median_abs_dev, loh_frac, loh_call

  loh_frac  该基因位点"属于 LOH 成分"的平均后验概率
  loh_call  LOH / balanced / ambiguous / no_data
"""
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp
from scipy.stats import norm

SIGMA_FLOOR = 0.010   # 系统噪声底
MIN_SITES = 100       # 少于这个位点不出 ρ
MIN_HET_GENE = 3      # 少于这个位点不出基因级 LOH
LOH_HI = 0.60         # loh_frac ≥ 此值 → LOH
LOH_LO = 0.30         # loh_frac ≤ 此值 → balanced
C_LOH_GRID = [1, 2, 3]


NARROW_T, WIDE_T = 0.10, 0.25   # 不确定性分级阈值（人为设定，正式解读请用 rho_width）


def grade_uncertainty(w):
    """按宽度分级；NaN 保持 NaN，不硬塞类别。"""
    w = pd.Series(w, dtype=float)
    out = pd.Series(np.nan, index=w.index, dtype=object)
    out[w < NARROW_T] = 'narrow'
    out[(w >= NARROW_T) & (w < WIDE_T)] = 'moderate'
    out[w >= WIDE_T] = 'wide'
    return out


def dev(c, rho):
    """(c,0) 状态下的 |BAF−0.5|"""
    return c * rho / (2 * (2 + rho * (c - 2)))


def foldpdf(x, mu, s):
    return norm.pdf(x, mu, s) + norm.pdf(-x, mu, s)


def site_ll(rho, pi, c_loh, x, s):
    """逐位点的 log 似然（两成分）"""
    c0 = np.log(np.maximum(pi * foldpdf(x, 0.0, s), 1e-300))
    c1 = np.log(np.maximum((1 - pi) * foldpdf(x, dev(c_loh, rho), s), 1e-300))
    return np.stack([c0, c1], axis=1)


def negll(rho, pi, c_loh, x, s):
    if not (0.02 < rho < 0.95 and 0.0 <= pi <= 1):
        return 1e12
    return -np.sum(logsumexp(site_ll(rho, pi, c_loh, x, s), axis=1))


def opt_pi(rho, c_loh, x, s):
    r = minimize_scalar(lambda p: negll(rho, p, c_loh, x, s), bounds=(1e-4, 1 - 1e-4), method='bounded')
    return float(r.x)


def opt_rho(pi, c_loh, x, s, lo=0.05, hi=0.90):
    r = minimize_scalar(lambda q: negll(q, pi, c_loh, x, s), bounds=(lo, hi), method='bounded')
    return float(r.x)


def fit_c(x, s, c, starts=(0.15, 0.30, 0.45, 0.60), rounds=3):
    """固定 c_loh，多起点 + 多轮交替，返回 (ll, rho, pi)。"""
    best = None
    for rho0 in starts:
        rho, pi = rho0, 0.5
        for _ in range(rounds):
            pi = opt_pi(rho, c, x, s)
            rho = opt_rho(pi, c, x, s)
        ll = negll(rho, pi, c, x, s)
        if best is None or ll < best[0]:
            best = (ll, rho, pi)
    return best


def fit_all(x, s):
    """对 c_loh ∈ {1,2,3} 分别拟合，全部返回。"""
    return {c: fit_c(x, s, c) for c in C_LOH_GRID}


def profile_ci(x, s, ll_best, c_best, grid, dlogl):
    """对 ρ 做剖面：δπ 在每个网格点重新优化；c_loh 固定为最优值。"""
    out = []
    for q in grid:
        pi = opt_pi(q, c_best, x, s)
        out.append(negll(q, pi, c_best, x, s))
    prof = np.array(out)
    keep = grid[prof < ll_best + dlogl]
    if len(keep) == 0:
        return np.nan, np.nan
    return float(keep.min()), float(keep.max())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sites', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--out-genes', default=None)
    ap.add_argument('--grid-lo', type=float, default=0.05)
    ap.add_argument('--grid-hi', type=float, default=0.85)
    ap.add_argument('--grid-step', type=float, default=0.01)
    ap.add_argument('--dlogl', type=float, default=2.0)
    ap.add_argument('--c-loh-primary', type=int, default=2,
                    help='主估计假设的 LOH 拷贝数（1/2/3；默认 2 = 拷贝中性 LOH）')
    a = ap.parse_args()

    S = pd.read_csv(a.sites, sep='\t', header=None,
                    names=['gene', 'chrom', 'pos', 'tumor_baf', 'depth', 'sample'])
    # 空文件/异常类型时保证数值列是 float（否则空的 object 列会在减法处崩）
    for _c in ('tumor_baf', 'depth'):
        S[_c] = pd.to_numeric(S[_c], errors='coerce')
    S = S[S.tumor_baf.notna() & S.depth.notna() & (S.depth > 0)].copy()
    S['x'] = (S.tumor_baf.values - 0.5).__abs__()
    S['sig'] = np.sqrt(0.25 / S.depth.values) + SIGMA_FLOOR
    if len(S) == 0:
        _empty = pd.DataFrame(columns=['pair_id','n_sites','rho_baf','rho_ci_lo','rho_ci_hi',
                                       'frac_LOH','c_loh','logL','n_outside_grid','status',
                                       'rho_c1','rho_c2','rho_c3','loh_peak_dev',
                                       'rho_lo_eff','rho_hi_eff','rho_width','rho_uncertainty'])
        _empty.to_csv(a.out, sep='\t', index=False)
        print('[C2] 没有可用位点：请检查 --sites 与 --baf-bed 的染色体命名是否一致')
        return
    grid = np.arange(a.grid_lo, a.grid_hi + 1e-9, a.grid_step)

    rows, gene_rows = [], []
    for samp, g in S.groupby('sample'):
        x = g.x.values
        s = g.sig.values
        if len(x) < MIN_SITES:
            rows.append(dict(pair_id=samp, n_sites=len(x), rho_baf=np.nan, rho_ci_lo=np.nan,
                             rho_ci_hi=np.nan, frac_LOH=np.nan, c_loh=np.nan, logL=np.nan,
                             n_outside_grid=0, status='too_few_sites',
                             rho_c1=np.nan, rho_c2=np.nan, rho_c3=np.nan,
                             loh_peak_dev=np.nan, rho_lo_eff=np.nan, rho_hi_eff=np.nan))
            continue
        allf = fit_all(x, s)
        # 主估计用 c_loh = --c-loh-primary（默认 2 = 拷贝中性 LOH）
        c = a.c_loh_primary
        ll, rho, pi = allf[c]
        lo, hi = profile_ci(x, s, ll, c, grid, a.dlogl)
        n_out = int(((rho < a.grid_lo) | (rho > a.grid_hi)))
        rows.append(dict(pair_id=samp, n_sites=len(x), rho_baf=round(rho, 3),
                         rho_ci_lo=round(lo, 2) if np.isfinite(lo) else np.nan,
                         rho_ci_hi=round(hi, 2) if np.isfinite(hi) else np.nan,
                         frac_LOH=round(1 - pi, 3), c_loh=int(c),
                         rho_c1=round(allf[1][1], 3), rho_c2=round(allf[2][1], 3),
                         rho_c3=round(allf[3][1], 3),
                         # 有效范围 = (ρ,c) 退化跨度 ∪ 条件 CI
                         rho_lo_eff=round(min(allf[3][1], lo if np.isfinite(lo) else 0.9), 3),
                         rho_hi_eff=round(max(allf[1][1], hi if np.isfinite(hi) else 0.0), 3),
                         # BAF-only 能确定的只是 LOH 峰位置 d；ρ 与 c 精确退化
                         loh_peak_dev=round(dev(c, rho), 4),
                         logL=round(ll, 1), n_outside_grid=n_out, status='ok'))

        # ---- 每基因 LOH 判定（用该样本拟合出的 ρ、π、c）
        post = np.exp(site_ll(rho, pi, c, x, s))
        post = post / post.sum(axis=1, keepdims=True)
        g2 = g.assign(p_loh=post[:, 1])
        for gene, gg in g2.groupby('gene'):
            n = len(gg)
            if n < MIN_HET_GENE:
                gene_rows.append(dict(pair_id=samp, gene=gene, n_het=n,
                                      median_abs_dev=np.nan, loh_frac=np.nan,
                                      loh_call='no_data'))
                continue
            lf = float(gg.p_loh.mean())
            call = 'LOH' if lf >= LOH_HI else ('balanced' if lf <= LOH_LO else 'ambiguous')
            gene_rows.append(dict(pair_id=samp, gene=gene, n_het=n,
                                  median_abs_dev=round(float(gg.x.median()), 4),
                                  loh_frac=round(lf, 3), loh_call=call))

    R = pd.DataFrame(rows)
    # schema 恒定：派生列无论是否有数据都先建好
    for _c in ('rho_c1','rho_c2','rho_c3','loh_peak_dev','rho_lo_eff','rho_hi_eff'):
        if _c not in R.columns:
            R[_c] = np.nan
    if len(R):
        R['rho_width'] = (R.rho_hi_eff - R.rho_lo_eff).round(3)
        R['rho_uncertainty'] = grade_uncertainty(R.rho_width)
    else:
        R['rho_width'] = pd.Series(dtype=float)
        R['rho_uncertainty'] = pd.Series(dtype=object)
    if len(R) == 0:
        R = pd.DataFrame(columns=['pair_id', 'n_sites', 'rho_baf', 'rho_ci_lo', 'rho_ci_hi',
                                  'frac_LOH', 'c_loh', 'logL', 'n_outside_grid', 'status'])
        R.to_csv(a.out, sep='\t', index=False)
        print('[C2] 没有可用位点：请检查 --sites 与 --baf-bed 的染色体命名是否一致')
        return
    R.to_csv(a.out, sep='\t', index=False)
    print('[C2] 写出', a.out)
    print(R.to_string(index=False))

    if a.out_genes:
        G = pd.DataFrame(gene_rows)
        G.to_csv(a.out_genes, sep='\t', index=False)
        print(f'[C2] 写出 {a.out_genes}  {len(G)} 行')
        if len(G):
            print('[C2] 基因级 LOH 判定:', G.loh_call.value_counts().to_dict())

    ok = R[R.status == 'ok']
    if len(ok):
        print(f'[C2] ρ 范围 {ok.rho_baf.min():.2f}–{ok.rho_baf.max():.2f}，中位 {ok.rho_baf.median():.2f}')
        print(f'[C2] c_loh 分布: {ok.c_loh.value_counts().to_dict()}')
        print(f'[C2] ρ 区间宽度中位: {(ok.rho_ci_hi - ok.rho_ci_lo).median():.3f}')
        print(f'[C2] LOH 峰位置 d 中位 {ok.loh_peak_dev.median():.3f}')
        print(f'[C2] 有效 ρ 范围宽度中位 {ok.rho_width.median():.3f}'
              f'  （条件 CI 中位 {(ok.rho_ci_hi-ok.rho_ci_lo).median():.3f}）')
        print(f'[C2] 不确定性分级: {ok.rho_uncertainty.value_counts().to_dict()}')
        print('[C2] 注意：d 固定时 (c, rho) 精确退化，rho_c1/c2/c3 是同一个解的重参数化')


if __name__ == '__main__':
    main()
