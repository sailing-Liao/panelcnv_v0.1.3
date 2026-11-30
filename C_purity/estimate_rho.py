#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""C2 · 只用 BAF 估肿瘤纯度 ρ（完全不碰深度）

原理
  所有杂合位点的 |BAF − 0.5| 是两类的混合：
    平衡（如 2/1）  : |BAF−0.5| ~ 半正态，均值 0
    LOH（如 2/0）   : |BAF−0.5| ~ 折叠正态，均值 ≈ ρ/2
  位点噪声由深度决定：σ_i = sqrt(0.25/depth_i) + 系统底
  拟合 ρ 与 LOH 比例 π。

输入
  --sites  <tsv>  C1 输出（gene, Chromosome, Position, tumor_baf, depth, sample）
  --out    <tsv>  输出（每样本一行）

输出列（rho_estimate.tsv）
  pair_id, n_sites, rho_baf, rho_ci_lo, rho_ci_hi, frac_LOH, logL, status

  rho_baf    只用 BAF 的 ρ 点估计
  rho_ci_*   剖面似然区间（ΔlogL < 阈值）
  frac_LOH   估计的 LOH 位点比例（1 − π）
  status     ok / too_few_sites / fit_failed

注意
  这个 ρ 是模型估计，不是真值。它假设：
    - 位点独立
    - LOH 比例在所有位点上相同（单一克隆）
    - 噪声只来自二项分布 + 固定系统底
  若肿瘤是亚克隆或 LOH 分布不均，估计会有偏。
"""
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import norm

SIGMA_FLOOR = 0.010   # 系统噪声底
MIN_SITES = 100       # 少于这个位点不出 ρ


def foldpdf(x, mu, s):
    """|N(mu, s)| 的密度"""
    return norm.pdf(x, mu, s) + norm.pdf(-x, mu, s)


def negll(rho, pi, x, s):
    if not (0.02 < rho < 0.95 and 0.0 <= pi <= 1):
        return 1e12
    c0 = np.log(np.maximum(pi * foldpdf(x, 0.0, s), 1e-300))
    c1 = np.log(np.maximum((1 - pi) * foldpdf(x, rho / 2, s), 1e-300))
    m = np.maximum(c0, c1)
    return -np.sum(m + np.log(np.exp(c0 - m) + np.exp(c1 - m)))


def fit_one(x, s, grid, dlogl):
    best = None
    for rho0 in [0.1, 0.2, 0.3, 0.45, 0.6]:
        r = minimize_scalar(lambda p: negll(rho0, p, x, s), bounds=(0.02, 0.98), method='bounded')
        pi = r.x
        rr = minimize_scalar(lambda q: negll(q, pi, x, s), bounds=(0.05, 0.90), method='bounded')
        if best is None or rr.fun < best[0]:
            best = (rr.fun, rr.x, pi)
    ll, rho, pi = best
    prof = np.array([negll(q, pi, x, s) for q in grid])
    keep = grid[prof < ll + dlogl]
    return ll, rho, pi, (keep.min() if len(keep) else np.nan), (keep.max() if len(keep) else np.nan)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sites', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--grid-lo', type=float, default=0.05)
    ap.add_argument('--grid-hi', type=float, default=0.85)
    ap.add_argument('--grid-step', type=float, default=0.01)
    ap.add_argument('--dlogl', type=float, default=2.0)
    a = ap.parse_args()

    S = pd.read_csv(a.sites, sep='\t', header=None,
                    names=['gene', 'chrom', 'pos', 'tumor_baf', 'depth', 'sample'])
    grid = np.arange(a.grid_lo, a.grid_hi + 1e-9, a.grid_step)

    rows = []
    for samp, g in S.groupby('sample'):
        x = (g.tumor_baf.values - 0.5).__abs__()
        s = np.sqrt(0.25 / g.depth.values) + SIGMA_FLOOR
        if len(x) < MIN_SITES:
            rows.append(dict(pair_id=samp, n_sites=len(x), rho_baf=np.nan,
                             rho_ci_lo=np.nan, rho_ci_hi=np.nan, frac_LOH=np.nan,
                             logL=np.nan, status='too_few_sites'))
            continue
        try:
            ll, rho, pi, lo, hi = fit_one(x, s, grid, a.dlogl)
            rows.append(dict(pair_id=samp, n_sites=len(x), rho_baf=round(rho, 3),
                             rho_ci_lo=round(lo, 2), rho_ci_hi=round(hi, 2),
                             frac_LOH=round(1 - pi, 3), logL=round(ll, 1), status='ok'))
        except Exception as e:  # noqa: BLE001
            rows.append(dict(pair_id=samp, n_sites=len(x), rho_baf=np.nan,
                             rho_ci_lo=np.nan, rho_ci_hi=np.nan, frac_LOH=np.nan,
                             logL=np.nan, status=f'fit_failed:{e}'))

    R = pd.DataFrame(rows)
    if len(R) == 0:
        R = pd.DataFrame(columns=['pair_id','n_sites','rho_baf','rho_ci_lo','rho_ci_hi',
                                  'frac_LOH','logL','status'])
        R.to_csv(a.out, sep='\t', index=False)
        print('[C2] 没有可用位点：请检查 --sites 与 --baf-bed 的染色体命名是否一致')
        return
    R.to_csv(a.out, sep='\t', index=False)
    print('[C2] 写出', a.out)
    print(R.to_string(index=False))
    ok = R[R.status == 'ok']
    if len(ok):
        print(f'[C2] ρ 范围 {ok.rho_baf.min():.2f}–{ok.rho_baf.max():.2f}，中位 {ok.rho_baf.median():.2f}')


if __name__ == '__main__':
    main()
