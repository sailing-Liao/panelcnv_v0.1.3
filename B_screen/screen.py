#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""B · 初筛：基于相对剂量 r 的阴阳性筛查（不是最终 CN）

输入
  --r        <tsv>  A2 的 r_matrix.tsv
  --out      <tsv>  输出

输出列（screening.tsv）
  pair_id, gene, chr, start, end, gc, r, sigma, z, p, q,
  call, reliability, detect_limit, flag

  call ∈ {LOSS, GAIN, NEUTRAL, INDET_mute, INDET_low_count, INDET_no_gc, INDET_extreme_gc,
          INDET_blacklist}
  detect_limit = 3σ（该基因的检测下限，单位 log2）
  reliability  = precise (σ<=reliable_sd) / loose

说明
  B 只用深度，不含先验，也不含 CN 模型。它的用途是：
    - 给一个不依赖模型假设的"信号强弱"视角；
    - 与 D 的 CN 结果对照。
  最终结论应以 D 的概率化 CN 为准（见 README）。
"""
import argparse
import numpy as np
import pandas as pd
from scipy.stats import norm


def bh(p):
    """Benjamini-Hochberg 校正"""
    p = np.asarray(p, float)
    ok = np.isfinite(p)
    q = np.full_like(p, np.nan)
    if ok.sum() == 0:
        return q
    pv = p[ok]
    n = len(pv)
    o = np.argsort(pv)
    ranked = pv[o]
    qv = ranked * n / (np.arange(n) + 1)
    qv = np.minimum.accumulate(qv[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.clip(qv, 0, 1)
    q[ok] = out
    return q


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--r', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--sigma-floor', type=float, default=0.098)
    ap.add_argument('--q-threshold', type=float, default=0.05)
    ap.add_argument('--z-floor', type=float, default=3.0)
    ap.add_argument('--reliable-sd', type=float, default=0.15)
    ap.add_argument('--mute-3sigma', type=float, default=0.45)
    a = ap.parse_args()

    d = pd.read_csv(a.r, sep='\t')
    d['sigma'] = np.maximum(np.nan_to_num(d.sd_excess.values, nan=a.sigma_floor), a.sigma_floor)
    d['z'] = d.r.values / d.sigma.values
    d['p'] = 2 * norm.sf(np.abs(d.z.values))
    d['q'] = np.nan
    for pid, g in d.groupby('pair_id', sort=False):
        d.loc[g.index, 'q'] = bh(g.p.values)

    call = np.full(len(d), 'NEUTRAL', dtype=object)
    call[d.flag != 'ok'] = 'INDET_' + d.flag[d.flag != 'ok'].astype(str)
    sig = (d.flag == 'ok') & (d.q < a.q_threshold) & (d.z.abs() >= a.z_floor)
    call[sig & (d.r < 0)] = 'LOSS'
    call[sig & (d.r > 0)] = 'GAIN'
    mute = (d.flag == 'ok') & (3 * d.sigma > a.mute_3sigma)
    call[mute] = 'INDET_mute'
    d['call'] = call
    d['reliability'] = np.where(d.sigma <= a.reliable_sd, 'precise', 'loose')
    d['detect_limit'] = (3 * d.sigma).round(3)

    cols = ['pair_id', 'gene', 'chr', 'start', 'end', 'gc', 'r', 'sigma', 'z', 'p', 'q',
            'call', 'reliability', 'detect_limit', 'flag']
    d[cols].to_csv(a.out, sep='\t', index=False)
    print(f'[B] 写出 {a.out}  {len(d)} 行')
    print('[B] call 分布:', d.call.value_counts().to_dict())


if __name__ == '__main__':
    main()
