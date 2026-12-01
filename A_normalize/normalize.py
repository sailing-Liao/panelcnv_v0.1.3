#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""A2 · 归一化：counts → 相对剂量 r（含审计字段）

输入
  --counts   <tsv>  A1 的 counts.tsv（无表头：chr start end gene + 每 BAM 一列）
  --order    <tsv>  A1 的 bam_order.tsv（column / kind / pair_id）
  --panel    <bed>  panel BED（chr start end gene）
  --gc       <csv>  每基因捕获 GC（gene, gc_capture_hg38）
  --unstable <csv>  不稳定基因（gene, UNSTABLE, sd_excess）
  --out      <tsv>  输出长表（每行 = 一个 样本×基因）

输出列（r_matrix.tsv）
  pair_id, tumor_id, normal_id, gene, chr, start, end, gc,
  r, r_pair_raw, r_pair_norm, r_gc, tot_ratio,
  count_T, count_N, sd_excess, flag

  r           最终相对剂量（GC 校正 + 中位数中心化后的 log2 比值）
  r_pair_raw  真正未处理的配对比值 log2(T_g/N_g)
  r_pair_norm 除以 panel 总量后的比值
  r_gc        GC 校正后、最终中心化前
  tot_ratio   log2(T总/N总) —— 被归一化消掉的"全局剂量"（审计用）

处理链（顺序与代码一致）
  1. nrm = count / 该样本 panel 总 reads
  2. r_pair_norm = log2(nrm_T / nrm_N)
  3. r -= median(r)                      ← 第一次中心化（为 GC 拟合）
  4. r -= gc_fit(r, GC)                  ← 12 箱中位数插值
  5. r -= median(r)                      ← 第二次中心化
  6. 打可用性标记
"""
import argparse, os
import numpy as np
import pandas as pd


def gc_fit(r, gcv, mask, nbins=12):
    """按 GC 分箱取中位数，再线性插值回每个基因。"""
    x, y = gcv[mask], r[mask]
    qs = np.unique(np.quantile(x, np.linspace(0, 1, nbins + 1)))
    xs, ys = [], []
    for i in range(len(qs) - 1):
        lo, hi = qs[i], qs[i + 1]
        m = (x >= lo) & (x <= hi) if i == len(qs) - 2 else (x >= lo) & (x < hi)
        if m.sum() > 3:
            xs.append(np.median(x[m])); ys.append(np.median(y[m]))
    out = np.zeros(len(r))
    ok = np.isfinite(gcv)
    if len(xs) >= 2:
        out[ok] = np.interp(gcv[ok], np.array(xs), np.array(ys))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--counts', required=True)
    ap.add_argument('--order', required=True)
    ap.add_argument('--panel', required=True)
    ap.add_argument('--gc', required=True)
    ap.add_argument('--unstable', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--min-count', type=int, default=200)
    ap.add_argument('--gc-lo', type=float, default=0.30)
    ap.add_argument('--gc-hi', type=float, default=0.68)
    ap.add_argument('--gc-bins', type=int, default=12)
    a = ap.parse_args()

    order = pd.read_csv(a.order, sep='\t')
    cols = list(order.column)

    cnt = pd.read_csv(a.counts, sep='\t', header=None)
    if cnt.shape[1] != 4 + len(cols):
        raise SystemExit(f'列数不符：counts 有 {cnt.shape[1]} 列，期望 4+{len(cols)}')
    cnt.columns = ['chr', 'start', 'end', 'gene'] + cols

    gc = pd.read_csv(a.gc)
    gc['gene'] = gc.gene.str.strip()
    gcmap = dict(zip(gc.gene, gc.gc_capture_hg38))

    un = pd.read_csv(a.unstable)
    un['gene'] = un.gene.str.strip()
    blacklist = set(un[un.UNSTABLE].gene)
    sde = dict(zip(un.gene, un.sd_excess))

    gcv = cnt.gene.map(gcmap).values
    # 每样本 panel 总 reads
    tot = cnt[cols].sum()
    nrm = cnt[cols].div(tot, axis=1)

    out = []
    for pid, g in order.groupby('pair_id', sort=False):
        t = g[g.kind == 'T'].column.iloc[0]
        n = g[g.kind == 'N'].column.iloc[0]
        r_pair_raw = np.log2((cnt[t].values + 1e-9) / (cnt[n].values + 1e-9))
        r_pair_norm = np.log2((nrm[t].values + 1e-9) / (nrm[n].values + 1e-9))
        tot_ratio = float(np.log2((tot[t] + 1e-9) / (tot[n] + 1e-9)))

        # 先算"数据质量"flag（与 r 无关），再用它决定 GC 拟合用哪些基因
        flag = np.full(len(cnt), 'ok', dtype=object)
        flag[(cnt[t].values < a.min_count) | (cnt[n].values < a.min_count)] = 'low_count'
        flag[~np.isfinite(gcv)] = 'no_gc'
        flag[np.isfinite(gcv) & ((gcv < a.gc_lo) | (gcv > a.gc_hi))] = 'extreme_gc'
        is_unstable = cnt.gene.isin(blacklist).values

        r = r_pair_norm.copy()
        r = r - np.median(r)
        # GC 拟合只用"数据质量 ok 且不属于不稳定基因"的基因（避免被低覆盖/极端 GC 带偏）
        fitmask = (flag == 'ok') & ~is_unstable
        if fitmask.sum() > 40:
            r = r - gc_fit(r, gcv, fitmask, a.gc_bins)
            r_gc = r.copy()
            r = r - np.median(r)
        else:
            r_gc = r.copy()

        out.append(pd.DataFrame({
            'pair_id': pid, 'tumor_id': t, 'normal_id': n,
            'gene': cnt.gene, 'chr': cnt.chr, 'start': cnt.start, 'end': cnt.end,
            'gc': gcv, 'r': r, 'r_pair_raw': r_pair_raw, 'r_pair_norm': r_pair_norm,
            'r_gc': r_gc, 'tot_ratio': tot_ratio,
            'count_T': cnt[t].values, 'count_N': cnt[n].values,
            'sd_excess': cnt.gene.map(sde).values, 'flag': flag,
            'unstable': is_unstable, 'gc_fit_used': fitmask}))

    res = pd.concat(out, ignore_index=True)
    res.to_csv(a.out, sep='\t', index=False)
    print(f'[A2] 写出 {a.out}  {len(res)} 行  ({res.pair_id.nunique()} 对 × {res.gene.nunique()} 基因)')
    print('[A2] 可用性:', res.flag.value_counts().to_dict())


if __name__ == '__main__':
    main()
