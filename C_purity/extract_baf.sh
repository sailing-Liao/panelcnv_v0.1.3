#!/usr/bin/env bash
# ============================================================================
# C1 · 从 FACETS snp-pileup 抽杂合位点 BAF，并分配给基因
# ============================================================================
# 输入
#   <pileup.gz>  FACETS snp-pileup 输出（gzip），列：
#                Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D,
#                File2R,File2A,File2E,File2D
#                约定 File1 = 正常，File2 = 肿瘤
#   <label>      样本/配对标签（写进 sample 列）
#   <panel.bed>  染色体命名必须与 pileup 的 Chromosome 列一致（1/2/... 或 chr1/...）
#   <out.tsv>    输出
#
# 杂合位点定义
#   正常深度 >= 20  且  正常 BAF ∈ (0.35, 0.65)  且  肿瘤深度 >= 20
#
# 输出列（无表头）
#   gene  Chromosome  Position  tumor_baf  depth(tumor)  sample
#
# 依赖：bedtools
# ============================================================================
set -euo pipefail

if [[ $# -ne 4 ]]; then
  echo "用法: $0 <pileup.gz> <label> <panel.bed> <out.tsv>" >&2
  exit 2
fi
PILE=$1; LABEL=$2; BED=$3; OUT=$4

MIN_DEPTH=${MIN_DEPTH:-20}
BAF_LO=${BAF_LO:-0.35}
BAF_HI=${BAF_HI:-0.65}

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# 1) 抽杂合位点 → BED-like（chrom start end tumor_baf tumor_depth）
zcat "$PILE" | awk -F, -v OFS='\t' -v md="$MIN_DEPTH" -v lo="$BAF_LO" -v hi="$BAF_HI" '
  NR > 1 {
    n1 = $5 + $6; n2 = $9 + $10
    if (n1 >= md && n2 >= md) {
      b1 = $6 / n1
      if (b1 > lo && b1 < hi) print $1, $2 - 1, $2, ($10 / n2), n2
    }
  }' > "$tmp/hets.bed"

# 2) 分配给基因
bedtools intersect -a "$tmp/hets.bed" -b "$BED" -wa -wb 2>/dev/null | \
  awk -F'\t' -v OFS='\t' -v s="$LABEL" '{print $9, $1, $3, $4, $5, s}' > "$OUT"

n=$(wc -l < "$OUT")
echo "[C1] $LABEL: $n 个杂合位点"
