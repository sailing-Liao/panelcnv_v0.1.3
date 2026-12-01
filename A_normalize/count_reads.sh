#!/usr/bin/env bash
# ============================================================================
# A1 · 每基因 reads 计数（bedtools multicov）
# ============================================================================
# 输入
#   --pairs   <tsv>  三列无表头：pair_id  tumor.bam  normal.bam
#   --bed     <bed>  四列无表头：chr  start  end  gene
#   --out     <dir>  输出目录
#   --jobs    <int>  并行进程数（默认 1；每对单独 multicov 后合并）
#
# 输出
#   <out>/counts.tsv      无表头；chr start end gene 后接每个 BAM 一列
#   <out>/bam_order.tsv   有表头；column kind pair_id  → 列顺序说明
#
# 依赖：bedtools (>=2.30)
# ============================================================================
set -euo pipefail

PAIRS=""; BED=""; OUT=""; JOBS=${JOBS:-1}
while [[ $# -gt 0 ]]; do
  case "$1" in
    --pairs) PAIRS="$2"; shift 2;;
    --bed)   BED="$2";   shift 2;;
    --out)   OUT="$2";   shift 2;;
    --jobs)  JOBS="$2";  shift 2;;
    *) echo "未知参数: $1" >&2; exit 2;;
  esac
done
[[ -z "$PAIRS" || -z "$BED" || -z "$OUT" ]] && { echo "用法: $0 --pairs <tsv> --bed <bed> --out <dir> [--jobs N]" >&2; exit 2; }
mkdir -p "$OUT"

# ---- 校验输入并写 bam_order
: > "$OUT/bam_order.tsv"
printf 'column\tkind\tpair_id\n' >> "$OUT/bam_order.tsv"
PAIR_LIST=$(mktemp)
TMPD=""
trap 'rm -f "$PAIR_LIST"; [[ -n "$TMPD" ]] && rm -rf "$TMPD"' EXIT
while IFS=$'\t' read -r pid tum nor; do
  [[ -z "${pid:-}" || "$pid" == \#* ]] && continue
  for f in "$tum" "$nor"; do
    [[ -f "$f" ]] || { echo "找不到 BAM: $f" >&2; exit 3; }
    [[ -f "$f.bai" ]] || { echo "缺 .bai: $f" >&2; exit 3; }
  done
  printf '%s\t%s\t%s\n' "$pid" "$tum" "$nor" >> "$PAIR_LIST"
  printf '%s_T\tT\t%s\n' "$pid" "$pid" >> "$OUT/bam_order.tsv"
  printf '%s_N\tN\t%s\n' "$pid" "$pid" >> "$OUT/bam_order.tsv"
done < "$PAIRS"

NP=$(wc -l < "$PAIR_LIST")
echo "[A1] $NP 对样本，开始 multicov（jobs=$JOBS）..."

if [[ "$JOBS" -le 1 ]]; then
  # ---- 串行：一次 multicov 处理全部 BAM
  BAMS=()
  while IFS=$'\t' read -r pid tum nor; do BAMS+=("$tum" "$nor"); done < "$PAIR_LIST"
  bedtools multicov -q 1 -bams "${BAMS[@]}" -bed "$BED" > "$OUT/counts.tsv"
else
  # ---- 并行：每对一个 multicov，再按列合并
  TMPD=$(mktemp -d)
  export BED TMPD
  # shellcheck disable=SC2016
  awk -F'\t' '{print $1"\t"$2"\t"$3}' "$PAIR_LIST" | \
    xargs -P "$JOBS" -I{} bash -c '
      pid=$(echo "{}" | cut -f1); tum=$(echo "{}" | cut -f2); nor=$(echo "{}" | cut -f3)
      bedtools multicov -q 1 -bams "$tum" "$nor" -bed "$BED" > "$TMPD/$pid.tsv"
    '
  # 合并：第一对的 chr/start/end/gene + 每对的第 5、6 列
  FIRST=$(head -1 "$PAIR_LIST" | cut -f1)
  cut -f1-4 "$TMPD/$FIRST.tsv" > "$OUT/counts.tsv"
  while IFS=$'\t' read -r pid tum nor; do
    if [[ ! -s "$TMPD/$pid.tsv" ]]; then echo "计数失败: $pid" >&2; exit 4; fi
    cut -f5,6 "$TMPD/$pid.tsv" > "$TMPD/${pid}.cols"
  done < "$PAIR_LIST"
  COLLIST=$(while IFS=$'\t' read -r pid tum nor; do printf '%s ' "$TMPD/${pid}.cols"; done < "$PAIR_LIST")
  # shellcheck disable=SC2086
  paste "$OUT/counts.tsv" $COLLIST > "$OUT/counts.merged.tsv"
  mv "$OUT/counts.merged.tsv" "$OUT/counts.tsv"
fi

n_gene=$(wc -l < "$BED")
n_row=$(wc -l < "$OUT/counts.tsv")
n_col=$(awk -F'\t' 'NR==1{print NF}' "$OUT/counts.tsv")
echo "[A1] 完成：$n_row 行（BED $n_gene 行），$n_col 列（= 4 + $((NP*2))）"
