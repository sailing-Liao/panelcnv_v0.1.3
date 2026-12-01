#!/usr/bin/env bash
# ============================================================================
# C0 · 生成 FACETS snp-pileup（C 模块的上游输入）
# ============================================================================
# 为什么需要这一步
#   C 模块的 BAF 来自 FACETS 的 snp-pileup 输出。本包**不自带** pileup 文件
#   （它们是中间产物，且依赖 dbSNP 版本），所以这里给一个生成脚本。
#
# 输入
#   --pairs   <tsv>   三列无表头：pair_id  tumor.bam  normal.bam
#   --vcf     <vcf.gz> dbSNP/常见 SNP 位点（**染色体命名必须与 BAM header 一致**）
#   --out     <dir>    输出目录
#   --jobs    <int>    并行数（默认 1）
#   --profile <str>    ours（默认，复现本项目的设置）| clean（更严格的质控）
#
# 输出
#   <out>/<pair_id>.snp_pileup.gz
#
# 依赖
#   snp-pileup（conda install -c bioconda snp-pileup）
#
# 关于 --profile
#   ours  : -A -d 4000 -P 50 -q 0 -Q 0   ← 27 例验证时上游用的设置
#   clean : -q 20 -Q 20 -d 1000          ← 一般推荐；位点更干净，但数值不会与 ours 完全相同
#   **要逐值复现我们的结果，必须用 ours + 同一份 VCF + 同一批 BAM。**
# ============================================================================
set -euo pipefail

PAIRS=""; VCF=""; OUT=""; JOBS=1; PROFILE=ours
while [[ $# -gt 0 ]]; do
  case "$1" in
    --pairs)   PAIRS="$2"; shift 2;;
    --vcf)     VCF="$2"; shift 2;;
    --out)     OUT="$2"; shift 2;;
    --jobs)    JOBS="$2"; shift 2;;
    --profile) PROFILE="$2"; shift 2;;
    -h|--help) sed -n '2,30p' "$0"; exit 0;;
    *) echo "未知参数: $1" >&2; exit 2;;
  esac
done
[[ -z "$PAIRS" || -z "$VCF" || -z "$OUT" ]] && { echo "用法: $0 --pairs <tsv> --vcf <vcf.gz> --out <dir> [--jobs N] [--profile ours|clean]" >&2; exit 2; }
command -v snp-pileup >/dev/null || { echo "缺 snp-pileup：conda install -c bioconda snp-pileup" >&2; exit 3; }
[[ -f "$VCF" ]] || { echo "找不到 VCF: $VCF" >&2; exit 3; }
mkdir -p "$OUT"

case "$PROFILE" in
  ours)  FLAGS="-A -d 4000 -P 50 -q 0 -Q 0";;
  clean) FLAGS="-q 20 -Q 20 -d 1000";;
  *) echo "--profile 只能是 ours 或 clean" >&2; exit 2;;
esac
echo "[C0] profile=$PROFILE  flags=$FLAGS"

export OUT VCF FLAGS
run_one() {
  local pid="$1" tum="$2" nor="$3"
  local tmp="$OUT/.${pid}.csv"
  # snp-pileup 的参数顺序：<vcf> <out> <bam1> <bam2>；File1=bam1=正常，File2=bam2=肿瘤
  # shellcheck disable=SC2086
  snp-pileup $FLAGS "$VCF" "$tmp" "$nor" "$tum" > "$OUT/.${pid}.log" 2>&1
  gzip -c "$tmp" > "$OUT/${pid}.snp_pileup.gz"
  rm -f "$tmp" "$OUT/.${pid}.log"
  echo "[C0] $pid done"
}
export -f run_one

N=0
while IFS=$'\t' read -r pid tum nor; do
  [[ -z "${pid:-}" || "$pid" == \#* ]] && continue
  [[ -f "$tum" && -f "$nor" ]] || { echo "[C0] 跳过（BAM 缺失）: $pid" >&2; continue; }
  printf '%s\t%s\t%s\n' "$pid" "$tum" "$nor"
  N=$((N+1))
done < "$PAIRS" > "$OUT/.jobs.tsv"

xargs -P "$JOBS" -a "$OUT/.jobs.tsv" -d '\n' -I{} bash -c 'IFS=$'"'"'\t'"'"' read -r p t n <<< "$1"; run_one "$p" "$t" "$n"' _ {}
rm -f "$OUT/.jobs.tsv"
echo "[C0] 完成：$N 对 → $OUT/<pair_id>.snp_pileup.gz"
echo "[C0] 下一步：./run_all.sh --pileup-dir $OUT ..."
