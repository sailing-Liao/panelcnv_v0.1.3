#!/usr/bin/env bash
# ============================================================================
# GC panel CNV 分析流程 · 一键运行
# ============================================================================
# 用法
#   ./run_all.sh                                   # 用 config/config.yaml
#   ./run_all.sh --pairs X.tsv --out Y             # 命令行覆盖
#   ./run_all.sh --pileup-dir /path/pileup          # 额外跑 C（BAF 纯度）
#   ./run_all.sh ... --baf-bed X.bed                 # C 用的 BED（默认同 --panel）
#   PYTHON=/path/to/python3 ./run_all.sh            # 指定 python
#
# 依赖
#   bedtools (>=2.30), samtools, python>=3.9 (numpy scipy pandas pyyaml)
#   pip install -r requirements.txt
#
# 产物（<out>/）
#   A/counts.tsv, A/bam_order.tsv, A/r_matrix.tsv
#   C/baf_sites.tsv, C/rho_estimate.tsv, C/gene_baf.tsv   （仅当提供 pileup）
#   （pileup 没有？用 C_purity/make_pileup.sh 从 BAM + SNP VCF 生成）
#   D/<pair>.cn_probabilities.csv                 ← 表 1（每基因 CN 概率）
#   D/<pair>.rho_sensitivity.csv                  ← 表 3（ρ 敏感性，含 rho_source）
#   D/<pair>.l0_sensitivity.tsv                   L0 平滑强度敏感性
#   D/sample_summary.tsv                          ← 表 2（每样本汇总）
# ============================================================================
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PYTHON:-python3}
JOBS=${JOBS:-1}
CFG="$HERE/config/config.yaml"

# ---- 先读 config.yaml，再用命令行覆盖
CLI_PAIRS=""; CLI_OUT=""; CLI_PILEUP=""; CLI_PANEL=""; CLI_BAFBED=""; CLI_GC=""; CLI_UNSTABLE=""; CLI_STAD=""; CLI_RHO=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --pairs)       CLI_PAIRS="$2"; shift 2;;
    --out)         CLI_OUT="$2"; shift 2;;
    --pileup-dir)  CLI_PILEUP="$2"; shift 2;;
    --panel)       CLI_PANEL="$2"; shift 2;;
    --baf-bed)     CLI_BAFBED="$2"; shift 2;;
    --gc)          CLI_GC="$2"; shift 2;;
    --unstable)    CLI_UNSTABLE="$2"; shift 2;;
    --stad)        CLI_STAD="$2"; shift 2;;
    --rho)         CLI_RHO="$2"; shift 2;;
    --config)      CFG="$2"; shift 2;;
    -h|--help)     sed -n '2,26p' "$0"; exit 0;;
    *) echo "未知参数: $1" >&2; exit 2;;
  esac
done

if [[ -f "$CFG" ]]; then
  eval "$("$PY" "$HERE/config/build_args.py" "$CFG")"
else
  echo "[warn] 没找到 $CFG，使用内置默认值" >&2
  CFG_PAIRS=""; CFG_OUT="outputs"; CFG_PANEL=""; CFG_GC=""; CFG_UNSTABLE=""; CFG_STAD=""
  CFG_PILEUP=""; CFG_MINCOUNT=200; CFG_GCLO=0.30; CFG_GCHI=0.68; CFG_GCBINS=12
  CFG_SIGMA=0.098; CFG_QTHR=0.05; CFG_ZFLOOR=3.0; CFG_RELIABLE=0.15; CFG_MUTE=0.45
  CFG_BAFDEPTH=20; CFG_BAFLO=0.35; CFG_BAFHI=0.65; CFG_RHOGRID="0.05,0.85,0.01"; CFG_DLOGL=2.0
  CFG_STATES="0,1,2,3,4,5,6"; CFG_L0=5000000; CFG_TRANSMAX=0.5
  CFG_FALLBACK="0.3,0.4,0.5,0.6,0.7"; CFG_PRIORS="none,stad"
  CFG_WNONE=1.0; CFG_WSTAD=1.0; CFG_CMED=2.0
  CFG_UNREL=0.45; CFG_L0LIST=""; CFG_MINPC=0.01; CFG_SIGMA=0.098
  CFG_ZGCWIN=0.03; CFG_ZGCMIN=30
fi

# 相对路径按仓库根目录解析
resolve() { [[ -z "$1" ]] && { echo ""; return; }; if [[ "$1" = /* ]]; then echo "$1"; else echo "$HERE/$1"; fi; }

PAIRS=${CLI_PAIRS:-$(resolve "$CFG_PAIRS")}
OUT=${CLI_OUT:-$(resolve "$CFG_OUT")}
PILEUP_DIR=${CLI_PILEUP:-$(resolve "$CFG_PILEUP")}
PANEL=${CLI_PANEL:-$(resolve "$CFG_PANEL")}
BAF_BED=${CLI_BAFBED:-$PANEL}   # C 模块用；须与 pileup 的染色体命名一致
GC=${CLI_GC:-$(resolve "$CFG_GC")}
UNSTABLE=${CLI_UNSTABLE:-$(resolve "$CFG_UNSTABLE")}
STAD=${CLI_STAD:-$(resolve "$CFG_STAD")}
RHO=${CLI_RHO:-}

[[ -z "$PAIRS" || ! -f "$PAIRS" ]] && { echo "配对表不存在: '$PAIRS'（用 --pairs 指定）" >&2; exit 2; }
[[ -z "$OUT" ]] && { echo "必须给 --out" >&2; exit 2; }
mkdir -p "$OUT"/{A,C,D}

IFS=',' read -r GRID_LO GRID_HI GRID_STEP <<< "$CFG_RHOGRID"

# ---------------- A ----------------
echo "==================== A 归一化 ===================="
bash "$HERE/A_normalize/count_reads.sh" --pairs "$PAIRS" --bed "$PANEL" --out "$OUT/A" --jobs "${JOBS:-1}"

"$PY" "$HERE/A_normalize/normalize.py" \
    --counts   "$OUT/A/counts.tsv" \
    --order    "$OUT/A/bam_order.tsv" \
    --panel    "$PANEL" \
    --gc       "$GC" \
    --unstable "$UNSTABLE" \
    --out      "$OUT/A/r_matrix.tsv" \
    --min-count "$CFG_MINCOUNT" --gc-lo "$CFG_GCLO" --gc-hi "$CFG_GCHI" --gc-bins "$CFG_GCBINS"

# ---------------- C ----------------
if [[ -n "$PILEUP_DIR" ]]; then
  echo "==================== C 纯度（BAF） ===================="
  : > "$OUT/C/baf_sites.tsv"
  while IFS=$'\t' read -r pid tum nor; do
    [[ -z "${pid:-}" || "$pid" == \#* ]] && continue
    gz="$PILEUP_DIR/${pid}.snp_pileup.gz"
    if [[ ! -f "$gz" ]]; then echo "[C] 跳过（无 pileup）: $pid"; continue; fi
    MIN_DEPTH="$CFG_BAFDEPTH" BAF_LO="$CFG_BAFLO" BAF_HI="$CFG_BAFHI" \
      bash "$HERE/C_purity/extract_baf.sh" "$gz" "$pid" "$BAF_BED" "$OUT/C/${pid}.baf.tsv"
    cat "$OUT/C/${pid}.baf.tsv" >> "$OUT/C/baf_sites.tsv"
    rm -f "$OUT/C/${pid}.baf.tsv"
  done < "$PAIRS"
  "$PY" "$HERE/C_purity/estimate_rho.py" \
      --sites "$OUT/C/baf_sites.tsv" \
      --out   "$OUT/C/rho_estimate.tsv" \
      --grid-lo "$GRID_LO" --grid-hi "$GRID_HI" --grid-step "$GRID_STEP" --dlogl "$CFG_DLOGL" \
      --out-genes "$OUT/C/gene_baf.tsv"
  RHO="$OUT/C/rho_estimate.tsv"
else
  echo "==================== C 纯度：跳过（未提供 pileup） ===================="
fi

# ---------------- D ----------------
echo "==================== D 拷贝数 ===================="
"$PY" "$HERE/D_cn/infer_cn.py" \
    --r          "$OUT/A/r_matrix.tsv" \
    --rho        "${RHO:-}" \
    --gene-baf   "$OUT/C/gene_baf.tsv" \
    --stad-prior "$STAD" \
    --out-dir    "$OUT/D" \
    --states     "$CFG_STATES" \
    --L0         "$CFG_L0" \
    --trans-max  "$CFG_TRANSMAX" \
    --min-pc     "$CFG_MINPC" \
    --zgc-window "$CFG_ZGCWIN" --zgc-min-controls "$CFG_ZGCMIN" \
    --sigma-floor "$CFG_SIGMA" \
    --unreliable-sigma "$CFG_UNREL" \
    --L0-list    "$CFG_L0LIST" \
    --c-med      "$CFG_CMED" \
    --fallback-rho-grid "$CFG_FALLBACK" \
    --prior-modes "$CFG_PRIORS" \
    --weight-none "$CFG_WNONE" --weight-stad "$CFG_WSTAD"

echo
echo "全部完成。输出: $OUT"
echo "  表1 每基因 CN 概率 : $OUT/D/<pair>.cn_probabilities.csv"
echo "  表2 每样本汇总     : $OUT/D/sample_summary.tsv"
echo "  表3 纯度敏感性     : $OUT/D/<pair>.rho_sensitivity.csv"
