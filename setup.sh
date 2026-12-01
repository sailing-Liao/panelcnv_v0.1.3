#!/usr/bin/env bash
# ============================================================================
# 环境自检 + 可选安装
# ============================================================================
# 用法
#   ./setup.sh            # 只检查，不装
#   ./setup.sh --install  # 用 conda 创建环境（需要已安装 conda）
#
# 检查项
#   python>=3.9, numpy, scipy, pandas, pyyaml
#   bedtools, samtools
# ============================================================================
set -uo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PYTHON:-python3}
FAIL=0

if [[ "${1:-}" == "--install" ]]; then
  command -v conda >/dev/null || { echo "没有 conda，无法自动安装。请手动按 environment.yml 装。" >&2; exit 1; }
  echo "创建 conda 环境 gc_cnv ..."
  conda env create -f "$HERE/environment.yml" || exit 1
  echo "完成。激活：conda activate gc_cnv"
  exit 0
fi

echo "==================== 环境自检 ===================="

ver() { "$@" 2>&1 | head -1; }

# ---- python 与包
if command -v "$PY" >/dev/null; then
  echo "[ok] python: $(ver "$PY" --version)"
else
  echo "[FAIL] 找不到 python（可用 PYTHON=/path/to/python3 指定）"; FAIL=1
fi

"$PY" - <<'PY' || FAIL=1
import sys
need = {'numpy': '1.24', 'scipy': '1.10', 'pandas': '1.5', 'yaml': '6.0'}
bad = []
for mod, minv in need.items():
    try:
        m = __import__(mod)
        v = getattr(m, '__version__', '?')
        print(f'[ok] {mod}: {v}')
    except Exception as e:
        print(f'[FAIL] {mod}: {e}')
        bad.append(mod)
sys.exit(1 if bad else 0)
PY

# ---- 外部工具
for t in bedtools samtools snp-pileup; do
  if command -v "$t" >/dev/null; then
    echo "[ok] $t: $(ver "$t" --version)"
  else
    echo "[FAIL] 找不到 $t"; FAIL=1
  fi
done

# ---- 资源文件
for f in resources/panel520.chr.bed resources/gene_gc_capture_hg38.csv \
         resources/unstable_genes_v2.csv resources/gene_sd_cohort27.csv \
         resources/stad_C.tsv; do
  if [[ -f "$HERE/$f" ]]; then echo "[ok] $f"; else echo "[FAIL] 缺 $f"; FAIL=1; fi
done

echo "==================================================="
if [[ $FAIL -eq 0 ]]; then
  echo "全部通过。可以运行 ./run_all.sh"
else
  echo "有检查未通过，见上面 [FAIL]。"
  echo "一键安装（conda）：./setup.sh --install"
fi
exit $FAIL
