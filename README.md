# GC panel CNV：配对样本的基因级拷贝数推断（v0.1）

从**配对肿瘤/正常 panel 测序**估计**每个基因的拷贝数状态及其不确定性**，并用独立的湿实验（IHC、FISH、ddPCR）验证特定基因的表现。

**本工具不把任何其他算法（FACETS / CNVkit / Sequenza）的输出当作真值。**

---

## 0. 一句话说明它能给你什么

| 输出 | 含义 |
|---|---|
| **每基因 CN 概率**（P(CN=0..6)） | 这个基因是几拷贝，各有多大可能 |
| **同一套结果，有先验 / 无先验** | 先验把结论改变了多少 |
| **纯度估计 + 区间** | 这个样本的肿瘤纯度（BAF 估，不用深度） |
| **纯度敏感性** | 纯度不确定时，CN 结论会不会变 |
| **初筛阴阳性** | 不依赖 CN 模型的信号强弱视角 |

---

## 1. 先看这一节：什么样的数据才能跑

**这是最容易踩坑的地方。** 不满足下面的条件，结果会静默失真（不报错，但结论不可信）。

### 1.1 配对模式（Pairing）—— 什么才算一个合格的配对

本流程的核心是**配对 T/N 比值**。所以"配对"必须是真正可比的两个人：

| 要求 | 说明 | 不满足会怎样 |
|---|---|---|
| **① 同一患者** | 肿瘤与该患者的正常组织 | 比值无意义 |
| **② 同一捕获 panel / 试剂盒** | 肿瘤和正常必须用同一个 panel 捕获 | GC 与捕获效率不同 → 比值系统偏移，检出率崩塌 |
| **③ 同一测序平台/批次最佳** | 不同批次的文库差异可达 2–4 倍 | 只影响全局尺度（可被归一化吸收一部分），但会放大噪声 |
| **④ 正常样本最好是外周血 WBC** | 癌旁正常也可，但可能混入肿瘤细胞 | 正常被肿瘤污染 → 比值被拉向 0 → **缺失看起来变轻（假阴性）** |
| **⑤ 肿瘤含量足够** | 一般要求 >20–30% | 太低时信号被稀释，缺失检不出 |
| **⑥ 两个 BAM 都坐标排序且有 .bai** | — | 直接报错退出 |
| **⑦ 染色体命名一致** | BAM / BED / pileup 三者对齐（见 1.3） | 读数为 0，或 BAF 位点为 0（**静默失败**） |

**一个患者可以有多对样本**（如原发灶 + 转移灶），只要 `pair_id` 唯一即可。
**不建议**一个肿瘤配多个正常，或一个正常配多个肿瘤来做"重复"——那会引入非独立样本。

### 1.2 输入清单（Checklist）

跑之前逐项确认：

- [ ] `pairs.tsv`：每行 `<pair_id> <tumor.bam> <normal.bam>`，tab 分隔，无表头
- [ ] 每个 BAM 存在、可读、**已排序**、**有同名 `.bai`**
- [ ] `panel.bed`：4 列 `<chr> <start> <end> <gene>`，**染色体命名与 BAM header 一致**
- [ ] `gene_gc.csv`：覆盖 panel 里**绝大多数**基因（缺失的会被标 `no_gc`）
- [ ] `unstable_genes.csv`：可选，但建议提供
- [ ] `stad_C.tsv`：可选（不用先验时可不给）
- [ ] 如果跑 C 模块：pileup 文件 `<pileup_dir>/<pair_id>.snp_pileup.gz`，且**染色体命名与 `--baf-bed` 一致**

### 1.3 染色体命名：一个 panel 要准备三个版本

实测（27 对 WES）踩过的坑：

| 环节 | 需要的命名 | 原因 |
|---|---|---|
| **A 模块（multicov）** | `NC_000001.11`（或 `chr1`） | 必须匹配 **BAM header** |
| **C 模块（BAF）** | `1`（裸数字） | 必须匹配 **pileup 的 Chromosome 列** |
| **D 模块** | 无要求 | 只用 r_matrix |

为了省事，`resources/` 里已经提供同一套 520 基因 panel 的三个版本：

| 文件 | 染色体命名 | 用途 |
|---|---|---|
| `panel520.chr.bed` | `chr1` | hg38 chr 命名数据 |
| `panel520.NC.bed` | `NC_000001.11` | RefSeq 命名数据（部分公司的 BAM） |
| `panel520.bare.bed` | `1` | 裸数字（多数 pileup） |

**所以 `run_all.sh` 有两个独立参数：**

```bash
--panel    A 用的 BED（匹配 BAM）
--baf-bed  C 用的 BED（匹配 pileup，默认同 --panel）
```

命名不一致时**不会报错**，只会得到"0 个杂合位点"或"读数为 0"——**务必检查日志**。

### 1.4 深度要求

- A 模块：每个基因在肿瘤或正常任一边 **< 200 reads → 标 `low_count`**（不参与 D）
- C 模块：每个杂合位点要求正常、肿瘤深度均 **≥ 20**；每个样本至少 **100 个位点**才估 ρ

---

## 2. 依赖与快速搭建

### 2.1 已验证的版本组合（v0.1）

| 组件 | 版本 |
|---|---|
| Python | 3.11 |
| numpy | 2.4.6 |
| scipy | 1.17.1 |
| pandas | 3.1.1 |
| pyyaml | 6.0.3 |
| bedtools | 2.31.1 |
| samtools | 1.24 |

### 2.2 三种搭建方式

**A. conda（推荐）**

```bash
conda env create -f environment.yml
conda activate gc_cnv
./setup.sh                 # 自检
```

**B. pip + 系统工具**

```bash
pip install -r requirements.txt
# 另需自行安装 bedtools >= 2.30 与 samtools
./setup.sh                 # 自检
```

**C. Docker**

```bash
docker build -t gc-cnv:v0.1 .
docker run --rm -v /your/data:/data -v $PWD/outputs:/app/outputs gc-cnv:v0.1 \
  ./run_all.sh --pairs /data/pairs.tsv --out /app/outputs
```

### 2.3 自检

```bash
./setup.sh
```

会逐项检查 python / 包 / 工具 / 资源文件，输出 `[ok]` 或 `[FAIL]`。
`./setup.sh --install` 会直接用 conda 建环境。

**如果系统里有多个 python**，用环境变量指定：

```bash
PYTHON=/path/to/python3 ./run_all.sh --pairs ... --out ...
```

---

## 3. 生物学背景与建模思路

### 3.1 为什么用"配对 T/N 比值"

panel 测序只有测序深度，没有拷贝数的绝对标尺。用同一个病人的正常样本做参照：

```
r_g = log2( 肿瘤在该基因的深度占比 / 正常在该基因的深度占比 )
```

### 3.2 为什么 r 是"相对剂量"而不是绝对 CN

流程对 r 做了**样本内中位数中心化**（GC 校正前后各一次）。后果是：

> **r = 0 的含义是"等于这个样本的中位基因"，不是"等于 2 拷贝"。**

数学上，通式

```
2^r = [2(1−ρ) + ρ·C] / [2(1−ρ) + ρ·ψ]        ψ = 肿瘤平均倍性
```

中心化后 ψ 被精确抵消（分子分母同时出现），留下

```
2^r = [2(1−ρ) + ρ·C] / [2(1−ρ) + ρ·C_med]    C_med = 中位基因的 CN
```

**所以：**
- `C_med` 才是这套数据里能被言说的"基线"，ψ 不能；
- `C_med = 2`（中位基因二倍体）是**默认假设**，不是测量；
- 即使把 `--c-med` 改成 3/4，也只是换刻度，**不能恢复绝对拷贝数**。

### 3.3 可识别性（必读）

**绝对 CN 在这类数据上是"部分可识别"的。** 27 例 WES 实测（ρ 从 0.3 扫到 0.7）：

| CN 状态 | 跨 ρ 完全不变的基因比例 |
|---|---|
| **CN2** | **91%** |
| CN1 | 30% |
| CN3 | 33% |
| **CN0** | **18%** |
| **CN4** | **0.3%** |
| **CN5** | **0%** |

**含义：**
- **CN≈2 附近可以给整数结论**；
- **CN0 与 CN1 无法只靠深度区分**；
- **CN4/CN5 也无法区分**。

**因此本流程输出概率与累积概率（P(CN≤1)、P(CN≥3)），而不是只给一个整数。**
**要得到真正的绝对 CN，必须有外部锚**：独立倍性估计、全基因组数据、二倍体参考区、或 FISH/ddPCR。

---

## 4. 输入格式

### 4.1 配对表（`pairs_file`）

Tab 分隔，无表头，三列：

```
pair_id	tumor.bam	normal.bam
P001	/data/P001T.bam	/data/P001N.bam
```

`examples/pairs.tsv` 是格式模板（路径需替换）。

### 4.2 panel BED

Tab 分隔，无表头，四列：

```
chr1	8004403	8026312	ERRFI1
chr1	9629888	9730117	PIK3CD
```

### 4.3 每基因 GC（`resources/gene_gc_capture_hg38.csv`）

```
gene,gc_capture_hg38
ERRFI1,0.6123
PIK3CD,0.5781
```

**注意**：GC 必须来自**捕获区间**的序列，不是整基因体。

### 4.4 不稳定基因（`resources/unstable_genes_v2.csv`）

```
gene,UNSTABLE,sd_excess
CDKN2A,True,0.21
```

### 4.5 STAD 先验（`resources/stad_C.tsv`）

行 = 基因，列 = TCGA-STAD 样本，值 = 该样本该基因的整数 CN。
先验由"每基因偏离自身中位数的分布"构造。

### 4.6 可选：FACETS snp-pileup（`pileup_dir`）

每个 pair 一个文件 `<pileup_dir>/<pair_id>.snp_pileup.gz`，列：

```
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D,File2R,File2A,File2E,File2D
```

**约定 File1 = 正常，File2 = 肿瘤。**
**没有 pileup 也能跑**：C 模块跳过，D 用 `fallback_rho_grid` 的固定纯度网格。

---

## 5. 输出格式

```
<out>/
├── A/
│   ├── counts.tsv            原始计数（chr start end gene + 每 BAM 一列）
│   ├── bam_order.tsv         列顺序说明
│   └── r_matrix.tsv          相对剂量长表（见 5.1）
├── B/
│   └── screening.tsv         初筛（见 5.2）
├── C/                        （仅当提供 pileup）
│   ├── baf_sites.tsv         杂合位点（见 5.3）
│   └── rho_estimate.tsv      纯度估计（见 5.4）
└── D/
    ├── <pair>.cn_probabilities.csv   ★ 表 1（见 5.5）
    ├── <pair>.rho_sensitivity.csv    ★ 表 3（见 5.6）
    └── sample_summary.tsv            ★ 表 2（见 5.7）
```

### 5.1 `r_matrix.tsv`

| 列 | 含义 |
|---|---|
| `pair_id`, `tumor_id`, `normal_id` | 标识 |
| `gene`, `chr`, `start`, `end`, `gc` | 基因与捕获区间 |
| **`r`** | **最终相对剂量**（GC 校正 + 中位数中心化后的 log2 比值） |
| `r_pair_raw` | 真正未处理的配对比值 log2(T_g/N_g) |
| `r_pair_norm` | 除以 panel 总量后的比值 |
| `r_gc` | GC 校正后、最终中心化前 |
| `tot_ratio` | log2(T总/N总)，被归一化消掉的全局剂量（审计用） |
| `count_T`, `count_N` | 原始 reads |
| `sd_excess` | 该基因的经验离散度 |
| `flag` | `ok` / `low_count` / `no_gc` / `extreme_gc` / `blacklist` |

### 5.2 `screening.tsv`

| 列 | 含义 |
|---|---|
| `r`, `sigma`, `z`, `p`, `q` | 信号与显著性（BH 校正） |
| `call` | `LOSS` / `GAIN` / `NEUTRAL` / `INDET_*` |
| `reliability` | `precise`（σ≤0.15）/ `loose` |
| `detect_limit` | 3σ，该基因的检测下限 |

**B 不依赖 CN 模型，也不含先验。** 只给"信号够不够强"的视角。

### 5.3 `baf_sites.tsv`

无表头六列：`gene, chrom, pos, tumor_baf, tumor_depth, sample`

### 5.4 `rho_estimate.tsv`

| 列 | 含义 |
|---|---|
| `pair_id`, `n_sites` | 配对与杂合位点数 |
| **`rho_baf`** | **只用 BAF 的纯度估计** |
| `rho_ci_lo`, `rho_ci_hi` | 剖面似然区间（ΔlogL<2） |
| `frac_LOH` | 估计的 LOH 位点比例 |
| `status` | `ok` / `too_few_sites` / `fit_failed` |

**这是模型估计，不是真值。**

### 5.5 ★ 表 1：`<pair>.cn_probabilities.csv`

**每行一个基因**，在参考纯度 `rho_used` 下：

| 列组 | 含义 |
|---|---|
| `pair_id, gene, chr, start, end, gc, r, sigma, flag` | 基因信息 |
| `rho_used`, `c_med_used` | 本次用的纯度与基线 |
| **`none_P0` … `none_P6`** | **无先验**时 CN=0..6 的概率 |
| `none_MAP`, `none_P_le1`, `none_P_ge3` | 无先验的 MAP 与累积概率 |
| **`stad_P0` … `stad_P6`** | **有先验（TCGA-STAD）**时 CN=0..6 的概率 |
| `stad_MAP`, `stad_P_le1`, `stad_P_ge3` | 有先验的 MAP 与累积概率 |
| `prior_MAP_changed` | 两种先验下 MAP 是否不同 |

### 5.6 ★ 表 3：`<pair>.rho_sensitivity.csv`

长表，**每行 = 一个基因 × 一个先验 × 一个纯度**：

| 列 | 含义 |
|---|---|
| `pair_id`, `gene`, `prior`, `rho` | 情景标识 |
| `CN_MAP` | 该情景下最可能的 CN |
| `P_le1`, `P_ge3` | 累积概率 |

**用途：看"纯度不确定时结论会不会变"。** 同一基因在 `rho` 上 `CN_MAP` 是否一致，就是它的稳健性。

### 5.7 ★ 表 2：`sample_summary.tsv`

**每行一个配对样本**：

| 列 | 含义 |
|---|---|
| `pair_id`, `tumor_id`, `normal_id` | 标识 |
| `n_genes`, `n_baf_sites` | 可用基因数、杂合位点数 |
| **`rho_est`, `rho_ci_lo`, `rho_ci_hi`, `frac_LOH`** | **纯度估计与区间** |
| `rho_source` | `C_purity`（BAF 估计）/ `fallback_grid`（固定网格） |
| `rho_grid` | 本次实际用的纯度取值 |
| `c_med` | 参考基线 |
| `none_n_CN0..6`, `none_frac_CN2`, `none_frac_CN_le1`, `none_frac_CN_ge3` | **无先验**的 CN 分布 |
| `stad_*` | **有先验**的 CN 分布 |
| `n_MAP_changed`, `frac_MAP_changed` | **先验改变了多少基因的结论** |

---

## 6. 使用

### 6.1 最简（无 pileup，只跑 A/B/D）

```bash
./run_all.sh --pairs /path/to/pairs.tsv --out outputs
```

### 6.2 完整（含 BAF 纯度）

```bash
./run_all.sh \
  --pairs      /path/to/pairs.tsv \
  --pileup-dir /path/to/pileup \
  --out        outputs
```

### 6.3 命名不一致时（常见）

```bash
./run_all.sh \
  --pairs   /path/to/pairs.tsv \
  --panel   /path/to/panel.NC.bed \
  --baf-bed /path/to/panel.bare.bed \
  --pileup-dir /path/to/pileup \
  --out outputs
```

### 6.4 大样本量（并行）

```bash
JOBS=8 ./run_all.sh --pairs /path/to/pairs.tsv --out outputs
```

`JOBS` 控制 A 模块的 multicov 并行度（每对单独跑再合并）。
27 对 WES 在 `JOBS=6` 下约 20 分钟。

### 6.5 单独跑某一步

```bash
python3 A_normalize/normalize.py \
  --counts outputs/A/counts.tsv --order outputs/A/bam_order.tsv \
  --panel resources/panel520.chr.bed --gc resources/gene_gc_capture_hg38.csv \
  --unstable resources/unstable_genes_v2.csv --out outputs/A/r_matrix.tsv

python3 D_cn/infer_cn.py \
  --r outputs/A/r_matrix.tsv --rho outputs/C/rho_estimate.tsv \
  --stad-prior resources/stad_C.tsv --out-dir outputs/D
```

---

## 7. 参数

全部集中在 `config/config.yaml`，`run_all.sh` 会读取它（用 `config/build_args.py` 展开），
命令行参数优先。关键参数：

| 参数 | 默认 | 说明 |
|---|---|---|
| `A.min_count` | 200 | 肿瘤或正常任一边 reads 下限 |
| `A.gc_lo/gc_hi` | 0.30/0.68 | 极端 GC 判定 |
| `B.sigma_floor` | 0.098 | 单病人噪声底 |
| `B.z_floor` | 3.0 | 初筛最小 z |
| `C.baf_min_depth` | 20 | BAF 位点深度下限 |
| `D.cn_states` | 0..6 | CN 状态空间 |
| `D.hmm_L0` | 5e6 | 基因间距离尺度 |
| **`D.c_med`** | **2.0** | **参考基线（中位基因 CN）** |
| `D.prior_modes` | none,stad | 是否算有/无先验两套 |

---

## 8. 已知限制（请务必读）

1. **绝对 CN 不可从当前数据完全恢复**：全局剂量在归一化时丢失，且 `tot_ratio` 被文库大小污染（与 FACETS ploidy 相关仅 −0.16）。
2. **CN0 与 CN1 在深度上不可分**：小基因（如 MTAP，135 kb）尤其明显。
3. **先验会显著改变结论**：低纯度时先验可改变 40%+ 的基因判读；纯度正确时约 9%。
4. **B 模块的 z 不是检验统计量**：它是相对同 GC 基因的偏离分数，对照集本身含 CNV。
5. **IHC 是蛋白证据，不是 DNA CN 真值**。用 IHC 验证 DNA CN 时必须把"蛋白终点"和"DNA 终点"分开。
6. **本工具不宣称优于任何其他方法**。FACETS 等只能作为方法间比较，不是真值。
7. **正常样本被肿瘤污染**（癌旁）会系统性地把缺失"变轻"，且不会报错。

---

## 9. 复现性

v0.1 在 27 对 WES 上做过完整复现验证：

| 检查项 | 结果 |
|---|---|
| r_matrix | 14,040 行，最大绝对差 **0.000e+00** |
| 可用性 flag | 全同（11,448 ok） |
| C 模块 ρ | 27/27，最大绝对差 **0.000e+00** |
| 全基因 CN（11,448 对） | **100.000% 一致** |
| MTAP CN | 27/27 一致 |

---

## 10. 输出示例

表 1（节选）：

```
gene      r        rho_used  none_MAP  none_P_le1  stad_MAP  stad_P_le1  prior_MAP_changed
TNFRSF14  0.2138   0.296     2         0.0002      2         0.0001      False
SPEN      0.4579   0.296     3         0.0000      3         0.0000      False
```

表 2（节选）：

```
pair_id     rho_est  rho_ci_lo  rho_ci_hi  frac_LOH  none_frac_CN2  stad_frac_CN2  frac_MAP_changed
RS1824636   0.296    0.29       0.30       0.485     0.351          0.671          0.423
```

> 最后一列：在这个低纯度样本上，**加先验让 42% 的基因改变了 CN 判读**。

表 3（节选）：

```
pair_id     gene      prior  rho   CN_MAP  P_le1   P_ge3
RS1824636   TNFRSF14  none   0.29  2       0.0059  0.5566
```

---

## 11. 目录结构

```
code_261130/
├── run_all.sh                 一键运行
├── setup.sh                   环境自检 / 一键安装
├── environment.yml            conda 环境（推荐）
├── requirements.txt           pip 依赖
├── Dockerfile                 容器
├── config/
│   ├── config.yaml            全部参数
│   └── build_args.py          YAML → shell 变量
├── A_normalize/
│   ├── count_reads.sh         reads → 每基因计数（支持并行）
│   └── normalize.py           计数 → 相对剂量 r
├── B_screen/screen.py         初筛
├── C_purity/
│   ├── extract_baf.sh         pileup → 杂合位点 BAF
│   └── estimate_rho.py        BAF → 纯度 ρ
├── D_cn/infer_cn.py           CN 推断（三张表）
├── resources/                 panel / GC / 黑名单 / STAD 先验
└── examples/pairs.tsv         配对表模板
```

---

## 12. 版本

- **v0.1（2026-11-30）**：首版；27 对 WES + 13 对 panel 验证通过
- 噪声底 σ=0.098 来自 13 对 panel 数据的分箱 GC 拟合
- STAD 先验来自 TCGA-STAD 的 CNV 调用
