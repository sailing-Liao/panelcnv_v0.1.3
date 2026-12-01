# GC panel CNV：配对样本的基因级拷贝数推断（v0.1.3）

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

---

## 0.1 v0.1.1 相对 v0.1 改了什么

| # | 问题 | 改动 |
|---|---|---|
| 1 | **D 把不可靠基因整行删掉**（违反"测不准就给宽结果"） | 改为**全部保留**，`flag != ok` 的基因 σ 放大到 `unreliable_sigma`，标 `call_status=low_confidence`，不进汇总 |
| 2 | **σ 用队列跨样本 sd，把真实 CNV 当噪声** | 改为 **Poisson 计数噪声**：`σ = max(sqrt(1/T+1/N)/ln2, sigma_floor)`。实测 MTAP 在 27 例里跨样本 sd=0.446（因为它真的缺失），用旧的会抹平信号 |
| 3 | **黑名单把 CDKN2A/2B 吞掉** | `unstable` 从 `flag` 里拆出，**只用于 A 的 GC 拟合**，不再影响 CN 判定 |
| 4 | **GC 拟合被低覆盖基因污染** | 拟合只用 `flag==ok 且非 unstable` 的基因。实测 `low_count` 基因的 r 均值 **+2.58**（vs ok 的 −0.15），旧拟合被严重带偏 |
| 5 | **B 模块价值有限、且其 σ 与 D 语义冲突** | **整个 B 模块删除**（v0.1.3），避免误解 |
| 6 | **C 把 LOH 峰钉死在 ρ/2**（只对 2/0 成立） | 改为 **c_loh ∈ {1,2,3} 三种假设并列输出**，默认 c=2，并给出 `rho_c1/rho_c2/rho_c3` |
| 7 | **C 只交替一轮、CI 固定 π** | 改为 **3 轮交替**；CI 剖面**每个网格点重新优化 π** |
| 8 | **相邻基因被强制同状态**（gap=0 → pc=1e-4） | 新增 `--min-pc`（默认 1e-2），允许 focal 事件 |
| 9 | **L0 未标定** | 新增 `<pair>.l0_sensitivity.tsv`，扫 L0 = 1e6 / 5e6 / 2e7 |
| 10 | **CN 上限 0..6 没写进限制** | 写进 §8 限制清单 |
| 11 | **sd_excess 定义未文档化** | 见 §4.4，并说明它只用于 GC 拟合 |
| 12 | **表 3 的 ρ 网格用了 0.01 宽的条件 CI**（假稳健） | 改用 `{rho_c1, rho_baf, rho_c3}`，加 `rho_source`；表 2 加 5 列有效范围 |
| 13 | **表 2 没输出有效范围**（正文说 25 倍，表里给 0.01） | 表 2 新增 `rho_lo_eff/hi_eff/width/uncertainty/loh_peak_dev`；旧列改名 `rho_ci_*_c2` |
| 14 | **C 在全样本位点不足/空输入时崩溃** | 补齐 `too_few_sites` 字段；空输入强制数值化并给友好提示；schema 恒定 18 列 |
| 15 | **旧格式 rho 表会静默退回单点 ρ、rho_source 为空** | 退回固定网格并打警告；`rho_source` 标 `grid` |
| 16 | **边界路径仍会把"假窄区间"带回来** | fallback 给 `width=0.4, unc=wide`；缺 `lo_eff` 时重建或置 NaN，不回落到 0.01 CI |

**唯一没改的：CN 状态空间仍是 0..6。** 扩增侧（如 11q13）会饱和，见 §8。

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
- [ ] `stad_C.tsv`：**默认需要**（`prior_modes` 含 `stad`）；不想用先验就把 `prior_modes` 改成 `["none"]` 或传 `--prior-modes none`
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

### 3.4 ρ 与 LOH 状态是**精确退化**的（重要）

C 模块的 BAF 混合模型里，LOH 成分的位置取决于 LOH 后的总拷贝数 c：

```
d(c, ρ) = |BAF − 0.5| = c·ρ / [2(2 + ρ(c − 2))]
   c=1 → ρ/(2(2−ρ))      c=2 → ρ/2（拷贝中性）      c=3 → 3ρ/(2(2+ρ))
```

**反解 ρ：给定峰位置 d，`ρ = 4d / [c − 2d(c−2)]`。**

也就是说：**数据只能确定峰位置 d，不能同时确定 (c, ρ)。**
(c, ρ) 落在同一条曲线上，**三个拟合的似然完全相同**（实测 Δnegll ≤ 0.03，多数 1e-6 量级）。

**27 例实测：**

| 假设 | ρ 中位 | Δnegll |
|---|---|---|
| c = 1 | 0.555 | ~1e-6 |
| **c = 2（默认）** | **0.384** | — |
| c = 3 | 0.294 | ~1e-6 |

> ⚠️ **这不是"三种假设各自的支持度"，而是同一个解的三种重参数化。**
> 所以 `rho_c1/rho_c2/rho_c3` 不能当作"ρ 的置信区间"来读。
> 真正被数据确定的是 `loh_peak_dev`（峰位置 d）；`rho_baf` 是"在 c=2 假设下"的 ρ。

**要真正拆开 (ρ, c)，必须同时用深度**（深度给 C、BAF 给 M），那是另一条线（v0.2）。

**因此表 3 的 ρ 网格用的是 `{rho_c1, rho_baf, rho_c3}`，不是 C 的统计 CI。**
统计 CI 只有 0.01 宽（条件在 c=2 下），而 (ρ,c) 退化跨度是 **0.25**（25 倍）——
用 CI 做网格会给出"很稳"的假象。表 3 的 `rho_source` 列标明这一行是哪个假设。

`rho_estimate.tsv` 另给 `rho_lo_eff / rho_hi_eff / rho_width / rho_uncertainty`：
有效范围 = c 退化跨度 ∪ 条件 CI，分级 `narrow`(<0.10) / `moderate` / `wide`(≥0.25)。

---

## 4. 输入格式

### 4.0 输入总览：我们和 FACETS 的输入**不完全一样**

**先看这张表，这是最容易误解的地方：**

| | **FACETS** | **本流程** |
|---|---|---|
| **唯一/主要输入** | **pileup**（snp-pileup 的输出，1 个文件） | **配对 BAM ×2**（A 模块）+ **pileup**（仅 C 模块） |
| 从哪来 | `snp-pileup <dbSNP.vcf> <out> <normal.bam> <tumor.bam>` | A：`bedtools multicov` 直接数 BAM；C：同上生成 pileup |
| 深度信息 | 从 pileup 的 `File1R/A/File2R/A` 取 | **从 BAM 直接按 panel 区间精确计数**（不走 pileup） |
| 等位信息 | 从 pileup 的 BAF 取 | 从 pileup 的 BAF 取（**同一个格式**） |
| 覆盖范围 | 全基因组/全外显子（按 SNP 分布） | **只算 panel BED 里的基因**（默认 520 个） |
| 额外需要 | dbSNP VCF | panel BED、每基因 GC、STAD 先验（都已随包） |

**结论：**

- **C 模块和 FACETS 共用同一个 pileup 格式** —— 我们的 `extract_baf.sh` 读的就是 FACETS snp-pileup 的原始输出；
- **但 A 模块不用 pileup**，它直接从 BAM 数每个 panel 区间的 reads（这样 panel 内计数最准，也不受 SNP 稀疏的影响）；
- **所以"我们的输入"= FACETS 的输入（pileup）+ BAM + panel BED + 三张资源表。**

**两条运行路径：**

| 路径 | 需要什么 | 能得到什么 |
|---|---|---|
| **最小**（不跑 C） | `pairs.tsv`（BAM×2）+ `panel.bed` + GC 表 + sd 表 | A + D（ρ 用 fallback 网格，表 2 标 `rho_source=fallback_grid`） |
| **完整** | 上面 + **pileup**（或用 `make_pileup.sh` 生成）+ STAD 先验 | A + C + D（有自己的 ρ 估计） |

**流程示意：**

```
tumor.bam + normal.bam ──A(bedtools multicov)──> r + σ ──┐
                                                          ├──D──> 表1/2/3
tumor.bam + normal.bam + dbSNP.vcf                        │
        └──snp-pileup──> pileup ──C1──> BAF ──C2──> ρ ───┘
                                    （与 FACETS 共用同一份 pileup）
                                          STAD 先验 ──────┘
```

---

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

### 4.4 不稳定基因 / 队列 sd（`resources/gene_sd_cohort*.csv`）

| 文件 | 来源 | 用途 |
|---|---|---|
| `unstable_genes_v2.csv` | 13 对 panel | 旧表，含 `sd_obs / sd_excess / UNSTABLE` |
| `gene_sd_cohort27.csv` | **27 例 WES**（v0.1.1 新增） | 新表，同上 |

```
gene,sd_obs,sd_excess,median_count,UNSTABLE
CDKN2A,0.531,0.422,...
```

**定义**：`sd_obs` = 该基因在各样本 r 的跨样本标准差；
`sd_excess = sqrt(max(sd_obs² − σ_meas², 0))`，σ_meas 取 0.098。

**⚠️ 重要：这张表只用于 A 的 GC 曲线拟合排除，不进入 CN 推断。**

原因：跨样本 sd 会把**真实 CNV** 算成"噪声"。27 例实测：

| 基因 | sd_excess | 真相 |
|---|---|---|
| **MTAP** | **0.446** | 部分样本确实缺失 |
| CDKN2A | 0.531 | 部分样本确实缺失 |
| CDKN2B | 0.585 | 同上 |
| ERBB2 | 1.619 | 部分样本确实扩增 |

如果拿它当 σ，**最想看的基因反而会被抹平**。所以 v0.1.1 起 σ 改用 Poisson 计数噪声（见 §5.5）。

**多队列的用法**：
- **多个样本一起分析** → 用这批样本自己的 `sd_obs` 重算一张表（脚本见 §4.4.1）；
- **单样本分析** → 队列 sd 无法估计，但 **σ 不受影响**（Poisson 只用该样本自己的计数），只需沿用任意一张 `UNSTABLE` 表做 GC 拟合排除。

#### 4.4.1 重算一张队列 sd 表

```bash
python3 - <<'EOF'
import pandas as pd, numpy as np
r = pd.read_csv('outputs/A/r_matrix.tsv', sep='\t')
r = r[r.flag == 'ok']
g = r.groupby('gene').r.agg(std='std', count='count')
g['sd_obs'] = g['std']
g['sd_excess'] = np.sqrt(np.maximum(g.sd_obs**2 - 0.098**2, 0))
g['UNSTABLE'] = g.sd_excess > 0.318
g[['sd_obs','sd_excess','UNSTABLE']].reset_index().to_csv('my_cohort_sd.csv', index=False)
EOF
```

### 4.5 STAD 先验（`resources/stad_C.tsv`）—— **已随包提供**

**形状 520 基因 × 214 个 TCGA-STAD 样本**，值是整数 CN（0–362，362 = 高扩增）。

**构造方式**（`D_cn/infer_cn.py: load_stad_prior`）：

```
dev_g,s = C_g,s − median_s(C_·,s)          # 相对该样本中位数
P_g(CN=c) ∝ count_s(dev_g,s == c−2) + 0.5  # 加 0.5 伪计数后归一化
```

**所以先验编码的是"偏离本样本中位数的程度"**，与 A 的中位数中心化在同一个坐标系——
这是设计上的刻意对齐，不是巧合。

**注意**：这是**队列先验**，不是本样本的测量。用 `--prior-modes none` 可完全不使用它。

### 4.6 pileup（C 模块的输入）——**怎么生成**

C 的 BAF 来自 FACETS 的 `snp-pileup`。**本包不附带 pileup 文件**（中间产物，且依赖 dbSNP 版本），
但提供生成脚本：

```bash
./C_purity/make_pileup.sh \
  --pairs pairs.tsv \
  --vcf   dbSNP_common.hg38.vcf.gz \
  --out   pileup/ \
  --jobs  8
```

产物：`pileup/<pair_id>.snp_pileup.gz`，格式

```
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D,File2R,File2A,File2E,File2D
```

**约定 File1 = 正常，File2 = 肿瘤**（脚本内部保证了顺序）。

#### 三个必须注意的点

| 点 | 说明 |
|---|---|
| **① VCF 的染色体命名必须与 BAM 一致** | `chr1` vs `NC_000001.11` 不匹配 → **0 个位点，且不报错** |
| **② SNP 密度决定 C 的质量** | 实测：exac 子集（5.8 万位点）→ 184 个杂合位点；dbSNP common → 878 个。**位点越多，ρ 越稳** |
| **③ 两种 profile** | `ours`（`-A -d 4000 -P 50 -q 0 -Q 0`，27 例验证用的设置）/ `clean`（`-q 20 -Q 20 -d 1000`，一般推荐）。**逐值复现必须用 `ours`** |

**没有 pileup 也能跑**：C 模块跳过，D 用 `fallback_rho_grid` 的固定纯度网格（表 2 会标 `rho_source=fallback_grid`）。

---

## 4.7 这个包是否自包含？

| 内容 | 在仓库里？ | 备注 |
|---|---|---|
| 全部代码（A/C/D + run_all + setup） | ✅ | |
| panel BED ×3（chr / NC_ / bare） | ✅ | 同一套 520 基因 |
| 每基因 GC | ✅ | |
| **TCGA-STAD 先验（520×214）** | ✅ | `resources/stad_C.tsv` |
| 队列 sd 表（13 对 / 27 例） | ✅ | 只用于 GC 拟合排除 |
| conda 环境 / Dockerfile | ✅ | |
| **BAM / FASTQ** | ❌ | 需自备（未去标识化的原始数据） |
| **SNP VCF（dbSNP / gnomAD）** | ❌ | 需自备，见 §4.6 |
| **pileup** | ⚠️ | 可用 `make_pileup.sh` 生成 |

**所以：`git clone` 后，只要有 BAM + SNP VCF，就能跑出我们的结果。**
A/C/D 全部确定性（无随机数），同一输入 + 同一环境 → 逐值一致。

---

## 5. 输出格式

```
<out>/
├── A/
│   ├── counts.tsv            原始计数（chr start end gene + 每 BAM 一列）
│   ├── bam_order.tsv         列顺序说明
│   └── r_matrix.tsv          相对剂量长表（见 5.1）

├── C/                        （仅当提供 pileup）
│   ├── baf_sites.tsv         杂合位点（见 5.2）
│   └── rho_estimate.tsv      纯度估计（见 5.3）
└── D/
    ├── <pair>.cn_probabilities.csv   ★ 表 1（见 5.4）
    ├── <pair>.rho_sensitivity.csv    ★ 表 3（见 5.5）
    ├── <pair>.l0_sensitivity.tsv     L0 平滑强度敏感性
    └── sample_summary.tsv            ★ 表 2（见 5.6）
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
| `sd_excess` | 该基因的队列级离散度（**只用于 GC 拟合排除，不进入 CN 推断**） |
| `unstable` | 是否属于不稳定基因（同上） |
| `gc_fit_used` | 是否参与了 GC 曲线拟合 |
| `flag` | `ok` / `low_count` / `no_gc` / `extreme_gc`（**v0.1.2 起不再有 `blacklist`**） |

### 5.2 `baf_sites.tsv`

无表头六列：`gene, chrom, pos, tumor_baf, tumor_depth, sample`

### 5.3 `rho_estimate.tsv`

| 列 | 含义 |
|---|---|
| `pair_id`, `n_sites` | 配对与杂合位点数 |
| **`rho_baf`** | **只用 BAF 的纯度估计（条件在 c=2 下）** |
| `rho_ci_lo`, `rho_ci_hi` | 剖面似然区间（ΔlogL<2，**条件在 c=2 下**） |
| **`loh_peak_dev`** | **真正被数据确定的量：LOH 峰位置 d** |
| `frac_LOH` | 估计的 LOH 位点比例 |
| `c_loh` | 主估计用的 LOH 拷贝数（默认 2） |
| `rho_c1`, `rho_c2`, `rho_c3` | c=1/2/3 下的 ρ（**同一解的重参数化，不是三种支持度**） |
| `n_outside_grid` | 落在网格外的点数（诊断用） |
| `status` | `ok` / `too_few_sites` / `fit_failed` |

**这是模型估计，不是真值。**

### 5.4 ★ 表 1：`<pair>.cn_probabilities.csv`

**每行一个基因**，在参考纯度 `rho_used` 下：

| 列组 | 含义 |
|---|---|
| `pair_id, gene, chr, start, end, gc, r` | 基因信息 |
| `count_T`, `count_N` | 原始 reads（σ 由它们算出） |
| `sigma` | **Poisson 噪声** `max(sqrt(1/T+1/N)/ln2, sigma_floor)` |
| `flag` | `ok` / `low_count` / `no_gc` / `extreme_gc` |
| `unstable` | 是否属于不稳定基因（只影响 A 的 GC 拟合） |
| `usable` | 是否可判读（`flag=='ok'`） |
| `call_status` | `callable` / `low_confidence` |
| **`z_gc`** | **模型无关量**：相对"同 GC 基因中位数"的稳健偏离（MAD 归一化） |
| `n_gc_controls` | 该基因的 GC 匹配对照数（<30 时 `z_gc` 为空） |
| `detect_limit` | `3σ`，该基因的检测下限 |
| `rho_used`, `c_med_used` | 本次用的纯度与基线 |
| **`none_P0` … `none_P6`** | **无先验**时 CN=0..6 的概率 |
| `none_MAP`, `none_P_le1`, `none_P_ge3` | 无先验的 MAP 与累积概率 |
| **`stad_P0` … `stad_P6`** | **有先验（TCGA-STAD）**时 CN=0..6 的概率 |
| `stad_MAP`, `stad_P_le1`, `stad_P_ge3` | 有先验的 MAP 与累积概率 |
| `prior_MAP_changed` | 两种先验下 MAP 是否不同（**1/0，不可判读为空**；v0.1.2 起由 True/False 改为 1/0） |
| **`LOH_call`** | **`LOH` / `balanced` / `ambiguous` / `no_data`**（来自 C 的每基因 BAF） |
| `LOH_frac` | 该基因位点属于 LOH 成分的平均后验概率 |
| `LOH_n_het` | 该基因的杂合位点数 |

**✅ `LOH_call` 对 (ρ,c) 退化几乎免疫**：实测 c=1 与 c=2 的 `loh_frac` 最大差 **0.00004–0.0034**，
c=3 最大差 **0.035**。所以即使 ρ 不可识别，**这一列是可信任的**（它只依赖 LOH 峰位置 d）。

**⚠️ `LOH_call` 对 CN0 天然无信息。** 纯合缺失时肿瘤不贡献 reads，观测 BAF 全来自正常细胞
→ 恒为 0.5 → `balanced`。所以 `LOH_call` 只能与 **CN1 / CN3+** 交叉验证，
**不能用来确认或排除 CN0**（例：PT19 是 CN0，但 `LOH_call=balanced`，两者不矛盾）。

### 5.5 ★ 表 3：`<pair>.rho_sensitivity.csv`

长表，**每行 = 一个基因 × 一个先验 × 一个 ρ 情景**：

| 列 | 含义 |
|---|---|
| `pair_id`, `gene`, `prior`, `rho` | 情景标识 |
| **`rho_source`** | **`c=1` / `c=2` / `c=3`**（这一行假设的 LOH 拷贝数） |
| `CN_MAP` | 该情景下最可能的 CN（不可判读为空） |
| `P_le1`, `P_ge3` | 累积概率 |
| `call_status` | `callable` / `low_confidence` |

**ρ 网格 = `{rho_c1, rho_baf, rho_c3}`**，覆盖 (ρ,c) 退化跨度（不是 0.01 宽的条件 CI）。

**用途：看"ρ 不确定时结论会不会变"。** 同一基因在三个 `rho_source` 上 `CN_MAP` 是否一致，
就是它对 (ρ,c) 假设的稳健性。

### 5.6 ★ 表 2：`sample_summary.tsv`

**每行一个配对样本**：

| 列 | 含义 |
|---|---|
| `pair_id`, `tumor_id`, `normal_id` | 标识 |
| `n_genes`, **`n_callable`**, `n_baf_sites` | 总基因数、可判读基因数、杂合位点数 |
| `c_loh`, `rho_c1`, `rho_c2`, `rho_c3` | LOH 假设与三种重参数化（见 §3.4） |
| **`rho_est`** | **纯度点估计（条件在 c=2 下）** |
| `rho_ci_lo_c2`, `rho_ci_hi_c2` | **条件在 c=2 下的统计 CI（宽约 0.01，别单独用）** |
| **`rho_lo_eff`, `rho_hi_eff`, `rho_width`** | **有效范围 = (ρ,c) 退化跨度 ∪ 条件 CI（宽约 0.25）** |
| `rho_uncertainty` | 分级（`narrow`<0.10 / `moderate` / `wide`≥0.25）——**阈值是人为的，以 `rho_width` 数值为准** |
| **`loh_peak_dev`** | **真正被数据确定的量：LOH 峰位置 d** |
| `frac_LOH` | LOH 位点比例 |
| `rho_source` | `C_purity`（BAF 估计）/ `fallback_grid`（固定网格） |
| `rho_grid` | 本次实际用的纯度取值 |
| `c_med` | 参考基线 |
| `none_n_CN0..6`, `none_frac_CN2`, `none_frac_CN_le1`, `none_frac_CN_ge3` | **无先验**的 CN 分布 |
| `stad_*` | **有先验**的 CN 分布 |
| `n_MAP_changed`, `frac_MAP_changed` | **先验改变了多少基因的结论** |

---

## 6. 使用

### 6.1 最简（无 pileup，只跑 A/C/D）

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
4. **本版本没有 B 模块**（v0.1.2 删除）。"不依赖 CN 模型"的信号用表 1 的 **`z_gc`** 列
   （相对同 GC 基因中位数的稳健偏离），它不依赖 ρ / 先验 / `c_med` 三个假设。
5. **IHC 是蛋白证据，不是 DNA CN 真值**。用 IHC 验证 DNA CN 时必须把"蛋白终点"和"DNA 终点"分开。
6. **本工具不宣称优于任何其他方法**。FACETS 等只能作为方法间比较，不是真值。
7. **正常样本被肿瘤污染**（癌旁）会系统性地把缺失"变轻"，且不会报错。
8. **CN 状态空间硬上限是 0..6。** 扩增侧会饱和：11q13/CCND1 的 r≈2.96 按 ρ 反算需要 CN 40–56，模型只能给 6。**缺失侧不受影响。**
9. **ρ 与 LOH 状态 c 退化**（见 §3.4）：同一批数据只改 c，ρ 中位可从 0.555 变到 0.294。
10. **BAF 的 LOH 判定需要足够杂合位点**：每基因 ≥3 个才出 `LOH_call`，否则 `no_data`（27 例里约 44% 的**基因-样本对**是 `no_data`；**MTAP 本身**是 7/27 例）。

---

## 8.1 判定终点与验证金标准（重要）

**本流程输出的是 CN 概率，不是临床判定。** 如果要给出"缺失/不缺失"的结论，必须单独定义规则，
并且明确规则是**探索性的**。

### 8.1.1 本项目当前采用的定义

| 终点 | 定义 | 证据 |
|---|---|---|
| **DNA 终点** | `P(CN=0) ≥ 0.9` → 纯合缺失 | 无独立 DNA 验证 |
| **蛋白终点** | MTAP IHC 阴性 → 蛋白缺失 | 27 例 IHC |

**金标准（当前这批数据）**：

```
IHC 3 例"缺失"  → 金标准 CN=0
其余 24 例"有表达" → 金标准 非CN0（不要求是 CN2）
```

**理由**：单拷贝（CN1）仍可表达蛋白，所以"有表达"不等于"CN=2"。
**这是蛋白终点，不是 DNA 终点。**

### 8.1.2 不确定性怎么报

用户要求：**当 `P(CN=0)` 与 `P(CN=1)` 都在 0.5 附近时，不要强行判定，只输出到表里。**

建议的判定分档（`cn_probabilities.csv` 已有全部原料）：

| `P(CN=0)` | 判定 |
|---|---|
| ≥ 0.90 | CN0（纯合缺失） |
| 0.50–0.90 | 倾向 CN0，低置信 |
| **P(CN=0) 与 P(CN=1) 都在 0.30–0.70** | **ambiguous —— 只报告，不判定** |
| `P(CN=1)` ≥ 0.90 | CN1（单拷贝） |
| 其他 | 按 MAP |

### 8.1.3 当前这批 27 例的结果（v0.1.3）

**MTAP 的判定强烈依赖 (ρ,c) 假设**（表 3 的三个 `rho_source`；下表为 `prior=stad`）：

| ρ 假设 | 3 个缺失样本的 CN | 敏感度 | 特异度 | 准确率 | 假阳性 |
|---|---|---|---|---|---|
| **c=1** | [1, 0, 0] | **2/3** | **24/24** | 26/27 | — |
| **c=2（默认）** | [0, 0, 0] | **3/3** | **23/24** | **26/27** | PT04 |
| **c=3** | [0, 0, 0] | **3/3** | **22/24** | 25/27 | PT04, PT05 |

> **PT19 是最敏感的那个样本**：c=1 时 ρ=0.581 → CN1；c=2 时 ρ=0.409 → CN0。
> 它恰好落在两个状态的边界上，所以在任何单一 ρ 下的判定都不应被当作定论。

**结论：`CN=0` 规则在当前数据上给 3/3 敏感、23/24 特异（c=2 假设下）；
换成 c=1 会变成 2/3 + 24/24。这个依赖性必须随结果一起报告。**

**唯一的假阳性是 PT04**：IHC 有表达（H-score 198），但我们给 CN0、FACETS 给 CN1。
它有 ~35 Mb 的 chr9p 缺失（FACETS segment：cnlr=−1.71, mafR=0.62, tcn=1, lcn=0），
MTAP 区只有 2 个杂合位点。**这是目前唯一无法用现有数据解决的问题**，建议 FISH/ddPCR 复核。

> **`low_confidence` 行的 `*_MAP` 是空的**（v0.1.2 起）：σ 被放大后 MAP 仍可能看起来很确定，
> 所以直接不给整数结论，只保留概率列。
>
> ⚠️ 3 个阳性 → 敏感度的 95% CI 下界约 **29%**；`CN=0` 阈值是事后选的。
> **不能声称已校准。**

---

## 9. 复现性与版本间差异

**v0.1.2 不承诺与 v0.1 逐值一致。** 只承诺**主结论一致**。

| 版本 | A 的 ok 数 | GC 拟合 | σ | MTAP `CN=0` 规则 |
|---|---|---|---|---|
| v0.1 | 11,448 | 只排除黑名单 | 队列 `sd_excess` | 3/3, 23/24, 26/27 |
| **v0.1.2** | **11,782** | 排除 low_count/extreme/unstable | **Poisson** | **3/3, 23/24, 26/27** |

**逐值差异来源**：GC 拟合的 mask 变了 → r 的 median|Δ| = **0.021**、max **0.59**、
11.6% 的行 |Δ|>0.1；全基因 MAP 与 v0.1 相比变了 **13.4%**。

**4 个 CN0 样本（PT04/19/21/25）在所有版本里都没变。**

**同一版本内的可复现性**：27 对在相同输入下重跑，r 与 ρ 的最大绝对差均为 **0.000e+00**。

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
pair_id     rho_est  rho_ci_lo_c2  rho_ci_hi_c2  rho_lo_eff  rho_hi_eff  rho_width  rho_uncertainty  loh_peak_dev
RS1824636   0.296    0.29          0.30          0.219       0.457       0.238      moderate         0.148
```

> `rho_ci_*_c2` 是条件在 c=2 下的统计区间（宽 0.01）；`rho_lo_eff/hi_eff` 才是**含 (ρ,c) 退化**的有效范围（宽 0.24）。
> **不要只读 `rho_ci_*_c2`。**

> 最后一列：在这个低纯度样本上，**加先验让 42% 的基因改变了 CN 判读**。

表 3（节选）：

```
pair_id     gene      prior  rho   CN_MAP  P_le1   P_ge3
RS1824636   TNFRSF14  none   0.29  2       0.0059  0.5566
```

---

## 11. 目录结构

```
code_261201/                   (= GitHub sailing-Liao/panelcnv_v0.1.3)
├── run_all.sh                 一键运行
├── REPRODUCE.md               ★ 给复现者：数据准备 / 命名 / 验收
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
├── C_purity/
│   ├── make_pileup.sh         BAM + SNP VCF → pileup（C0）
│   ├── extract_baf.sh         pileup → 杂合位点 BAF（C1）
│   └── estimate_rho.py        BAF → 纯度 ρ（C2）
├── D_cn/infer_cn.py           CN 推断（三张表）
├── resources/
│   ├── panel520.{chr,NC,bare}.bed   同一套 520 基因的三种命名
│   ├── gene_gc_capture_hg38.csv     每基因捕获 GC
│   ├── stad_C.tsv                   TCGA-STAD 先验（520×214）
│   ├── unstable_genes_v2.csv        13 对队列的 sd 表
│   └── gene_sd_cohort27.csv         27 例队列的 sd 表
└── examples/pairs.tsv         配对表模板
```

---

## 12. 版本

- **v0.1（2026-11-30）**：首版
- **v0.1.1（2026-12-01）**：修 12 项（σ→Poisson、GC 拟合、C 的 LOH 状态、L0 敏感性等）
- **v0.1.2（2026-12-01）**：**删除 B 模块**；修 `sig` 索引 bug；C 改为报告 `loh_peak_dev`；`low_confidence` 不给 MAP
- **v0.1.3（2026-12-01）**：表 3 网格改用 (ρ,c) 退化跨度（26.7% 判读会变，v0.1.2 仅 1.75%）；
  表 2 输出有效范围 5 列；`z_gc/n_gc_controls/detect_limit` 进表 1；
  修 C 的崩溃路径与 schema；旧格式 rho 表退回网格并标 `grid`；边界路径不再产生假窄区间
- 噪声底 σ=0.098 来自 13 对 panel 数据的分箱 GC 拟合
- STAD 先验来自 TCGA-STAD 的 CNV 调用
