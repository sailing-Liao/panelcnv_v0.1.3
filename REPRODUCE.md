# 复现指南（给复现者）

本文档说明**要用这套工具复现我们的结果，需要哪些数据、怎么放、怎么跑、怎么验收**。

---

## 1. 一句话：需要三样东西

| # | 需要什么 | 谁提供 | 备注 |
|---|---|---|---|
| ① | **配对 BAM**（肿瘤 + 正常） | 已有 | 排序过、有 `.bai` |
| ② | **配对表** `pairs.tsv` | 已有（`pairing/*.txt`） | 三列：`pair_id  tumor.bam  normal.bam` |
| ③ | **pileup**（FACETS snp-pileup 输出） | **就是 FACETS 复现时用的那份** | 见 §3 |

外加本仓库自带的：panel BED、GC 表、STAD 先验、sd 表 —— **不需要额外准备**。

**没有 pileup 也能跑**（A + D），但拿不到我们自己的纯度估计 ρ。

---

## 2. ⚠️ 最容易出错的地方：染色体命名

**同一个 panel 需要三个版本**，用错会**静默失败**（0 reads / 0 位点，不报错）：

| 环节 | 用哪个 BED | 为什么 | 仓库里的文件 |
|---|---|---|---|
| **A（数 reads）** | `panel520.NC.bed` | 必须匹配 **BAM header**（`NC_000001.11`） | `resources/panel520.NC.bed` |
| **C（提 BAF）** | `panel520.bare.bed` | 必须匹配 **pileup 的 Chromosome 列**（裸数字 `1`） | `resources/panel520.bare.bed` |
| D | 不需要 BED | 只用 r_matrix | — |

> 如果某家的 BAM 是 `chr1` 命名，A 就改用 `resources/panel520.chr.bed`。
> **判断方法**：`samtools view -H tumor.bam | grep '^@SQ' | head -3`

---

## 3. pileup：就是 FACETS 复现用的那份

**是的，同一份文件。** 位置：

```
<DATA_ROOT>/BeiZhong/analysis_out/snp_pileup_1024/samples/<公司>/<pair_id>__<hash>/
    ├── <pair_id>__<hash>.snp_pileup.gz           ← 用这个（normalized）
    └── <pair_id>__<hash>.native.snp_pileup.gz    ← 不要用（RefSeq 命名，会 0 位点）
```

**这份 pileup 的生成设置**（上游 FACETS 流程用的）：

```bash
snp-pileup --count-orphans --gzip -P 50 -d 4000 \
    <dbSNP151_common，已重标到 BAM 的染色体字典> \
    <out>.snp_pileup.gz \
    normal.bam tumor.bam
# 注意：File1 = normal（第一个 BAM），File2 = tumor
```

**它的 `Chromosome` 列是裸数字**（`1`、`2`…），所以 C 必须配 `--baf-bed panel520.bare.bed`。

### 3.1 把 pileup 整理成工具期望的目录

工具要求 `<pileup_dir>/<pair_id>.snp_pileup.gz`（按 pair_id 命名）。用软链即可：

```bash
mkdir -p pileup
while read -r pid tum nor; do
  src=$(find <DATA_ROOT>/BeiZhong/analysis_out/snp_pileup_1024/samples \
        -name "${pid}__*.snp_pileup.gz" ! -name "*.native.*" | head -1)
  [ -n "$src" ] && ln -sf "$src" "pileup/${pid}.snp_pileup.gz"
done < pairs.tsv
```

> `<pair_id>` 指的是**测序样本 ID**（如 `BP2209652`、`CP70074724`），
> 而 pileup 目录名是 `<pair_id>__<hash>`，hash 部分不用管。

### 3.2 如果没有 pileup，自己生成

```bash
./C_purity/make_pileup.sh --pairs pairs.tsv --vcf <dbSNP.vcf.gz> --out pileup/ --jobs 8
```

**要逐值复现我们的结果，必须用 `--profile ours`（默认）+ 同一份 VCF + 同一批 BAM。**
换 SNP 列表会导致位点数变化 → ρ 变化 → CN 变化（实测：exac 子集 184 位点 vs dbSNP common 878 位点）。

---

## 4. 跑

```bash
# 0) 环境
conda env create -f environment.yml && conda activate gc_cnv
./setup.sh          # 自检：python/包/bedtools/samtools/snp-pileup/资源

# 1) 一条命令
./run_all.sh \
  --pairs    pairs.tsv \
  --out      outputs \
  --panel    resources/panel520.NC.bed \
  --baf-bed  resources/panel520.bare.bed \
  --pileup-dir pileup

# 大样本量：加 JOBS=8 ./run_all.sh ...
```

**27 对 WES 的参考耗时**：A 约 20 分钟（`JOBS=6`），C 约 1–2 分钟，D 约 40 秒。

---

## 5. 验收：跑出来应该看到什么

### 5.1 产物清单（每对一个）

```
outputs/
├── A/  counts.tsv, bam_order.tsv, r_matrix.tsv
├── C/  baf_sites.tsv, rho_estimate.tsv, gene_baf.tsv
└── D/  <pair>.cn_probabilities.csv     ← 表1 每基因 CN 概率
        <pair>.rho_sensitivity.csv      ← 表3 ρ 敏感性
        <pair>.l0_sensitivity.tsv       ← L0 敏感性
        sample_summary.tsv              ← 表2 每样本汇总
```

### 5.2 三个必须检查的数字

| 检查 | 期望 | 不符说明 |
|---|---|---|
| `r_matrix.tsv` 行数 | 27 × 520 = **14,040** | panel 或 BAM 数不对 |
| `flag=='ok'` 比例 | 约 **84%**（11,782/14,040） | 太低 = 深度不足或 BED 错 |
| `baf_sites.tsv` 位点数 | 27 例约 **36,545**（每例 865–1,827） | 接近 0 = **命名不匹配**（见 §2） |
| `sample_summary.tsv` 的 `rho_est` | 0.23–0.76，中位 **0.38** | 全空 = C 没跑 |
| `rho_width` | 中位 **0.25** | 若是 0.01，说明用了旧格式 rho 表 |

### 5.3 和我们的结果对照（MTAP，`prior=stad`）

| ρ 假设 | 敏感度 | 特异度 | 准确率 |
|---|---|---|---|
| c=1 | 2/3 | 24/24 | 26/27 |
| **c=2（默认）** | **3/3** | **23/24** | **26/27** |
| c=3 | 3/3 | 22/24 | 25/27 |

3 个 IHC 缺失样本（在 c=2 下）应得到 **CN=0**。

---

## 6. 交付时必须说清的 4 件事

1. **这是条件化结果，不是绝对 CN。**
   `CN=2` 是定义（中位基因），不是测量。绝对 CN 需要外部锚（FISH/ddPCR/全基因组）。

2. **ρ 不可识别，只能给区间。**
   BAF-only 能确定的只有 LOH 峰位置 `loh_peak_dev`；(ρ, c) 精确退化，跨度约 0.25。
   表 2 的 `rho_ci_*_c2` 是条件在 c=2 下的 0.01 宽区间，**不能单独用**；要用 `rho_lo_eff/hi_eff/width`。

3. **`CN=0` 判定规则是探索性的。**
   3/3 敏感的后验选择，c=1 时掉到 2/3。不能声称已校准。

4. **唯一的不一致样本是 PT04。**
   IHC 有表达（H-score 198），但测序显示 ~35 Mb chr9p 缺失（FACETS: cnlr=−1.71, tcn=1），
   MTAP 区只有 2 个杂合位点。**建议用 FISH/ddPCR 复核**，不要当"谁对谁错"。

---

## 7. 常见报错与排查

| 现象 | 原因 | 处理 |
|---|---|---|
| `baf_sites.tsv` 0 行 / 位点数极少 | BED 与 pileup 命名不一致 | 换 `--baf-bed`（bare vs chr） |
| `counts.tsv` 全 0 或极少 | BED 与 BAM 命名不一致 | 换 `--panel`（NC_ vs chr） |
| `runtime error: missing .bai` | BAM 没建索引 | `samtools index`（只读数据可 `-o` 写到别处） |
| `rho_estimate.tsv` 全 `too_few_sites` | 每样本 < 100 个杂合位点 | 换更密的 SNP 列表 |
| `prior_modes 含 stad，但 --stad-prior 不存在` | 关掉先验或给表 | `--prior-modes none` 或给 `resources/stad_C.tsv` |
| `rho_width` 只有 0.01 | 用了旧格式 rho 表（缺 `rho_c1/c3`） | 用本版本的 C 重新生成 |
