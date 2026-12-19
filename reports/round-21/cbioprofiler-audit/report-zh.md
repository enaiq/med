# CBioProfiler 的 ABAT 乳腺癌荟萃分析：重复阵列、重复随访与研究权重

## 核实结果

1. **合并分析的八个平台条目合计 780 份记录，实为 437 个唯一 GEO 样本号。** 重复计入 **343** 份记录；其中 **222 个 GSM** 跨条目重复。GSE10886、GSE18229、GSE2607 和 GSE6130 在相同平台上的 **12 对**重叠，一共逐对匹配到 **498 次**同一 GSM；所有重叠记录的**整列探针值与缺失位置字节相同**。这些是同一次公开阵列的重复列。
2. **有重叠的七个非零权重条目，在森林图内合占 17.9%。** 例如 GSE10886 与 GSE18229 的 GPL1390 项分别占 **3.7%、4.0%**，共有 **84 个**逐探针吻合的 GSM，其中 **76 个**公开总生存时间及事件状态亦完全一致。七个有权重条目在源文件内可明确定位的正总生存时间及事件记录合计 **597 份／326 个唯一 GSM**。
3. **文章报告 6,992 名患者，对应附表数据集的样本量直接相加。** 正文与森林图 31 个条目中，29 个同名 S2 条目合计 **6,493**；另两项与 S2 的 NKI 337、UCSF 162 相加恰为 **6,992**。对其中八项单独按唯一原始 GSM 去重，记录合计上界相应从 **6,992** 降至 **6,649**。
4. **保守排除检查保留 ABAT 关联方向。** 用森林图印刷的效应、标准误重算全图，随机效应合并 HR **0.8302（95% CI 0.7620–0.9046）**。在可证重叠的八项中只保留 GSE18229 两种平台时，HR **0.8451（0.7716–0.9256）**；排除八项时为 **0.8722（0.8004–0.9503）**。这三个数字对应不同纳入集。

## 原始来源

- Liu 等，*CBioProfiler: A Web and Standalone Pipeline for Cancer Biomarker and Subtype Characterization*，《Genomics, Proteomics & Bioinformatics》，22(3)，qzae045，[DOI](https://doi.org/10.1093/gpbjnl/qzae045)、[正式 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC11464420.1/PMC11464420.1.xml)。Results 的 “Case study: meta-analysis” 将 31 项合并、6992 及 ABAT 风险比相连；[原附件](https://pmc-oa-opendata.s3.amazonaws.com/PMC11464420.1/qzae045_supplementary_data.zip)的 `Table S2-done.docx` 给出样本数，`Figure S30.tif` 给出每项效应、标准误与权重。森林图把 GSE10886_GPL887 列为 SE=Inf、权重 0.0%。
- 原 GEO 项目：[GSE10886](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE10886)、[GSE18229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18229)、[GSE2607](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2607)、[GSE6130](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6130)；精确的八份平台矩阵 URL 与校验值见 [`meta-results.json`](meta-results.json)。示例 [GSM34431](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM34431) 的原记录可查所属 Series。
- [论文发布期源码，冻结 6a71297](https://github.com/liuxiaoping2020/CBioProfiler/blob/6a7129734e1940cf151ba09194f0b0d6f91420fc/inst/app/funcs.R#L216-L272)：`metagene` 分数据集筛可用随访并拟合 Cox，再将逐项 HR 与区间直接传给 `metagen`。这段代码的样本对齐在每个数据集内部进行。跨研究共享的 GSM 和相应效应协方差在已发表结果中有待交代。
- 森林图 `Veer_2002` 与 S2 的 NKI 来源 [Van ’t Veer 2002](https://pubmed.ncbi.nlm.nih.gov/11823860/) 对应；`Korkola_2007` 与 S2 UCSF 所列 [Korkola 2007](https://pubmed.ncbi.nlm.nih.gov/17428335/) 对应，该原文独立报告 162 个乳腺肿瘤。附表未直接打印森林图两种别名，6,992 的恒等式按原作者、数据源和表 S2 对应作账面复核。

## 复算

| GEO 条目 | 源样本数 | 其中明确记录正 OS 时间和事件 | 森林图权重 |
|---|---:|---:|---:|
| GSE10886・GPL1390 | 197 | 177 | 3.7% |
| GSE10886・GPL887 | 27 | 24 | 0.0% |
| GSE18229・GPL1390 | 199 | 157 | 4.0% |
| GSE18229・GPL887 | 94 | 53 | 2.5% |
| GSE2607・GPL1390 | 64 | 52 | 2.5% |
| GSE2607・GPL887 | 50 | 41 | 0.9% |
| GSE6130・GPL1390 | 96 | 84 | 3.3% |
| GSE6130・GPL887 | 53 | 33 | 1.0% |

- **身份核对**按 `!Sample_geo_accession` 与表达矩阵列头对齐，分别对每列“探针标识：原刊数值”计算 SHA-256。八个输入的 GSM multiplicity：215 个出现一次、135 个两次、53 个三次、34 个四次。28 个条目对中，12 对有重叠；同一 GSM 的整列哈希相同。两平台之间的 GSM 精确交集为 0，是交叉对照；不同平台仍可能测过同一个人。
- **结局核对**以提交者元数据中的 `overall survival months`、`overall survival event` 或对应 OS 字段为准。只纳入明确、唯一、正时间及明确二分类事件。同对的每个共享可用项进一步比较整列向量、OS 时间及事件；例 GPL1390 的 GSE18229—GSE6130 为 73 个共享阵列，64 个同时有完全相同的 OS 对。OS 完整计数为独立重建的源文件对应，并非期刊森林图未刊出的分项拟合样本量。
- **森林图对照**，[`forest-s30.tsv`](forest-s30.tsv)录入 31 项 log HR、SE、权重，在印刷精度下用 REML 重算异质性方差 **0.029132**，与图示 **0.0291** 相符。敏感性计算以去掉整项解决这八项之间的已证重合，不是对全体共享病例协方差的调整；其余数据集仍有待核对。

```bash
python -m pip install numpy scipy
python verify_meta.py > meta-rerun.json
# 或按 meta-results.json 中的名称准备官方文件：
python verify_meta.py --source-dir /path/to/public-inputs > meta-rerun.json
```

**同刊另一案：**[肺腺癌外部图表时间单位与风险重估](validation-addendum-zh.md)。

## 解释边界

同一 GSM 的复用在 GEO 多个 Series 中可以完全合法；问题在于把这些来源视为相互独立的结局证据。6,649 是按已证重复阵列扣减后的来源记录上界，并非重新统计的分析患者数；实际统计人数取决于其余条目的重合及原分析对随访的筛选。保守排除不使观察效应反向，也不能修复其余研究间未知的协方差。以上证据不判断研究者意图。
