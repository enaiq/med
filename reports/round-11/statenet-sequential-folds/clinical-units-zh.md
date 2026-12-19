# StateNet 补充核查：生存队列的样本与病例分母

1. **六个 TCGA 队列中，五个所刊样本数超过相应的 NCI 项目病例总数。** UCEC 567/560、LUSC 542/504、KIRC 602/537、THCA 567/507、PRAD 551/500；五队列的正差合计 221 个样本。STAD 为 381/443。正文汇总为 3,210 个 *clinical samples*，Methods 对 Kaplan–Meier 分组使用 *patients*。[StateNet 正文](https://academic.oup.com/gpb/article/24/3/qzaf123/8362871)；[NCI 项目统计接口](https://docs.gdc.cancer.gov/API/Users_Guide/Search_and_Retrieval/)。
2. **UCSC Xena 的三组公开基准矩阵中，主要肿瘤组织、正常组织及其他样本可来自同一病例。** KIRC 606 个样本对应 533 个病例；THCA 572 对应 505，LUSC 553 对应 502。连接独立 TCGA 临床数据，保留总生存状态为 0/1 且随访时间大于零的样本后，以上三组仍分别为 604/531、571/504、545/494。病例统计以 TCGA 条形码前三段去重，样本代码 01 表示原发实体肿瘤，11 表示正常实体组织。[NCI 样本代码](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes)；[TCGA 条形码定义](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/)；[UCSC Xena 样本查询](https://github.com/ucscXena/xenaPython/blob/master/xenaPython/queries/datasetSamples.xq)；[TCGA 临床生存原始研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC6066282/)。

论文：Wen 等，*Genomics, Proteomics & Bioinformatics*，DOI [10.1093/gpbjnl/qzaf123](https://doi.org/10.1093/gpbjnl/qzaf123)。数字出处为 Results → *Identifying prognosis-related programs and risk genes for variant cancers* 首段及 Materials and methods → *Survival analysis and Cox proportional hazards modeling*。以下 NCI 项目总数取自 2026-12-19 的 `data.summary.case_count`。

| 队列 | 正文样本 | NCI 项目病例 | 样本减病例 | 旧版 Xena HiSeqV2 样本 / 病例 | 同一 Xena 矩阵连接 CDR 并筛有效生存后 |
|---|---:|---:|---:|---:|---:|
| UCEC | 567 | [560](https://api.gdc.cancer.gov/projects/TCGA-UCEC?expand=summary) | +7 | 201 / 194 | 188 / 181 |
| LUSC | 542 | [504](https://api.gdc.cancer.gov/projects/TCGA-LUSC?expand=summary) | +38 | 553 / 502 | 545 / 494 |
| KIRC | 602 | [537](https://api.gdc.cancer.gov/projects/TCGA-KIRC?expand=summary) | +65 | 606 / 533 | 604 / 531 |
| THCA | 567 | [507](https://api.gdc.cancer.gov/projects/TCGA-THCA?expand=summary) | +60 | 572 / 505 | 571 / 504 |
| STAD | 381 | [443](https://api.gdc.cancer.gov/projects/TCGA-STAD?expand=summary) | −62 | 450 / 418 | 422 / 392 |
| PRAD | 551 | [500](https://api.gdc.cancer.gov/projects/TCGA-PRAD?expand=summary) | +51 | 550 / 497 | 550 / 497 |

KIRC 经上述公开基准筛选后，531 个主要肿瘤、72 个正常组织、1 个其他新发原发肿瘤共享 531 个病例前缀。THCA 为 504 个主要肿瘤、59 个正常组织、8 个转移样本，共 504 个病例前缀；LUSC 为 494 个主要肿瘤、51 个正常组织，共 494 个病例前缀。这一步为公开候选数据版本的对照。

## 表 S7 数值复用对照

[补充工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC13833375.1/qzaf123_supplementary_data.zip)中 255 行的 HR、置信区间中心和 Wald `p` 可由相应系数及区间界复算，最大绝对差分别为 `4.47e-15`、`3.86e-15`、`1.23e-14`。255 行对应 237 个不同的 `p/β/HR/CI下界/CI上界` 五元组；18 个重复五元组的行各为同一癌种、同一基因隶属不同程序。例如 `Cox Models Results` 第 4、5 行均为 UCEC 的 ATAD2，分别注明 Cell Cycle G1/S 和 Chromatin (2)。这是同一基因结果跨程序注释的对照。

## 复算

`python3 verify_clinical.py`（依赖 `openpyxl`）读取作者 XML 与补件、NCI 项目统计和 Xena 的 `TCGA.<队列>.sampleMap/HiSeqV2` 样本清单，并以同一样本名查询 Pan-Cancer Atlas 的 `Survival_SupplementalTable_S1_20171025_xena_sp` 两列 `OS` 和 `OS.time`。[clinical-results.json](clinical-results.json)记录匿名聚合计数、原始响应的哈希与每队列代码分布。

## 证据边界

221 的界只在所列样本均归属于对应 NCI 项目病例，且项目快照覆盖分析来源时成立；它代表所报样本列的病例上界差额。作者正文已使用 *samples*；这里核对的是论文后续 *patients* 分组所对应的风险集。旧版 Xena 基准在六组均有计数差异，PRAD、UCEC 的所报样本数还超过此版矩阵总列数，因此它不能替代作者的实际输入。Kaplan–Meier 图未列初始风险集人数，归档缺少临床病例选取和实际版本清单；现有证据不能判定任一同病例组织实际被重复计入生存模型。公开检索使用 DOI、总样本计数及队列名，结果指向原论文。
