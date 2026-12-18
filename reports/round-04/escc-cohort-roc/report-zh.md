# 食管鳞癌预后研究的队列溯源与九项 AUC 核查

## 查证结果

1. **同一批病例进入 Zhang 等的训练与所谓外部验证。** 《胸部疾病杂志》论文将 GSE53625 的 177 例列为训练队列、将 GSE53624 的 117 例列为外部验证。后者源自前者的子系列：原始 GEO 编号交集为 **238 份标本、119 名患者**。根据公开人数，117 例中至少 **115 例（98.29%）** 同时属于训练队列；按论文公布的生存筛选条件重建，两组重叠 **117/117 例**。
2. **九项七基因 AUC 在两组不同标签下逐项相同。** 原版图 6F、6I、补图 S3A 标为 **2、3、4 年**；正文与图 7 图注将相同顺序结果标为 **1、3、5 年**。三个队列合计 **9/9 项数值相同、6 项时点标签相冲突**，包括 TCGA 队列。
3. **同一来源在另一篇论文的汇总中重复计算整组 179 人。** Wang 等补图 S1C 将 GSE53625、其两个互斥子系列和 TCGA 四行一并汇总。四行合计 439 人次、至多 260 名不同患者；三条 GEO 行占发表权重 **98.0%**。两种保留互斥记录的敏感性复算均扩大区间。

## 主案例：张等，2026

Q. Zhang、D. Li、H. Yin 等，*Single-cell and machine learning identify a trihydroxybutyrylation-related prognostic signature in esophageal cancer*，*Journal of Thoracic Disease* 18(8):913。DOI [10.21037/jtd-2026-0900](https://doi.org/10.21037/jtd-2026-0900)，[期刊全文](https://jtd.amegroups.org/article/view/121070/html)，[正式 PDF](https://cdn.amegroups.cn/journals/pbpc/files/journals/2/articles/121070/public/121070-PB14-7473-R3.pdf)。该刊是广州医科大学附属第一医院等机构的[官方出版物](https://zzs.gzhmu.edu.cn/qkjj/_Journal_of_Thoracic_Disease_.htm)。

### 病例如何重叠

[数据原始论文（Gut）](https://doi.org/10.1136/gutjnl-2013-305806)设计为 119 人原始队列（60 人训练、59 人内部测试）及另外 60 人独立队列。NCBI GEO 将这两批的配对肿瘤和癌旁标本分别登记为 [GSE53624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53624) 和 [GSE53622](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53622)，并在 [GSE53625](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53625) 汇总。核查分别解析这三个系列的 SOFT 标本记录，用 GEO 的 **GSM 标本号**求交集，用成对组织标签核实患者数。

| 系列号 | 肿瘤标本 | 匹配癌旁标本 | 患者 | 与汇总系列相同的标本 |
|---|---:|---:|---:|---:|
| GSE53624 | 119 | 119 | 119 | 238 |
| GSE53622 | 60 | 60 | 60 | 120 |
| GSE53625 | 179 | 179 | 179 | 358 |

两个子系列的 GSM 和患者代号交集均为 0；两者完整组成汇总系列。例如 GEO 标本 [GSM1297076](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1297076) 与 [GSM1297077](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1297077) 在后者和 GSE53624 的记录相同。

[主案例 Methods: Data source，表 1、图 6G/J](https://jtd.amegroups.org/article/view/121070/html#table1)分别给出队列用途、177/117 人数及 Kaplan–Meier 零时点风险集人数（88+89；59+58）。同一 179 人来源内，177 人训练集与 117 人评估集至少交叠 `177 + 117 − 179 = 115` 人。两份 [119 人临床簿](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53624/suppl/GSE53624_clinical_data_of_patients_orignial_set.xlsx.gz) 与 [60 人临床簿](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53622/suppl/GSE53622_clinical_data_of_patients_independent_set.xlsx.gz) 的生存时间和结局齐全；119 人中 2 人生存小于 1 个 30 日月，60 人中是 0 人。按论文过滤条件，仅从 GSE53624 去掉这 2 人，即得到重建的 177 人训练集与作为其子集的 117 人评估集。用另一队列名报告这些病人的得分，属于对共用训练病例的重新汇总。

### AUC 时点冲突

| 研究用队列 | 图 6 或补图：2、3、4 年 | 图 7：1、3、5 年 | 数值按相同顺序 |
|---|---|---|---|
| GSE53625 | 原图 6F | 原图 7A、B、C | 0.882、0.853、0.859 |
| GSE53624 | 原图 6I | 原图 7D、E、F | 0.873、0.845、0.847 |
| TCGA-ESCC | 补图 S3A | 原图 7G、H、I | 0.704、0.852、0.656 |

数字逐项从[图 6 原图](https://cdn.amegroups.cn/journals/pbpc/files/journals/2/articles/121070/public/121070-PB11-9097-R1.jpg)、[图 7 原图](https://cdn.amegroups.cn/journals/pbpc/files/journals/2/articles/121070/public/121070-PB12-5169-R1.jpg)和[补充 PDF 第 2 页](https://cdn.amegroups.cn/static/public/JTD-2026-0900-Supplementary.pdf)目视转录，时间根据图例、正文和图注。其中 3 年标签对齐，2→1 年及 4→5 年标签分别冲突。图 7 的 TN 分期、联合模型曲线未用于本次数值配对。[公开审稿回信](https://jtd.amegroups.org/article/view/121070/prf)第 2 项记载，跨三个数据集的 TN 分期对照是在修订中加入的。[TRIPOD 清单](https://jtd.amegroups.org/article/view/121070/rc)列了需报告队列差异的第 12 项。另有一处队列标注冲突：正文称图 6F 的 GSE53625 为训练队列，图 6 图注称它为测试集。

## 扩展：同一基础队列的权重重复

Wang 等发表于境外刊 *Frontiers in Immunology* 的[原始报告](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1662599/full)（DOI [10.3389/fimmu.2025.1662599](https://doi.org/10.3389/fimmu.2025.1662599)）是同一数据入口在本领域的范围外佐证。主文第 3.2 节和 [PMC 存档补图 S1C](https://pmc-oa-opendata.s3.amazonaws.com/PMC12689953.1/Table2.docx)将四行用于随机效应汇总。三条 GEO 行的发表权重分别为 49.9%、31.3%、16.8%；两个子系列的 179 名患者在汇总行各出现一次，在子系列行又各出现一次。该文将汇总系列随机切成 90 人训练、89 人测试，而两条列作外部验证的子系列合计覆盖全部 **90 名训练者**；对 GSE53624 单独可证的训练重叠为 **30–90 人**，对 GSE53622 为 **0–60 人**，确切分配取决于随机分割。这里直接查证的是行独立性与精度。

| 汇总输入 | HR | 95% 区间 |
|---|---:|---:|
| 原刊四行 | 1.73 | 1.52–1.97 |
| 四行，按补图取整后的输入重建 | 1.73 | 1.52–1.97 |
| 保留汇总系列与 TCGA 两行 | 1.73 | 0.57–5.23 |
| 保留两个互斥子系列与 TCGA 三行 | 1.76 | 1.31–2.36 |
| 仅列原刊 TCGA 外部结果 | 2.66 | 0.98–7.18 |

敏感性分析以森林图四舍五入后的对数 HR、置信区间反推标准误，用 DerSimonian–Laird 估计组间方差、Hartung–Knapp 求区间。保留互斥记录的两种方案回答权重重复对汇总的影响；模型本身的变量筛选和训练仍来自 GSE53625。TCGA 行的结果与两种敏感性均单独列出。

## 复核路径

- [sources.json](sources.json)：原始 URL、不可变文件校验值、两组 AUC 数字及在原图中的定位、森林图转录。
- [verify.py](verify.py)：下载 GEO 官方记录与原始 XLSX，校验 SHA-256 并重建配对、筛选、交集和汇总。运行 `python -m pip install openpyxl` 后执行 `python verify.py`；加入 `--verify-publications` 同时校验论文、图版、审稿文件及扩展森林图原件。复算输出为 [results.json](results.json)。
- 一种复验设计是以 GSE53624 开发新模型、锁定时点与参数后仅在互斥的 GSE53622 中验证，再按预先指定的规则使用 TCGA。若继续使用完整 GSE53625 开发，应换用独立受试者样本，并公开训练与评估 GSM 清单、验证脚本、每个时点的分值与 ROC 输入。

[TCGA 时点附录](tcga-time-grid-addendum-zh.md)另用补图风险集与图 7I 的假阳性率阶跃交叉核对五年标签。

## 既有记录与证据边界

[ReCAST 方法第 2.2 节](https://pmc.ncbi.nlm.nih.gov/articles/PMC13701590/)已在其自己的研究中说明 GSE53624 包含于 GSE53625，并用剩余 60 人作外部测试。子系列关系属于既有知识；本报告新增的是主案例按临床规则的样本重建、发表图 6/7/S3 的逐项 AUC 对照，以及伴随研究森林图的审计及敏感性分析。[定向检索记录](prior-checks.json)包含 PubMed、Crossref、Evidence Guide、PubPeer 索引、Blacklight 和 Metascience Observatory；本次检索未见针对这些具体结果的前序记录，覆盖以可取得的公开来源为限。

115 例是依据公开病例总数的下界；117 例是按论文生存规则对 GEO 原件的重建值。在作者分析清单及逐时点预测记录公开前，无法确定另外的数据选取、哪个时点标签与分析代码一致，以及原始 ROC 曲线如何生成。图版说明与队列独立性有可复核的冲突，不单独用于判断作者动机、确认全部生物学结论或评估临床适用性。
