# 肝细胞癌蛋白分型：重叠生存对照与 690 人合池来源

## 可核查发现

1. **图 1E 的 MES 与 ZS-S3 对照标出 P=0.04；同一合池的附图 S2B 画出两标签间的同病例连带。** 结果段把 MES 称为 ZS-S3 的子集，S2B 以 690 人为共同底池、用连带表示两个分类中相匹配的样本。图 1D 与 1E 的紫色 MES 生存线按坐标轴对齐后，在固定的 132 个像素列，两个描线中心全部相差至多 2 像素；这对应同一 MES 轨迹在两个面板的呈现。若按两曲线标签原义进行通常的独立组 log-rank，MES→ZS-S3 的共有成员进入两套风险集。若要检验 ZS-S3 内的增量分层，互斥对照为 `ZS-S3 ∩ MES` 与 `ZS-S3 去除 MES`；若保留两个边际分组，则需使用把共同成员纳入方差的推断。[原刊图 1 与结果](https://spj.science.org/doi/10.34133/cancomm.0020)；[正式图 1 图件](https://pmc-oa-opendata.s3.amazonaws.com/PMC13058230.1/cancomm.0020.fig.001.jpg)；[期刊补件区](https://spj.science.org/doi/10.34133/cancomm.0020#supplementary-materials)的 `25-00163 Supplementary file - final.pdf` 第 5 页，Fig. S2B。
2. **图 1D 合池写作 690 人，其中 NCI 113 人列为 GSE4024；该 accession 对应 49 个肿瘤标记。** GEO 冻结表的 98 阵列列按 Cy3/Cy5 双染交换正好分为 49 对。另一个 NCI 存档 GSE1898 内含 182 阵列列、91 个肿瘤标记；两个 NCI 存档共有 140 个全标记，按连字符后缀归并为 139 个基础标记。既往 [LEC/NCI 原分析](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0078624) 明列两个 accession、139 人及其中有生存资料的 113 人。把本刊其余四项维持 100、240、78、159，单独使用 GSE4024 的 49 个组织标记时，分母合计 626，与 690 相差 64。[GSE4024 官方 GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4024)；[GSE1898 官方 GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1898)；[Jeong 正式刊 Methods](https://spj.science.org/doi/10.34133/cancomm.0020)。
3. **图 1D/1E 两处横轴均为术后月数；意大利来源由诊断时活检入组。** 论文写入该中心 78 例，与 Villa 等原研究的 78 人训练队列相合。意大利原文记载训练队列有 9 人仅接受最佳支持治疗；当前 GEO 归档有 81 个肿瘤组织列具正数生存月数，以及 80 个邻近非恶性组织列。这要求区分档案组织、用于生存分析的人、原随访起点与合池图的术后起点。[意大利原刊](https://gut.bmj.com/content/65/5/861.short)；[原刊版正文治疗段](https://www.researchgate.net/publication/272095695_Neoangiogenesis-related_genes_are_hallmarks_of_fast-growing_hepatocellular_carcinomas_and_worst_survival_Results_from_a_prospective_study)；[GSE54236 官方 GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54236)。

## 论文及范围

Jeong 等，*Cancer Communications*，2026-04-08，[10.34133/cancomm.0020](https://doi.org/10.34133/cancomm.0020)。该刊为中山大学肿瘤防治中心合作出版，见[主办与分发说明](https://spj.science.org/page/cancomm/about)。本核查涉及原文的肝癌整体生存、公开分型图与数据系列。正式 Figure 1D 的发现组模型来自 MDACC 110 个肿瘤表达谱；附图 S1 的 TCGA 184 人是同技术 RPPA 蛋白分型复核，和图 1D 的五组转录谱合池是两项分析。

## 证据 1：同池的两套分型如何进入检验

- Fig. 1D：图注指定 690 人池，三个 MDACC 规则标签 MES、MA、GS 各画一条曲线，图上给 P<0.001。
- Fig. 1E：图注以同一个合池比较 Zhongshan 的三类与 MES；正文确切说明 MES 与 ZS-S3 的从属关系。图上右侧括号连接蓝色 ZS-S3 和紫色 MES，标注 P=0.04，左下另印 P<0.001。一般方法段使用 Kaplan–Meier 与 log-rank。附图 S2B 图注说明连带连接同一样本在两个分型中的归属；MES 通向 ZS-S3 的主粉色带可见。**分类器不同、标签不同，与患者互斥是两个问题。**
- 媒体核对：正式图原像 786×1078；两面板底线行号 606、956，相差 350 像素。固定 x=528–659，取各列粉色线中位像素；平移后 132/132 在 2 像素内（平均绝对差 1.019）。同样取 Fig. 1D 的蓝 GS 与 Fig. 1E 的蓝 ZS-S3，0/132 在 2 像素内（平均 56.144）。附图 S2B 的原始嵌入图 951×956，x=115–198 的粉色横带每列27–28 个像素，由 MES 框向 ZS-S3 框连通。图像用于确认对照口径与图形复用，线宽没有换算成精确人数。
- 通常两组 log-rank 使用每一事件时点的两组在险人数与事件数，方差对应同一风险集内一次归组。若 A 为 MES、B 为 ZS-S3 且 A 是 B 的子集，那么将 A 和原样 B 视作独立样本会给 A 的同一事件和在险记录两次入表。在合成完全嵌套情形，写 C=B 去除 A；忽略重复所得每个时点得分，恰是用互斥 A/C 得分乘以 `(Y_A+Y_C)/(2Y_A+Y_C)`，通常连各时点权重都变了，方差也改了。实际如果只能确认部分重合，则要按实际交集确定互斥组，或使用为该依赖结构设定的推断。
- 固定合成数据的对照：用同一个 A 分别与互斥 B 去除 A、以及含 A 的完整 B 比较；相同基础记录因入组规则得到两套得分、方差与 P（示例的传统计算分别为 0.1453 和 0.3504），详见 [results.json](results.json)。常规方法之外的配对生存推断也有专门设计，例见 [Jung, *Rank tests for matched survival data*](https://doi.org/10.1023/a:1009635201363)；该例不是为本图现成指定的算法。

## 证据 2：公开合池入口与正对照

| 合池来源 | 正式 Methods 计数 | 冻结公开证据 |
|---|---:|---|
| NCI | 113 | GSE4024 为 49 个双染交换肿瘤标记；GSE1898（正式数据入口遗漏的早期存档）为 91 个双染交换肿瘤标记。 |
| 韩国研究机构 | 100 | [GSE16757](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE16757) 100 个样本列，原档称 100 个肿瘤。 |
| Samsung | 240 | [GSE36376](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36376) 的 433 列由 240 肿瘤与 193 邻近非肿瘤组成。 |
| 意大利 Modena/Reggio Emilia | 78 | [GSE54236](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54236) 归档 81 肿瘤及 80 邻近组织；78 与早期临床训练队列相合。 |
| 中山医院 | 159 | [OEP000321](https://www.biosino.org/node/project/detail/OEP000321)，[最初 Gao 等研究](https://doi.org/10.1016/j.cell.2019.08.052)。 |

两 NCI 系列每个完整肿瘤标记各含一列 Cy3、一列 Cy5；两个系列的全标记交集是 0。GSE1898 由 91 个完整标记归为 90 个前缀，GSE4024 仍是 49；合计 139 个前缀与历史 LEC 论文所列人数相合。这个前缀规则用于解释归档单位的一处差别，实际临床归档应以受试者级原键为准。另有一项[既往原研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC4262723/) 同时列两个 accession，并报告 113 人有总体生存资料。历史合并属于来源正对照，本次新证是 *Cancer Communications* 这一出版版本的入口与合池分析对应。

发现组 [GSE134568](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134568) 的 110 个肿瘤列可闭合训练组；七个检查档之间 21 个 GSM 交集均为 0，这只回答同一公开阵列号。GSE9843（91 个阵列列）出现在原文一般数据可用性段，区别于 Methods 为图 1D 指定的五组，记录为附带来源。

## 复查

[来源清单和冻结哈希](sources.json)；[公开查重](prior-checks.md)。脚本读取开放源的聚合报告、图件与 GEO 元数据表头；补图从本地核定的正式 PDF 读入。输入本地 ZIP 时，只提取清单标示的 PDF 成员。GEO 表头哈希包含截至 `!series_matrix_table_begin` 的解压原始行；全压缩快照哈希另列。结果只输出聚合计数及图像像素定位。

```sh
python -m pip install numpy Pillow PyMuPDF
python verify.py --supplement-pdf '/path/to/25-00163 Supplementary file - final.pdf' > rerun.json
cmp rerun.json results.json
# 加 --source-dir DIR 改用本地七个 GEO 压缩档、XML 和图 1；
# 持有正式 ZIP 时可用 --supplement-zip PATH 代替 --supplement-pdf。
```

## 边界

若 Fig. 1E 实际将 MES 先从蓝组删去，或对共享病例采用专门的相关性方差，上述风险集解释随实际实现改变。公开图及补表提供了标签关系，但没有披露用于该括号的精确入险、事件、删失与两组去重日志，故不能替代 P=0.04 的病例级复算；重复病例引起的 P 偏差方向也不能由图推出。意大利来源的 78 人筛选、原记录计时和合并后的起始日需有正式分析表确认。NCI 双系列可以解释分母，但不能凭聚合人数判定 Jeong 等实际采用了哪 113 人。该核查不推断个人意图、样本伪造或独立的临床风险效应；例如中山队列 Table S2 的单独 Cox 模型是另一项分析。
