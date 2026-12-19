# dbDEMC 3.0：图 4 分母、置换表、癌种标签与差异方向复核

1. **图 4 的 19 个富集点使用了约 2,588 的总分母；方法段列出的两个数相加为 1,588。** 按作者公开的 19 项 TCGA 癌组织／正常组织比较及表 S4 重算，用 2,588 得到 19/19 为正、平均 LOD 0.64563，逐点最大图读偏差 0.00847。用方法段的 688+900 得到 9/19 为正、平均 LOD −0.05899。
2. **表 S5 有 36 行同向比例达到 1。** 按方法段「严格超过观测值」的定义，这 36 行的 P 均为 0。表中 35 行 P 大于 0.0001，最高 0.5605。公开 TCGA 方向表与 S4 可复算 106/106 行的同向和异向癌种数。
3. **子宫癌／正常组织下载分类中，两项是良性子宫平滑肌瘤。** 这两项贡献该分类的 161/188 条高通量方向记录；135 个具有成熟 miRNA ID 的条目中，108 个仅来自这两个良性项目。该分类另有 10 条低通量验证，全部出自一项良性平滑肌瘤原研究。
4. **胰腺导管腺癌条目 EXP00248 的两条记录，把 3.745394970、3.304226359 放入原始 P 栏并标为下调。** GEO 原始探针同时测两对 miRNA，病例减对照的 `log2(1+x)` 均值差分别为 +2.433825、+0.714850。向左复位一栏后的两个 t/P 配对逐项复现；两行改计上调后，方向合计与实验表的 55 上／25 下相符。
5. **另外 467 条芯片差异记录的校正 P ≥ 0.05；三项实验的来源编号分属不同项目。** 胃肠间质瘤 EXP00139 全部 48 条校正 P 为 0.05860–0.27658；小肠神经内分泌瘤 EXP00518/EXP00519 分别有 212、207 条达到或超过 0.05。实验表将一个膀胱癌比较链接到睾丸癌项目，将两个小鼠结肠癌比较链接到人类胃肠间质瘤甲基化项目。

## 原件与复算

- 期刊原刊：Xu 等，*Genomics, Proteomics & Bioinformatics*，20(3), 446–454，[10.1016/j.gpb.2022.04.006](https://doi.org/10.1016/j.gpb.2022.04.006)。定位：Data collection、Data processing、Analysis of homogeneous dysregulation pattern of miRNA clusters in cancer、Results 的 miRNA clusters 段，[图 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC9801039.1/gr4.jpg)、[表 S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC9801039.1/mmc4.docx)、[表 S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC9801039.1/mmc6.xlsx)、[表 S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC9801039.1/mmc7.xlsx)。
- 门户：[下载入口](https://www.biosino.org/dbDEMC/download)的 datasets、experiments、validations、MiRExpAll。核对 403 项来源、807 项实验、160,799 行方向记录和来源表样本数之和 46,388，均与刊文数一致。每个公开原件的链接和 SHA-256 见 [sources.json](sources.json)；证据输出为 [results.json](results.json)。
- 在本目录执行 `python verify.py` 从公开来源重算；若门户更新，下载这些版本至同一目录后执行 `python verify.py --source-dir /path/to/source`。使用 Python 3、NumPy、SciPy、openpyxl、Pillow。这里发布的是病例数、公共项目与实验编号、miRNA 记录、图点坐标和复核统计。

## 1. 图 4 与表 S5

表 S4 确认 143 个有名簇、688 个独特成熟 miRNA。对每项 TCGA 癌组织／正常组织比较，通过 `ExperimentID` 从 MiRExpAll 取成熟 miRNA ID，计数总差异 ID (N_c) 与其中落入 S4 的 (X_c)。刊载公式等价于 `log2((Xc/Nc)/(688/B))`。正文方法给出 (B=688+900=1,588)；正文结果另给 (B=2,588)。后者较前者常量上移 0.704626705。按图轴坐标规则提取 19 个绿色点，图读值与两套复算的最大偏差分别是 **0.71310、0.00847 LOD**。用 2,588 算得的几何平均倍数为 **1.56443**，与文中 1.56 相符；688/2,588 为 **26.58%**，同一结果段另印了 **22.8%**。例如胰腺腺癌的 (X_c/N_c=79/277)，两套分母给 −0.60323 与 +0.10140，图点约 +0.10。

[表 S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC9801039.1/mmc7.xlsx)的 106 个比例均等于 T/(T+F)。把每癌种至少 2 个且至少半数簇成员有差异方向设为入选门槛，把入选成员全部同向计为 T，复得 **106/106** 行 T/F。例如第 44 行 `hsa-miR-142-5p | hsa-miR-142-3p | hsa-miR-4736` 为 11/12，刊载 P=.004；第 75–76 行是 S4 第 120–121 行的两个有名簇，成熟成员及公布的 T=6、F=2、P=.1892 完全相同，计为 106 个刊载行、105 个唯一成熟成员集合。

按正文的超过次数除以 10,000，观测比例为 1 时计数必为 0；加一版本也只给约 .0001。表中有 35 个比例为 1 的行高于这个值。例如 S5 的 `hsa-miR-3913-5p | hsa-miR-3913-3p` 为 T=1、F=0、P=.5605。这是方法文字与表值的直接差异，区别于有条件的替代统计。作为独立对照，固定每癌种的上下调总量和该簇入选的成员数 (k)，从 (U+D) 中抽样 (k) 个，全部同向的概率为 `[choose(U,k)+choose(D,k)]/choose(U+D,k)`。对癌种独立随机化，卷积得到同向癌种数的双版本（严格大于、包含等于）精确尾概率。以第 44 行为例，两者约 .00001930 和 .00039187，和作者刊值 .004 分列保存。

## 2. 良性子宫组织被连入癌症类别

| 实验 | 原始项目 | 门户病例／对照 | 方向记录 |
|---|---|---:|---:|
| EXP00023 | [GSE2564](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2564)，S2 第 3 行 | 10／9 | 27 |
| EXP00030 | [GSE5244](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5244)，S2 第 5 行 | 51／51 | 148 |
| EXP00588 | [GSE159959](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159959)，S2 第 314 行 | 6／6 | 13 |

GSE5244 原论文纳入 41 例平滑肌瘤患者；GEO 已发布 51 张双通道芯片，每张为肌瘤与配对肌层。低通量表的 10 条验证均同源于该[原研究（PMID 17243163）](https://pubmed.ncbi.nlm.nih.gov/17243163/)。GSE159959 的 GEO 总说明与 `tissue:` 字段为 3 对单发、3 对多发，均为平滑肌瘤病理；样本标题把六个病灶都写成单发，门户病例栏也写单发 6。公开数据说明区分了这两组的来源；[表达效应补件](leiomyoma-grouping-addendum-zh.md)用原 GEO 矩阵比较三种分组，13 个效应整体最接近全 6 对。[基于该 GEO 项目的 2022 年原始再分析](https://doi.org/10.3389/fbioe.2022.856745)同样列作良性子宫肌瘤。

以数据库下载表的方向为投票单位，`hsa-miR-100-5p` 有两个子宫癌上调票（约 +0.698 与 +3.721），各一票来自这两项良性项目；对照另一个例子，`hsa-miR-200a-3p` 在 GSE2564 为上调 +2.794，在 GSE5244 为下调 −0.323。这里的票数根据公开下载表计算；论文 Analyzing tools 节给出以方向票数进行 meta-profiling 的定义。

## 3. 胰腺联合探针、阈值及来源键

- `MiRExpAll` 行 24,172、24,195（表头为第 1 行）：两个联合探针在数据库被写为各自的首个名称；公开 [GSE41369](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41369) 的原名分别为 `hsa-miR-199a-3p+hsa-miR-199b-3p`、`hsa-miR-181b+hsa-miR-181d`。该实验其他 56 条有九位小数的正常条目拟合有效 t 自由度 20.30514。把两行现有 P 栏当作 t 后算得两侧 P=.0012485165 和 .0034891701，与右邻已刊数字 .001248517、.003489171 分别相差约 (5.4\times10^{-10})、(9.4\times10^{-10})。现有 B 栏的 .018557499、.033589947 各与两个邻近正常探针的校正 P 形成等值组。用独立 GEO 矩阵复算方向，取病例减对照为正，交换组别为负对照。
- 全 160,799 行的校正 P 扫描得到 467 行达到或超过 0.05；其中 263 行连原始 P 也达到或超过 0.05。三项都是 limma 芯片对比，见 [GSE31741](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31741)、[GSE103317](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103317)。另有一项公开实验 EXP00690 的正常组为两个重复，原项目 [GSE76449](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76449) 的正常细胞系外泌体记录可核。
- 按同一 `ExperimentID` 连表，44 个来源字符串不同，其中存在合法别名。例如 EXP00704，原 [GSE125961](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125961) 的 Series relation 明列 SRP183064。相对地，EXP00433 明列膀胱癌分期比较，135+139 样本与明细 TCGA_BLCA 相容；实验表所指 TCGA_TGCT 在 S2 的全项目总数只有 149。EXP00787/788 的 17 条方向行都列 [GSE93936](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93936) 小鼠结肠 miRNA 芯片；实验表列 [GSE93963](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93963)，其原始项目为人类胃肠间质瘤甲基化芯片。两者物种、检测对象和平台均可从 GEO 区分。

## 4. 既有披露与解释范围

[2024 年官方更正](https://doi.org/10.1093/gpbjnl/qzae037)处理作者单位。到 2026-12-19 为止，按题名、DOI 及重点实验号交叉检索 PubPeer、Blacklight、Metascience Observatory、出版社和可索引网页；检索记录见 [prior-checks.json](prior-checks.json)。原 GEO 早已标注组织病理，原刊亦公布全部来源；本次增补是所列数据表间的可复算对应关系、差异数量和图点复算。

比较采用冻结的公开数据库版本。图 4 复算识别出与图相符的分母，图注 P 的具体检验对象、S5 实际置换和并列处理仍需作者计算材料来确定。S5 的有条件精确计算是独立敏感性模型。胰腺的联合探针无法区分各成员的独立表达，网络页面返回状态也不用于推断数据库后端传播。全表 325,221 对实验结果指纹筛查未检出完整精确重复或符号反转块；S5 的相同成员集合被分作两个有名簇。以上证据定位发表和数据整理环节的可复核差异；作者意图、历史代码及未公开运行记录不在本次推断范围。
