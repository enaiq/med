# HematoMap：图3D 的双星阈值、1,878 条 bulk 记录的队列编号与健康参照验证单位

1. **图3D 的 GMP、GMP–Mono 上方各印有 `**`（图注定义为 P＜.01）。图注给出3名患者各在第0日和第2日的配对资料，并将检验写为“paired Mann–Whitney U”。按这3名患者计算，配对 Wilcoxon 精确检验的双侧最小 P 是 .25；把两组各3个数独立处理，Mann–Whitney 精确双侧最小 P 是 .10。对应单侧最小值依次是 .125 和 .05。** [原刊 PDF 第6页](https://gpb.big.ac.cn/articles/download/1235#page=6)
2. **同一期刊论文在 Methods 和 Results 对调 bulkDS4、bulkDS5 的疾病标签。** Results 与表 S1、S5 均把 **bulkDS4 指向 AML（655条）**、**bulkDS5 指向 BCP-ALL（1,223条）**；Methods 的队列括号采用相反编号。 [原刊 PDF 第9、11页](https://gpb.big.ac.cn/articles/download/1235#page=9)；[官方补件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12343003.1/qzaf005_supplementary_data.zip)
3. **健康参考表25行中有19行来自 GSE120221；该原始登记的25个库来自20名成人供者。** 若参考中的19行分别来自19名供者，同一来源在参考以外最多提供 **1名新供者**。92.3% 的 10X 验证所用 scDS3 同供者不同时间点由正文披露；7条正常 bulk 自验证记录全部与参考表标签逐字匹配。 [原刊 PDF 第4–7、9页](https://gpb.big.ac.cn/articles/download/1235#page=4)；[原始 GSE120221](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120221)；[官方补件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12343003.1/qzaf005_supplementary_data.zip)

## 核查对象

Dai 等，*Resolving Leukemia Heterogeneity and Lineage Aberrations with HematoMap*，*Genomics, Proteomics & Bioinformatics* 23(2):qzaf005（2025），DOI [10.1093/gpbjnl/qzaf005](https://doi.org/10.1093/gpbjnl/qzaf005)。主办方为中国科学院北京基因组研究所／中国国家生物信息中心与中国遗传学会。文章以103,871个细胞建立人正常骨髓参照，并用它比较多种白血病细胞谱系和整样本队列。 [期刊主办方](https://academic.oup.com/gpb/pages/reasons-to-submit)；[作者软件](https://github.com/NRCTM-bioinfo/HematoMap/tree/8615169ef719a4143360cae76d37189ded85b0bb)

## 1. 图3D：以患者为单位，精确检验的最小可达 P

中国主办刊和 NLM 取得的 PDF 文件摘要各异，两个版本第6页的嵌入整幅图 **4,190 × 4,051**，解码像素 SHA-256 相同（`a9a1257dc3c058ec45f6c8941a852294c1618aa5778cb5ad26eba6b820ff3aa5`）。以 NLM 版左上为原点，图3D 核对窗为 **[430, 49, 564, 175] pt**，可由脚本直接渲染。图内依次是 LMPP `#`、CMP `#`、GMP `**`、GMP–Mono `**`；图注印明 `#` 对应 P≥.05、`**` 对应 P＜.01。 [中国主办刊 PDF 第6页](https://gpb.big.ac.cn/articles/download/1235#page=6)；[NLM 同版 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12343003.1/PMC12343003.1.pdf#page=6)；[图注 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12343003.1/PMC12343003.1.xml)

| 以图注患者为单位的统计定义 | 等概率分配数 | 单侧最小 P | 双侧最小 P |
|---|---:|---:|---:|
| 配对 Wilcoxon 符号秩，3个非零差值 | 2³＝8 | .125 | .250 |
| 独立 Mann–Whitney／Wilcoxon 秩和，第0日3例、第2日3例 | C(6,3)＝20 | .050 | .100 |
| 同图3B，独立11例与5例（对照） | C(16,5)＝4,368 | .00022894 | .00045788 |

配对计算枚举3个差值的符号；独立计算枚举合并6个顺序位置中哪3个分给第一组。标准双侧计算将较小含边界尾部的概率乘二。零差会减少可翻转的配对数；秩并列会让多个分配获得同一个统计量。另用**标准、不作连续性校正的正态近似**核查：3对符号秩的最大绝对 Z 为 √3，单侧下限 .04163；遍历独立3＋3的4,683种含并列弱序、按通常公式纠正秩并列的方差，最大绝对 Z 为 √5，单侧下限 .01267、双侧 .02535。 [R stats 官方检验定义](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/wilcox.test.html)

同组上游 Jin 等论文由该图谱引用为 scDS6 的数据来源；该文图6D 也明载第0日与第2日各3个标本，但图注指定的是**单侧 Student t**，提供了相同标本数采用另一种检验的原刊对照。两个研究的分类标注按各自图注读取。 [Jin 等原刊图6](https://www.nature.com/articles/s41467-024-45737-7/figures/6)；[Jin 等档案 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC10873341.1/PMC10873341.1.xml)

## 2. bulkDS4 与 bulkDS5 的双向来源核对

| 原件位置 | bulkDS4 | bulkDS5 |
|---|---|---|
| 原刊 Results，第9页，LASSO 队列段 | AML，[20] | BCP-ALL，[21] |
| 原刊 Materials and methods，第11页，bulk RNA-seq 来源段 | BCP-ALL，正文写1,223例，[21] | AML，[20] |
| 补件 TableS1.xlsx，`Sheet1`第12、13行 | AML，655，PMID 36442087 | BCP-ALL，1,223，PMID 30487223 |
| 补件 TableS5.xlsx，工作表与A列实数 | `bulkDS4(AML)`，A4:A658，655条 | `bulkDS5(BCP-ALL)`，A3:A1225，1,223条 |
| 上游正式记录 | [Cheng 等，AML，10.1073/pnas.2211429119](https://pubmed.ncbi.nlm.nih.gov/36442087/) | [Li 等，BCP-ALL，10.1073/pnas.1814397115](https://pubmed.ncbi.nlm.nih.gov/30487223/) |

A列以列头后的非空标识计，工作表内各不重复；只公开汇总数。重做按疾病分层的图4分析时，表 S1、表 S5 工作表名及其上游引文提供一致映射。 [原刊第9页](https://gpb.big.ac.cn/articles/download/1235#page=9)；[第11页](https://gpb.big.ac.cn/articles/download/1235#page=11)；[补件 ZIP](https://pmc-oa-opendata.s3.amazonaws.com/PMC12343003.1/qzaf005_supplementary_data.zip)

## 3. 区分参考标本、同供者复测和跨平台验证

表 S3 的 `Sheet1` 第3–27行共25条参考标本。按数据源前缀分组，在每行将公开细胞比例转换为分母不大于20,000和30,000的近似分数，取各列分母最小公倍数，限差 (10^{-12})。两个限额给出相同分母；合计精确回到论文的103,871个细胞。 [原刊第4、11页](https://gpb.big.ac.cn/articles/download/1235#page=4)；[表 S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12343003.1/qzaf005_supplementary_data.zip)

| 参考来源 | 参考表行数 | 由比例反推细胞数 | 原始采样记录 |
|---|---:|---:|---|
| DS1／[GSE132509](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132509) | 2 | 5,268 | 正常儿童参考来源 |
| DS2／[GSE130116](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130116) | 4 | 18,514 | GEO 设计和4个正常样本标题共同注明 CD45+；表 S3 三个红系类别合计223（1.2045%） |
| DS3／[GSE120221](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120221) | 19 | 80,089 | 原始25库、20名供者：18人各1库、1人3库、1人4库 |
| 合计 | 25 | 103,871 | 参照表单位为标本，摘要单位表述为供者 |

* 10X 92.3%（95% CI 86.5%–98.1%）：正文把这一项指向其他 scDS3 正常骨髓单个核细胞。其披露的同供者不同时间点属于可检验的生物复测。独立的新供者能力要按供者分组验证；用原始来源各库视作独立个体会改变该统计究竟回答的问题。 [正文第4–7页](https://gpb.big.ac.cn/articles/download/1235#page=4)；[Oetjen 等原文](https://insight.jci.org/articles/view/124928)
* 跨技术阳性对照：原刊图4C 明载从同7个正常标本对照两种读出；GSE120444 登记8个库；表 S5 `bulkDS1(Normal)` 列示的7个标本全部与表 S3 参考标签匹配。该结果定位的是技术读出一致性。正文另列非10X队列的80.4%，是不同验证项。 [图4及其前文](https://gpb.big.ac.cn/articles/download/1235#page=8)；[GSE120444](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120444)

## 4. 复现

```bash
python -m pip install openpyxl pymupdf
python verify.py --cache source --output recheck.json --panel-png figure3d-local.png
cmp results.json recheck.json
```

[sources.json](sources.json) 列原件地址、大小与 SHA-256；[results.json](results.json) 含图像定位、所有枚举结果、工作簿成员摘要及汇总读数。提前下载原件后可加 `--offline`。程序只输出源级汇总。2026-12-19 UTC 的 DOI、样本库名与关键词查询详见 [prior-checks.json](prior-checks.json)：PubPeer、Crossref、PubMed、Retraction Watch、Blacklight 与 Metascience Observatory 快照的阳性对照及目标命中同时列出。

## 解释边界

图3D 的极值以患者为分析单位，且限于所列秩检验。图中每名患者百分比、实际检验函数及其参数宜由编刊方或作者提供；t 检验、改用细胞或亚簇为单位、图注或图上标记错误属于不同的待查解释。统计界限与队列编号倒置分别是公开图注和公开文件的证据，不能由此判定原分析误标了病例、疗效结论错误或存在主观行为。92.3% 已披露同源复测，参考外还有几位供者取决于具体样本映射；最多1名的界限以参考中的19条 scDS3 行都来自不同供者为前提。CD45+ 组的红系比例是描述汇总，受队列和技术选择共同影响。所列索引和公开搜索未发现本报告的同一图表问题，但索引和网络查询覆盖有限。
