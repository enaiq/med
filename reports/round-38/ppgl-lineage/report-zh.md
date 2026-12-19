# 第38轮｜PPGL 公共表达矩阵、临床方向和病理档案

## 核实的事实

1. **两种测量进入同一个“基因表达”样本分母。** 陈等（Discover Oncology，2026）方法 §2.1 和表1将 GSE60459 计为 24 份肿瘤、3 份对照，合并 GSE19422 后为 108 份肿瘤、9 份对照。NCBI 子系列的实际构成为 **12 份 aCGH 拷贝数、12 份肿瘤表达、3 份正常髓质表达**；前两组系同一批 12 个肿瘤材料标签，各自六项公开属性逐一相同。出版补图 S1A 的原始 TIFF 上，GSE60459 的 27 列由近零值域 **12 列**和高值域 **15 列**组成；S1B 共同归一后仍为 27 列。两个 GEO 矩阵合计提供 **96 份肿瘤表达、9 份对照表达**。
2. **协和队列正文与原表给出相反的血浆 MN 方向。** 周等（《中华医学杂志》，2024）正文在 Ki-67≥3% 组列血浆 MN 升高比例为“更高”；表2为 **25/83（30.1%）对 62/135（45.9%）**，高 Ki-67 组低 **15.81 个百分点**。两侧 Yates χ²复算为 **4.71537，P=.029894**，与文本和表内检验数一致。
3. **吉林 PPGL 病理档案的物种、标记字段和公开文件使用三套标识。** 刘等（eLife，2025）最终版数据可用性将 IHC 指向 **S-BIAD2381**；档案 Biosample 物种为 **Mus musculus (mouse)**，Study Component 列 **ANGPT2、PCSK1N、GPX3**，公开九个文件的文件名标记为 **CD8×2、CD56×2、Ki67×5**。正式版 Fig3B 显示患者分型的 CD8 图；Fig5B 显示 ANGPT2、PCSK1N 和 GPX3 的 3×3 图。独立 RNA 表保留与正文一致的 **87 个供者编码、87 个文库**。

## 1. GSE60459：从正式图回追测量对象

[出版原文](https://link.springer.com/article/10.1007/s12672-026-04393-7#Sec2)、[表1](https://link.springer.com/article/10.1007/s12672-026-04393-7/tables/1)、[出版补件](https://static-content.springer.com/esm/art%3A10.1007%2Fs12672-026-04393-7/MediaObjects/12672_2026_4393_MOESM1_ESM.docx)分别给出方法、样本表及批次校正图。表1将第二个平台行显示为 GPL1015 和 GPL13607；[GEO上位登记](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60459) 给出完整平台号 GPL10152 与 GPL13607。

| 数据源与测量 | 肿瘤列 | 临床参照列 | 核验定位 |
|---|---:|---:|---|
| [GSE19422](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19422) 表达／GPL6480 | 84（PCC 61、PGL 23） | 正常肾上腺 6 | 矩阵第一通道特征；公共 RNA 为第二通道 |
| [GSE60457](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60457) aCGH／GPL10152 | 12 | 0 | 第一通道肿瘤；参考 DNA 为第二通道 |
| [GSE60458](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60458) 表达／GPL13607 | 12（PCC 2、PGL 10） | 正常肾上腺髓质 3 | 第一通道组织来源、诊断 |
| 两个表达子集合计 | **96** | **9** | GSE19422 + GSE60458 |

配对只移除样本题名末尾的 aCGH 后缀。同名 12 对在性别、年龄、诊断、组织、原发部位与病理分类六字段逐一一致，两边 GSM 集合完全分开。两种测量有独立 GSM、同一批肿瘤材料标签。归档全部列中位数范围：aCGH 为 −0.01106 至 −0.00342，表达矩阵是 7.41403；GSE19422 为 −0.119 至 0.111。Figure S1 为作者后续筛选和制图后的分布，源矩阵用于近零／高值物理量的校准。

原补图是 DOCX 内 word/media/image1.tiff，1268×830。A 图紫色图例为 GSE60459。从零起半开像素窗：A 低值 [65,123)×[344,358)、A 高值 [123,194)×[220,240)、B 归一后 [713,840)×[288,310)。每窗按 R>120、B>120、R−G>22、B−G>22 对 x 投影，连续紫色区间为 12、15、27；逐列坐标见 results.json。图、表与原矩阵把 24+3 的来源连起来。§2.2 的主差异分析另来自 TCGA；此处对应使用合并 GEO 的外部核验（补 Fig S1、S3）。

**对照。** [Shi 等 2021，第2页](https://www.jstage.jst.go.jp/article/ggs/96/2/96_20-00057/_pdf#page=2) 对同一上位库明确选 GPL13607，使用其中 3 个肿瘤表达和 3 个正常；对 GSE19422 使用 84 个肿瘤和 5 个正常。这是合法限制平台后再选子集的公开对照。[López-Jiménez 等原始研究](https://doi.org/10.1210/me.2010-0256) 与 [Fishbein 等 TCGA 原著](https://doi.org/10.1016/j.ccell.2017.01.001) 是发现谱系的上游。

## 2. 《中华医学杂志》399例：方向与检验对应

[正式原文](https://rs.yiigle.com/cmaid/1509067) 内原刊 JATS 表2从左至右为全部、低 Ki-67 组、高 Ki-67 组、检验值、P。399 人中 302 人有 Ki-67；血浆 MN 实际低/高组分母为 135/83。其四格为 [[62,73],[25,58]]（行低/高，列升高/其余）。复算 χ² 4.71537，P=.029894；同句另两项尿指标的方向与各中位数一致，正文的“更高”把血浆 MN 同列其中。血浆 MN 与按 NMN 划分的分泌型是不同指标。

**对照。** 表1 ¹³¹I-MIBG 行 115/127 对 51/63，Yates χ² 2.69973、P=.100365，对应印刷 2.7、.100。按表1头颈、肾上腺两类重新用病理部位作分母，Ki-67≥3% 为 19/31、54/160，方向与原文一致，Yates P=.007226；这是对比例和 P 的交叉读数，区别于文中列出的 W。

## 3. 病理档案、图例及文库对照

[Liu 等最终版 PDF](https://cdn.elifesciences.org/articles/107108/elife-107108-v3.pdf) 第7页 Fig3B、第11页 Fig5B、第18页 Data availability；[BioImage 正式档案](https://doi.org/10.6019/S-BIAD2381)、[公开文件 API](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-BIAD2381/files?page=1&pageSize=20)。登记的三标记与 Fig5B 图例一致；文件标记 CD8 与 Fig3B 图例有交集。文中另有小鼠模型章节，同文存在两类材料。作为公开材料正对照，[E-MTAB-16109 的 SDRF](https://www.ebi.ac.uk/biostudies/files/E-MTAB-16109/E-MTAB-16109.sdrf.txt) 的 174 行对应 87 个文库与 87 个供者编码；[Fig1 数据表](https://cdn.elifesciences.org/articles/107108/elife-107108-fig1-data1-v3.xlsx) 全部具有 C1–C3 分型的行是 24+29+34=87。文件名及个体行留在来源端。

## 复算

依赖 pymupdf、numpy、scipy、pillow、lxml、openpyxl。

    python verify.py --cache ./downloaded --out local-results.json
    cmp results.json local-results.json

已备缓存可加 --offline。底本链接、位置及 SHA-256 见 sources.json；检索范围见 registered-scope.md、prior-checks.json。

## 核查边界

图的列数和量程、表1两平台标识、原矩阵共同支持双平台进入合并展示；单个基因的混并逻辑及其对模型的影响仍需分析脚本确认。两个 GEO 组织数量为公开材料列，区别于独立供者确认。协和结果是公开表与一句正文的方向分歧。吉林档案顶层物种及文件标记是元数据证据，不能单独确定任何组织实物的物种、染色、病例或刊载图的具体身份。公开检索范围见日志。本报告核对可复算的报告与来源差异，不判断动机。
