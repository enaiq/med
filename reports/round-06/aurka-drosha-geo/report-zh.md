# 乳腺癌 AURKA–DROSHA 研究：图 3 的样本来源与对照类型

## 核实的问题

1. **图 3o 的人源轨道，图注和结果写作“人脑”，引用的 GSE29714 人源样本为 HEK293T。** [Cell Research 原刊图 3及图注](https://www.nature.com/articles/s41422-020-00397-2/figures/3)在上轨写 Human DROSHA，图注和结果具体写人脑，下轨写小鼠脑。[GEO GSE29714](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE29714&targ=self&form=text&view=quick)共 11 个样本记录：**6 个是人源 HEK293T（3 个 IP、3 个 input），5 个是小鼠全脑**。[逐条记录与下载指纹](geo-records.json)；[人源 IP 实例](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM928399)；[小鼠全脑实例](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM854223)。
2. **图 3b 把蓝线标作 input；所引 GSE60213 将对照列为 IgG 免疫沉淀。** [原刊图 3b](https://www.nature.com/articles/s41422-020-00397-2/figures/3)有两条标作 input 的蓝轨。[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60213&targ=self&form=text&view=quick)共列三条 MDA-MB-231 记录：[IgG 对照](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1467744)、[m⁶A #1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1467745)和[m⁶A #2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1467746)。将两幅数据窗仅竖移 **136 像素**对齐，蓝色区域交并比为 **0.952**，逐列峰高相关 **0.995**；同区域红色交并比为 **0.358**。[原图坐标与颜色阈值检查](results.json)。

## 图 3o 轨道的独立核验

以原图标出的区间为准：人源 **chr5:31,400,550–31,401,850（hg19）**，小鼠 **chr15:12,934,950–12,935,350（mm10）**。直接读取 GEO 发布的大二进制轨道所覆盖的短区间，按 50 bp 滑动均值画在对应的转录方向，横向平移固定为 **0**。小鼠原始轨道为 mm9，使用[UCSC 官方链](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm9.over.chain.gz)将整段投影到图示坐标。

| 原图轨道 | GEO 对照 | 图示方向的相关系数 | 反向对照 |
|---|---|---:|---:|
| 人源红色 IP | HEK293T GSM928399 | 0.9567 | −0.2263 |
| 人源红色 IP | HEK293T GSM928401 | 0.9541 | −0.2174 |
| 小鼠红色 IP | GSM854223 | 0.9729 | 0.8593 |
| 小鼠蓝色 input | GSM854224 | 0.9642 | 0.5209 |

[短区间数值、源 URL、HTTP 读取范围与 mm9/mm10 区段](track-evidence.json)；[完整逐轨对照及原刊图 SHA-256](results.json)。小鼠第一组资料中的索引标题和文件后缀角色相反：GSM854223 的记录标题为 MeRIP、文件字样为 cntl；GSM854224 的标题为 Non-IP Control、文件字样为 merip。表内以 GEO 样本标题分配小鼠角色，并报告实际用于对比的样本号。

## 替代数据来源与复现

Peng 等，*Cell Research*，2021，31:345–361，[DOI 10.1038/s41422-020-00397-2](https://doi.org/10.1038/s41422-020-00397-2)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/32859993/)。方法还列出另外三套 MeRIP-seq：[GSE60213](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60213)是 MDA-MB-231 核 RNA，[GSE90642](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90642)是 HepG2 细胞，[GSE54365](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54365)包含小鼠系列与培养的人细胞系列。其[人源子系列 GSE55572](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55572)的神经祖细胞来自体外分化设计；[小鼠子系列 GSE55575](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55575)包含小鼠脑组织。逐条 GEO 记录与 archive 范围均可在仓库复查。

运行 `python verify_drosha.py`（Python 3、OpenCV、NumPy、SciPy）。脚本验证[出版商原生 PNG](https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41422-020-00397-2/MediaObjects/41422_2020_397_Fig3_HTML.png)文件指纹，复测图 3b、3o。也可传 `--fig3 原图路径`。数据窗读取实现见 [bigwig_range.py](bigwig_range.py)。[既有记录查询](prior-checks.json)保存版本、公开核查索引及检索条件。

## 证据边界与说明

图 3o 的冲突落在所引档案与人源组织标注之间：若实际导入了另一份脑组织数据，需要补充确切样本号及作图参数；若使用的是本档案，需更正组织描述。局部覆盖的高相关支持 HEK293T 信号与出版图形相容，不能唯一认定真实导入的是哪一份样本，也不排除别的材料在同一区域形状相似。图 3b 的蓝线近重合与共用单个 IgG 对照相容；重复绘制共享对照本身并非问题，关键在于免疫沉淀阴性对照与总 RNA input 的实验含义不同。论文其他乳腺癌细胞、组织与功能实验不由此两图复核推翻。公开排重记录有覆盖边界；这些差异支持澄清来源和标注，不支持判断意图。
