# 来源与复跑

## 主案原刊

- [李清杨、梁霁、彭佩、袁俊兴，《基于随机森林算法及人工神经网络的多形性胶质母细胞瘤诊断模型的构建》](https://gxyxzz.gxmsi.cn/web/doc/77839)，广西医学 2023；45(22)：2717–2724。DOI 10.11675/j.issn.0253-4304.2023.22.10。[官方原刊 PDF](https://gxyxzz.gxmsi.cn/web/doc/download/77839)（3,296,901 字节、8 页，SHA-256 05303b0ff204ed9a1318ebc11fd2909c4046fb67a46fb5302b24c2274e19052f）。[同期期刊目录](https://gxyxzz.gxmsi.cn/web/doc/currentDir?issueNo=202322)，[期刊主管及主办](https://gxyxzz.gxmsi.cn/web/sitecontent/105)。
- 第 2719 页表 1 给训练／验证编号，各二分类分母；§1.5 规定分别通过三个独立验证数据集做外部验证。第 2721 页 §2.5 和图 7 图注明确 A 训练、B GSE66354、C GSE11650、D GSE15824。PDF 第 5 页图 7 为对象 64，PyMuPDF 抽取 PNG 尺寸 **2028×535**，SHA-256 4649f55914002675d91a191286c6ac5ee393693eb1e18a1d53236edc6e9b7941；同页图 6（ANN 架构）对象 62，1071×552，SHA-256 eccbe2c9c03756cc784994e842d19f75cd2aaa0f49d2e18fb1b17d8398b84a37。图 7 数字逐面板目验，程序验证承载数字的完整原件与图像对象。
- PLOS [Blomberg 等](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0349101)在表 2 对另一个 GSE4290/GSE108474 组合剔除 76 个已交叠样本，是既有对照，详见 [prior-check.md](prior-check.md)。

## NCBI GEO 原发布

| 序列 | 用途与资源 |
|---|---|
| [GSE4290](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4290) | 原文训练：[GEO Series Matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE4nnn/GSE4290/matrix/GSE4290_series_matrix.txt.gz)、[源研究 PMID 16616334](https://pubmed.ncbi.nlm.nih.gov/16616334/)。77 个 GSM 明列 glioblastoma 及 23 个非肿瘤；GEO 序列设计摘要给所有 GBM 81，代码按可逐号标签筛选。 |
| [GSE50161](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50161) | 原文训练：[GEO Series Matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50161/matrix/GSE50161_series_matrix.txt.gz)、[原始项目](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA216955)、[Griesinger 等 2013](https://pubmed.ncbi.nlm.nih.gov/24078694/)。 |
| [GSE66354](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66354) | 原文外部验证 B：[GEO Series Matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE66nnn/GSE66354/matrix/GSE66354_series_matrix.txt.gz)、[源研究 PMID 25968456](https://pubmed.ncbi.nlm.nih.gov/25968456/)。每对的正向／反向重分析关系及同一 CEL 地址见 CSV。 |
| [GSE11650](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE11650) | 原文外部验证 C 登记号：[GEO Series Matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11650/matrix/GSE11650_series_matrix.txt.gz)；GPL6919；Hordeum vulgare；样本两条。 |
| [GSE116520](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116520) | 图 C 的编号更正候选：[GEO Series Matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116520/matrix/GSE116520_series_matrix.txt.gz)、[源研究 PMID 30460633](https://pubmed.ncbi.nlm.nih.gov/30460633/)。GPL10558；17 肿瘤核心、17 邻瘤、8 非肿瘤脑。 |
| [GSE15824](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15824) | 原文外部验证 D：[GEO Series Matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15824/matrix/GSE15824_series_matrix.txt.gz)，原发 GBM 与正常脑组织在标题逐号分组，培养星形胶质细胞另列。 |
| [GSE108474](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108474) / [GSE68848](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68848) | REMBRANDT：两套 [Matrix1](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE108nnn/GSE108474/matrix/GSE108474_series_matrix.txt.gz) 和 [Matrix2](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68848/matrix/GSE68848_series_matrix.txt.gz)、[Gusev 等原始资源](https://doi.org/10.1038/sdata.2018.158)。 |

GSE50161/GSE66354 典型原件逐条可查看：[GSM1214880](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1214880) 和 [GSM1620256](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1620256)。两条 13,550,794 字节的解压 CEL SHA-256 均为 ff50a3b19766a677b882c46ba26666ece1a7b0e5eb9d10dbf9096dc6c22440d9。其余 29 对的本地实际读取结果在 [matched-ids.csv](matched-ids.csv)；同表另列 34 个其他诊断类别的 GEO 重分析关系及处理后的表达相关性。AUC 去重以指定公共编号的原件重用为剔除标准。

## 下游对照

- [Zou 等，Frontiers in Bioscience–Landmark](https://journal.hep.com.cn/FBL/EN/10.31083/FBL47692)，§2.1 及图 1：GSE4290、GSE116520 为发现集；GSE66354、GSE50161、GSE108474 为所称独立验证。原出版社亦[存该文](https://www.imrpress.com/journal/FBL/31/1/10.31083/FBL47692)。
- [Dong 等，Discover Oncology](https://link.springer.com/article/10.1007/s12672-026-04909-1)，摘要、§2.1 和 Data availability 给两个 REMBRANDT 存档的研究角色。作为示例，以下三对原始 CEL 的本地下载解压摘要相同；程序另按三类各验一对并写入 results.json。全体 550 个键见 [rembrandt-keys.csv](rembrandt-keys.csv)：

| GSE108474 | GSE68848 | CEL 同 SHA-256 |
|---|---|---|
| [GSM2899178](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2899178) | [GSM1683574](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1683574) | 4c6d400aa6741b99619ddb09a4ceb083b3d92bacf06e9c1cfc7e2a5d247a28de |
| [GSM2899179](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2899179) | [GSM1683609](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1683609) | 828f499f21c524c3a05b6add6cdad5d99ab093f987bcc1474a04a60cb39469f9 |
| [GSM2899185](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2899185) | [GSM1683766](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1683766) | 3798a708adc6b991d5daa43250b09a3b65dd0bb761c599c9ece50a607c070ea5 |

## 复跑

只需要 Python 3.10+、NumPy；使用 --figure 时附加 PyMuPDF。脚本内有每个压缩原始矩阵的完整 SHA-256。--raw 从 CSV 中链接的 GEO 原端点流式解压统计 30 个跨训练／验证的同号 CEL 对。

~~~
OPENBLAS_NUM_THREADS=1 python3 verify.py --figure --raw --rembrandt --csv matched-ids.csv --rembrandt-csv rembrandt-keys.csv > results.json
~~~

原始资料由原提供方托管。本目录仅记录可公开定位的样本注册号、出处、重复指示和指纹。
