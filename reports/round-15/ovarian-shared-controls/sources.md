# 原始资料与复跑

## 国内原刊与图版

- 刘美琳、赵海东、陈江静、甘翔、黄玲玲，《卵巢癌ceRNA网络及预后模型的构建与验证》，《广西医科大学学报》2023;40(5):830–837，[出版社](https://journal.gxmu.edu.cn/article/doi/10.16190/j.cnki.45-1211/r.2023.05.017)、[8 页原刊 PDF](https://journal.gxmu.edu.cn/cn/article/pdf/preview/10.16190/j.cnki.45-1211/r.2023.05.017.pdf)。3,455,078 字节，SHA-256 `26287057bcbb60061c573b9e2210aad1d61f203376decbf89a13fb5bcc5a7b3d`。
- 摘要分布于 PDF 1–2 页，样本检索和阈值 §1.1 位于第 2 页，表 2 和取交 §2.1 位于第 3 页（832），评分式 §2.3 位于第 4 页（833），§2.4 位于第 5 页（834）。
- 图 3（训练）位于 PDF 第 5 页，原生 JPEG xref 64，1671 × 1417、SHA-256 `243bc53e453fa35f90172e697bcce582ad3d4134f8adefc23d462d30a029165b`。图 4（验证）位于第 6 页，xref 60，1628 × 1417，`3b13a5a92c1456d2adc8a2e2d552b54cfb1271e30457ac62c14cf528642e8231`。训练和验证图 A 的名义 P 分别为 7.632e−06、2.529e−04。
- 图 5（qPCR）位于 PDF 第 6 页（835），是 1356 × 945 的内嵌 JPEG，xref 61，SHA-256 `cac01ec29e63e55444ca93e3593db81814fbec829e3c7e8d8e2ecb9472078cc2`。用定位和原件哈希复验，仓库保存转录、数值和脚本。

## 原始 GEO 源

| GEO 系列矩阵原件 | 原始压缩文件 SHA-256 |
|---|---|
| [GSE40595](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40595/matrix/GSE40595_series_matrix.txt.gz) | `0557434854cba76945230825247eebda732a157b81ec10334d82621185b5d7e5` |
| [GSE27651](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE27nnn/GSE27651/matrix/GSE27651_series_matrix.txt.gz) | `1ff60dfd9fab38c67d9cfd7e5a6c133b5124d5094b1982eac0fe0feac0305ac7` |
| [GSE29450](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE29nnn/GSE29450/matrix/GSE29450_series_matrix.txt.gz) | `cad641c00a7e078d9fd723f06949449583d5263ec7967b0ece793589cc4c5022` |
| [GSE38666](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE38nnn/GSE38666/matrix/GSE38666_series_matrix.txt.gz) | `300ceb8b9c545eb462503044560e8219209e3caac86e38396229edc68f48a211` |
| [GSE54388](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE54nnn/GSE54388/matrix/GSE54388_series_matrix.txt.gz) | `973da0e6b11d0411485699cbd0584e7767cb3e705ded458c011b2fcc9e19d792` |
| [GSE26712](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE26nnn/GSE26712/matrix/GSE26712_series_matrix.txt.gz) | `2bc70b914cac7052ab1dcc1215ab0ca179753be7549e97853360a8fb63b27a3a` |
| [GSE9891](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE9nnn/GSE9891/matrix/GSE9891_series_matrix.txt.gz) | `bc6d88539b6c77d3bab3b51410b096b05bf91115d3c0eca890c414f605ac2ab6` |

- 6 对同平台正常 CEL 原件下载链接、解压字节长度和 SHA-256 见 [cel-pairs.csv](cel-pairs.csv)，跨平台同标签的十对原件见 [cross-platform-hose.csv](cross-platform-hose.csv)；平台注释链接和 SHA-256 见 [results.json](results.json)。
- [GSE27651 创制论文，PMID 21451362](https://pubmed.ncbi.nlm.nih.gov/21451362/)；[GSE29450 创制论文，10.1371/journal.pone.0021121](https://doi.org/10.1371/journal.pone.0021121)；[GSE26712 创制论文，PMID 18593951](https://pubmed.ncbi.nlm.nih.gov/18593951/)；[GSE9891 创制论文，10.1158/1078-0432.CCR-08-0196](https://doi.org/10.1158/1078-0432.CCR-08-0196)。
- GSE26712 的公开样本元数据提供 survival years 与 DOD、AWD、NED；同一公开 RMA 兼容探针按文献系数用于训练复算。GSE9891 的 [原作者 GEO 组织分类附件](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE9nnn/GSE9891/suppl/GSE9891_clinical_anns.csv) SHA-256 `3ffca864fd182761955a796d0b554d2c92ebf5cc1fa9c8961bbcb4f7a7200aaa`，含 AOCSID、组织来源、性状、亚型、分期和分级。有关 OS 原始补表定位可对照 [MD Anderson 文献数据准备报告](https://bioinformatics.mdanderson.org/Supplements/ResidualDisease/Reports/assembleTothillClinical.html)。
- [Li 等，2018，七项整合分析](https://doi.org/10.1186/s13048-018-0467-z)，表 1 和图 1C；[2024 年 PPT2 表达外验](https://doi.org/10.1186/s13048-024-01527-9)，Data collection 和外部表达对照。两文对同一 CEL 来源的下游使用与国内主要报告分开定位。

## 复跑

Python 3、NumPy、SciPy；图件另需 PyMuPDF 和 Pillow。GEO 脚本约需下载七份矩阵和十二个 CEL 压缩文件；结果只留源链接、指纹、数据分类计数及统计汇总。

```sh
OPENBLAS_NUM_THREADS=1 python verify.py > results.json
OPENBLAS_NUM_THREADS=1 python verify-figure.py > fig5-pixels.json
```

差异筛选的方差收缩用 log 残差方差的矩匹配，采用双侧比较、固定 fold change/P 门槛，和 Welch 双侧比较互为敏感性。风险评分核对只用跨 GPL96、GPL570 同一探针 ID 且两表同一直接基因映射的探针；原尺度为未经跨组标准化的公开 RMA 值。图件的比对矩形坐标为原生 x/y 像素，软件提取时以完整 PDF 和单图双重哈希固定版本。
