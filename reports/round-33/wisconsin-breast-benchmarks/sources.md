# 证据出处与原件定位

| 对象 | 主来源和定位 |
|---|---|
| 李兆恩、张智海，2023，《中国科学：技术科学》53(7):1031–1042 | [DOI 10.1360/SST-2022-0470](https://doi.org/10.1360/SST-2022-0470)；[正式 PDF 第9页（纸页1039）](https://dds.sciengine.com/cfs/files/pdfs/1674-7259/10E4F8E0432D4381A58C600B2A2AE7D4.pdf#page=9)，[出版商备用 PDF](https://cdn.sciengine.com/doi/pdf/5278C1EAE7454691B6EDD38634C75027#page=9)。表6–8由期刊 PDF 正文人工转录 [verify-printed.py](verify-printed.py)。§4.2 两列文字分别给拆分及差值；§4.1 另述模拟分类实验以重复均值。 |
| Ali Rezaei-Latifi、Amirhossein Rezaei Latifi，2026，AIP Advances 16:125202 | [出版商原文](https://pubs.aip.org/aip/adv/article/16/12/125202/3409540/From-nuclear-geometry-to-malignant-states-A)，[DOI 10.1063/5.0358458](https://doi.org/10.1063/5.0358458)。方法 §II.B 公式(3)，§III.D.1、图8和表V为内部诊断，§III.D.2、图9和表VI为 WPBC 投影和复发比较。图文使用的单位和独立性措辞以这几处共同为准。 |
| 湛航等，2021，《计算机应用》41(9):2658–2667 | [期刊入口](https://www.joca.cn/CN/10.11772/j.issn.1001-9081.2020111801)，[下载原 PDF](https://www.joca.cn/CN/article/downloadArticleFile.do?attachType=PDF&id=24923)，文件 1,248,942 字节，SHA-256 `56682c824f1f110e067bc6bf25b68c646707a59a29c33889b854452e102c9f64`。第5–6页（纸页2662–2663），表1、表3、公式(12)、§3.3。表3行和指数经原版 PDF 渲染目视复核；[函数脚本](verify-joca-rule.py) 可加 `--pdf 路径` 验证文件摘要。 |
| 谢娟英等，2022，《自动化学报》48(5):1292–1306 | [期刊原文](https://www.aas.net.cn/cn/article/doi/10.16383/j.aas.c200704)，[原 PDF](https://www.aas.net.cn/cn/article/pdf/preview/10.16383/j.aas.c200704.pdf)，文件 1,088,512 字节、SHA-256 `2153d64463bb6c665deef9bfc330447867c5c728316456a0265efb42804abdaa`。§4.1 表1的来源样本/字段数与表2–5的验证组；第5页（纸页1296）正文确认删除4条。 |
| Yoon、Jeong、Kwon，2026，Sensors 26:7403 | [原文 §4.1.3](https://www.mdpi.com/1424-8220/26/23/7403)，[DOI 10.3390/s26237403](https://doi.org/10.3390/s26237403)，报告 194 条完整记录及排除 `Time` 后的32个输入。 |
| Wolberg、Street、Mangasarian 原始项目 | [1994 AAAI 报告](https://cdn.aaai.org/Symposia/Spring/1994/SS-94-01/SS94-01-019.pdf)，[1995 临床方法](https://pubmed.ncbi.nlm.nih.gov/7612134/)，[1995 Operations Research](https://doi.org/10.1287/opre.43.4.570)，[UW Xcyt 项目](https://pages.cs.wisc.edu/~olvi/uwmp/cancer.html)。1994 版第3页使用 569 诊断队列中的 175 人随访（35 人复发），1995 临床版摘要使用 166 人预后子集；当前 WPBC 198 条是本次直接比对的发布文件。 |

## UCI 可执行输入

| 文件 | 官方记录 | 原始字节与用户端复算的定位 |
|---|---|---|
| WDBC | [UCI Machine Learning Repository dataset 17](https://archive.ics.uci.edu/dataset/17/breast-cancer-wisconsin-data-set) | [原件数据](https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/wdbc.data)、[原件字段说明](https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/wdbc.names) |
| WPBC | [UCI dataset 16](https://archive.ics.uci.edu/dataset/16/breast+cancer+wisconsin+prognostic) | [原件数据](https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/wpbc.data)、[原件字段说明和24月例子](https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/wpbc.names) |
| Original | [UCI dataset 15](https://archive.ics.uci.edu/dataset/15/breast+cancer+wisconsin+original) | [原件数据](https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/breast-cancer-wisconsin.data)、[原件字段说明](https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/breast-cancer-wisconsin.names) |

每个 UCI 文件的字节数、SHA-256 和 URL 都在 [lineage-results.json](lineage-results.json) 的 `uci_sources`。已下载原件可用 `python verify-lineage.py --source-dir <目录>` 离线复查。参数目录只需上述 6 个原文件。脚本只输出集合数量、汇总指标及整体文件摘要。

## 记录口径

期刊表项按出版商正式版取值。公开 UCI 病例代码和原始形态数据在脚本内作精确关联，仓库仅发布统计汇总；相同代码异向量、异代码同向量分别列项。
