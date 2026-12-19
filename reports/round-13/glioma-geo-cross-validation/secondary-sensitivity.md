# REMBRANDT：重复计数的量化敏感性

[Dong 等](https://link.springer.com/article/10.1007/s12672-026-04909-1)在摘要称 GSE68848 与 GSE108474 独立，并在 §2.1 合并成训练组。两个 GEO 来源按 chip 名称核对：[GSE68848](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68848)的 228 GBM／28 非肿瘤包含[GSE108474](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108474)表达矩阵非空的 221 GBM／28 非肿瘤。本节隔离同芯片重复计数的影响：只采用 GSE68848 的发布表达值，按芯片身份把 249 份匹配样本的值原样增加一次，以重现 505 行的重复结构；与每个芯片只出现一次的 256 行比较。

| 已发表候选基因／GPL570 探针 | 256 个唯一芯片：Welch SE | 505 行当作独立：Welch SE | 后者相对前者 |
|---|---:|---:|---:|
| PPIB／200967_at | 203.70 | 144.19 | 70.78% |
| PPIB／200968_s_at | 131.93 | 93.64 | 70.97% |
| PTPRN／204945_at | 94.02 | 65.94 | 70.13% |

探针注释来自 [NCBI GPL570 原文件](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz)（SHA-256 d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394）。以重复行均相互独立时，同一来源的标准误表面约缩小三成；两组均值差方向保持，绝对点估计变动低于 1%。[脚本](pseudorep.py) · [机器输出](pseudorep.json)

这是一项固定表达值、只改变行权重与名义独立单位的敏感性。它不是原文 ComBat、差异表达、调参或生存模型的逐步复现，也不影响另外使用的 GEPIA2 来源。
