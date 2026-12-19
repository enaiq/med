# HCCDB 独立补证：两个不同 GEO 号共享原始表达芯片文件

**HCCDB1/GSE22058 与 HCCDB3/GSE25097 的两个配对原始 CEL 文件，在两种不同 gzip 封装下解压后整文件 SHA-256 分别全等。** 作者下载页把两个目录号都标为 `metaDiff=Yes`。这两个等值同时覆盖不同数据集名、不同 GEO 运行条目和不同探针注释名。最低名次的抽查对及最高配对的第二候选，解压后哈希均相异。

从 [GSE22058](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE22058) 和 [GSE25097](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25097) 的公开表达矩阵，用原始平台 GPL6793/GPL10687 的 `RosettaGeneModelID` 得到 **21,085** 个一一注释的共同探针模型。对表达取 log₂，各自减去癌旁均值，再按样本中心化并计算 Pearson 相关。197 个来源样本的最近邻覆盖对方 **192** 个条目，**197/197** 个最近邻的肿瘤/非肿瘤类别相同。固定复验最高、中位、最低相关各一个配对，并加最高相关样本的第二候选为阴性对照；仅公开汇总，单个原始 CEL 位置由脚本从 GEO 元数据推导。两份原始数据资料都可从 GEO 正常公开下载。同院队列原始研究已披露在不同表达分析中使用同一批组织，并分别列出两个 GEO 来源；本补件的新证据是可复算的 CEL 跨归档精配及 HCCDB 两目录的纳入标记。先前披露见 [原始研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC3162431/)。

运行 `python verify_cross_accession.py` 公共源现抓复算，或加 `--source-dir PATH` 在同目录内读取冻结矩阵、平台注释及当地保存的核验用 CEL；[输入与版本](cross-accession-sources.json)、[汇总](cross-accession-results.json)只列清单和比较结果。8 个解压 CEL 源件的校验和按抽查顺序拼接后再哈希，保留版本指纹而不发布单个样本的校验值。本补件证明抽中的两份芯片原件跨档案复用；其余候选不能仅凭相关性认证。它不估计全库有多少跨来源重复样本，也不推断差异表达结果的效应变化或作者意图。
