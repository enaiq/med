# R50｜Ge 等胰腺癌甲基化诊断模型：补表 FDR 与内部评估

## 已核事实

1. **郑州大学团队 AME《Journal of Gastrointestinal Oncology》原刊 Methods 规定差异甲基化 FDR＜.05；正式补表1的 TCGA 栏 7628 行中达阈值为 0 行。** 最小纸面 FDR **.1169486114**，7628 行的名义 P 均＜.05。ICGC 栏 9463 行中有 4759 行达 FDR＜.05。两栏按完整 CpG 号交叠 3809 个；依各栏 FDR 字段同时合格的为 0。发布的四个模型探针在 TCGA 栏的 FDR **均为 1.000**，ICGC 栏分别为 **.001655261、1.064674×10⁻⁸、3.163410×10⁻⁸、.002451763**，按公式顺序列示。[原文 Methods、图1及补表1](https://jgo.amegroups.org/article/view/87734/html)｜[补表全量复算](supplement-results.json)
2. **图1先以两整档的肿瘤/正常标签产生 DMR 候选；图4D 的内部验证分区来自同两个已经用于差异筛选的源档。** 源档合计 **445 肿瘤＋35 正常**，图示训练 **222＋18**、验证 **223＋17** 正好用完。按标签计，仅从 TCGA 最大容量便可推出验证至少含 **39 个 ICGC 肿瘤和 7 个 ICGC 正常**。图4D AUC 为训练 **.984**、验证 **.988**；后一数是保留全档特征发现前置接触的内部验证结果。[正式 PDF 图1、图4D](https://jgo.amegroups.org/article/download/87734/pdf)
3. **相关 GEO 处理版 GSE49149 的 196 条记录提供四个原公式探针中的三个。** 用这三个已公开系数，167 肿瘤、29 癌旁的 **4810/4843** 对由肿瘤评分严格居高，AUC **.9931860**。其余 cg10547050 在该处理矩阵缺行；这是三探针敏感性核算。[GEO 原档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE49149)｜[复算](geo-results.json)

## 复算来源

Ge P 等 10.21037/jgo-23-985，原刊 pp1267–1274；[PDF](https://jgo.amegroups.org/article/download/87734/pdf)、[原始补表1](https://cdn.amegroups.cn/static/public/jgo-23-985-1.xls)。补表第一工作表 TCGA 用 A–G，ICGC 用 I–O，两个 FDR 列为 G/O；均逐行保留原表，另按唯一 CpG 计数。四个最终输入分别出现在 TCGA Excel 行 **7470、1130、1671、2514**；ICGC 行 **2612、207、272、2796**。原文章两栏的 7628/9463 描述与补表行数逐一闭合，芯片号映射后的唯一数另列。
  
NCBI 说明 [GSE50827](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50827) 属 ICGC Pancreatic Cancer (QCMG, AU)，并指向 GSE49149 的相应 450K 甲基化记录；处理矩阵只用样本类型及公开的四位点坐标。对 AUC，逐对给肿瘤分数大者 1 分、平手 ½ 分。2026-12-19 UTC 以 DOI、文章名和四探针加 `correction`、`FDR`、`PubPeer` 检索原刊、[PubPeer](https://pubpeer.com/search)、[Blacklight](https://blacklight.science/posts/papers-report-rng-data/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)；当前索引中上述两栏原表复算及三探针计算为本次独立新增。

```bash
mkdir -p input
curl -fLsS https://jgo.amegroups.org/article/download/87734/pdf -o input/jgo-original.pdf
curl -fLsS https://cdn.amegroups.cn/static/public/jgo-23-985-1.xls -o input/jgo-tables.xls
curl -fLsS https://ftp.ncbi.nlm.nih.gov/geo/series/GSE49nnn/GSE49149/matrix/GSE49149_series_matrix.txt.gz -o input/GSE49149.matrix.gz
python3 verify-supplement.py input | cmp - supplement-results.json
python3 verify-jgo.py input | cmp - geo-results.json
sha256sum -c SHA256SUMS
```

依赖 Python 3.11+、xlrd、NumPy、SciPy。

## 解释边界

FDR 事实针对出版补表所印列，其他可能的中间表、FDR 计算或列名解释须原始代码确认。两个源档都参加前置标签筛选，原文对后续随机森林/LASSO 与随机划分前后的个别句子顺序并不完全一致；仅第一层全档筛选即可确定此信息先于评估。验证分区的最低源档计数以论文列出的全量作为前提，不能推出同患者样本跨折。GSE49149 部分评分既不是四探针原模型，也不是病例级独立外部验证或对联合批次校正的复刻。原文另做的本地蛋白 IHC/WB 验证是不同终点与材料。上述结果不判定作者动机。
