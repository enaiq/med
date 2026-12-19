# 子宫内膜癌：图1D的癌/正常列数与三源表达方向

1. Wu 等 [PLOS ONE 原刊](https://doi.org/10.1371/journal.pone.0342333) 图1D 的 [原版 PNG](https://journals.plos.org/plosone/article/figure/image?size=large&id=10.1371/journal.pone.0342333.g001) 含 **41 粉红 Tumor、59 青色 Normal**。同一论文 Methods 的三个数据集分别给出 7/5、28/33、24/3（癌/对照），合计 **59 癌、41 对照**。两组列数互换，总数均为100。
2. Results 报图1D中 MMP12、LCN2、CCL20 癌组下调、SFRP4、OSR2 癌组上调。按原文明确的三份公开矩阵及其源标签，各队列各自比较，**15 个基因×队列的表达均值差方向与该句相反**。原始组别和组织来源核验见同轮主包。
3. [GSE63678](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63678) 相关 12 列的数据库 Hybridization 文本为 Drosophila，公开物理 CEL 文件头 **12/12** 均为人体 HG-U133A_2 对应平台；[Pappa 等原研究](https://doi.org/10.1371/journal.pone.0142229) 亦明确使用该人体平台。[GSE106191](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106191) 提交批归属之外，公开 CEL 文件名年段分别为 28早批癌全06；33增生为14个07、19个16；36晚批癌为1个06、35个16。5个组×年单元各有1个物理 CEL 文件头日期与文件名对应。

| 固定基因 | GSE63678 癌−对照 | GSE106191 28癌−33增生 | GSE115810 癌−对照 |
|---|---:|---:|---:|
| MMP12 | +3.591 | +1.064 | +0.960 |
| LCN2 | +2.170 | +0.642 | +2.433 |
| CCL20 | +1.798 | +0.903 | +0.744 |
| SFRP4 | −2.871 | −2.108 | −3.008 |
| OSR2 | −3.014 | −1.482 | −2.448 |

三源：[GSE63678](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63678)、[GSE106191](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106191)、[GSE115810](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115810)。表取[同轮主包 `audit-results.json`](../endometrial-sources/audit-results.json) 的 `fixed_marker_scores` 对照；量纲是每套归档已发布矩阵的分析尺度。图1D的每个顶端彩色条对一列；固定原图坐标 x∈[750,1559)、y=1152,1154,…1174，12条水平扫描逐条按 RGB 阈值对连续同色分段计数，结果完全相同。图例青=Normal、粉=Tumor，编码依原图。图1D以结果正文标号和实际面板字母定位。

```bash
# Python 3 + Pillow
python3 verify-figure.py --download | cmp - figure-results.json
python3 verify-cel.py --download | cmp - cel-results.json
```

## 先前公开记录与范围

2026‑12‑19 按 DOI 与图号检索了原刊更正及 PubPeer、Blacklight 的公开索引；本次查询未见同一图列计数的既有描述。索引范围以公开可检索记录为限。

图例互换与分类编码互换都是可与观察结果相容的具体解释；出版图和公开归档不区分负责生成该错配的代码环节。矩阵方向是分队列原值复算，不代替论文跨队列批校正和作者训练代码；两类结果分开。CEL 的提交、文件名及文件头日期也分开解释，五个检查单元为抽核。PLOS 原文临床和细胞实验各有独立来源，此处仅核对公开表达输入及图1D。
