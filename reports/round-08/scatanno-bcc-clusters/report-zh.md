# scATAnno 基底细胞癌图 3：原簇投票与准确率分母

## 核对结果

1. **两阶段的簇标注均使用原研究分组。** 作者公开的 BCC notebook 在两阶段均传入 `cluster_col="Clusters"`，将每簇的多数预测赋给该簇全部细胞。正式论文的方法节描述了既有分组投票与 Leiden 分组两种模式；这两个留出样本的教程运行对应既有分组模式。
2. **图 3G–H 的 806 个免疫细胞对应 14 个原簇。** GEO 原独立存档显示两样本合计 1,737 个细胞、19 簇。穷举 11,628 种 14 簇组合，唯一同时给出教程的 618 和 188 个细胞的是 Cluster1–14。14 个簇的细胞数多重集与出版图 3G 的 14 类人数完全一致。
3. **图 3H 的 Accuracy 92.9% 为 14 类等权平均。** 其中 13 类的召回率为 100%，Th1 的 23 个细胞均归为 unknown，得到 13/14＝92.857%。若逐细胞等权，则为 783/806＝97.146%，在该表也恰等于加权 F1（图 3H 的 97.1%）。

4. 公开参考库含一位测试供者的另一访视：治疗前访视有 188 个图 3G–H 测试细胞；同一供者的治疗后访视有 38 个参考细胞。两个测试访视本身在参考库各为 0。[参考库来源复核](reference-atlas-addendum-zh.md)

## 原始出处与证据链

- Jiang 等，*Genomics, Proteomics & Bioinformatics*（[主办方](https://gpb.big.ac.cn/about)），[DOI 10.1093/gpbjnl/qzaf108](https://doi.org/10.1093/gpbjnl/qzaf108)，[刊文存档](https://pmc.ncbi.nlm.nih.gov/articles/PMC13568823/)的 BCC 病例章节及[正式图 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13568823.1/qzaf108f3.webp)。G 为各原细胞类型的命中/unknown 数，H 将两个汇总分别标作 Accuracy 和 Weighted F1 score。论文方法节区分两种模式，结果节对两个样本报告 BCC 参考图库评价。
- [作者 BCC 官方教程](https://scatanno-main.readthedocs.io/en/latest/tutorials/demo_BCC_multiple_samples.html)及[固定版本 notebook](https://github.com/Yijia-Jiang/scATAnno-main/blob/a45de92bc98ff2e7fb6ab9146c12c895ae399ed4/doc/tutorials/demo_BCC_multiple_samples.ipynb)：
  - In[17]、[36] 从 `BCC_study_metadata.csv` 按索引引入原研究元数据，含 `Clusters`、`true_label` 和原 UMAP 坐标。
  - In[20]、[39] 给[分组投票函数](https://github.com/Yijia-Jiang/scATAnno-main/blob/a45de92bc98ff2e7fb6ab9146c12c895ae399ed4/scATAnno/scATAnno_assignment.py#L455-L503)传入 `Clusters`；实现按既有簇对模型列 `2.corrected_celltype` 取众数，向同簇细胞赋值。
  - In[22]、[27] 用第一阶段 `cluster_annotation` 的 Immune Cells 选定第二阶段样本，分别保留治疗后样本的 618/666 个和治疗前样本的 188/1,071 个。In[43]–[47] 对比 `true_label` 与 `cluster_annotation`，分别计算类别内准确率、对 14 个真实类等权平均，并提取支持度加权 F1。
- Satpathy 等，[原研究](https://doi.org/10.1038/s41587-019-0206-z)及 [GSE129785](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129785) 的[公开聚类表](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE129nnn/GSE129785/suppl/GSE129785_scATAC-TME-All.cell_barcodes.txt.gz)。按两个测试样本的 `Group` 和 `Clusters` 汇总。第一阶段将整个簇赋为同一类，因此以整簇为枚举单位。阳性核对为两样本全量 666 和 1,071 与教程一致；对照将细胞总数固定为 806、按样本移一格为 (619,187)，获得零个组合。仅以合计 806 计则有 15 个候选。

## 复算及建议

执行 `python3 verify.py > regenerated.json`。脚本检查四份公开来源的 SHA-256，静态读取作者 notebook、源码和 GEO 聚类表，复算枚举及评分，结果见 [results.json](results.json)。图 3G 的数字为对出版图的人工转录，脚本核对转录值与教程计数；仅记录簇级总数。

图注标明“以原研究分组为输入的簇标注”，可同时报告类平衡准确率 92.9% 与逐细胞准确率 97.1%，并在相同测试样本、相同亚型筛选规则下把模型逐细胞预测、以新 Leiden 簇投票、以既有簇投票分别作图。三种输出可展示外部分组带来的实际变化。

独立的淋巴瘤基准中，两名对照方法的[图 2B 柱高与正文数值](figure2-addendum-zh.md)另有差异，排名首位相同。

## 核对边界

该结果复算的是给定原分组的标签迁移。投票读取模型预测与原簇编号，评分另行读取原类型；本复算没有依据认定投票直接读取原类型。本报告未从片段数据重跑全流程，完整参考库的供者层级另见上述补证；去掉原分组后的表现仍待评估或研究者意图。23 个细胞对应的两个同规模原簇，须用原研究图 4B 消除数量歧义，见[分群与留出补证](cluster-mapping-addendum-zh.md)。公开纠错和历史检索范围见 [prior-checks.json](prior-checks.json)；其可见范围之外的记录未纳入。
