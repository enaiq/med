# Degeneration Directory：帕金森病与黄斑变性频次榜混入参考样本对比

1. **帕金森病两榜首来自同一组五位临床对照。** 作者公开人单细胞频次图的 HSPA1A 上调 **30 条**、SLC6A1-AS1 下调 **26 条**，分别等于公开目录 DD10010（皮层）与 DD10011（黑质）的 **12+18**、**13+13** 条尸后时距对比。两条目来自同一批供者的配对组织。同一目录的 DD10033 另列真实帕金森病病例与对照，两个基因分别有 **17、10** 条同方向比较。
2. **黄斑变性两榜首来自两位供者的参考眼年龄对比。** EIF5A 上调 **16 条**、TPI1 下调 **15 条**分别等于 DD10005（黄斑）与 DD10009（周边视网膜）的 **8+8**、**7+8** 条年龄对比。真实 AMD 病例对照目录另有 **1** 条 TPI1 下调。
3. **论文举例的 SPP1、CD74，两项都各有九条上调频次来自这四个对照条目。** 公开人单细胞上调图中 SPP1 排第 **3**、总计 **79**，其中帕金森病 **5**、黄斑变性 **4**；CD74 排第 **30**、总计 **54**，其中两病分别是 **6**、**3**。公开基因明细按病种逐一汇总，两个基因分别与图中 **16/16** 个病种标签逐项相等。
4. **公开签名文件有 670 个表头字段和 666 个数据字段。** **3,564/3,564** 个数据行宽度都是 666。四个含逗号的细胞类型表头被拆为八个字段；从左逐位置配对时，**556/666** 个数据列位置的表头与合并局部断裂后的结果相异。修复表头映射后，前述帕金森病参考组织占 **21** 列、黄斑变性参考眼占 **39** 列。

## 对象和证据链

Yan 等，《Degeneration Directory: a multi-omics web resource for degenerative diseases》，《Protein & Cell》15(5):385–392，DOI [10.1093/procel/pwad066](https://doi.org/10.1093/procel/pwad066)。原刊 [PMC 正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11074994/) 的 “Single-cell transcriptome” 将数据归为疾病相关基因表达差异；“DD gene frequency analysis” 把跨病种高频数解释为共同变化，并用 SPP1 与 CD74 举例；“DD gene enrichment analysis” 说明它以收集的疾病基因签名做富集。本核查冻结 2026-12-19 的[作者公开目录](http://data.iscr.ac.cn/degeneration/browse)、[频次图](http://data.iscr.ac.cn/degeneration/frequency)和[下载区](http://data.iscr.ac.cn/degeneration/download)，并逐条与原始研究匹配。

| 疾病栏和目录 ID | 原始样本与目录实际比较 | 病例对照参照 |
|---|---|---|
| 帕金森病：[DD10010](http://data.iscr.ac.cn/degeneration/single?id=DD10010)、[DD10011](http://data.iscr.ac.cn/degeneration/single?id=DD10011) | Agarwal 等 [原刊方法、补表 1](https://www.nature.com/articles/s41467-020-17876-0)、[GSE140231 Overall design](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140231)：同一组 5 位临床神经系统疾病筛查为对照的供者，皮层和黑质合计 12 个组织样本，含两个黑质复样。原刊将外部疾病遗传关联与参考细胞图谱结合；目录明细的比较字段是尸后时距分组。 | [DD10033](http://data.iscr.ac.cn/degeneration/single?id=DD10033) 为临床病例与对照；[DD10034](http://data.iscr.ac.cn/degeneration/single?id=DD10034) 为路易体痴呆与对照。两者源自 [GSE178265](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178265)；帕金森病病例与对照设计亦见 [Kamath 等原刊](https://www.nature.com/articles/s41593-022-01061-1)。 |
| 黄斑变性（AMD）：[DD10005](http://data.iscr.ac.cn/degeneration/single?id=DD10005)、[DD10009](http://data.iscr.ac.cn/degeneration/single?id=DD10009) | Lyu 等 [原刊 Methods：Study subjects](https://www.nature.com/articles/s41598-021-95122-3) 与 [GSE155288](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155288)：同两位成年供者的眼睛在肉眼病理检查中呈参考状态，黄斑与周边两个区室分别入库。目录单细胞比较字段是年龄分组。 | 同篇真实 AMD 疾病分组属于另一块整体组织 RNA 数据：黄斑 13 份（对照、早期、进展分别 6、4、3），周边 15 份（8、4、3）。不同研究 [Orozco 等](https://doi.org/10.1016/j.xgen.2023.100302) 的公开目录 [DD10027](http://data.iscr.ac.cn/degeneration/single?id=DD10027)、[DD10028](http://data.iscr.ac.cn/degeneration/single?id=DD10028) 明列 AMD 与对照。 |

四个对照条目的公开比较下拉框覆盖全部类别：DD10010、DD10011 各列 **5 个尸后时距组的全部 10 个两两配对**；DD10005、DD10009 各列 **2 个年龄组的唯一配对**。四个真病例参照条目的下拉框各有唯一的病例对照选项。各组明细首页合计逐条核查 320/320。主证另针对两个全图基因收齐公开明细全部页（SPP1 97/97、CD74 68/68），针对四个疾病榜首逐基因核对完整返回条目，不把首页当成数据全集。

| 人单细胞上调图 | 原图记录数 / 正计数病种标签 | 仅移走已核实的四个对照条目后 |
|---|---:|---:|
| SPP1 | 79 / 13 | **70 / 11** |
| CD74 | 54 / 10 | **45 / 8** |

频次的计数单位是符合方向的明细记录。同一基因可因细胞类别或两组对比重复计数。病种标签逐一相等、对照明细贡献与原图两个病种的计数逐一相等。疾病榜首同理。帕金森病真病例条目的病种字段用 ASCII 撇号，图的病种栏用弯撇号，按真实病例条目的拼法查询公开频次图，目标返回 0 个基因；同一接口的弯撇号拼法返回排名。公开结果由此揭示疾病榜与病例条目之间的可见断层。

## 签名下载、表头与计数

[作者签名 gzip](http://data.iscr.ac.cn/dd-api/manage/down.file?fileName=Degeneration%20Signatures) 内含 `Degeneration_Signatures.csv`，压缩件 SHA-256 为 `e2b741c39b7cdc98b9568d4df3bf6d96e712eb8016276081c5b582ddf5b08ec6`。表头第 111–114、265–268 字段分别是 Barrett 食管与胃炎的同一细胞类型上/下调列被拆后的四对片段；相邻片段合并后得到 666 个唯一表头。表头后还原的第 **592** 列为 DD10011 黑质少突胶质细胞（ODC）下调，第 **325** 行是 MAPT；直接配对的原始第 592 个表头字段却标记 GABA 神经元下调。两种表头处理均在 [复算脚本](verify.py) 里保留，并用合成的带引号与未带引号细胞标签作对照。

| 下载签名的目录范围 | 列数 | 基因在列内出现总数 | 去重基因 |
|---|---:|---:|---:|
| 帕金森病标签的两个对照条目 | 21 | 9,511 | 4,403 |
| 帕金森病标签的其余两条目 DD10033、DD20005 | 35 | 8,821 | 2,801 |
| 黄斑变性标签的两个参考眼条目 | 39 | 3,607 | 1,467 |
| 黄斑变性标签的其余五条目 | 54 | 12,735 | 7,279 |

帕金森病标签下有 **3,088** 个基因仅由这两个对照条目带入；黄斑变性标签下对应 **743** 个。计数剔除填充空格，各组按基因符号精确去重。另一个独立的整体组织例子：[DD20007 在公开目录](http://data.iscr.ac.cn/degeneration/browse) 和签名第 301、302 列标为 *Hepatitis*，而 Schreiter 等的 [GSE183915 Overall design](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183915) 按年龄分 9 人与 8 人，[原刊方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC8709089/) 说明取的是组织病理筛作正常的肿瘤旁肝组织。两下载列合计 30 个基因符号。此条证据来自目录与下载签名。

## 复算与版本

- [sources.json](sources.json)：作者公开按钮/页面用到的确切 GET URL 与 SHA-256，及对照原文。公开入口为论文所列 HTTP 地址。
- [results.json](results.json)：逐条目分组模式、榜首复对、SPP1/CD74 的图与明细 16 组对应、普通表头与合并后的复算结果；只输出分组与汇总。
- `python verify.py | diff -u results.json -` 尝试下载公开响应并按冻结哈希复算；动态页面内容可能随更新变化，获取失败或哈希变化时会明确停下。已保存冻结原响应时，以 `python verify.py --source-dir PATH` 按 [sources.json](sources.json) 里的本地文件名读取。哈希校验固定这次比较的数据版本。
- [prior-checks.json](prior-checks.json)：已公开同类发现与期刊版本的检索范围。

## 解释边界

本核查定位指定快照的可见频次、表头和样本身份。完整富集/网络构建流程与历史线上版本需由发布者核对；从两种撇号的不同返回不能确定忽略病例条目的底层原因。年龄和尸后时距差异有研究价值，但不能当作病例相较对照的表达差异。Agarwal 等记载对照中有一人同时存在脑淀粉样血管病；原文临床分类仍为对照。本文将对照来源与真实病例区分，不发布单个供者属性组合。重算列出剔除四个已知条目后的基因频次，不据此推断剔除后的全榜名次、疾病效果、任一成果的独立验证或作者意图。原刊 MAPT 示例在实时目录 DD10001 的 AD vs Control 少突胶质单元可找到（log₂FC +0.1054、调整 P=0.0035）；该基因在同名下载两列的集合中缺席，两个公开输出可有版本或筛选差异。先前公开检索未发现相同核查，检索覆盖范围有限。
