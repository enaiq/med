# scCirclehunter：泛癌样本清单、GBM 参考训练与细胞分组复核

## 首要发现

1. **表 S3 的结构清单跨出标题所列的 148 份肿瘤样本。** 与表 S2 按来源编号连接，S3 覆盖全部 54 份判阳样本，另含 **2 份视网膜母细胞瘤、1 份髓母细胞瘤，合计 4 个独立结构记录**。表 S3 共 57 个来源、273 个结构；按表 S2 范围计为 54 个来源、269 个结构。[表 S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12686523.1/41421_2025_842_MOESM3_ESM.xlsx) · [表 S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12686523.1/41421_2025_842_MOESM4_ESM.xlsx)
2. **CIBERSORTx 的 T 细胞候选池为 96 个，发表方法写每类随机抽取 200 个。** 若填满七类 1,400 个训练槽位，按公布的候选数，独特细胞至多 1,296 个，T 细胞重复占位至少 104 个。这一步用于估计 47 份 TCGA-GBM 转录组的细胞组成，见图 S6h–j。[论文第 14 页](https://www.nature.com/articles/s41421-025-00842-9.pdf#page=14)
3. **细胞分类评分有两种公开口径。** 发表式写全比对读数作分母、以 2 为底取对数。冻结的作者 R 实现先筛选常染色体再求分母，并计算自然对数 ln(1+CPM)。两种口径在合成计数上可使细胞排序反转。[发表公式](https://www.nature.com/articles/s41421-025-00842-9.pdf#page=14) · [作者实现第 139–172 行](https://github.com/suda-huanglab/scCirclehunter/blob/55d347ae120ef397edb51bb7cb8b055b2e47793a/scripts/ecDNA_assign.R#L139-L172)
4. **公开演示的 ecMDM4 读段参照检验随细胞纳入范围变化。** 477 个恶性细胞中，GMM 判阳 447 个，含异常配对读段的 5 个全在判阳组，双侧 Fisher 精确检验为 **P=1.000**；演示改用含正常细胞的 GMM 输入后为 969 个细胞、**P=0.0186783**。原刊图 S6e/f 的另两项细胞状态检验则可由图中汇总计数精确复现。[作者渲染演示](https://github.com/suda-huanglab/scCirclehunter/blob/55d347ae120ef397edb51bb7cb8b055b2e47793a/demo/scCirclehunter_downstream_demo.html) · [补图 S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC12686523.1/41421_2025_842_MOESM1_ESM.pdf#page=7)

## 表与数据谱系

核查对象为 Jiang 等发表于 *Cell Discovery* 的方法论文，DOI [10.1038/s41421-025-00842-9](https://doi.org/10.1038/s41421-025-00842-9)。主文以表 S2、S3 一起支撑 10 类肿瘤的 148 份 scATAC/snATAC 样本。以两表第 2 行的 `GSM/EGA/SRA` 作精确连接，从 `ecDNA` 分组计结构，以表行计片段。S2 的 94 个判阴来源在 S3 的交集为 0。S3 额外条目落在工作簿第 492–494、1782 行；GEO 归档确认为肿瘤组织：[GSE166174](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166174)／[GSE166175](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166175) 及 [GSE240984](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240984)／[GSE240985](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240985)。本报告提供系列号与表行定位，逐样本连接键仅供复算过程使用。

[补图 S3a](https://pmc-oa-opendata.s3.amazonaws.com/PMC12686523.1/41421_2025_842_MOESM1_ESM.pdf#page=3) 的 10 类阳性、阴性合计 20 个计数全与 S2 一致，GBM 为 15/20 份样本，图注注明 13 名患者。S3 的 273 个结构均符合公布的宽度、平均深度和高覆盖比例阈值；片段宽度求和与全部结构总宽度一致。按排序后的染色体、起止、方向扫描，8 种单片段坐标签名各自重复；加入连结读段、平均深度和高覆盖比例后，重复签名为 0。

## 评分、参考训练与对照

**训练名额。** [CIBERSORTx estimation](https://pmc.ncbi.nlm.nih.gov/articles/PMC12686523/) 列出参考资料 [GSE131928](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131928) 的 OPC 1,753、NPC 893、AC 3,431、MES 556、巨噬细胞 978、少突胶质细胞 223、T 细胞 96，总计 7,930。对七个 200 槽位分组应用各组候选数上限，结果为 6 × 200 + 96 = 1,296 个独特输入。

**评分排序。** 取合成的（全比对计数、常染色体计数、目标区计数）A=(1,000,800,4)、B=(1,100,1,100,5)。发表分母下 A、B 的 CPM 为 4,000、4,545.45；公开 R 分母下为 5,000、4,545.45。相应的单调取对数保留各自次序，因此排序反转，差异来自分母口径。脚本核验冻结代码并计算两个公开公式。

**作者演示。** 表中行按模型阳性／阴性排列，列按异常配对读段阳性／阴性排列。双侧 Fisher 按固定边际计算，并逐项对回演示保留两位小数的输出。

| 同一 GBM 病例的演示段 | 分类流程 | 2×2 计数 | 精确 P |
| --- | --- | --- | ---: |
| ecEGFR，恶性细胞 | GMM | (166,194); (1,116) | 1.22758×10⁻²⁴ |
| ecPDGFRA，恶性细胞 | GMM | (6,113); (0,358) | 0.000218915 |
| ecMDM4，恶性细胞 | GMM | (5,442); (0,30) | 1.000 |
| ecMDM4，恶性细胞 | K-means | (5,330); (0,142) | 0.328256 |
| ecMDM4，加入正常细胞的演示段 | GMM | (10,627); (0,332) | 0.0186783 |
| 同上演示段 | K-means | (5,484); (0,272) | 0.166414 |

八张表的行列计数与显示精度对照见 [results.json](results.json)。公开 [K-means 代码第 366–394 行](https://github.com/suda-huanglab/scCirclehunter/blob/55d347ae120ef397edb51bb7cb8b055b2e47793a/scripts/ecDNA_assign.R#L366-L394) 根据异常配对读段比例决定哪簇为阳性，再用同一列联表检验。交换两簇标签，双侧 Fisher P 值保持原值。这个检验度量读段与分组的关联。

**图 S6e/f 阳性对照。** OPC、NPC、AC、MES 的分母依次为 93、261、60、63。把图示整数百分比转回可能的计数，以图 S6a 交集给出的总阳性数 360（ecEGFR）、116（ecPDGFRA）约束，唯一得到各状态阳性数 (50,215,55,40) 和 (32,60,3,21)。Pearson χ² 的 P 为 1.6812617×10⁻⁹、1.4405054×10⁻⁴，对应刊图 1.68×10⁻⁹、1.44×10⁻⁴。图 S6a 同时显示 23 个 ecEGFR/ecPDGFRA 双阳性标签；按细胞标签边际独立计算，期望值为 87.55。

**评估单位。** [图 2c 的公布方法](https://www.nature.com/articles/s41421-025-00842-9.pdf#page=14) 从 1,297 个 SW480 与 1,076 个 DLD1 细胞配出 90 个各 1,000 细胞的混合样本，以两个细胞系的身份为标签。90,000 个占位中至少 87,627 个为重复使用；如果每个混合样本内部抽取互异细胞，两次 90% 阳性混合至少共享 503 个 SW480，两次 10% 阳性混合至少共享 724 个 DLD1。肾透明细胞癌图 S11c 的供者级 3/6 对 2/13，两侧 Fisher 为 0.262126；图 S11d 的 χ² 则以汇集的肿瘤细胞为单位，二者分别对比供者发生比例和汇总细胞比例。[补图 S11](https://pmc-oa-opendata.s3.amazonaws.com/PMC12686523.1/41421_2025_842_MOESM1_ESM.pdf#page=14)

## 复算

固定 [PMC 开放版本与作者提交](sources.json)，使用 Python 3.10+ 与 `openpyxl`：

```sh
python verify.py | cmp - results.json
# 使用事先保存、散列相符的源文件
python verify.py --source-dir /path/to/frozen-sources | cmp - results.json
```

图 S3a、S6a/e/f、S11c 的数字为人工抄录，页码与工作簿、原稿、作者演示的散列见 [sources.json](sources.json)。[检索范围](prior-checks.json) 记录期刊更正、PubPeer、Blacklight、Metascience Observatory 与具体问题同现的查询。

## 补件

[MERCI 置换分辨率和并列排序](merci-addendum-zh.md)区分默认实现、发表方法和条件性合成复算。

## 证据边界

额外条目可以属于扩展分析，须补清其纳入清单及阴性分母；据此不能把分母改写为 151，或把表 S2 的 54 项阳性与补图 S3a 判错。T 细胞实际采用放回抽样、至多 200 的上限、额外参考来源或方法行文字简写，仍待签名矩阵的取样口径澄清；本报告未推定随机种子、训练重复或 47 例的估计误差。评分差异证明冻结辅助程序与发表公式的定义差异，不能确认历史运行口径或真实细胞所受影响。演示分组总数只绑定于对应公开列联表。异常配对读段来自同一读段证据，读段阴性的细胞不等同于独立金标准阴性；单病例状态检验和细胞系重抽样也不等同于跨患者验证。GEO 登记可更新，固定散列用于区分版本。本报告认定可复算的数据范围与实现差异，不推断蓄意行为。
