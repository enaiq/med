# 颅咽管瘤：同一批原始芯片如何进入多篇验证

1. **Yuan 等将 39 个阵列出现次数写为 39 位 ACP 患者；归档中这两组仅能提供至多 24 张不同 ACP 原始芯片。** 图 8E/F 确有训练 15、验证 24 列，图 8G/H 所列 WDR89 AUC 为 0.971／0.929。训练的 15 张原始 CEL 在验证 24 张中再次出现，占后者的 **62.5%**。[原刊 Fig 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC8710480.1/PMC8710480.1.pdf#page=7)。
2. **Feng 等以两档合并的 33 个正常阵列观测做差异分析；其中至少 6 个为同一原始正常芯片的重复出现。** 该文给出 16＋17，对应两档合计至多 **27** 张不同正常 CEL。[原刊方法第 2 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC11598535.1/PMC11598535.1.pdf#page=2)、[结果第 4 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC11598535.1/PMC11598535.1.pdf#page=4)。
3. **Lin 等将 GSE94349 作为 GSE68015 筛选的外部验证，两个标志物 AUC 都为 1；按其两档正常阵列数至少共有 6 张源芯片。** 方法还规定先取两个档的差异基因交集，再筛选标志物。[原刊第 3–4 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC9006448.1/PMC9006448.1.pdf#page=3)；[图 6F/G](https://pmc-oa-opendata.s3.amazonaws.com/PMC9006448.1/PMC9006448.1.pdf#page=9)。

## 传播与独立性

| 原刊 | 明示分析对象 | 公开底本可核的重复 |
|---|---|---|
| Yuan 2021，*Frontiers in Neurology* [10.3389/fneur.2021.704130](https://doi.org/10.3389/fneur.2021.704130) | GSE68015 15 ACP 为训练，GSE94349 24 ACP 为验证；另将两档合并做 39 ACP 的分型比较 | 原刊图 8 和 Methods 的 15/24 与公开归档一致。两档共有 15 张原始 ACP 芯片；故合并的 39 个出现次数按原始测量至多为 24 |
| Lin 2022，*Frontiers in Genetics* [10.3389/fgene.2022.830793](https://doi.org/10.3389/fgene.2022.830793) | 前档 15 ACP＋16 正常，后档 9 ACP＋17 正常；双档差异基因交集先筛，后档用于 ROC | 后档所述 17 正常来自 27 候选时，任取 17 均至少 6 张与前档正常原件相同。原刊图 2A/B 色条分别回读为 16 正常／15 ACP、17 正常／9 ACP；双档都曾参与上游特征筛选 |
| Wu 2023，*Translational Pediatrics* [10.21037/tp-23-152](https://doi.org/10.21037/tp-23-152) | 后档训练而前档验证，方向与前两篇相反；图 2A/6A 有 24 ACP＋27 正常 | [主报告](report-zh.md)逐 CEL 比对、交叉阴性和图版分母 |
| Feng 2024，*Frontiers in Endocrinology* [10.3389/fendo.2024.1362278](https://doi.org/10.3389/fendo.2024.1362278) | 两档合并，在 24 ACP 和 33 个正常观测上算差异表达；另有临床样品部分 | 正常组计数上界为 27 张不同原始芯片；9 个 ACP 子集名单未用于推算确切 ACP 重叠 |
| Han 2024，*PLOS ONE* [10.1371/journal.pone.0304404](https://doi.org/10.1371/journal.pone.0304404) | 明列 24 ACP／27 正常与 15 ACP／16 正常；GSE94349 进入组织有关的特征筛选，GSE68015 图 5 用于验证 | 两个按论文所列的档案子集共有 31 张原始芯片；论文选择和剔除步骤没有公开逐阵列清单，本补件将其作为谱系对照，未赋予拟合样本的确切交集 |

Yuan 第 7 页把两档合并的阵列描述为 39 位患者的测量，[An 等 2025 年 *Neuro-Oncology* 综述](https://pmc-oa-opendata.s3.amazonaws.com/PMC12187517.1/PMC12187517.1.pdf#page=8)继续以 39 位儿科患者转述。另一个可以独立核验的传播链是 **GSE60815 / GSE68015** 的字序：Yuan 正文多处写 GSE60815，而图 8 和方法资料段写 GSE68015。《中华医学杂志英文版》Wang 原刊第 860 页及 An 的综述转述采用 GSE60815 字样。真实 [GSE60815](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60815) 题名为副溶血弧菌表达，不是该人脑芯片；[GSE68015](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68015) 的物种和芯片资料与 Yuan 图 8 相符。该编号差异用于追踪引文及原件归属。

## 复核

先运行主包 [verify.py](verify.py) 核对两档完整原始阵列。补件 [addendum-verify.py](addendum-verify.py) 逐一验刊文底本 SHA-256，从 Yuan 原刊第 7 页抽取 1908×1241 的原始图 8 JPEG，以 y=407–699 的列梯度，在两个热图 x=10–739、x=849–1777 内分别识别 16、25 条格边，得 15、24 列；同时核出各原刊关键句所在 PDF 页码和集合上界。可执行：

    python addendum-verify.py --cache /目录/cranio-cache --main-results results.json --out addendum-results-local.json

输入、散列与页码见 [补件来源](addendum-sources.json) 和 [补件结果](addendum-results.json)。[更新排重记录](addendum-prior-checks.json)保留了主包原查询；其中 Wu 的 PubMed 锚点由 37303777 更正为 37305719，Yuan 由 34992498 更正为 34966342。主包已按正式 DOI 作的 PubPeer、Retraction Watch、Blacklight 与 Crossref 查询口径不受这两个 PMID 修订影响。

## 边界

原始测量的重复约束出版口径的独立性，不代替供者级去重或对独立外部样本重新估计性能。对 Lin、Feng 的最低交集以其所列正常子集来自对应指定归档为前提。不同档案的背景校正和归一化可能使同一 CEL 派生的数值不同，这不会新增独立测量。跨文献传播的计数和登录号文字不支持对动机的判断；本补件亦不评价各标志物的临床用途。
