# 头颈鳞癌 SFXN3 应答分析：组织取样时点与合并分母审计

## 核实的问题

1. **原刊图2C的333例与来源的治疗前、治疗后检测列采用不同统计单位。** 原刊将 TCGA-HNSCC、GSE40020、GSE210287 合并，报告233例应答、100例无应答，P=.008。GSE210287的公开表达文件对应 **12列治疗前活检、10列治疗后手术标本**；源试验入组21人，故完整22列分别入图时，至少1列超出一人一列。图2C的可审计分母需要各队列的纳入访次和患者汇总。见[原刊 §1.3.2、§2.2和图2C](https://xuebao.shsmu.edu.cn/CN/article/downloadArticleFile.do?attachType=PDF&id=13846#page=5)、[GSE210287归档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210287)及[源试验RNA测序方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC9701140/#Sec27)。
2. **GSE210287的SFXN3应答组差按取样时点反向。** 公开表达原值的组均值差（无应答减应答）是治疗前 **+0.1890**（5比7列，双侧 Welch P=.5788）、手术期 **−0.0491**（4比6列，P=.8856）。图2C给的是三个来源经批次调整的合并比较；下表分别保留这两种检测时点的源值和区间。见[官方表达工作簿](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210287/suppl/GSE210287_CPM_normalized_counts_18_0606.xlsx)及[复算输出](audit-results.json)。

## 研究位置和两套 GEO 原始定义

安俊伊等，《SFXN3在头颈部鳞状细胞癌中的表达及其对细胞增殖的影响》，《上海交通大学学报（医学版）》2024，44(4)：427–434，[DOI 10.3969/j.issn.1674-8115.2024.04.002](https://xuebao.shsmu.edu.cn/CN/10.3969/j.issn.1674-8115.2024.04.002)。[HTML §1.3.2](https://xuebao.shsmu.edu.cn/article/2024/1674-8115/1674-8115-2024-44-4-427.shtml)说明合并三个数据来源，以 sva/ComBat 调整批次，然后按治疗应答两组比较；§2.2和印刷第431页图2C给一组合计。

| 来源及定位 | 取样、标签 | R | NR |
|---|---|---:|---:|
| [GSE40020原矩阵](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40020/matrix/GSE40020_series_matrix.txt.gz) | HPV阳性 HNSCC/化放疗；Complete Response 与 Post-treatment Failure | 12 | 7 |
| [GSE210287原矩阵](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210287/matrix/GSE210287_series_matrix.txt.gz) | HPV无关 HNSCC 新辅助试验；治疗前活检，源注 Pre | 7 | 5 |
| 同上 | 同一试验，治疗后手术标本，源注 Post | 6 | 4 |

[GSE40020源研究](https://pubmed.ncbi.nlm.nih.gov/25481760/)入19人；[GSE210287源研究](https://doi.org/10.1038/s43018-022-00450-6)对应[NCT03635164](https://clinicaltrials.gov/study/NCT03635164)，试验入21人，RNA测定来自初次活检和手术。原试验以病理应答为相关性分析终点，讨论活检与术时差异；GSE40020用化放疗后的治疗表现分组。来源的两份已发表更正分别[补充利益披露](https://pmc.ncbi.nlm.nih.gov/articles/PMC9886545/)和[补入试验方案](https://pmc.ncbi.nlm.nih.gov/articles/PMC10824658/)。

233/100作为表面合计时，若GSE40020全19人、GSE210287全22列纳入，则其余 TCGA 部分应有208 R、84 NR；若前者不变、后者限治疗前12列，则为214 R、88 NR。这是两种给定纳入条件下的代数残差，供期刊对照入模表。批次模型和标本抽取规则是两种不同的处理步骤。

## 公开 SFXN3 表达的时点敏感性

用 GEO 标题里的归档测序列键将工作簿 CPM 页的 SFXN3 行与样本的 timepoint 和 response 对齐，22/22，表头与显式元数据标签互相核验。以下为工作簿公开原值，不转换为原始读数。

| 场景 | R/NR列数 | R均值 | NR均值 | NR−R（Welch 95%区间） | Welch P | 精确秩检验P |
|---|---:|---:|---:|---|---:|---:|
| 治疗前 | 7/5 | 6.0511 | 6.2401 | +0.1890 [−0.5551, 0.9331] | .5788 | .4318 |
| 治疗后手术 | 6/4 | 6.1975 | 6.1484 | −0.0491 [−0.9223, 0.8240] | .8856 | .7619 |
| 所有检测列临时平铺 | 13/9 | 6.1187 | 6.1993 | +0.0807 [−0.3846, 0.5459] | .7175 | .6948 |

最后一行是用来展示“把所有检测列平铺”效果的对照；真实病例推断应考虑纵向配对。基线及术时的小样本区间均跨零，点估计的正负变化有明确的时点口径。

## 复查入口

    python3 verify-audit.py | cmp - audit-results.json
    sha256sum -c SHA256SUMS

Python 3.10+、openpyxl、SciPy；可用 --source-dir 指向三份原件的现有目录。证据JSON固定源摘要，脚本只输出聚合统计。原刊DOI、GEO号和 SFXN3 与“更正、撤稿、PubPeer、Blacklight”配对，在公开检索、[PubPeer](https://pubpeer.com/)、[Blacklight](https://blacklight.science/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)及仓库索引检查；2026-12-19检索范围内未见已报告同篇图2C这组访次/表达复算。源试验的前后取样是已披露事实，归属源作者。

## 适用范围

刊文公开图2C没有发布纳入逐例表、访次筛选、从单患者多次检测到计数的处理、TCGA响应分类及最终 ComBat 后输入，因而无法由GEO全22列断定图2C实际重复了个体。本文的双侧比较是单源、未批次校正的灵敏度检验，不是对合并 P=.008 的复现，也不声称两个时点的真实效应相反。原研究体外和组织实验为不同分析，留在本次核查之外。本文处理报告单位和可复算公开表达，不能支持对意图的推断。
