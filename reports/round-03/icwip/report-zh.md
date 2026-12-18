# ICWIP 肺癌辅助治疗试验：三年用药完成率、年龄分层及获益方向

## 核实的问题

1. **同组 66 人中，论文讨论称 58 人完成三年用药；结果报告的治疗时长中位数为 32.9 个月，下四分位数为 20.6 个月。** 若 58 人实际用药满 36 个月，按时长排序的第 9 至 66 人都应达到 36 个月，下四分位数和中位数也都应至少为 36 个月。即使按 12 个 12 周周期（约 33.1 个月）理解，20.6 个月仍早于名义疗程。图 1 的埃克替尼符合方案集恰为 58 人；论文定义允许因发生终点而停药者进入该集。[结果，第 2 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13522608.1/PMC13522608.1.pdf#page=2)｜[讨论，第 10 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13522608.1/PMC13522608.1.pdf#page=10)｜[图 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13522608.1/41392_2026_2994_Fig1_HTML.webp)｜[仓内字段与方案出处](evidence.json)
2. **同一全分析集的两个面板，按相同年龄标签列出了两套人数。** 埃克替尼组中，图 3a（无病生存期，DFS）标示 34 人 <65 岁、32 人 ≥65 岁；图 3b（总生存期，OS）分别为 31、35 人，两个面板的组内合计都是 66。依照图 3a 字面，同组第 33、34 位年龄均 <65 岁，表 1 却列中位年龄 66 岁。[原刊图 3，第 6 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13522608.1/PMC13522608.1.pdf#page=6)｜[表 1，第 4 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13522608.1/PMC13522608.1.pdf#page=4)｜[逐格抄录](evidence.json)
3. **正文与图 3a 对四个亚组的获益方向给出相反标签。** 正文第 2 页将这些组的 DFS 获益归于安慰剂。图中横轴把 HR <1 标为埃克替尼获益；ECOG 体能评分为 0、从未吸烟、女性和 T3 期四组的 HR 分别为 0.59、0.49、0.45、0.26，对应 95% 置信区间上限依次为 0.95、0.79、0.77、0.95。[原刊结果](https://pmc-oa-opendata.s3.amazonaws.com/PMC13522608.1/PMC13522608.1.pdf#page=2)｜[原刊图 3a](https://pmc-oa-opendata.s3.amazonaws.com/PMC13522608.1/41392_2026_2994_Fig3_HTML.webp)

## 研究与数字的出处

Liu 等，2026，*Signal Transduction and Targeted Therapy*，[DOI 10.1038/s41392-026-02994-w](https://doi.org/10.1038/s41392-026-02994-w)。期刊[官网](https://www.nature.com/sigtrans/journal-information)列国内统一连续出版物号 CN 51-1758/R 和四川大学华西医院关联。ICWIP 是双盲、安慰剂对照的 III 期试验；[登记 NCT02125240](https://clinicaltrials.gov/study/NCT02125240)。141 人经随机分组，135 人进入全分析集及安全集（药物组 66、对照组 69）。[结果与流程图](https://pmc.ncbi.nlm.nih.gov/articles/PMC13522608/#Fig1)

### 从治疗时长到完成率

[研究方案附件](https://pmc-oa-opendata.s3.amazonaws.com/PMC13522608.1/41392_2026_2994_MOESM2_ESM.docx)收入原方案和修订方案。正文记载，2017 年 7 月 4 日由 v1.3 改为 v2.0，将计划治疗从两年延至三年。v2.0 §5.1、§9.1 规定连续治疗 36 个月，复发、死亡或特定毒性可提前停药；§7.2 将治疗期记为 12 个 12 周访视周期并规定访视窗。2020 年公开的[方案论文](https://doi.org/10.2147/CMAR.S240275)也将用药和随后随访分开。[统计分析计划](https://pmc-oa-opendata.s3.amazonaws.com/PMC13522608.1/41392_2026_2994_MOESM4_ESM.docx)按安全集分治疗组统计暴露时长，以含首尾两天的给药起止跨度除以 30.4375 换算月数。给药时长并非随访时长。

对于 66 个从小到大排序的时长，中位数取第 33、34 位平均。若中位数为 32.9 个月，则按实际满 36 个月计，**至多 33 人**达到该门槛。作为独立复核，若 58 人完成某个时长门槛，至多 8 人低于该门槛，第 17 位已在达标组中；常用下四分位数的取法（第 17 位，或第 17、18 位间插值）都得出同一界限。即使以 144 周换算 33.117 个月，并将一周访视浮动计入，主文下四分位数 20.6 与该门槛仍相距一年左右。上四分位数 33.1 则接近名义访视周期总长。

讨论用本研究的 58/66 与另一项 ADAURA 试验的 224/339 比较耐受性。58/66 确实四舍五入为 87.9%；需区分的是**分子的含义**。符合方案集用于估计疗效，允许依方案因终点提前停药；完成随访、进入符合方案集、完成计划访视和实际足月用药是不同计数。可通过按组并按方案版本列出达到治疗期末的人数、实际用药满 36 个月的人数及提前停药原因来核对。

### 年龄分母与亚组方向

下表按图例的“事件数／患者数”抄录。使用分母比较患者年龄，使用分子比较对应事件。图 3a、3b 均标注 FAS。

| 治疗组 | 图 3a DFS：<65 岁 | 图 3a DFS：≥65 岁 | 图 3b OS：<65 岁 | 图 3b OS：≥65 岁 |
|---|---:|---:|---:|---:|
| 埃克替尼 | 24/34 | 22/32 | 6/31 | 10/35 |
| 安慰剂 | 26/34 | 22/34 | 6/32 | 10/36 |

安慰剂两幅图的年龄分母各合计 68，表 1 和两幅图总行均列 69 人。药物组的年龄分母各合计 66，但人数在两个年龄档间相差 3。就第 3 项，[申办方发表当日的中文结果介绍](https://bettapharma.com/News/show/id/2872)把这些亚组的方向写为埃克替尼，与图相同。亚组风险比位于 1 的某侧与治疗效应是否因亚组而异，属于不同统计问题。

## 复核与检索

本目录的 [evidence.json](evidence.json) 逐项保存表图数字、位置、原版下载地址、字节数及 SHA-256。[verify.py](verify.py) 仅用 Python 3 标准库。运行 `python verify.py` 离线复算人数、顺位和上下界；`python verify.py --sources` 同时核验六份原始载体的哈希，提取 XML 和方案附件的依据。也可预先按原名下载后运行 `python verify.py --directory 文件夹`。图 1 最后两框以及图 3 两个面板的 Age 行由人工对图，脚本验证图版身份和转录数值的算术。

截至 2026-12-18 UTC，本次以 DOI、编号和 ICWIP 串核过 [Handmer](https://science.caseyhandmer.com/alzheimers/)、[Blacklight 清单](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)、[Metascience Observatory 索引](https://metascienceobservatory.org/scaling-forensic-metascience/findings)、[Evidence Guide](https://evidence.guide/paper-checks?scheme=doi&value=10.1038%2Fs41392-026-02994-w)、[Crossref 更正关联](https://api.crossref.org/works?filter=updates:10.1038%2Fs41392-026-02994-w&rows=5)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/42660909/)及公开网页检索。检索词、正对照、数据库结果和 PubPeer 访问状态均在[同一清单](evidence.json)中。

## 证据边界

秩界以论文各处指向同一批 66 人、时长按统计计划定义为前提；若“完成”是另一种操作定义，需注明定义和分母。公开汇总无法还原个体用药日期、年龄计算时点或真实完成数。图表方向差异可由单词误植解释；具体发现不能判定作者动机，也不推翻总体 DFS 的比较。PubPeer 直接访问受限，检索结果只及所列公开范围。
