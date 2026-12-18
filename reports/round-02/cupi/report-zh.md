# 肝癌 CUPI 国际验证：基线表、外部人群和下游模型排名

## 核实的问题

1. **同组肿瘤直径的范围与标准差冲突。** Chan 等在香港局部消融亚组（33 人）列肿瘤径 1.0–5.0 cm、均值 4.2 cm、标准差 4.1 cm。按所示极值，即使采用分母 32 的样本标准差，上限也只有 2.0310 cm；将所列极值分别向外扩展 0.05 cm，上限为 2.0818 cm。[2014 年原表 1，页 484](https://pmc-oa-opendata.s3.amazonaws.com/PMC4198751.1/PMC4198751.1.pdf#page=4) · [复算](verify.py)
2. **另两处表内数字错位。** 香港全组血清白蛋白中位数 37 g/L，高于表列最大值 34 g/L（范围 18–34）。英国姑息亚组在表 4 表头列 39 人，CUPI、BCLC、CLIP 三种分期的行数分别加总至 339 人；表 1 和图 2 均列 339 人。[表 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC4198751.1/PMC4198751.1.pdf#page=3) · [表 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC4198751.1/PMC4198751.1.pdf#page=8) · [图 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC4198751.1/PMC4198751.1.pdf#page=9)
3. **下游文献将英国丙肝人数写成了百分比。** 2014 年表 1 列英国 HCV 92 人、总计 567 人，即 16.2%；巴西研究将这同一队列写成 567 人、HCV 占 92%，用来讨论 CUPI 在西方人群的适用性。两者相差约 75.8 个百分点。[原始表 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC4198751.1/PMC4198751.1.pdf#page=3) · [2018 年 Discussion 第 10 页、引文 42](https://pmc-oa-opendata.s3.amazonaws.com/PMC5884519.1/PMC5884519.1.pdf#page=10)
4. **下游比较表的六项似然值高于公开共同样本的计算上界。** [巴西研究表 5](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0194922#pone-0194922-t005)按 AIC 和对数似然将 CUPI 排首位。[作者工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC5884519.1/pone.0194922.s001.xls)有 247 行，七项分期共同有值者 169 人，其中死亡 61 人。常规单位权重 Cox 部分似然在此样本上的拟合负对数似然上限为 312.924；七项表值中六项在 327.883–398.481，均高于此界。[复算及各模型分母](verify.py)

## 研究链与核查方法

[2002 年建模研究](https://doi.org/10.1002/cncr.10384)用 926 人发展 CUPI；同一香港中心随后发表[亚洲前瞻性验证](https://doi.org/10.1111/j.1440-1746.2010.06329.x)。[2014 年原论文](https://doi.org/10.5732/cjc.014.10133)刊于中山大学肿瘤防治中心主办的 *Chinese Journal of Cancer*，比较香港和伯明翰两个中心的 CUPI、BCLC、CLIP。英国 567 人、香港 517 人；生存结局自诊断日起计。英国全队列 CUPI 的低、中、高风险组中位生存分别为 3.15、1.24、0.29 年（表 2），香港为 2.07、0.32、0.10 年。下游[巴西研究](https://doi.org/10.1371/journal.pone.0194922)既引用这项国际验证，也在本地数据上比较七种评分。此处分别核对文献转述和该项独立分析。[期刊主办方说明](https://spj.science.org/page/cancomm/about)

**范围约束。** 若观测值均位于 `[a,b]`，以 n−1 为分母的样本方差至多为 `n/(n−1) × (b−a)²/4`。若已知均值 μ，由每项 `(x−a)(b−x)≥0` 可得更紧上界 `n/(n−1) × (b−μ)(μ−a)`。代入 33、1.0、5.0、4.2，样本 SD 上限 1.6248 cm；将范围放宽到 [0.95,5.05]、均值放宽到 [4.15,4.25]，相应上限 1.7234 cm，仍低于 4.1 的舍入下限 4.05。对照：同表英国 61 人、范围 1.0–4.8、SD 0.8，符合范围约束。

**英国样本的三套加总。** 姑息组的 CUPI 为 151+149+39，BCLC 为 19+39+251+30，CLIP 为 48+250+41；均为 339，且 567−228=339。HCV 原表还将英组合并 HBV/HCV 感染列为 0；故英国 HCV 一行的 92/567=16.22575%。香港单列 HBV 为 415/517=80.27%，与下游同句对香港的约 80% 描述相符。

**判别力报告。** [2014 年表 3，第 487 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC4198751.1/PMC4198751.1.pdf#page=7)中，英国根治组 CUPI 点值 0.52、所列 95% CI 0.60–0.66；BCLC 点值 0.51、所列 CI 0.56–0.62。此处仅报告点值与所列区间的位置关系。

### 下游 Cox 排名：为什么要看同一批人

巴西研究的方法段指定 `Status` 表示死亡，结局采用生存月数；表 5 用较低 AIC 和较高对数似然选择模型。按实际工作簿字段逐列清点，死亡计为 `Status=1`，空白与纯空格均按缺失处理：

| 系统（数据字段） | 有分期人数 | 死亡数 | 论文表 5 的 −log L |
|---|---:|---:|---:|
| Okuda | 233 | 80 | 362.643 |
| BCLC（BCLC2） | 232 | 81 | 367.448 |
| JIS（JISAFTTNMCHILD） | 211 | 76 | 327.883 |
| CLIP | 228 | 79 | 349.268 |
| CUPI（CUPIcat） | 189 | 66 | 281.240 |
| GRETCH（GETCHcat） | 225 | 78 | 347.948 |
| TNM | 246 | 88 | 398.481 |
| 七项共同完整 | 169 | 61 | 数学上界 312.924 |

对共同风险集、单位权重的 Cox 部分似然，在系数取零时，每次死亡对负对数似然的贡献至多为 `log(n)`；最大化似然只会让负对数似然降低。Breslow 与 Efron 处理并列事件均满足此宽松上界，因为各风险集分母至多为 n。因此 `−log L(fit) ≤ d × log(n) = 61 × log(169) = 312.923822`。只限制到 CUPI 有值的最大群体（189 人、66 个死亡），相应上界为 345.955303。使用同一分析集是按 AIC 比较模型的重要条件。[R 官方 AIC 文档](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/AIC.html)

## 原件与复算

[本轮运行输出](results.json)。运行 `python verify.py`（Python 3，需 xlrd 2.x）。脚本从上列两个版本化的 PMC XML 和公开 XLS 提取数字，以 SHA-256 验证来源，只输出汇总；也可以传入含同名源文件的本地目录。印刷 PDF 已逐页核对。2014 年 PDF SHA-256：`47839c76c530951433458136cf0c17a8e7b524c24796ef145bf437f6a1737f48`；2018 年 PDF：`ee4186328b7e375b6a6e86e2352f5f3759aa17314fb02995667bcf4eb4936dea`。数据及 XML 指纹见脚本。

## 证据边界与说明

2014 年的汇总字段存在互斥约束；可能原因为列、单位、数据子集或排版差异。非对称或百分位置信区间不必包含点估计，点值与区间的位置关系本身不能证明统计错误。文献中的 92% 是下游讨论对英国人群的转述，不是巴西模型的原始 92% 输入。

下游的界限针对公开分期值、共同完整样本与常规未加权 Cox 部分似然。逐模型删除缺失值、另行插补、使用其他版本的数据或不同的似然定义会改变比较；逐模型样本数是公开字段的可用人数，而非作者实际拟合人数的证明。工作簿列出二元 Status、二元或空白的 DEATH，未提供与方法段对应的逐人随访月数；据此不能重拟合同批人的排名，也不能确定真实最优模型。以缺失处理说明、每个模型的样本数/死亡数及同一人群重拟合结果即可核实。

按两篇 DOI、题名和具体字段查询公开文献与勘误记录。[Crossref：2014](https://api.crossref.org/works/10.5732/cjc.014.10133) 和 [2018](https://api.crossref.org/works/10.1371/journal.pone.0194922) 的 relation 均为空，均未返回 update-to 或 updated-by。[Evidence Guide 批量公开查询](https://api.evidence.guide/checks/v1/public/identifier-counts?id=doi%3A10.3389%2Ffpls.2023.932923&id=doi%3A10.5732%2Fcjc.014.10133&id=doi%3A10.1371%2Fjournal.pone.0194922)的对照 DOI 为 1 条，两篇各 0 条。对 [Blacklight 500 条完整 CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) 和 [Metascience Observatory 409 个唯一 DOI 的随机数专题 CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv)逐行检索两篇 DOI 与规范化标题，均为 0；全文检索两项 PMCID 也为 0。Blacklight 阳性对照 DOI 10.1371/journal.pone.0344573 命中。[逐库结果](prior-search.json)记录 2026-12-17 的完整快照。另对 [Handmer 网页](https://science.caseyhandmer.com/alzheimers/)和公开索引作查询；PubPeer 直接接口返回 HTTP 403，两项随机数清单也不覆盖所有统计问题。所述检查于 2026-12-18 UTC 进行。本文为独立文献与数据复核，不能据此推断蓄意行为、原始评分整体失效、临床决策影响或全球首次发现。
