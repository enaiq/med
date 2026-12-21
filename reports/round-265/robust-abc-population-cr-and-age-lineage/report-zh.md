# ROBUST：试验人群标签、完全缓解率与实际年龄范围

## 核查发现

1. **网络荟萃分析将 ROBUST 的 PFS 结果放在 non-GCB 人群下。** 广西团队 2026 年在 *Frontiers in Immunology* 的 Eligibility criteria 中用这一说法解释其排除来那度胺相关方案的部分理由，同时列了双表达亚组生存资料的要求。ROBUST 原刊方法和结果将随机入组限定为 **ABC 型**，两组各 285 人；主要 PFS 的 HR 为 **0.85（95% CI 0.63–1.14，P＝.29）**。[网状荟萃原刊](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1832980/full)；[ROBUST 原刊](https://ascopubs.org/doi/10.1200/JCO.20.01366)。
2. **另一篇综述表 4 的两格与 ROBUST 表 1、2 有差异。** Zhang 等在 ROBUST 行将两组 ORR／CRR 列为 **91／63 对 91／65%**、中位年龄（范围）列为 **65（18–83）岁**。原试验表 2 对应为 **91／69 对 91／65%**；表 1 实际 ITT 总体为 **65（21–83）岁**。18 岁是原方法列出的资格下限，21 岁是实际样本表中的最小值。[综述表 4](https://journals.sagepub.com/doi/full/10.1177/17588359261457855)；[原试验表 1、2](https://ascopubs.org/doi/10.1200/JCO.20.01366)。

## 原刊对照

- ROBUST NCT02285062 是成人Ⅲ期随机试验。原刊 Methods 的中央筛选类别为 ABC 和 non-ABC（GCB 与未分类型），从 2,109 人的筛查进入 570 名 ABC 患者的随机分析。2026 年荟萃分析自己对另一项全招 non-GCB 的试验在表 1 单列 ABC 比例（77.0%／74.8%）。国内《循证医学》2020 年的 [9] 实引 ROBUST 会刊首报，正文也区分 ROBUST 的 ABC 和 PHOENIX 的 non-GCB。[《循证医学》§2.1](https://www.jebm.cn/fileXZYX/journal/article/xzyx/html/2020/1671-5144-20-1-21.html)。
- 原试验表 2 独立评估的完全缓解人数为 **197/285** 和 **185/285**，分别约 69% 和 65%；两组客观缓解均为 259/285，约 91%。《临床血液学杂志》2026 年 [5] 按原刊列 69%／65%。年龄表两组实际范围为 21–82 和 28–83 岁，合起来为 21–83 岁；原方法的资格范围另列为 18–80 岁。[国内刊原文](https://www.whuhzzs.com/article/doi/10.13201/j.issn.1004-2806.2026.05.001)；[原刊表 1](https://ascopubs.org/doi/pdfdirect/10.1200/JCO.20.01366#page=5)、[原刊表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8078325/pdf/#page=6)。

运行 `python3 verify_robust.py` 可核人数、两率和年龄范围。

## 排重与边界

固定树 11,609 项，实读 R13、R31、R80、R118、R173、R264 等十一篇；R264 只核同一国内综述的 L-MIND [55]。官方 2021-03-10 Publisher’s Note 属利益披露区。公开索引筛查范围见 JSON，Blacklight 限公开检索。SAGE 证据限验证出现前的正式公开表索引。这些原刊差异不用于判断综述排试的决定、荟萃结论有效性、临床干预或作者意图。
