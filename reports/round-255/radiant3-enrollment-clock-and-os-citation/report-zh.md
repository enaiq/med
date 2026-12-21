# RADIANT‑3：随机入组窗口与总生存转引

## 核实的问题

1. **2016 年 JCO 终末总生存报告把 410 人的随机窗口写到 2014 年 3 月；2011 年首报将同一批 410 人的随机入组列为 2007 年 7 月至 2009 年 5 月。** 终末文的摘要写入组至 2014 年 3 月，正文“Patients and Treatment”同样将该月份用于随机。同篇 Methods 则明确 **2014‑03‑05 是最终总生存（OS）数据截点**。两报都是 **207／203 人**，随机窗口末月与最终截点所在月份相隔 **58 个月**。国内梅斯医学明示引这篇 JCO，并复述入组到 2014 年 3 月；同一月份表述也见于好大夫在线的研究解读。[NEJM 首报 Results][N]；[JCO 摘要、Methods、Results][J]；[梅斯医学原页][M]；[好大夫在线原页][H]。
2. **美国国家癌症研究所（NCI）报道将所引 JCO 更新的对照组中位 OS 写为 37.3 个月；作者原刊为 37.7 个月。** NCI 的正文链接指向 PMID 27621394、DOI `10.1200/JCO.2016.68.0702`，其试验组 **44.0 个月**与该报告相合；两份对照中位数相差 **0.4 个月**。[NCI 第24行及其文献链接][NCI]；[JCO 作者终末结果][J]。

## 同一队列的三个日期及正对照

| 字段 | 正式刊载 |
|---|---|
| RADIANT‑3（NCT00510068）初始随机 | 2007‑07 至 2009‑05；207／203 人 |
| 主要无进展生存（PFS）分析截点 | 2010‑02‑28；两臂中位 PFS 11.0／4.6 月，HR 0.35［95% CI 0.27–0.45］ |
| 最终总生存分析截点 | 2014‑03‑05；两臂中位 OS 44.0／37.7 月，HR 0.94［0.73–1.20］，P=.30 |

[《中国癌症杂志》2025 年指南](https://www.china-oncology.com/zh/article/doi/10.19401/j.cnki.1007-3639.2025.01.010/)印115页 §4.3.1.2.2 保留 **410 人**及 **11.0／4.6 月**的 PFS 标签。作者 2014 年正式会摘也列最终 OS **44.0／37.7** 和检验边界 **.0249**；其 **P=.30** 高于该边界。[NEJM 首报][N]；[JCO Methods 与 Results][J]；[作者会摘 1132O][A]。

[证据表](evidence.json)附刊位、访问范围和固定树排查；运行 `python3 verify_radiant3.py` 复算人数、月份差和中位数差。

[N]: https://www.nejm.org/doi/10.1056/NEJMoa1009290
[J]: https://pmc.ncbi.nlm.nih.gov/articles/PMC5791842/
[M]: https://www.medsci.cn/article/show_article.do?id=52d8819890c
[H]: https://www.haodf.com/neirong/wenzhang/4869546860.html
[NCI]: https://www.cancer.gov/types/pancreatic/research/neuroendocrine-sunitinib-everolimus
[A]: https://www.annalsofoncology.org/article/S0923-7534%2819%2952546-7/fulltext

## 范围

中文两页为资讯，国内指南为同行期刊正式出版；已出现相同日期的中文转引与原作者刊载分列。这里只核公开成人组级的日期、结果标签和引文，不据刊载差异推断随机实施或写作原因。
