# 来源与复验定位

| 对照 | 正式入口 | 定位 |
|---|---|---|
| 成人原始试验正文 | [Sebag-Montefiore等，Lancet 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2668947/) | 373:811–820，DOI 10.1016/S0140-6736(09)60484-0；Methods明确主要终点，Table 1年龄及手术状态聚合（索引L257–280）；Results正文1237/1274（L319）；Table 2三年局部复发与DFS（L348–355）及［*］脚注（L379）。 |
| 真实书目 | [NLM PMID19269519](https://pubmed.ncbi.nlm.nih.gov/19269519/) · [ISRCTN28785842](https://www.isrctn.com/ISRCTN28785842) | 首三位作者，刊物卷期页，原报告主要终点与独立登记。 |
| 国内学会文本 | [中国临床肿瘤学会](https://www.csco.org.cn/cn/ncontent.aspx?oid=6733) | “中低位局部进展期直肠癌围术期规范化治疗——今天”，新辅助部分MRC C07句（索引L112），4.4%/10.6%紧接在局部控制率表述后。 |
| 国内期刊综述 | [姜玉娟等，《肿瘤防治研究》](https://html.rhhz.net/ZLFZYJ/html/8578.2022.21.0783.htm) | 2022，DOI 10.3971/j.issn.1000-8578.2022.21.0783，第0节引言（索引L55）并提两试验与切除率。 |
| 国内期刊书目 | [《现代消化及介入诊疗》期刊网站](https://xdxh.cbpt.cnki.net/portal/journal/portal/client/paper/94698016fd527d058da99273d74c6a85) | 公开参考文献［19］（索引L100），只核前三名、题名、期刊卷页。 |

`node verify.mjs` 计算若干出版对照；双侧Fisher累加在固定边际下不大于观测四格概率的尾表，输入仅为原刊聚合计数。
