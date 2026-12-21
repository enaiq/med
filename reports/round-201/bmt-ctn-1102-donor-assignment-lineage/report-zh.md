# BMT CTN 1102：同组生存率对应的分配和受治口径

## 核实的问题

1. **北大肿瘤医院快讯和 NMDP 导语将供者分配比较写成移植接受比较。** 北肿 2020 年快讯的结果句给“移植组和不移植组” **47.9%／26.6%**，同页下一段另外列按受治分析。NMDP 2021 年网页导语把 **47.9%** 放在找到供者并实际接受治疗的人群，同页 Results 又以供者分配组报告这对数值。Nakamura 原刊把 **47.9%／26.6%** 放在供者可用性分配的意向分析（260／124人），另报告按受治的三年总生存 **47.4%／16.4%**。[北肿机构发布](https://www.bjcancer.org/Html/News/Articles/12685.html)；[NMDP 导语及 Results](https://network.nmdp.org/research/research-publications/bmt-ctn-1102-study-results-support-early-hct-referral-for-older-patients-with-mds)；[Nakamura 正式作者摘要](https://pubmed.ncbi.nlm.nih.gov/34106753/)、[原刊按受治段](https://ascopubs.org/doi/full/10.1200/JCO.20.03380)。
2. **国内期刊对同母试验实际受治对照刊16.0%，JCO 定稿为16.4%。** 杜理超、陈林《临床医学进展》§4.2.1 将供者分配的 **47.9%／26.6%** 与实际受治 **47.4%／16.0%** 分开；JCO 正刊后者为 **47.4%／16.4%**。其所标[25]的同一文末书目为 Saygin 与 Carraway 的《Blood Reviews》综述。[国内刊版印1712](https://pdf.hanspub.org/acm2025153_2188102972.pdf#page=6)、[同刊印1715书目](https://pdf.hanspub.org/acm2025153_2188102972.pdf#page=9)；[JCO 原刊按受治段](https://ascopubs.org/doi/full/10.1200/JCO.20.03380)。

## 端点与版次复算

| 对位 | 来源及复算 |
|---|---|
| 供者分配比较 | 260＋124＝384。三年总生存(47.9−26.6)＝21.3个百分点；无白血病生存(35.8−20.6)＝15.2个百分点。[原作者摘要](https://pubmed.ncbi.nlm.nih.gov/34106753/)；[NMDP 正式结果摘要](https://network.nmdp.org/-/media/project/nmdp/networkresourcecenter/pdfs/research/research-publications/1102-mds-study-summary-network-2022-02-08.pdf?hash=CE56A679C014C84005C7AA4F398FB9F7&rev=ff162849402c4970aa0793077c7ef44a#page=2)；[NIH研究题录](https://biolincc.nhlbi.nih.gov/studies/bmt_1102/)。 |
| 按受治比较 | JCO 定稿三年总生存点差47.4−16.4＝31.0个百分点；国内期刊的两数点差47.4−16.0＝31.4个百分点。北肿早期快讯自己的按受治段也印31.4个百分点，与国内期刊后来的数对算术相合。定稿和国内刊载的无白血病生存同为39.3／10.9，点差28.4个百分点。[JCO 正刊](https://ascopubs.org/doi/full/10.1200/JCO.20.03380)；[北肿 L221–222](https://www.bjcancer.org/Html/News/Articles/12685.html)；[国内刊版](https://pdf.hanspub.org/acm2025153_2188102972.pdf#page=6)。 |

`python3 verify.py` 从 [source-values.json](source-values.json) 复算；见 [results.json](results.json)、[定位与来源](sources.md)、[查重记录](prior.json)。

## 解释边界

供者可用性生物学分配属于原刊定义的分析标签，实际接受治疗属于另一分析；两者的点估计不可互当。31.4 与47.4／16.0的对应仅说明算术和公开传播层次，不确定早会摘口径、各版差额原因或所经出处。原刊摘要的讨论性结语也含实际接受治疗字样；本报告以 Methods、Results 和按受治小节的明确字段对位，不判断个人意图，不从观察性切组比较推断个体疗效。
