# 早期乳腺癌两条术后证据链：CALGB C9741 和 ECOG E1199

## 核实的问题

1. **国内期刊把 CALGB C9741 的两个 ER 分层点估计写成 HR 分层。** 《肿瘤防治研究》§2（参考[10]）将相对降低 **32%／19%** 分给“HR阴性／HR阳性”，并称前者更获益。[Citron 首刊印1434](https://ptabdata.blob.core.windows.net/files/2017/IPR2017-00959/v13_Exhibit%201014%20Citron%20%282003%29.pdf#page=4) 将同一对数分给 **ER 阴性／ER 阳性**，同时将两层差异的治疗×ER交互判为统计不显著；[同母12年发表的正式摘要](https://ascopubs.org/doi/abs/10.1200/JCO-24-01875)沿用这一交互结论。[国内正刊和原参考号](https://html.rhhz.net/ZLFZYJ/html/8578.2020.19.0451.htm)。
2. **北大肿瘤医院快讯正文写 P1 优于 D3；同文报告的原试验估计各自比较 P3。** 快讯首段 L218 将直接比较指向 D3。L224 复述原试验长期整体结果：P1 对 P3 的 DFS/OS HR **0.84／0.87**，D3 对 P3 为 **0.79／0.86**。2020 年《中华肿瘤杂志》共识正文的两个实验臂也共用 P3 参照。[北肿机构发布](https://www.bjcancer.org/Html/News/Articles/3513.html)；[E1199长期原刊摘要](https://pubmed.ncbi.nlm.nih.gov/26077235/)；[中华肿瘤共识](https://cmab.yiigle.com/uploads/guide_html/%E4%B9%B3%E8%85%BA%E7%99%8C%E4%B8%AD%E7%B4%AB%E6%9D%89%E7%B1%BB%E8%8D%AF%E7%89%A9%E4%B8%B4%E5%BA%8A%E5%BA%94%E7%94%A8%E4%B8%93%E5%AE%B6%E5%85%B1%E8%AF%86.html)。

## 同源正控和数值口径

| 对位 | 可复算字段 |
|---|---|
| C9741 首次报告与国内[10] | 同一试验首报随机 2,005 人。国内段的整体 DFS 0.74、OS 0.69 及四年 DFS 82%／75% 与原摘要对位。亚组的32%与19%相差13个百分点，这是两个点估计之差；交互是原报告的另一个统计问题。[首刊作者摘要](https://pubmed.ncbi.nlm.nih.gov/12668651/)；[印1434](https://ptabdata.blob.core.windows.net/files/2017/IPR2017-00959/v13_Exhibit%201014%20Citron%20%282003%29.pdf#page=4)。 |
| C9741 12年随访 | 独立发表同母全组 DFS HR 0.77（0.66–0.90）、OS HR 0.80（0.67–0.95）；时间点、整体分析和 ER 交互各有定义。[正式更新摘要](https://ascopubs.org/doi/abs/10.1200/JCO-24-01875)。 |
| E1199 首报与后报 | 首报登记 5,052，合格 4,950；长期摘要明确合格 4,954。早期相反方向 HR 1.27、1.32 取倒数后分别为 0.79、0.76，复得同一早期比较在北肿 L227 的表述；后报的 0.84、0.87 是另一随访时点估计。[首报作者摘要](https://pubmed.ncbi.nlm.nih.gov/18420499/)；[既刊勘误](https://www.nejm.org/doi/10.1056/NEJMx080020)；[后报作者摘要](https://pubmed.ncbi.nlm.nih.gov/26077235/)；[北肿 L227](https://www.bjcancer.org/Html/News/Articles/3513.html)。 |

E1199 的 P1、D3、P3 均是原研究组别标签。长期摘要另列三阴性亚组的 P1 对 P3，DFS 及 OS 的 HR 同为 0.69（P 分别为 .010 与 .019）。快讯后段明确把它称为探索性，且同时报道了同期述评对按亚组做优劣外推的质疑。[原摘要](https://pubmed.ncbi.nlm.nih.gov/26077235/)；[同期述评题录](https://pubmed.ncbi.nlm.nih.gov/26101243/)。2008 年期刊既刊勘误将排印误改的 OR 名称更正为 HR，属于既有记录。

`python3 verify.py` 从 [source-values.json](source-values.json) 复算；定位见 [sources.md](sources.md)，定界查重见 [prior.json](prior.json)，稳定输出见 [results.json](results.json)。

## 解释边界

ER 与 HR 是不同的临床亚组标签，公开文本只支持对位标签，不支持推断个体受体状态；13个百分点是点估计差，不能替代原交互检验。共同对照的两对估计及点估计差不能替代 P1 对 D3 的直接检验，报告也不推断哪臂总体更有效。不同发表版本的合格人数只按原文计，本次不推断差额的成因。核查不判断原作者或转述者的主观意图，不评价治疗选择；外部先例查重限于记载的公开索引。
