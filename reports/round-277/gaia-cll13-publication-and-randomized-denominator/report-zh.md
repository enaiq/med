# GAIA/CLL13：原始报告归属与筛查、随机人数

## 已核实的刊载差异

1. **梅斯医学 2023 年资讯把 GAIA/CLL13 试验结果的发表刊名写为 *Nature Reviews Clinical Oncology*。** 文末所列 DOI **10.1038/s41571-023-00786-7** 对应 Romero 的 **Research Highlight（研究短评）**，短评的原始文献栏列 Eichhorst 等发表于 *The New England Journal of Medicine* 的试验报告 **10.1056/NEJMoa2213093**。中文资讯列出的四组人数 **229／237／229／231** 与原研究人数一致。[梅斯医学，首段、人数段与文末 DOI][CN23]；[短评题录及 Original article 栏][NR]；[首次原始报告][NEJM]；[作者四年报告，四组人数][LAN]。
2. **梅斯医学 2026 年「聊聊血液」文章把 1,080 人写成随机分组人数。** 对应英文上游 *HemaSphere* 综述 §CLL13 同样写 1,080 人随机、表 1 列总数 1,080；该段的 [19] 指向 Eichhorst 的首报。作者四年报告的 Findings 将 **1,080 人列为筛查、926 人列为随机**（四组 **229＋237＋229＋231**），相差 **154 人**。这是一条上游综述与中文转述中共有的字段差异。[中文资讯，CLL13 研究首句][CN26]；[英文综述，§CLL13、表 1 和 [19]][HEMA]；[作者四年报告，Methods／Findings][LAN]。

## 复核范围

四年报告将 GAIA/CLL13 登记为 `NCT02950051`，入组年龄下限为 18 岁。固定 12,057 项审阅树实读 R01、R109、R120、R156、R172、R217、R224、R260、R275、R276 的近邻报告；R120 为 CLL14，R217 为 MURANO，R224 为 TAX 327。用试验号和 DOI 检索公开勘误与既有披露，查询范围见 [evidence.json](evidence.json)。本轮核查的是出版身份和人数栏角色；原始个体记录、临床实施与意图属于本轮范围之外。复算见 `python3 verify_gaia_cll13.py`。

[CN23]: https://www.medsci.cn/article/show_article.do?id=ceade7446606
[NR]: https://www.nature.com/articles/s41571-023-00786-7
[NEJM]: https://pubmed.ncbi.nlm.nih.gov/37163621/
[CN26]: https://www.medsci.cn/article/show_article.do?id=ec4c9249403e
[HEMA]: https://onlinelibrary.wiley.com/doi/10.1002/hem3.70303
[LAN]: https://researchportal.helsinki.fi/en/publications/first-line-venetoclax-combinations-versus-chemoimmunotherapy-in-f/
