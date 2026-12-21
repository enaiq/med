# ELOQUENT‑2：事件列举门槛与两项试验的引文归属

## 核实的问题

1. **北大肿瘤医院《全球肿瘤快讯》把 15% 写成发生 3／4 级不良事件的患者比例；同期英文报道将 ≥15% 用作列举事件类别的门槛。** 中文同句列两臂中性粒细胞减少 **25%／33%**、贫血 **15%／16%**；同期 *The ASCO Post* 的两对数完全相同。按同臂同口径，单项中性粒细胞减少率已分别超过中文所述的 15% **10、18 个百分点**。[北肿 2015‑06‑30“全球肿瘤快讯”安全段][CNNEWS]；[*The ASCO Post* 2015‑05‑25，Toxicity][ASCOPOST]。
2. **《中华医学杂志（英文版）》在 ELOQUENT‑2 的总生存句末标 ［74］；其书目 ［74］ 是 ELOQUENT‑3。** 综述“Anti-CS1 mAb”段把 **48.3／39.6 月、HR 0.82［95.4% CI 0.68–1.00］**列作 ELOQUENT‑2，匹配该试验在 *Blood Cancer Journal* 的最终总生存报告。该综述下一句的另一组总生存 **29.8／17.4 月**也标 ［74］，这才是所引 ELOQUENT‑3 终刊的数字。两项试验登记号分别为 **NCT01239797／NCT02654132**。[综述该段及书目［74］][CMJ]；[ELOQUENT‑2 作者终刊][OS2]；[所引 ELOQUENT‑3 作者终刊][OS3]。

## 原始报告与中文正对照

- 2015 年 ELOQUENT‑2 作者会摘及原刊列 **321／325 人，共 646 人**。按试验组／对照组，首次两项主要结果为中位无进展生存（PFS）**19.4／14.9 月**、总体缓解率（ORR）**79%／66%**。北肿在“中位缓解时间”之后括注明写这对数字的 PFS 全称，标签差异与数字转录分开记录。《医药导报》§1.1 引 **［6］**，准确保留两臂 **79%／66%**。[作者会摘 8508][ASCO]；[NEJM 首报][NEJM]；[北肿临床报道][CNNEWS]；[《医药导报》§1.1 与书目［6］][YY]。
- ELOQUENT‑2 后续作者报告把 **48.3／39.6 月**列在 **2018‑10‑03** 最终总生存（OS）截点；两臂相差 **8.7 个月**，正式检验 **P=.0408**，分配阈值 **.046**。保留作者所印 **95.4%** 置信水平及显示上限 **1.00**。[最终 OS 作者报告，Results][OS2]。

[证据表](evidence.json)附刊位和固定树排查。运行 `python3 verify_eloquent2.py` 复核组数、事件类条件下界、引文身份及刊载差值。

[CNNEWS]: https://www.bjcancer.org/Hospitals/Journals/ArticleIndex/1966
[ASCOPOST]: https://ascopost.com/issues/may-25-2015/novel-agent-elotuzumab-added-to-lenalidomidedexamethasone-extends-progression-free-survival-in-multiple-myeloma/
[CMJ]: https://pmc.ncbi.nlm.nih.gov/articles/PMC12721771/
[OS2]: https://www.nature.com/articles/s41408-020-00357-4
[OS3]: https://ascopubs.org/doi/10.1200/JCO.21.02815
[ASCO]: https://ascopubs.org/doi/10.1200/jco.2015.33.15_suppl.8508
[NEJM]: https://pubmed.ncbi.nlm.nih.gov/26035255/
[YY]: https://www.yydbzz.com/article/2018/1004-0781/1004-0781-37-10-1160.shtml

## 范围

北肿和 *The ASCO Post* 是临床资讯；《医药导报》与《中华医学杂志（英文版）》是期刊。北肿仅笼统标“自ASCO网站”，并列英文稿凭同期、同组同字段作对照；下界以同臂同口径为条件，不将子类别相加，也不推作者意图或试验总不良事件率。
