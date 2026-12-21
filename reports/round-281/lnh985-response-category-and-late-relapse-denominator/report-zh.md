# LNH‑98.5：75% 的缓解类别与 7% 的复发分母

## 已核实的刊载差异

1. **《中华血液学杂志》2024 年老年 DLBCL 共识将 75.0% 写成总有效率（ORR）。** 同一试验作者的十年报告在 Results 回列既刊反应分类：R‑CHOP 组 **75%**、CHOP 组 **63%** 对应 **CR＋CRu（完全缓解及未确认完全缓解）**；PR（部分缓解）和 SD（疾病稳定）合列为 **8%／6%**，是另一统计栏。共识该句的 [20] 引用 Feugier 等 2005 年五年报告；这里用同一母试验的 2010 年作者数据段确认 75% 所在类别。[共识原刊 L132][CN]；[书目 [20]][CNBIB]；[Feugier 报告题录][FIVE]；[Coiffier 作者报告 Results L229][TEN]。
2. **同一共识把 7.0% 写成“诊断5年后复发风险”。** 所引 [21] 的 *Blood* 十年报告把 7% 定义为**所有进展病例中随访五年后复发所占比例**：两臂 **204** 名进展者中，首三年 **178** 名、第 4 至第 5 年 **12** 名、五年后 **14** 名，故 **14/204＝6.86%**，按整数显示为 **7%**。同一句的 R‑CHOP 组十年 PFS **36.5%**、OS **43.5%** 与作者摘要一致。[共识原刊 L132][CN]；[书目 [21]][CNBIB]；[原作者摘要及 Results L246–247][TEN]。

## 复核范围

LNH‑98.5 的作者报告列 60–80 岁成人，共随机 **399** 人（R‑CHOP **202**、CHOP **197**）。[十年正式会议摘要][CONF]；[十年作者报告][TEN]。ORR 的单独 PR 分子与全队列自诊断起的迟发复发累积风险属于不同数据需求；这里复核公开刊字与分母，范围为两项转引。固定树与在先公开检索见 [evidence.json](evidence.json)，复算用 `python3 verify_lnh985.py`。

[CN]: https://cs.medjournals.cn/article/doi/full/10.3760/cma.j.cn121090-20231228-00343
[CNBIB]: https://pmc.ncbi.nlm.nih.gov/articles/PMC11168000/
[FIVE]: https://pubmed.ncbi.nlm.nih.gov/15867204/
[TEN]: https://pmc.ncbi.nlm.nih.gov/articles/PMC2951853/
[CONF]: https://ashpublications.org/blood/article/114/22/3741/76321/10-Years-Follow-up-of-the-GELA-LNH98-5-Study-First
