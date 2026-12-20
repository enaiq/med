# 中文 RBANS 全量表：源验证、两类模型 AIC 与社区刊载复核

## 查证问题

1. **《中国全科医学》两类模型 AIC 的共同还原值比刊值高约 90。** [聂佳慧等 2026，正式表1、表2](https://www.chinagp.net/CN/10.12114/j.issn.1007-9572.2024.0697) 对 209 名重性抑郁障碍受试者的 RBANS 分型，二类一行印 **AIC 8561.267、BIC 8704.744、aBIC 8654.048**。若三量共用样本与对数似然，按通常的 Sclove 样本修正，后两值共同确定 **16** 个参数，并给出 AIC 区间 **8651.266631–8651.267152**。同表 3、4、5 类模型以 **22、28、34** 个参数逐行闭合。正式参考文献 **[8]** 指向张保华等的中文版验证。
2. **中文版源验证的相关下端与所印概率门槛分离。** [张保华等，《中国心理卫生杂志》2008，正式中英摘要](https://zxws.cbpt.cnki.net/portal/journal/portal/client/paper/3468669741adcf858d7b653eb1b66d4a) 在 **97** 人的效标组报告相关范围 **r=0.21–0.59**，并给 **均 P<0.01**。采用通常 Pearson 相关检验，以 97 人和最低一格最有利的舍入上端 r=0.215 计算，得到单侧 P 至少 **0.01722**、双侧至少 **0.03444**。
3. **源验证摘要中两组 CFA 指标的常规定义给出独立差异。** [同一中文原刊 CFA 摘要](https://zxws.cbpt.cnki.net/portal/journal/portal/client/paper/3468669741adcf858d7b653eb1b66d4a) 印 **χ²/df=4.13、RMSEA=0.079、CFI=0.91、NNFI=0.93**。用同一未校正 χ²/df 和 451 人求 RMSEA，典型 `N−1` 口径约 **0.08340**，在宽松 `N` 口径和舍入下限也至少 **0.08324**。若共用独立基线、卡方偏差为正且基线自由度至少等于拟合模型，CFI≥NNFI；两刊值反推出的自由度比拟合／基线区间为 **1.1333–1.4615**。
4. **下游社区论文的同一 RBANS 总样本在年龄合并时出现均值和 F 差。** [Shen 等 2021，正式表1–2](https://www.frontiersin.org/journals/psychology/articles/10.3389/fpsyg.2021.728165/full) 的年龄四组人数 **243、258、132、11** 恰合 **644**。按两表共用同一完整等权样本计算，年龄行组均值按人数合并为 **87.02189**，原刊总均值为 **87.04**；若组内括号为常规样本 SD，普通单因素 F 复算 **35.85670**，印 **35.74**。纳入每个输入末位舍入后，合并均值的宽边界 **87.01689–87.02689**，F 的宽边界 **35.78236–35.93118**。

## 发表与引用路径

| 文献 | 研究对象与实际引用 |
|---|---|
| [《中国心理卫生杂志》张保华等 2008](https://zxws.cbpt.cnki.net/portal/journal/portal/client/paper/3468669741adcf858d7b653eb1b66d4a) | 北京健康便利样本 451，效标 97，12 周重测 41；[DOI 题录](https://doi.org/10.3321/j.issn%3A1000-6729.2008.12.001) 对应 22(12):865–869。 |
| [Cheng 等 2011 正式期刊](https://www.archivesofmedicalscience.com/Cinical-research-Reliability-and-validity-of-the-Repeatable-Battery-for-the-Assessment,52727,0,2.html) | 上海社区老年人 236，RBANS 总分 86.02 (14.19)，摘要列整体内部一致性 0.806，与 MMSE 相关 0.594；[NLM 摘要](https://pubmed.ncbi.nlm.nih.gov/22291831/) 同列。 |
| [《中国全科医学》聂等 2026](https://www.chinagp.net/CN/10.12114/j.issn.1007-9572.2024.0697) | 209 名 MDD 与 51 名健康对照；分型仅用病例，公开表2病例亚型 16+57+136=209；正式参考 [8] 对应北京验证。 |
| [《首都医科大学学报》王等 2025](https://journal03.magtech.org.cn/Jweb_sdykdxxb/CN/Y2025/V46/I5/877) | 维持性血透 84 例，参考 [9] 对应 Cheng；是另一底层样本。 |
| [Shen 等 2021](https://www.frontiersin.org/journals/psychology/articles/10.3389/fpsyg.2021.728165/full) | 招募 814、分析 644 名城市社区老人；Methods 明引 Cheng 的中文版本，Discussion 同时引北京 Zhang 和上海 Cheng 的样本均值作比较。 |

## 复算与正对照

**信息准则共享同一似然。** 定义 `AIC=−2ℓ+2p`、`BIC=−2ℓ+p ln(n)`、`aBIC=−2ℓ+p ln((n+2)/24)`，见 [AIC/BIC 标准定义](https://book.lavaan.org/10_fitresdiag.html)及 [Mplus 公开输出示例](https://www.statmodel.com/usersguide/chap6/ex6.13.html)的样本校正项。两 BIC 的差先消去 `−2ℓ`，按三位显示闭区间寻找整数 `p`；各自倒推的 AIC 盒相交后再对原栏。

| 类数 | 可行参数数 | 两 BIC 限定的 AIC | AIC 刊值 |
|---:|---:|---:|---:|
| 2 | 16 | [8651.266631, 8651.267152] | 8561.267 |
| 3 | 22 | [8557.597805, 8557.598146] | 8557.598 |
| 4 | 28 | [8513.251141, 8513.251980] | 8513.252 |
| 5 | 34 | [8494.536154, 8494.537135] | 8494.537 |

即使允许分型样本为病例和对照合计以内的任意 `n≤260`，在同一似然和惩罚公式下，二类的 `BIC−AIC` 也要求至少 **41** 个参数；于是 `BIC−aBIC=p ln(24n/(n+2))` 至少 **85.25710**，刊值的宽上界为 **50.697**。对二类作上述重算，二类与三类 AIC 的排序保持原向；这里只核表中统计量。

**普通相关的比较。** 以 `t=r√((n−2)/(1−r²))` 和 `n−2` 自由度，脚本穷举 3–97 的有效样本数及 r 上端。同期北京摘要重测的最低 r=0.53 与 41 人、上海社区验证的 r=0.594 与 236 人，分别给小于 .01 和 .001 的双侧 P，作为各自来源的独立计算对照。

**CFA 复算。** [标准 CFI/TLI 与 RMSEA 定义](https://book.lavaan.org/10_fitresdiag.html)中，若目标模型和基线卡方偏差 `D=χ²−d`、`D₀=χ₀²−d₀` 满足 `0<D<D₀`，则 `(1−CFI)/(1−NNFI)=d/d₀`。两边按同一量纲，`d≤d₀` 时 CFI≥NNFI。RMSEA 常用 `√((χ²/d−1)/(N−1))`；把北京所印 RMSEA 与 χ²/df 反推，容许两格末位舍入需要 **496–509** 人，摘要报告上限 **451**。不同医院的[王等 2025 血透样本](https://journal03.magtech.org.cn/Jweb_sdykdxxb/CN/Y2025/V46/I5/877) 给正对照：84 人、χ²/df=1.587 对应 RMSEA **0.08410**，舍入到印值 **0.084**，且 **CFI 0.967 > TLI 0.947**。

**社区量表括号角色。** 在 [Shen 正式表1–2](https://www.frontiersin.org/journals/psychology/articles/10.3389/fpsyg.2021.728165/full)，RBANS 以年龄组括号作 SD 得总体 SD **16.73112**，吻合印 **16.73**；性别两组也可合成总均值 **87.04**。相邻的年龄 MMSE 括号列 **0.23、0.22、0.31、1.07**，这四格与由公布 F=43.63 反推共同残差、再用各组 `SE=√(MSE/nᵢ)` 所得 **0.22797、0.22125、0.30931、1.07149** 逐位相容，可同期还原表1总体 SD **3.89114**。当作每组样本 SD 时，普通 F 反而约 **7156.1**。表2该行括号未附专门角色标签；共同标准误是与刊印读数相容的解释。

公开聚合、出处和离线结果：[inputs.json](inputs.json)、[sources.json](sources.json)、[results.json](results.json)、[source-check.json](source-check.json)。目录内运行：

```sh
python3 verify.py | cmp - results.json
python3 verify_sources.py | cmp - source-check.json
```

## 核查边界

按 [Casey Handmer](https://science.caseyhandmer.com/alzheimers/) 的公开原位、版本比对和正对照做法，查看固定审阅树 **7,161 项**，全文读回 **40 件**相邻报告或索引。R143 提及 Hammers 的英文 RBANS 学习斜率，与本轮中文整量表研究和具体字段分开。另对所见 [Blacklight](https://blacklight.science/posts/papers-report-rng-data/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)、Handmer 展示页、PubPeer、Retraction Watch 和期刊更正的公开索引以 DOI、别名和上述具体数字检索；未在可读范围找到同项复算。精确检索记录见 `sources.json`。

北京相关复算限普通 Pearson 及同一效标子样本；摘要未逐格指明相关检验和样本数。CFA 指标可由不同稳健调整、不同参照模型或不同定义生成，本轮标准恒等式检验不替代原拟合输出。下游模型表假设每行共用似然、参数和相同定义；社区复算假设同一完整、无权重分析集，括号若是标准误、调整量或有缺测，需要依其实际角色重算。诊断阈值、相关效度、模型分型和各临床样本分别描述，不由本轮文字和统计量推断研究者意图。
