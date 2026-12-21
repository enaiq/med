# EXPAND：主要终点和两臂 PFS 的刊载标签

## 已核刊载差异

1. **《肿瘤防治研究》同一段分别把总生存（OS）和无进展生存（PFS）放在 EXPAND 的主要终点位置。** 原试验正式摘要将主要终点列为 PFS；该中文段后一句也把 PFS 括注为主要终点，且参考文献 [9] 对应同一 Lordick 原刊。[王鑫、徐惠绵正文及参考文献](https://html.rhhz.net/ZLFZYJ/html/8578.2020.20.0252.htm) · [原刊 Methods](https://www.sciencedirect.com/science/article/abs/pii/S1470204513701025)
2. **上海作者的同行综述把 4.4、5.6 个月两组 PFS 都配上“XP group”。** 结果句前一句已分列加与不加西妥昔单抗两组。参考文献 [31] 所指原试验按此前的两组顺序将两个中位数分别列为 4.4 和 5.6 个月，HR 1.09〔95% CI 0.92–1.29〕、P=.32；四项数字与综述结果句相符。[李开春等正文及参考文献](https://onlinelibrary.wiley.com/doi/10.1155/2016/4105615) · [原刊 Findings](https://www.sciencedirect.com/science/article/abs/pii/S1470204513701025)

## 组级来源与复验

原试验为 2013 年 Lancet Oncology，DOI 10.1016/S1470-2045(13)70102-5；正式公开摘要明确招募 18 岁及以上成人，列 904 人，分作 455 与 449 人。以上仅用原试验标签和组级刊载差异，两组按加用西妥昔单抗与对照的顺序列示。[原刊 Methods 与 Findings](https://www.sciencedirect.com/science/article/abs/pii/S1470204513701025)

`node verify.mjs` 读取 `evidence.json`，核两臂合计和两条实际引用，区分原刊/综述的主要终点与 PFS 数值角色。输出为 `results.json`，查重范围见 `prior-check.md`。

## 边界

发现仅限于两处刊字与原出处的对应关系。综述保持了原数字，结果句中组名重复与数字本身的复验分列。这里未判断差异的成因、作者意图或治疗效果。公开先例核对有明确覆盖边界。
