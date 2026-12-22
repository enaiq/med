# 台湾 Qmci‑TW：两项 ROC 比较的 χ² 刊值

**正文把两项涉及 Qmci‑TW 的比较刊为 χ²＝−2.78（P＝.10）和 χ²＝−.0001（P＝.97）。** 前者是轻度认知障碍组对正常认知组的 Qmci‑TW 与 MoCA 比较；后者是痴呆组对轻度认知障碍组的 Qmci‑TW 与 MMSE 比较。常规 χ² 的取值从 0 开始；这两项的刊值均在 0 以下。[PLOS ONE 原刊 Results][A] · [R 统计手册][B]

## 同段对照

相邻两项均列正的 χ²：前一比较组的 Qmci‑TW 与 MMSE 为 **.54，P＝.46**；后一比较组的 Qmci‑TW 与 MoCA 为 **.70，P＝.40**。按常规一自由度卡方上尾复算，P 分别为 **.4624、.4028**，与原文显示精度相容。[同刊 Results][A] · [刊值](inputs.json) · [脚本](verify.js) · [复算输出](results.json)

Lee、Chang、Jang，*PLOS ONE* 2018;13(12):e0207851，DOI `10.1371/journal.pone.0207851`。Methods 列台湾新北、年龄 65 岁及以上；分析组共 102 人：**35 名正常认知、36 名轻度认知障碍、31 名痴呆**。[原刊 Participants、Results][A] · [固定近邻与先例记录](prior-checks.json)

[A]: https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0207851
[B]: https://stat.ethz.ch/R-manual/R-devel/library/stats/html/Chisquare.html

## 证据范围

这项核查定位正文的统计符号与刊值；实际检验、自由度和原模型输出尚待核实。一自由度仅用于相邻行的数值对照。
