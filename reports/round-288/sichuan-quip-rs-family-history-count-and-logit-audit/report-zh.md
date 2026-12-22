# 四川 QUIP-RS 中文应用：家族史交叉计数与单变量比值比

1. **同刊家族史行给出两套数值。** Shu 等的表1列帕金森病家族史5例，分为 QUIP-RS 筛查阳性 **3/16** 和阴性 **2/96**；表2的同名二分类变量以无家族史为参照，单预测变量栏列 **OR 4.43（95% CI 0.68–28.89）**。表1计数的交叉积比为 **10.846154**。[^shu]
2. **保持样本组数和家族史总数的唯一两位小数匹配为 2/16 和 3/96。** 按普通未加权单预测变量 logit 与 Wald 公式，枚举家族史5例在两组的所有整数分配，**2/16 与 3/96** 唯一同时复现表2的 **B 1.49、SE 0.96、Z 1.56、P 0.12、OR 4.43、CI 0.68–28.89**。[^shu]

## 刊载位置及复算

[原刊 PDF 表1及表下注、表2及表下注](https://psychiatry-psychopharmacology.com/index.php/pub/article/download/3535/2301)；[正式存档正文 Clinical Data／Table 1／Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13781270/)。表1标题为两组临床资料比较，脚注明定 2×2 组间比较用双侧 Fisher；正文把筛查阳性编码为 1、阴性为 0，表2标题为单预测变量 logistic，且家族史以 “No” 为参照。16/112＝14.285714%，对应正文 14.29%。

| 算术输入与口径 | 比值比 | 普通 Wald 95% CI | 对照 |
|---|---:|---:|---|
| 表1家族史 3/16、2/96，普通单变量 logit | 10.846154 | 1.653617–71.140433 | 双侧 Fisher P=0.02036983，对应表1 .02 |
| 维持组总数与5例的 2/16、3/96，普通单变量 logit | 4.428571 | 0.678910–28.887822 | 各字段分别舍入，逐项对应表2家族史行 |
| 同表性别、教育、吸烟三行的交叉积比 | 5.281690、0.636364、2.428571 | — | 各自对应表2点值 5.28、0.64、2.43 |

对四格 `(a,b,c,d)` 按阳性有家族史、阴性有家族史、阳性无家族史、阴性无家族史排列，`OR=ad/(bc)`，`B=ln(OR)`，`SE=sqrt(1/a+1/b+1/c+1/d)`；表1 Fisher 与表2 Wald 是各自口径。仓库附 [输入](inputs.json)、[脚本](verify.js)与[结果](results.json)。

## 中文工具与引用定位

[原刊参考文献第16条](https://psychiatry-psychopharmacology.com/index.php/pub/article/view/3535)列 Weintraub 等的 **QUIP-RS**（DOI `10.1002/mds.24023`）；四川作者在讨论中称本研究使用英文原版的中文译文。[浙江 Frontiers 原刊](https://www.frontiersin.org/journals/neurology/articles/10.3389/fneur.2021.731552/full)的方法定位 **C-QUIP** 为 Short‑Anytime During PD 筛查版。[中华医学会会议汇编](https://files.sciconf.cn/upload/file/20230511/20230511102936_90827.pdf#page=128)印刷页111，PU‑046 是襄阳团队另一项实际写出 **QUIP-RS** 名称的会议摘要。三者分别处于开发者引用、另一筛查版本、国内应用刊字位置；详见 [来源](sources.json)。

[^shu]: Shu X, Li P, Zou X, Lei L. *Psychiatry and Clinical Psychopharmacology* 2026;36(5):477–486. [DOI 10.65801/pcp.3535 原刊](https://psychiatry-psychopharmacology.com/index.php/pub/article/view/3535)；[原刊表格 PDF](https://psychiatry-psychopharmacology.com/index.php/pub/article/download/3535/2301)。

## 范围与限制

本核对仅限公开印刷字段。四川稿给出的起病年龄条件为低于80岁，当前公开核对范围未确认整个队列的成人下限，故这里仅作刊面复算。比值比的对读以纳入同一完整112人、同样的变量和参考组编码、无权重及通常的单预测变量极大似然模型为前提；不同有效集、权重、重编码或其他估计可以另有结果。2/16 和3/96是条件算术候选，不表示实际分组、原始数据或排版来历。16例代表筛查阳性，并非临床确诊人数。不同测试的 P 值不可直接互代；本稿也不判定工具效度、数据意图或学术不端。公开检索为有界去重，详见 [范围与旧稿记录](prior-checks.json)。
