# RTOG 9003：终刊摘要的随机叙述与正文分析人数

## 已核刊载差异

1. **2014 年终刊摘要将 1,076 人紧接“were randomized”的四组叙述；正文将同一数字列为排除后的最终分析人数。** 正文记录入组 1,113 人，排除 37 人（撤回同意 1、资格不符 33、缺随访 3），余 1,076 人参加该次分析。美国正式登记的实际入组字段同为 1,113。[2014 年原刊摘要及 Results](https://www.sciencedirect.com/science/article/pii/S0360301613036833) · [NCT00771641](https://clinicaltrials.gov/study/NCT00771641)

## 两个版本与国内实引

| 刊载 | 入组字段 | 分析字段 | 国内正式引用 |
|---|---:|---:|---|
| Fu 等，2000 首报 | 1,113 | 1,073 可作结局分析 | 《中华放射肿瘤学杂志》2019 共识参考文献 [21] |
| Beitler 等，2014 终刊 | 1,113 | 1,076 终期分析 | 《Journal of Xiangya Medicine》2022 参考文献 [10]，引言明确为 2014 年更新报告 |

[首报作者摘要](https://pubmed.ncbi.nlm.nih.gov/10924966/) · [终刊原文](https://www.sciencedirect.com/science/article/pii/S0360301613036833) · [《中华放射肿瘤学杂志》2019](https://cs.medjournals.cn/article/en/doi/full/10.3760/cma.j.issn.1004-4221.2019.09.001) · [《Journal of Xiangya Medicine》2022](https://jxym.amegroups.org/article/view/8169/html)

登记列出 18 岁及以上的成年人资格。两条国内引文分别对应首报与终刊；湘雅刊文另有独立研究本身的队列，本文只核其所引的 RTOG 原刊版本。

## 复验

`node verify.mjs` 从 `evidence.json` 对照原刊摘要和正文中的数字角色，复算 1＋33＋3 与 1,113−37，区分首报和终刊分析集。参考输出为 `results.json`；重复检查覆盖见 `prior-check.md`。

## 边界

这里的差异是同文摘要把分析人数接在随机叙述后，正文另外给出完整入组与分析分流；不能从该语法单独重建全体实际随机化流程。实际入组与年龄资格取自登记，未判断个体资料。两篇国内期刊只作引文正控，首报和终刊的分析人数差不是独立错误。记录只支持刊载口径比较，不支持判断临床实施、疗效或作者意图；公开先例检索有覆盖边界。
