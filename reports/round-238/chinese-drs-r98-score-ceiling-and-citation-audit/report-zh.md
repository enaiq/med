# 中文 DRS‑R‑98：卒中综述表2的总分上界与引文切点

## 首要观察

1. **中国团队的卒中谵妄综述在同一 DRS‑R‑98 表行写 13 个严重度计分单元各 0–3、3 个诊断计分单元各 0–2，同时列总分 0–46。** 按该行所列加法构成，总上界至多 **13×3＋3×2＝45**。原开发论文列严重度上界 **39**、总分上界 **46**。[Hao 等，正式刊版 p.6 表2](https://public-pages-files-2025.frontiersin.org/journals/neurology/articles/10.3389/fneur.2025.1664070/pdf#page=6)；[Trzepacz 等，原开发论文 Methods](https://psychiatryonline.org/doi/abs/10.1176/jnp.13.2.229)
2. **该综述正文随黄等原验引用列 89.3% 与 96.8%，表2另写阳性栏 ≥15。** 黄等正式摘要公开索引把这对敏感性、特异性与 **总分切点 15.5** 并列。[Hao 等，正文及［51］](https://www.frontiersin.org/journals/neurology/articles/10.3389/fneur.2025.1664070/full)；[黄等，正式公开摘要索引](https://pubmed.ncbi.nlm.nih.gov/19059519/)

## 构成与总分为何分开

Hao 等的表2把严重度和诊断两部分相加。按其逐部分说明，严重度至多 **39**，诊断部分至多 **6**；这与同一栏列出的 **46** 相隔 **1 分**。原开发论文的两个上界相减则给诊断部分 **7**。由原量表开发者参与的 Ryan 等成人急性医院研究以量尺构成文字列诊断计分单元的上界可为 **2 或 3**，总上界为 **46**。在三个单元且每个上界取 2 或 3 的条件下，和为 7 的无序上界组合唯一是 **2、2、3**。这解释了源量尺的总上界如何闭合。[Hao 等，表2正式文本](https://www.frontiersin.org/journals/neurology/articles/10.3389/fneur.2025.1664070/full)；[Trzepacz 等，正式原刊](https://psychiatryonline.org/doi/abs/10.1176/jnp.13.2.229)；[Ryan 等，BMJ Open / Methods](https://bmjopen.bmj.com/content/3/1/e001772)

## 实际引文的字段

Hao 等正文［51］明确指向 Huang、Lee、Lai 等的《Comprehensive Psychiatry》中文验证，2009 年 50(1):81–85，DOI **10.1016/j.comppsych.2008.05.011**。表2的 ≥15 属于综述栏；15.5 和 **89.3%/96.8%** 属于被引中文验证的公开摘要。因而可定位三种字段各自的出处。[Hao 等，正文、表2及参考文献［51］](https://www.frontiersin.org/journals/neurology/articles/10.3389/fneur.2025.1664070/full)；[Huang 等，正式公开索引](https://pubmed.ncbi.nlm.nih.gov/19059519/)

## 复核与证据边界

运行 `node verify.js | diff - results.json`；见[聚合输入](inputs.json)、[原刊定位](sources.json)、[查重记录](prior-checks.json)。

加法界是表2文字的必要条件。2、2、3 是与已发表构成和总界相容的聚合解释，不判断综述实际写错了哪一栏，也不给出施测规则。切点仅作正式文字与引文定位；未据摘要重估诊断性能或断言 ≥15 能沿用 15.5 的表现。黄等访问受限材料及其他门后内容未纳。本篇不评临床适用性或作者意图；公开查重覆盖有限。
