# 2022 年中国肺癌指南跨语种附查：隐匿癌代码与纳入边界

## 核实的问题

1. **隐匿性癌的代码在 2022 中文版仍写为 Tis，英译版已写为 TX。** [卫健委 2018 年原件](https://www.nhc.gov.cn/yzygj/c100068/201812/a7f5161869164dbb879df3782a144aec/files/1732871422990_49693.docx)、[2018 年指南英译](https://pmc.ncbi.nlm.nih.gov/articles/PMC6433582/)和[卫健委 2022 年中文版第 37 页](https://www.nhc.gov.cn/yzygj/c100068/202204/0c1f7d3aca0545abbeb02030ce255930/files/1732863054387_68585.pdf#page=37)把隐匿性癌列为 **TisN0M0**。[2022 年英文原刊第 191 页](http://article.cjcrcn.org/fileZGAZYJ/journal/article/zgazyj/2022/3/PDF/cjcr-34-3-LungCancer.pdf#page=17)按 [AJCC 第八版分组表](https://doi.org/10.3322/caac.21390)分别为隐匿性癌 **TXN0M0** 与 0 期 **TisN0M0**；[2022 年中文期刊版 §3.2](https://xhyxzz.pumch.cn/cn/article/pdf/preview/10.12290/xhyxzz.2022-0352.pdf#page=12)沿用原文件的 Tis。两套代码代表不同分期类别。
2. **浸润灶恰 5 mm 落在同一英文指南两节的不同侧。** [2022 中文版第 33 页](https://www.nhc.gov.cn/yzygj/c100068/202204/0c1f7d3aca0545abbeb02030ce255930/files/1732863054387_68585.pdf#page=33)及[英文刊 §3.2 的 T1mi](http://article.cjcrcn.org/fileZGAZYJ/journal/article/zgazyj/2022/3/PDF/cjcr-34-3-LungCancer.pdf#page=17)写 **≤5 mm**；[英文刊 §3.1.2 的组织学定义](http://article.cjcrcn.org/fileZGAZYJ/journal/article/zgazyj/2022/3/PDF/cjcr-34-3-LungCancer.pdf#page=16)写 **<5 mm**，与 2018 英译定义相同。[IASLC 多学科分类说明表 3](https://doi.org/10.1200/JCO.2012.46.9270)的界限也是 **≤5 mm**。[三项边界输入](lung-results.json)
3. **PET 部分代谢缓解的两条闭区间门槛在英译变为开区间。** [2022 中文表 1](https://www.nhc.gov.cn/yzygj/c100068/202204/0c1f7d3aca0545abbeb02030ce255930/files/1732863054387_68585.pdf#page=22)及 [2009 PERCIST 表 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC2755245/table/T7/)的部分代谢缓解条件含 **至少 30%、绝对降幅至少 0.8**；[2022 英文原刊表 1](http://article.cjcrcn.org/fileZGAZYJ/journal/article/zgazyj/2022/3/PDF/cjcr-34-3-LungCancer.pdf#page=12)用 **>30% 且 >0.8**，与 2018 英译表相同。以降幅 30%／绝对 1.2 或降幅 40%／绝对 0.8 为例，两版对数值门槛的判定不同。[边界复算](lung-results.json)

## 分期与代谢评价的版本细节

2009 年 PERCIST 的**代谢进展**行与**部分代谢缓解**行采用不同边界：对于已经测量的摄取值增加这条路径，表 7 的代谢进展用了严格大于 30%、严格大于 0.8；[2016 年 Practical PERCIST 说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC4976461/)在该路径用了含等号的下限。2022 中文表 1 把增加和下降两方向均列为含等号；2022 英译均列为严格大于。因此对于**减幅**可以把英译与原版直接对照；对**增幅**应区分 2009 表格、2016 说明和两种译文。

[原件清单](lung-fields.json)固定国家卫健委 2018 Word、2022 中文 PDF 与 CJCR 英文原刊 PDF 的定位和 SHA-256；另列 2018 英译与 AJCC／PERCIST 原始出处。运行 `python verify_lung.py`，或用 `python verify_lung.py --verify` 验证三版原件（需 Poppler）；可添加 `--directory 本地原件目录`。2026-12-18 按两份指南题名和 DOI 加“勘误／5 mm／PERCIST／TX／Tis”等词检索，结果包括上述指南和标准，所见结果中未检出逐项解释本版三处差异的公开勘误。

## 证据边界与说明

阈值比较只涉及所引文字及精确构造的数值；完整的组织学与 PET 评价还有其他条件。各问题分别对应 2018／2022 年发布文本与所引标准，不对当前临床实践、病例处置或作者动机下结论，也不主张穷尽既有公开评论。
