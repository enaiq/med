# BR.21：年龄交互、总生存分组与引文身份

## 已核实的刊载差异

1. **中国临床肿瘤学会刊登的授权节选将年龄界写成“>70岁”，并把两项 P 值连到厄洛替尼使用者的老年与年轻比较。** 所引 Wheatley–Price 的 BR.21 正式二次分析划为 **≥70 岁（163 人）**与 **<70 岁（568 人）**；PFS 的 **.77** 和 OS 的 **.31** 分别是年龄与随机治疗的**交互检验**，比较的是两年龄层的随机治疗效应。[CSCO「2．厄洛替尼」L126、正文 [30]][CSCO]；[作者 2008 年摘要，Methods／Results][AGE]。
2. **美国 NCI 的 PDQ 将总生存 6.7／4.7 月分别写给“既往两种化疗方案／既往含铂化疗”人群。** 所引 [14] 的首报在同一摘要写明：**49%／93%** 是这两种既往治疗特征的全试验比例，**6.7／4.7 月**是**厄洛替尼／安慰剂**随机两臂的中位总生存。CSCO 同段也按这两个随机臂刊载中位数。[NCI PDQ，Erlotinib 证据段 L2641–2643、[14]][NCI]；[Shepherd 等 2005 年首报][MAIN]；[CSCO 同段总体结果][CSCO]。 同段“两项随机安慰剂对照试验”句所列的 [14] 与 [15] 分别是 **同一 BR.21** 的[首报][MAIN]和[生活质量分析][QOL]，见 [PDQ 书目 L3021–3022][NCI]。

## 交叉复核

BR.21 的登记号为 `NCT00036647`，登记年龄下限 18 岁。二次分析的年龄层分组为 **112／51** 与 **376／192**，按臂相加为 **488／243**，与首报母试验的 **731 人**闭合。[正式登记][REG]；[年龄二次分析][AGE]；[日本 PMDA，BR.21 表][PMDA]。CSCO 页面明确标为《中华肿瘤杂志》文章的授权节选。[节选页说明][CSCO]；[作者机构正式书目][CNMETA]。

## 复核范围

国内刊字核查限于获授权的网页节选；年龄等于 70 岁的人数、患者级结果与临床实施属于本轮证据范围之外。固定审阅树与在先公开检索见 [evidence.json](evidence.json)。复算：`python3 verify_br21.py`。

[CSCO]: https://www.csco.org.cn/cn/ncontent.aspx?oid=6723
[CNMETA]: https://med.tongji.edu.cn/info/1408/8178.htm
[AGE]: https://ascopubs.org/doi/abs/10.1200/JCO.2007.15.2280
[NCI]: https://www.cancer.gov/types/lung/hp/non-small-cell-lung-treatment-pdq
[MAIN]: https://pubmed.ncbi.nlm.nih.gov/16014882/
[REG]: https://www.anzctr.org.au/Trial/Registration/TrialReview.aspx?id=297&isClinicalTrial=True
[PMDA]: https://www.pmda.go.jp/PmdaSearch/iyakuDetail/ResultDataSetPDF/530191_4291016F3031_1_02#page=5
[QOL]: https://ascopubs.org/doi/10.1200/JCO.2006.05.8073
