# 香港成人 RBMT-3：摘要敏感度、相关 P 值与诊断组分母

## 已核对的刊载差异

1. **摘要和作者本结果给两个相同分界配了对调的敏感度。** 正式摘要和作者本摘要依次把 **41.5／102.5／131.5** 配为 **73%／100%／94.1%**；作者本结果和表5依次为 **94.1%／100%／73%**。中间一项 **102.5→100%** 在三处一致。[NLM 正式摘要][nlm]；[作者本摘要][p1]、[结果][paper]、[表5][p32]
2. **痴呆组 RBMT-3 与 MoCA 的同一个偏相关有两个 P 值。** 作者本结果给 **r=.636、P=.006**；表4同一组同一对量表给 **r=.636、双侧 P 显示为 .000**，按表脚即 **P<.001**。以29人、控制年龄和教育、普通双侧偏相关检验计算，显示 r 给 **P≈.000363065**，三位 r 的舍入区间给 **约 .000358006–.000368186**。[作者本结果][paper]、[表4及表脚][p31]
3. **MCI 风险组与健康对照的十行 ROC，在两列分别按37人和34人闭合。** 表5这组比较的“敏感度”十行对应健康对照 **37人**，“特异度”十行对应 MCI 风险组 **34人**。例如 **131.5** 行的 **73%／50%** 对应 **27/37、17/34**。随印列分界增大，左列递减或持平，右列递增或持平。[作者本表1][p27]、[表5][p32]
4. **同一评分者 ICC 在摘要为 0，作者本结果为 .924。** 正式摘要及作者本摘要的该量同标为 **ICC(3,1)=0**；结果段印 **.924**。其余两项各为 **.997**（评分者间）和 **.990**（平行版本），跨段同值。[NLM 正式摘要][nlm]；[作者本摘要][p1]、[结果][paper]

## 范围与复算

Fong 等香港版 Rivermead Behavioural Memory Test 第三版在《Neuropsychological Rehabilitation》2017 年在线发表、2019 年编卷。核查正文、表4和表5来自香港理工公开收藏的**已接受作者稿**；比较对象为至少60岁的成人，组别是 MCI 风险 **34人**、轻至中度痴呆 **29人**、健康对照 **37人**。MCI 风险标签与确诊MCI分开。[正式摘要][nlm]；[香港理工大学书目][institution]；[作者本方法与表1][paper]

- **偏相关正对照。** 同表其余五个 `r/P` 对，以各行样本数、两项协变量和刊印精度计算，P 舍入窗口均相容。[表4][p31]
- **两列比例。** 将表5的整数和一位小数分别按其显示精度处理。若从1至37枚举一整列共同分母，左列唯一候选为37，右列唯一候选为34。若约定分数较低的 MCI 风险组为阳性，通常的经验率在同一分界下会把两列读成相反顺序；刊表数字也可对应另一种阳性类别约定。[作者本结果][paper]、[表5][p32]

运行 `node verify.js | diff - results.json` 可复算。另附[输入](inputs.json)、[出处和定位](sources.json)、[去重记录](prior-checks.json)。

[nlm]: https://pubmed.ncbi.nlm.nih.gov/28051902/
[institution]: https://research.polyu.edu.hk/en/publications/the-clinical-utility-reliability-and-validity-of-the-rivermead-be/
[paper]: https://ira.lib.polyu.edu.hk/bitstream/10397/97325/1/Fong_Clinical_Utility_Reliability.pdf
[p1]: https://ira.lib.polyu.edu.hk/bitstream/10397/97325/1/Fong_Clinical_Utility_Reliability.pdf
[p27]: https://ira.lib.polyu.edu.hk/bitstream/10397/97325/1/Fong_Clinical_Utility_Reliability.pdf#page=27
[p31]: https://ira.lib.polyu.edu.hk/bitstream/10397/97325/1/Fong_Clinical_Utility_Reliability.pdf#page=31
[p32]: https://ira.lib.polyu.edu.hk/bitstream/10397/97325/1/Fong_Clinical_Utility_Reliability.pdf#page=32

## 边界

摘要与作者本是可见的不同出版载体；此处不把作者本逐字外推到出版社正文。ROC 复算检验固定分母、普通未加权比例及类别解释，不识别软件实际编码。偏相关复算以表头人数等于有效人数、两项协变量和通常双侧 t 检验为条件。这些分界只用于定位纸面字段，不构成筛查建议。有限公开检索未见本报告四处字段的在先核查或确切勘误，不能保证首发，也不能单据刊载差异判断原始分析、人员或意图。
