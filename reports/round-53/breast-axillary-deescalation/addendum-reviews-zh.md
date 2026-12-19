# 第五十三轮补证：SOUND、INSEMA、BOOG 的综述转引

## 核查发现

1. ***Cancers* 综述 §3.4.1 将 SOUND 的两个分析组对换。** 综述将 708 人列为省略前哨结活检，697 人列为活检；试验正式原刊分别为 **697、708**，都合计 1,405。五年无远处病变生存率仍按原来的组序 **98.0%、97.7%**。[综述 §3.4.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13858774/#sec3dot4dot1-cancers-18-03787)；[SOUND 原论文](https://jamanetwork.com/journals/jamaoncology/fullarticle/2809872)。
2. **同一综述的 INSEMA 超声一格写为 No；试验作者的入选表明确列临床及超声两层。** 原协议修订版对临床与超声均阴性者入选；临床阴性、超声可疑者需取样阴性。这个要求与 SOUND 的具体门槛是否完全相同是另一问题。综述结论又把各指南统称为对这类人群实施活检；更早的 [ASCO 2025 原指南](https://ascopubs.org/doi/full/10.1200/JCO-25-00099) 已在推荐 1.1 给出选择性例外。[综述表1及结论](https://pmc.ncbi.nlm.nih.gov/articles/PMC13858774/)；[INSEMA 研究者方案入选栏](https://pmc.ncbi.nlm.nih.gov/articles/PMC5357224/#s2)。
3. **另一国际综述把 BOOG 2013‑08 的六个事件构成比例排在跨试验复发栏。** 综述的六个百分数逐项配对为 59 或 88 个事件中的 **9、3、14** 与 **8、8、26**。AACR 同会发布的患者层区域复发比例另为 **0.5%、1.2%**，且五年区域无复发生存为 **96.6%、94.2%**。[World Journal of Oncology 表2正式 HTML](https://wjon.elmerpub.com/tables/wjon2776t.htm)；[会议报道所列事件和分析对象](https://www.onclive.com/view/sentinel-lymph-node-biopsy-omission-shows-feasibility-in-select-hr-breast-cancer)；[AACR 同会发布](https://www.aacr.org/about-the-aacr/newsroom/news-releases/sentinel-lymph-node-biopsy-may-be-safely-omitted-in-some-patients-with-early-stage-breast-cancer/)。

## 分母复算

以活检在前、省略在后，出版 HTML 分别写局部复发 15.3%／9.1%，区域复发 5.1%／9.1%，远处转移 23.7%／29.5%。在会议报道所列事件数 59／88 内，对各百分数枚举整数分子并四舍五入到一位小数，每格得到唯一解。保持这些分子，若只作为数值对照改用同一报道的患者数 748／824，所得六个百分数逐项与表列不同。AACR 发布的 1,574 人（749／825）又与会议报道的 1,572 人属于两份对外版本。AACR 的区域无复发生存是包含区域复发或死亡的时间到事件估计；它与各方式的患者复发率、六格事件构成均分列。

[聚合输入](review-denominator-inputs.json)保存两出版文件的链接和校验值、以及资料的分母与组别；下载原文件同名保存在同目录后可另加 `--sources .` 核对两处刊载。运行 `python verify-review-denominators.py | cmp - review-denominator-results.json` 比对[输出](review-denominator-results.json)。本页与[第五十三轮国内证据主报告](report-zh.md)配套，以国际综述作为转引口径的额外校准。

## 资料范围

原文核实截至 2026-12-19；对 DOI 10.3390/cancers18233787、10.14740/wjon2776 和具体措辞查公开期刊勘误与同行讨论。已发表的原试验和指南内容不是本轮首次发现，本页新增为两综述的具体组别、入选栏和分母的逐项对应。INSEMA 与 SOUND 的入选影像流程有差别，原研究者的规则支持存在超声评估，不能据此宣称其与 SOUND 方案完全相同。ASCO 例外仅限原推荐定义的选择性人群和照护条件，不是所有早期患者。BOOG 的整数只表示会议报道的事件栏与百分数相容，不作为独立病人或最终发表原始记录。WJO 版面核对限出版 HTML。材料不支持推断编辑动机或个体治疗决策。
