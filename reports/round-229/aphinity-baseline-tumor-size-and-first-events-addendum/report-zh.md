# APHINITY 首报补证：病理直径与首次 iDFS 事件

## 核实的问题

1. **北大肿瘤医院报道将直径＜1 cm 写为排除；FDA 已分析人群有 272 人。** [《全球肿瘤快讯》会讯，研究细节](https://www.bjcancer.org/Hospitals/Journals/ArticleIndex/4725)将直径＜1 cm 的受试者列在研究入组范围外。[FDA 审评表13](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2017/125409Orig1s118.pdf)列出病理直径＜1 cm 者：淋巴结阴性 **58／60** 人、阳性 **86／68** 人，两臂分别 **144／128** 人。作者 [LBA500](https://ascopubs.org/doi/10.1200/JCO.2017.35.18_suppl.LBA500)及 [EMA 审评方案 A](https://www.ema.europa.eu/en/documents/variation-report/perjeta-h-c-002547-ii-0034-epar-assessment-report-variation_en.pdf)另列早期高危 T1b、淋巴结阴性可入的条件。
2. **另一篇报道的 171／210 是首次复合终点事件，其中死亡作为首项事件的有 28／26。** [《全球肿瘤快讯》研究编译页](https://www.bjcancer.org/Hospitals/Journals/ArticleIndex/4865)用“疾病复发”标这组数字；[FDA 审评表19](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2017/125409Orig1s118.pdf)分列远处复发 **112／139**、局部区域复发 **26／34**、对侧乳腺癌 **5／11**、以死亡为首项事件 **28／26**，四项相加正好 **171／210**。[同院会讯](https://www.bjcancer.org/Hospitals/Journals/ArticleIndex/4725)以浸润性乳腺癌发生状态表述 **94.1%／93.2%**，这对数值在 [LBA500](https://ascopubs.org/doi/10.1200/JCO.2017.35.18_suppl.LBA500)明确列为三年 iDFS。

## 原始口径与复算

试验编号 **NCT01358877**；下文两臂为帕妥珠单抗联合组／安慰剂联合组。FDA 审评的成人分析年龄为 **18–86 岁**。试验首报随机 **2,400／2,405** 人、监管意向治疗分析 **2,400／2,404** 人：[LBA500 Results](https://ascopubs.org/doi/10.1200/JCO.2017.35.18_suppl.LBA500)；[FDA 参与者流转及表7](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2017/125409Orig1s118.pdf)。

EMA 记载：病理淋巴结阴性时，方案 A 起初允许直径 **＞0.5 cm、≤1 cm** 且附加规定高危特征的患者；淋巴结阳性另行列规则。该资格条款与 FDA 表13的实际病理分层分别核对。[EMA Eligibility](https://www.ema.europa.eu/en/documents/variation-report/perjeta-h-c-002547-ii-0034-epar-assessment-report-variation_en.pdf)；[NICE 审评第3章](https://www.nice.org.uk/guidance/ta569/chapter/3-Committee-discussion)。两类复发作为首次事件合计 **138／173**；它只是 FDA 表19的类别加总。复验入口为 `node verify.mjs`，精确出版位置见 [来源清单](sources.md)。

## 已有工作和界限

[仓内第50轮](../../round-50/her2-adjuvant-endpoints/report-zh.md)已核 8 年更新的国内共识措辞。本补证只增加 2017 年两篇国内专业资讯、FDA 的实际病理分层及首次事件组成，不重做先案或推断作者意图。FDA 首次事件类别计数不等于各时点所有复发的累计人数。公开查重的范围及受限路线见 [查重记录](prior.json)。
