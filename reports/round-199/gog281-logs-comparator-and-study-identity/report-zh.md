# GOG 281/LOGS：低级别浆液性卵巢癌随机试验的对照和引文身份核查

## 已核实的问题

1. **《中国癌症防治杂志》共识把含内分泌与化疗的整个标准对照写成“化疗组”。** 2025 年刊本印16页 §7.2.3 的 GOG 281 段列出研究者可选的五种方案，随后把中位无进展生存期（PFS）**13.0／7.2 月、HR .48、P＜.0001** 的比较对象称为化疗组。实际所引的会摘与后来 *Lancet* 母试验均以**研究者选择的标准治疗**为对照：两项内分泌、三项化疗。**7.2 月是混合标准治疗臂 130 人的中位数。** [共识印16页][cn] · [［58］实际会摘][esmo] · [2022 年完整试验正式摘要][lancet]。
2. **同一共识的［58］把 2019 年会摘著录为 2024 年。** 印20页的作者、题名与卷 **30** 对应 *Annals of Oncology* **2019 年 10 月**第 30 卷增刊 5、LBA61（v897–v898，DOI **10.1093/annonc/mdz394.058**）。共识书目印 2024，较相应出版年晚 **5 年**。后来同试验 *Lancet* 原刊另为 2022 年。[原参考文献［58］][cn58] · [正式年卷题录][oup] · [Lancet/NLM 著录][lancet]。
3. **《Future Oncology》2025 年综述把 GOG‑281 写作 NRG‑GY004。** 出版社可见段落用括号把它们并列；NRG 官方项目将两者分别列入 **GOG‑0281**（GOG 281/LOGS，**NCT02101788**）与 **NRG‑GY004**（**NCT02446600**）。前者是复发低级别浆液性卵巢癌的两臂 260 人研究；后者是复发铂敏感卵巢癌的三臂比较，正式摘要列 565 名合格随机者。[综述正式刊字][future] · [NRG 的 GOG‑0281][nrg281] · [NRG 的 NRG‑GY004][nrg004] · [GY004 正式试验摘要][jco004]。

## 国内引文与统计口径

| 证据载体 | 对照和人群 | 原刊值 |
|---|---|---|
| 国内共识印16页、［58］ | 先列五种标准治疗选项，结果句称“化疗组”；引文写 Ann Oncol 2024 卷30 | 260 人；PFS 13.0／7.2 月，HR .48，P＜.0001 |
| *Annals of Oncology* ESMO 2019 LBA61 | 研究者选择标准治疗；早期报告 | 260 人；PFS 13.0／7.2 月，HR .48［.36，.64］，P＜.0001 |
| *Lancet* 2022 试验正式摘要 | 按研究者预定的五种标准治疗之一列对照，主要 PFS 为研究者评审的意向治疗分析 | 130／130 人；101／116 个 PFS 事件；PFS 13.0［9.9，15.0］／7.2［5.6，9.9］月，HR .48［.36，.64］ |

共识还将该队列描述为“一线含铂方案化疗后进展”。2022 年试验纳入规则是既往至少一种含铂方案、既往方案总数不限。[共识印16页][cn] · [LBA61 Methods／Results][esmo] · [Lancet Methods][lancet]。

原刊随机分母给出 **101／130＝77.69%** 与 **116／130＝89.23%**，分别复得 78% 和 89%，两臂事件合计 **217**。会摘的客观缓解率按曲美替尼／标准治疗为 **26.2%／6.2%**。按相同 130／130 分母和一位小数舍入，唯一相容整数是 **34／8**；未调整列联表得到优势比 **5.4010**，常规对数 Wald 95% 区间 **［2.3901，12.2052］**，与会摘 **5.4［2.39，12.21］** 的精度相容。该项用作两臂与小数位对应的独立复算，不将它与 PFS 风险比混同。[会摘数据][esmo] · [试验作者在 SGO 的结局分列][sgo]。详细数字及源码见 [evidence.json](evidence.json) 和 [reproduce.py](reproduce.py)。

## 旧案与公开更正

固定审阅点 `e7fcf3b477a0a7e3fe1aed81420707d928e282b6bbc34686760de97ba9f42be2`，完整 8,999 路径。实读 R183 浆液性卵巢肿瘤术前诊断、R185 初治 GOG‑111／OV10／ICON3、R161 早期术后辅助、R100 一线 PARP、R85 二次减瘤主稿；精确试验、出版物与字段分别核对。另已实读并排除 R134 的 Merkel 母案及 R176 的 EORTC 26101 母案，二者未进本案。

按国内 DOI、相关句、GOG 281 两版 DOI、综述 DOI 加两个 NRG 代码，在正式期刊/NLM题录、PubPeer、Retraction Watch、Blacklight、ScienceAudit、Metascience Observatory 的公开可检索页查重。本次可见资料包括准确描述标准治疗的转引和已发布的同期评论，未定位上述目标出版物所列具体标签及著录的正式勘误或专门核查。

[cn]: https://www.ddzxhospital.com/library/up_f/file/20250725/202507251042523414.pdf#page=6
[cn58]: https://www.ddzxhospital.com/library/up_f/file/20250725/202507251042523414.pdf#page=10
[esmo]: https://www.annalsofoncology.org/article/S0923-7534%2819%2960418-7/fulltext
[oup]: https://academic.oup.com/annonc/article/30/Supplement_5/mdz394.058/5578173?searchresult=1
[lancet]: https://pubmed.ncbi.nlm.nih.gov/35123694/
[future]: https://www.tandfonline.com/doi/abs/10.1080/14796694.2025.2582805
[nrg281]: https://www.nrgoncology.org/Clinical-Trials/Protocol/gog-0281/
[nrg004]: https://www.nrgoncology.org/Clinical-Trials/Protocol/nrg-gy004/
[jco004]: https://pubmed.ncbi.nlm.nih.gov/35290101/
[sgo]: https://www.sgo.org/news/trametinib-versus-standard-of-care-in-patients-with-recurrent-low-grade-serous-ovarian-cancer-gog-281-logs-david-m-gershenson-md/

## 解释边界

仅核公开成人临床汇总和刊字。母试验正文与会摘入口后来遇到访问问题，后续访问和等价入口保持停止，使用先获的正式公开文本。共识的一线措辞可描述复发背景，不当成其断言每名参与者此前只有一线。整体对照的估计不能直接分派给某个化疗或内分泌选项，两个独立试验的结果也不能互替。差异定位到刊载标签或著录，不证明原始结果被修改、不推定作者意图，不构成治疗建议。公开网页查重有范围上限。
