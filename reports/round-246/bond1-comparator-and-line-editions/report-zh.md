# BOND‑1：随机对照臂与综述线别的两个版本

## 核实的问题

1. **《实用肿瘤杂志》把 BOND‑1 的对照写作“化疗”。** [董茜等 2019 年综述](https://html.rhhz.net/syzlzz/html/138482.htm)写“Cet联合伊立替康较化疗”，并列应答率 **22.9%／10.8%**、进展时间 **4.1／1.5 月**和总生存 **8.6／6.9 月**。该句实际引文 [34] 的[随机报告](https://pubmed.ncbi.nlm.nih.gov/15269313/)与 [FDA 历史标签表](https://www.accessdata.fda.gov/drugsatfda_docs/bla/2004/125084_ERBITUX_PRNTLBL.PDF#page=5)均列出：**联合臂 218 人，对照为西妥昔单抗单药 111 人**。
2. **《世界华人消化杂志》两种发布载体对 BOND‑1 的线别写法不同。** [2010 年整期印版](https://storage.wjgnet.com/ejournals-1009-3079/WCJDv18i17.pdf#page=73)第 1.2.2 节标题为二线，段内把该试验称为“一线治疗CRC的代表性临床试验”；[同文正式 HTML](https://www.wjgnet.com/1009-3079/full/v18/i17/1804.htm)在这一处写“二线治疗”。两种载体均列既往含伊立替康治疗失败、218／111 人；[原试验](https://pubmed.ncbi.nlm.nih.gov/15269313/)比较的是既往含伊立替康治疗期间或之后进展的患者。

## 对读依据

- **实际引文及句法：**《实用肿瘤杂志》2019;34(2):99–105，DOI 10.13267/j.cnki.syzlzz.2019.02.001，“三线靶向治疗”段（L90–91），前句分别使用 Cet 与“化疗”描述联合方案；目标句以“较化疗”指比较对象。其参考文献 [34]（L142）直接列 Cunningham 等，`NEJM` 2004;351(4):337–345，DOI 10.1056/NEJMoa033025。
- **载体定位：** 王玉、方明治、金黑鹰《表皮生长因子受体靶向治疗结直肠癌的临床进展》，《世界华人消化杂志》2010;18(17):1804–1809，DOI 10.11569/wcjd.v18.i17.1804。整期 PDF 第 73 页（印页约 1806，L2761）与正式 HTML 第 1.2.2 节（L175）对读。印版书目 [18] 明列 Cunningham 等的同一 NEJM 原报告。
- **随机臂与数值正控：** [Cunningham 等原始摘要](https://pubmed.ncbi.nlm.nih.gov/15269313/)的两组为西妥昔单抗与伊立替康联合 218、西妥昔单抗单药 111，共 329。根据 [FDA 2004 年历史标签](https://www.accessdata.fda.gov/drugsatfda_docs/bla/2004/125084_ERBITUX_PRNTLBL.PDF#page=5)，全体年龄 26–84 岁；Table 1、2 并列同一组名。从原刊顺序对读，ORR 22.9%／10.8%（P=0.007）、中位 TTP 4.1／1.5 月（P<0.001）、中位 OS 8.6／6.9 月（P=0.48）；2019 综述所给 TTP P<0.01 是与原报告相容的上界。

## 复核和排重

- 运行 `python3 verify_bond1.py`，对照 [evidence.json](evidence.json) 中的组别与刊数字。固定库 `5c19a09d2577937b0c84cbbe0ad47dbd9cb90e0c291e69c440dd7399da4a86d6`，完整树 10,881 项；实读 R7 西妥昔单抗 β、R190 FIRE‑3／CALGB 80405、R195 TRIBE／TRIBE2、R209 BOND‑2／PACCE、R242 CONCUR 及 R245 TERRA，按 DOI、比较臂和字段区分。BOND‑2 的 43／40 人和该案勘误是独立母试验。
- 用原始 DOI、两中文刊 DOI、刊题及争议原词，加勘误、PubPeer、Retraction Watch、Academic Audit 等查公开索引。

## 限界

印版与网页仅按实际所见措辞分别记载，不判断更改时间；网页写“二线”也不证明所有原试验患者都处于严格同一治疗线。FDA 历史文件只作成人范围和组别核对。本报告不涉及原始数据、意图或临床建议，公开索引核查也不等于完整查重；受限材料和 Blacklight CSV 保持排除。
