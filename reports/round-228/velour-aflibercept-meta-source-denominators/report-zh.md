# 阿柏西普结直肠癌 Meta 分析：三处原始文献与分析人群

## 核实的问题

1. **讨论的 1,226 人来自 [12] VELOUR，句中所引 [15] 是日本 16 人Ⅰ期研究。** [童秀萍等，《世界华人消化杂志》2020](https://www.wjgnet.com/1009-3079/full/v28/i1/18.htm)讨论将Ⅲ期随机研究归给 Yoshino 等 [15]，并列中位总生存 **13.50／12.06 月**、中位无进展生存 **6.90／4.67 月**和客观缓解 **19.8%／11.1%**。[15] 正式原刊是 [Yoshino 一期试验](https://link.springer.com/article/10.1007/s10637-012-9895-6)，成人入组下限20岁，入组16人；整组数值逐项对应同篇书目 [12] 的 [Van Cutsem 等 VELOUR](https://ascopubs.org/doi/abs/10.1200/JCO.2012.42.8201)，两组随机 **612／614**。[FDA 正式统计审评](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2012/125418Orig1s000StatR.pdf)。
2. **表1、表2的 [7] 为单臂49人，国内表列随机两组各522人。** [Chibaudel 等正式原刊](https://www.spandidos-publications.com/10.3892/ijo.2019.4709)的 GERCOR VELVET 是前瞻性单臂Ⅱ期研究，纳入≥18岁，共 **49** 人，**48** 人可评价应答。[国内表1](https://www.wjgnet.com/1009-3079/full/v28/i1/18-T1.htm)；[国内表2](https://www.wjgnet.com/1009-3079/full/v28/i1/18-T2.htm)。
3. **表2的 [9] 两组为175／175，Li 等原刊为223／109。** [Li 等 AFLAME 原刊](https://www.futuremedicine.com/doi/pdf/10.2217/fon-2017-0669#page=9)结果明确随机 **223／109＝332**，入组≥18岁；表2同一引用列 **175／175＝350**。[国内表2](https://www.wjgnet.com/1009-3079/full/v28/i1/18-T2.htm)；[Li 等原刊 Methods](https://www.futuremedicine.com/doi/pdf/10.2217/fon-2017-0669#page=2)。

## 核对方式

逐项读国内正文、表1／2和文末 [7]、[9]、[12]、[15]，按 DOI 对回四篇出版物。VELOUR（NCT00561470）与 AFLAME（NCT01661270）各对应独立的随机人群；[FDA临床审评](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2012/125418Orig1s000MedR.pdf#page=63)记录前者两臂成人年龄范围。中文讨论的 OS、PFS 和客观缓解率共六个数值，以及对应的 OS／PFS 风险比和区间，可直接与 VELOUR 作者摘要对读。复算脚本 `node verify.mjs` 核对数值签名、组别加总及应答分析集的区分；出处另列于 [来源清单](sources.md)。

## 边界

三项只核引用身份、研究设计、公开成人群体计数和已刊疗效汇总；未读取患者级资料、图、临床操作或剂量。没有从 WJG 表2重算其合并疗效，亦不从发表差异推断意图。既有索引核查及已知更正范围见 [查重记录](prior.json)。
