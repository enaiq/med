# APOLLO：医保公示申报与作者原刊的试验期别

## 核实事项

**强生制药有限公司 2024 年医保药品目录调整公示材料将 APOLLO 列为 II 期；试验作者首报及延长随访均列为 III 期。** 申报“试验类型5”载成人骨髓瘤 APOLLO 共 **304 人**，按 DPd／Pd 两臂为 **151／153**，与两篇作者报告逐臂一致。原试验登记号 **NCT03180736**。[企业申报公示 PDF 第8页](https://www.nhsa.gov.cn/attach/Ypsn2024/YPSW202400034/YPSW202400034.pdf#page=8) · [2021 年作者首报](https://pubmed.ncbi.nlm.nih.gov/34087126/) · [2023 年作者延长随访](https://pubmed.ncbi.nlm.nih.gov/37793772/)。

## 出处与复算

《中华血液学杂志》2026 年首次复发指南也把 APOLLO 标为 **Ⅲ期**。企业名称见公示封面；作者首报与延长随访是同一随机试验的两篇出版记录。运行 `node verify_apollo.js` 可核两臂 **151＋153＝304** 与三个出处的期别。[国内正式期刊](https://pmc.ncbi.nlm.nih.gov/articles/PMC13103607/) · [企业署名封面](https://www.nhsa.gov.cn/attach/Ypsn2024/YPSW202400034/YPSW202400034.pdf#page=1) · [证据与固定版本查重](evidence.json)。

## 范围

公示文件是企业递交的材料，并非同行期刊或医保局审评决定。本件限同一成人试验的公开期别与随机人数，差异不用于推断形成经过、研究不端或临床决策。
