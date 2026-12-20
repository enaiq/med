# ORIENT‑1：同一综述表的登记号与 PFS 中位数

## 核实问题

1. **ORIENT‑1 行所列登记对应另一种淋巴瘤及另一种药物。** Huang 等《Journal of Hematology & Oncology》2025 年综述表 8 在 **复发／难治经典型霍奇金淋巴瘤、信迪利单抗、96 人**的 ORIENT‑1 行填 **NCT05498259**。该登记的原题为奥布替尼联合 R‑CHOP 样方案用于初治非 GCB 型弥漫大 B 细胞淋巴瘤；信迪利 ORIENT‑1 首报、作者随访及登记均为 **NCT03114683**。[综述表 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC12661887/#Tab8)；[所填登记](https://clinicaltrials.gov/study/NCT05498259)；[ORIENT‑1 登记](https://clinicaltrials.gov/study/NCT03114683)；[Lancet Haematology 首报](https://pubmed.ncbi.nlm.nih.gov/30612710/)。
2. **同一行 PFS 中位数为 8.6 个月，所列区间为 14.4–22.3 个月。** 原作者 2020 ASCO 摘要 8034 的 2019‑09‑30 截止、独立评审 PFS 为 **18.6［14.4，22.3］个月**，与综述相差 **10.0 个月**。同一会议摘要中的两年 OS **96.3%［88.9%，98.8%］**与综述完全相同，构成同一随访的对照。[作者原会摘](https://ascopubs.org/doi/10.1200/JCO.2020.38.15_suppl.8034)。

## 原件、分析集与复算

- [ORIENT‑1 登记](https://clinicaltrials.gov/study/NCT03114683)首次公开 2017‑04‑14，登记实际 96，药代号 IBI308。2019 [Lancet Haematology](https://www.sciencedirect.com/science/article/pii/S2352302618301923)首报 2018‑04‑16 截止，96 人接受治疗，FAS **92**；独立评审客观缓解 **74/92=80.4%**。综述表格的 96 是试验人数；其同排 80.4% 的实际分析分母是 92，以 96 除则为 **77.1%**。
- [ORIENT 另一登记](https://clinicaltrials.gov/study/NCT05498259)首次公开 2022‑08‑12，登记预计 46。其 [2023 EHA 摘要 P1196（《HemaSphere》7(S3)）](https://pmc.ncbi.nlm.nih.gov/articles/PMC10430923/)与[第 17 届 ICML 重刊摘要 659（《Hematological Oncology》41(S2):810–811）](https://onlinelibrary.wiley.com/doi/10.1002/hon.3165_659)均列 NCT05498259，标题和入组均为初治非 GCB DLBCL、奥布替尼联合含利妥昔单抗方案；ICML 摘要自注为曾提交 EHA 的再次发表，两个来源对应同一试验。
- 冻结基线审阅树 6,158 项，完整读取既往 132 轮索引及近期霍奇金、DLBCL、信迪利与奥布替尼代表报告；按试验号及准确字段排重。[Blacklight](https://blacklight.science/posts/papers-report-rng-data/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)、[Crossref](https://api.crossref.org/works/10.1186/s13045-025-01734-x)和 PubPeer/索引定向检索的数据见本目录。以 Python 3 运行 `verify.py` 可离线核算区间关系和缓解分母。

## 证据边界

本案核对综述表、两项官方登记及原作者各版公开汇总。表格中的 PFS、ORR 和入组全组分属不同分析层；这里不对两种疾病作疗效比较，不判断文字差异的形成过程或原试验数据真伪。限定范围排重不能证明不存在其他未检出的公开更正。
