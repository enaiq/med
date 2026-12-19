# 独立性和既有公开记录

检索时间：2026-12-19 UTC。主键 DOI 10.20892/j.issn.2095-3941.2020.0531、PMID 34018388、PMCID PMC8330543、题名关键串及登记号 ChiCTR-DDD-17013359；早期判据另查 DOI 10.1002/cam4.3293。

| 路径 | 复查对象与结果 |
|---|---|
| [Blacklight RNG 列表](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 项按主/早期 DOI 或主标题匹配0；SHA-256 5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d。 |
| [Metascience Observatory 欧洲 PMC 数值表](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 项；同样匹配0；SHA-256 5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf。 |
| [Metascience Observatory 欧洲 PMC 补充件](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 26 项；同样匹配0；SHA-256 c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82。 |
| [Crossref 主 DOI](https://api.crossref.org/works/10.20892/j.issn.2095-3941.2020.0531) | relation 为空，update-to、updated-by 未列。 |
| [PubPeer DOI 搜索](https://pubpeer.com/search?q=10.20892%2Fj.issn.2095-3941.2020.0531) | 公开网页取得搜索外壳；DOI/标题结合 PubPeer、Blacklight、Metascience 以及 erratum/correction/retraction 的公开索引检索，未定位本次具体数值发现的先报。 |
| [Europe PMC 引用目录](https://www.ebi.ac.uk/europepmc/webservices/rest/MED/34018388/citations?format=json&pageSize=100) | 当次 API 栏列8条引用，包含 Tang 2022 同系列再分析、Li 2022 白斑随诊、Liu 2022 评论。主标题加勘误、纠正、撤稿的过滤命中0。[Liu 2022 PubMed 记录](https://pubmed.ncbi.nlm.nih.gov/34695879/)标明该评论指向 Odell 的综述 PMID 33577101；它有主题关系，未将其作本报告已知纠错。 |
| [enaiq/med 主分支目录](https://github.com/enaiq/med/tree/main/reports) | 代码搜索精确短键 2020.0531 命中0；独立按公开树快照 Git SHA f8224fcc2c588506ed751d494c2c2ee8904ea110d6cbef08e08e9ab72ca3e99a（4012个对象）逐读 [R16](https://github.com/enaiq/med/tree/main/reports/round-16/oral-cohort-provenance)、[R34](https://github.com/enaiq/med/tree/main/reports/round-34/oral-screening-lineage)、[R84](https://github.com/enaiq/med/tree/main/reports/round-84/sacc-provenance) 三个主报告。前案范围是口腔公开表达生存、白斑长期进展/共识及涎腺病理。 |

Tang 所述的同810人是作者已有披露，作为数据指纹正对照。先前 401 人论文已给 DI≥3.5，作为既有判据；2024 同登记号的自体荧光报道公开写明其端点。新复核限于主刊 ROC 分辨率与面积、图1A四格及同源合计、表1统计格和正式登记字段的具体对照；使用分区重叠下界时明确假设。公开索引和现行更新只代表检索时可见覆盖。
