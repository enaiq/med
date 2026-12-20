# 在先查重与版本

核查日 2026-12-20（UTC）。本分案检查 DOI `10.1038/s41392-026-03051-2`（PMCID `PMC13639034`，*Gene-structured histology for deriving and predicting pancreatic cancer molecular subtypes*）及作者公开仓 `AI4Path-Lab/Hmodel`。原刊于 2026-10-06 发表；作者仓显示三个可见提交，最新 [bd1ce4de9bf0fd6cf687251e1f2c0a466c2a6dd2](https://github.com/AI4Path-Lab/Hmodel/commit/bd1ce4de9bf0fd6cf687251e1f2c0a466c2a6dd2) 时间 2026-07-07 14:15:11 UTC；另两次为 2026-03-05、2026-02-05。

| 公开清单 | 截面结果 |
|---|---|
| [Blacklight RNG CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 501 CSV 行含表头；SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`；按 DOI、全题、PMCID、GitHub 路径分别 0 命中。 |
| [Metascience RNG CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 419 CSV 行含表头；SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`；同四项为 0。 |
| [Metascience 补件 CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 27 CSV 行含表头；SHA-256 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82`；同四项为 0。 |
| [出版者](https://www.nature.com/articles/s41392-026-03051-2)、[NLM](https://pubmed.ncbi.nlm.nih.gov/42834032/)、普通索引及 `site:pubpeer.com` | 用 DOI、题名和作者配合 correction、erratum、retraction、reproducibility 检索；搜索命中原研究和文献索引，所见未有针对该脚本阶段选择、阈值、节点文件或维度的已有报告。 |
| `enaiq/med` | 检查冻结 `6e3fa33d50b4445e8770aa73fe60362d5d66c2f966d69aced267210ee3d170e2` 完整的 4,734 路径索引；主分支四个检索键（DOI、PMCID、作者仓路径、题名短语）全部 0 命中。 |

实际比对 [R23 胰腺癌谱系](../../round-23/pdac-reference-provenance/report-zh.md)、[R49 胰腺癌表达基准](../../round-49/pdac-provenance/REPORT.md)、[R69 胰腺囊性模型](../../round-69/cbm-pancreatic-cyst-validation/REPORT.md)、[R80 腺泡癌](../../round-80/pancreatic-acinar/report-zh.md)、[R93 胰 CT](../../round-93/pancreas-ct-lineage/report-zh.md) 的已归档正文。其原 DOI、观察单位与本次 Hmodel 具体程序不同。查重覆盖所列公开数据截面而非整个研究领域；部署样本及日后修改需以对应底本再确认。
