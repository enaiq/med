# IDEA／ACHIEVE 补核：登记号错挂出现在第三方试验索引

**Arca 的黑色素瘤 CheckMate 915 页面在 Publications 栏列出结肠癌 ACHIEVE 终稿 PMID 35512259，并标为登记派生文献。** 该条链接指向与 ClinicalTrials.gov 派生文献行相同的 PubMed 记录。[Arca Publications](https://www.arca.inc/tools/clinical-trial-tracker/NCT03068455) · [ClinicalTrials.gov 官方 JSON](https://clinicaltrials.gov/api/v2/studies/NCT03068455)

| 公开记录 | 复核位置与读数 |
| --- | --- |
| [ClinicalTrials.gov 的结果页说明](https://www.clinicaltrials.gov/study-basics/how-to-read-study-results#publications-section) | Publications → From PubMed：以 NCT 号搜索 PubMed，自动汇入对应文献。 |
| [ClinicalTrials.gov NCT03068455](https://clinicaltrials.gov/api/v2/studies/NCT03068455) | `protocolSection.referencesModule.references` 中 PMID 35512259 标为 `DERIVED`；`protocolSection.statusModule.lastUpdatePostDateStruct.date` 为 2021-09-20。 |
| [PubMed NCT 号检索](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=NCT03068455%5Bsi%5D&retmode=json&retmax=100) · [PMID 35512259 的 XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=35512259&retmode=xml) | 检索包含 2022 年 ACHIEVE； XML 的 `DataBankList` 同列 NCT03068455 与 UMIN000008543。 |
| [Arca 的 CheckMate 915 页面](https://www.arca.inc/tools/clinical-trial-tracker/NCT03068455) | Publications 栏的 Yoshino 2022 项标为 “Registry derived reference”，链接至 PMID 35512259；该栏将来源标为 ClinicalTrials.gov。 |
| [ACHIEVE 2019 初刊](https://pubmed.ncbi.nlm.nih.gov/31513248/) · [2022 终稿印刷页 3428](https://ascopubs.org/doi/pdfdirect/10.1200/JCO.21.02628#page=10) | 初刊摘要的注册号为 UMIN000008543；终稿的 Clinical Trial Information 列 UMIN000008543 与 jRCTs031180129。 |

复核日期：2026-12-19 UTC。原有字段、文件来源和复算方法见[主报告](README.md)与[证据清单](evidence.json)。

## 证据边界

官方说明和字段类型将自动汇入的文献与申办方提交内容区分开。2021-09-20 是试验记录的更新发布日期，不是派生文献首次出现的日期。Arca 的来源标记与官方记录一致；现有材料不能确定其实际抓取路径、错挂的首次出现时间或录入责任，也不涉及试验数据真伪。
