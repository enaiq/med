# EORTC 30986 来源与核对定位

| 载体 | 来源 | 定位 |
|---|---|---|
| 国内期刊主锚 | [曾世平等，《临床泌尿外科杂志》2020](https://www.whuhzzs.com/article/doi/10.13201/j.issn.1001-1420.2020.05.018) | 35(5)，第415页，第3.3节②。公开刊页的［30］段，238肾功能、七年及平均4.5，网站参考文献［30］（索引L131）为2012 JCO最终版。 |
| 试验最终版 | [De Santis等，JCO作者摘要](https://pubmed.ncbi.nlm.nih.gov/22162575/) | JCO 2012;30(2):191–199，10.1200/JCO.2011.37.3571。Patients and Methods的或条件，Results的29机构、七年随机、4.5中位与两套缓解率。作者正式原刊门前可见结果段为119／119。 |
| 赞助方登记信息 | [EORTC-30986项目页](https://www.eortc.org/research_field/clinical-detail/30986/) | 项目号与NCT00014274所列角色，研究标题与组别。 |
| 成人边界 | [丹麦药品委员会公开证据表](https://medicinraadet.dk/media/hiigs23k/baggrund-for-medicinr%C3%A5dets-anbefaling-vedr-atezolizumab-vers-1-0_adlegacy.pdf#page=116) | 证据表NCT00014274行，年龄“Age 18 and over”；只作为独立公开成人资格口径。 |
| 早版出处正控 | [国内《微创泌尿外科杂志》](https://wcmn.cbpt.cnki.net/portal/journal/portal/client/paper/635dffc6de824351ab97a4446e00cf12) · [JCO 2010作者会刊](https://doi.org/10.1200/JCO.2010.28.18_suppl.LBA4519) | 国内末参考文献［23］明列2010;28:18s，LBA4519；与［30］分版。 |

`node verify.mjs` 从 `source-values.json` 重放可核组级算术，检验 `results.json`。门槛真值表比较两个发表表述，不是个体分类。
