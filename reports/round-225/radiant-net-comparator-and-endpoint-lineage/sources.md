# 正式载体与字段定位

- **caca** [10.19401/j.cnki.1007-3639.2025.01.010](https://www.china-oncology.com/zh/article/doi/10.19401/j.cnki.1007-3639.2025.01.010/)：纸刊35(1):85–142，p115 §4.3.1.2.2；[219]、[221–224]；出版社HTML参考文献。 [出版PDF](https://www.china-oncology.com/fileup/1007-3639/PDF/1739775870262-1989546583.pdf#page=31)。
- **c2eu** [NCT01374451 / EudraCT 2010-023183-40](https://www.clinicaltrialsregister.eu/ctr-search/trial/2010-023183-40/results)：Subject disposition, Baseline characteristics, Primary: PFS。
- **c2df** [Dana-Farber protocol 11-375](https://www.dana-farber.org/clinical-trials/11-375)：题名、Trial Description。
- **c2original** [10.1093/annonc/mdx078](https://doi.org/10.1093/annonc/mdx078)：初见正常作者题名与摘要；后来工具错误，停止同源及等价。
- **r2** [10.1016/S0140-6736(11)61742-X](https://doi.org/10.1016/S0140-6736(11)61742-X)：首报摘要Methods/Findings，后续工具错误后只保留此前正式字段。
- **r2lung** [10.1378/chest.12-1108](https://pubmed.ncbi.nlm.nih.gov/23187897/)：作者摘要，探索性肺亚组。
- **r2os** [10.1093/annonc/mdx193](https://pubmed.ncbi.nlm.nih.gov/28444114/)：2017作者最终总生存摘要。
- **r2correct** [10.1093/annonc/mdz222](https://academic.oup.com/annonc/article/30/12/2010/5549003)：期刊正文；2019 p2010，资助信息更正。
- **r2colon** [10.1634/theoncologist.2012-0263](https://academic.oup.com/oncolo/article/18/1/46/6410161)：摘要及Patient Eligibility；复核成人资格与探索亚组。
- **r4first** [10.1016/S0140-6736(15)00817-X](https://doi.org/10.1016/S0140-6736(15)00817-X)：正式首报；NLM直查后来返回5行，保留此前作者摘要字段。
- **r4esmo** [Ann Oncol 2015;26 Suppl 9: ix40; 134O; NCT01524783](https://www.annalsofoncology.org/article/S0923-7534%2819%2946238-8/fulltext)：作者正式会刊初获 Results；后来工具错误，停止同文及等价。
- **r4label** [NLM DailyMed §14.2](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=5e325efa-8ae6-4dac-b59b-d7c74c73186c)：§14.2 RADIANT-4段及Table 22。
- **r4adult** [10.1016/S1470-2045(17)30471-0](https://pubmed.ncbi.nlm.nih.gov/28838862/)：作者发表的独立生活质量分析，Methods年龄资格。
- **cn2015** [北京大学肿瘤医院 全球肿瘤快讯，2015-10-20](https://www.bjcancer.org/Html/News/Articles/3737.html)：‘RADIENT-4研究’正文首段。
- **cn2016** [北京大学肿瘤医院 全球肿瘤快讯，2016-01-04](https://www.bjcancer.org/Hospitals/Journals/ArticleIndex/2707)：结果段及上一段年龄资格。
- **handmer** [Casey Handmer, Auditing the scientific literature with language models](https://science.caseyhandmer.com/playbook/)：方法参考：出版字段归位、独立复查和阳性对照。

## 载体区别

- 国内期刊锚为《中国癌症杂志》2025年35卷1期 p115，`4.3.1.2.2`。HTML书目补足PDF跨页的[222]。刊页与HTML属于同一文本的不同呈现，证据计一次。
- 两个北肿条目是原站专业资讯，分别按发布日期和载体描述。2015会议转述对照作者正式会刊，2016转述对照同试验正式摘要及标签；两条资讯不作两项试验计算。
- COOPERATE‑2按欧盟公开结果登记的组别、年龄和PFS值取数。COOPERATE‑2采用当地评审；RADIANT‑4的正式标签为独立中央评审。RADIANT‑2主要分析阈值只用作者标注的单侧口径。
- 停止的来源及搜索边界见 [prior.json](prior.json)。后遇异常的原件，仅保留在关闭前正规取得且允许纳入的摘要字段。
