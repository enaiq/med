# RADIANT 神经内分泌瘤研究：指南比较组、引用编号与总生存时间点

## 核实的刊载差异

1. **《中国癌症杂志》2025版指南把 COOPERATE‑2 的对照臂写成依维莫司加安慰剂；欧盟正式结果登记的对照臂是依维莫司单药。** 该试验为开放标签，160名成年胰腺神经内分泌瘤受试者分成79与81人。指南同句并以“较依维莫司单药”统括 COOPERATE‑2 和 RADIANT‑2；两项试验的共同背景分别是依维莫司和奥曲肽，比较的是不同的增量效果。[指南印页115][C]；[欧盟结果登记][EU]；[参研机构记录][DF]；[RADIANT‑2首次报告][R2]。
2. **该句所挂的[221]、[222]、[223]全部对应 RADIANT‑2。** 三条分别是2011年全组无进展生存（PFS）首报、2013年44人的探索性肺亚组和2019年补充资助信息的勘误。[指南正式书目][CB]；[肺亚组原刊摘要][LUNG]；[勘误正文][CORR]。
3. **北京大学肿瘤医院2015年会议资讯把 RADIANT‑4 第一期中总生存（OS）的 P 印作 <.037；作者正式会刊与该院2016年另一篇资讯列 P=.037，期中预设界值 .0002。** 同次期中 HR .64（95% CI .40–1.05）；后续官方标签的最终 OS HR 为 .90（.66–1.24）。[北肿2015][CN15]；[作者会刊134O][ESMO]；[北肿2016][CN16]；[正式标签§14.2][LABEL]。

## 核对与复算

- **COOPERATE‑2，NCT01374451。** 欧盟结果中登记18–64岁114人、65–84岁46人，合计160。预设本地评审PFS使用79/81，两个中位数为16.82／16.59月，普通差值0.23月，公开检验 P=.488。两个组名、组别人数及年龄边际都按登记本身定位；文章与参研中心按其正式标题说明开放标签和胰腺原发人群。[欧盟结果][EU]；[参研机构][DF]；[原刊题录][CO]。
- **RADIANT‑2，NCT00412061。** 首次全组报告216/213，中位PFS 16.4／11.3月，HR .77（.59–1.00），单侧P=.026；正式预设上界是 .0246，差 .0014。肺亚组分别33/11，HR .72（.31–1.68），P=.228，原作者标为探索性。指南接下来[224]报29.9／6.6月，逐项定位在另一个结直肠事后亚组（19/20，P=.011），并作为引文正控。2017年全组OS中位29.2／35.2月，HR 1.17（.92–1.49）；2019年同题名勘误增补的是资助信息。[首报作者摘要][R2]；[肺亚组][LUNG]；[结直肠亚组][CRC]；[2017年OS][OS2]；[2019年勘误][CORR]。
- **RADIANT‑4，NCT01524783。** 205+97＝302；指南[219]的PFS中位11.0／3.9月与正式标签表22一致。标签在同一PFS表把113／65个事件分成进展104／60和死亡9／5，两臂均闭合。由HR .48 得到的52%属于复合终点的瞬时风险比例表达；同期首次OS的 P=.037 是界值 .0002 的185倍。北肿2015同篇解读另称其为期中趋势；会刊和北肿2016分别列出预设界值。北肿2016另篇的入组资格印“>18岁”，作者独立生活质量分析 Methods 记 ≥18岁，实际入组范围22–86岁，两种年龄描述分列。[指南参考219][C]；[作者会刊][ESMO]；[作者生活质量原刊摘要][R4AGE]；[北肿2016][CN16]；[正式标签][LABEL]。

## 复验

[刊面定位及访问记录](sources.md)；[结构化刊值](source-values.json)；[离线复算结果](results.json)；[在先核查](prior.json)。运行 `node verify.mjs --check` 对比预期 JSON。方法采用 [Handmer 的跨载体归位和独立复查][H]。

[C]: https://www.china-oncology.com/fileup/1007-3639/PDF/1739775870262-1989546583.pdf#page=31
[CB]: https://www.china-oncology.com/zh/article/doi/10.19401/j.cnki.1007-3639.2025.01.010/
[EU]: https://www.clinicaltrialsregister.eu/ctr-search/trial/2010-023183-40/results
[DF]: https://www.dana-farber.org/clinical-trials/11-375
[CO]: https://doi.org/10.1093/annonc/mdx078
[R2]: https://doi.org/10.1016/S0140-6736(11)61742-X
[LUNG]: https://pubmed.ncbi.nlm.nih.gov/23187897/
[CRC]: https://academic.oup.com/oncolo/article/18/1/46/6410161
[OS2]: https://pubmed.ncbi.nlm.nih.gov/28444114/
[CORR]: https://academic.oup.com/annonc/article/30/12/2010/5549003
[ESMO]: https://www.annalsofoncology.org/article/S0923-7534%2819%2946238-8/fulltext
[CN15]: https://www.bjcancer.org/Html/News/Articles/3737.html
[CN16]: https://www.bjcancer.org/Hospitals/Journals/ArticleIndex/2707
[R4AGE]: https://pubmed.ncbi.nlm.nih.gov/28838862/
[LABEL]: https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=5e325efa-8ae6-4dac-b59b-d7c74c73186c
[H]: https://science.caseyhandmer.com/playbook/

## 适用范围

依据为公开成人试验的群体统计、组别和引文；期中与成熟OS、PFS成分与独立OS、局部与中央评审、总组与亚组分别比较。净差值与比例用于核对报告字段，不代替生存模型或做跨试验疗效排名。指南的引用失配属于文件层证据，不能据此判断形成原因、个体获益或任何人的意图。公开索引的搜索有覆盖边界；已知勘误和先行披露均独立列明。
