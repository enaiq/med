# DECISION：逐字段定位

| 编号 | 正式入口 | 使用的定位与字段 |
|---|---|---|
| C1 | [杨舒雯等，《中国癌症杂志》2025](https://www.china-oncology.com/zh/article/doi/10.19401/j.cnki.1007-3639.2025.10.005/) | 35(10):935，第1节第一段，对2015版指南的释因句；［3］与［4］分别是真实两篇Ⅲ期原刊。 |
| U1 | [2015版美国甲状腺学会正式指南](https://doi.org/10.1089/thy.2015.0020) | ［C42］、Recommendation 96证据段，以两个Ⅲ期已经发表作陈述；［1013］与［1034］。条款用于文献时间对照。 |
| U2 | [Brose等，Lancet原刊作者摘要](https://pubmed.ncbi.nlm.nih.gov/24768112/) | 2014;384(9940):319–328，DOI 10.1016/S0140-6736(14)60421-9；Methods成人、局部晚期或转移，Findings随机207/210、安全207/209、主要PFS及区间。 |
| U3 | [EudraCT 2009-012007-25机构登记](https://www.clinicaltrialsregister.eu/ctr-search/trial/2009-012007-25/results) | Trial information，Actual start date of recruitment；同NCT00984282。 |
| U4 | [Schlumberger等，NEJM原刊](https://doi.org/10.1056/NEJMoa1406470) | 2015;372(7):621–630，仅独立出版时间及文献身份。 |
| C2 | [CSCO 2013年会议报道](https://www.csco.org.cn/cn/ncontent.aspx?oid=4274) | 2013-08-12，介绍DECISION的段落（索引L108）；同段前句“局部晚期或转移”，后句把417列为转移性，随后刊PFS中位及HR。 |
| C3 | [CSCO 2015年授权公开节选](https://www.csco.org.cn/cn/ncontent.aspx?oid=6893) | 作者侯利民、徐德全、代文杰；索引L102–104是杂志社授权及载体身份，L119为分化型甲状腺癌段，NCT号、417转移标签与PFS字段。只将公开节选作为文字证据。 |
| U5 | [DailyMed正式标签](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=93f9c3b2-d4c5-80d3-5421-8b4c29fbf8a6) | Clinical Studies中Differentiated Thyroid Carcinoma，DECISION/NCT00984282段基线：全组417；转移96%。只用刊载百分数。 |

### 复算文件

`source-values.json` 为上述版次的组级最小输入；`node verify.mjs` 逐项对照 `results.json`。脚本仅做日期差、计数和比例的离线算术，不从转移百分数反推出人数。
