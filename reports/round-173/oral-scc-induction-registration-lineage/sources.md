# 来源及定位

| 来源 | 可复核位置 |
|:--|:--|
| Zhong 等，*J Clin Oncol* 2013；[10.1200/JCO.2012.43.8820](https://ascopubs.org/doi/10.1200/JCO.2012.43.8820) | 先取得的出版方公开摘要，NCT01542931，256／222，初期中位随访及两个风险比；有利反应≤10%。 |
| Zhong 等，*Oncotarget* 2015；[10.18632/oncotarget.4531](https://www.oncotarget.com/article/4531/text/) | Results L85–108，两个名义cN2结果；Discussion L126–131中对验证登记的两处标识；Assessments L153–157，病理阈值和终点定义。只核临床聚合与文字。 |
| [NCT02285543](https://clinicaltrials.gov/study/NCT02285543?tab=study) 与 [NCT02290145](https://clinicaltrials.gov/study/NCT02290145) | 已见公开正式登记题名与简述，分别为母试验cN2验证与Cyclin D1限定cN2。未取得历史版本。 |
| Ju 等，*Cancer Communications* 2021；[10.1002/cac2.12136](https://pmc.ncbi.nlm.nih.gov/articles/PMC7968883/) | 公开全文L168–175的随机分母、失访数、131月、十个10年率和119/33/16；L188–195的≤10%边界，以及对替代终点的措辞。 |
| 赵等，《中国口腔颌面外科杂志》2023；[10.19438/j.cjoms.2023.06.005](https://zgkqhmwk.magtechjournal.com/CN/10.19438/j.cjoms.2023.06.005) | 正式双语摘要253人、BMI正常且Ⅳa两终点四元组；参考文献[16]直接指Ju 2021。仅公开摘要及书目字段。 |
| 《口腔疾病防治》2026共识，[10.12016/j.issn.2096-1456.202550582](https://www.kqjbfz.com/CN/10.12016/j.issn.2096-1456.202550582)，[出版方PDF印110页](https://www.kqjbfz.com/fileup/2096-1456/PDF/2096-1456%EF%BC%882026%EF%BC%8902-0105-14.pdf#page=6) | 公开PDF正文L119–120：分段[11]、[34–36]、[43–45]；书目[11]指Wu、[34]指2013首版，[43–45]如下。 |
| Wu 等，*Oral Oncology* [10.1016/j.oraloncology.2025.107809](https://www.sciencedirect.com/science/article/abs/pii/S1368837525006384) | Results与公开章节摘出L32–33、L56：90／82／78／73，影像、病理及2年结局不同母集。 |
| [Li，10.3389/fimmu.2025.1669368](https://doi.org/10.3389/fimmu.2025.1669368)；[Yao，10.1038/s41420-025-02427-7](https://www.nature.com/articles/s41420-025-02427-7)；[Ju，10.1038/s41467-022-33080-8](https://www.nature.com/articles/s41467-022-33080-8) | 2026共识[43]、[44]、[45]的正式题录，核对指向对象、疾病名及靶点名。只据题录对照。 |

```sh
python3 verify.py > /tmp/r173-results.json
diff -u results.json /tmp/r173-results.json
```

`verify.py` 只使用标准库与公开集合计数，另含明确标作合成的两个结构相同组。两轮离线输出一致；病理人数格亦另行独立反演。
