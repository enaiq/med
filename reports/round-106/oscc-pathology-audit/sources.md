# 原始证据与稳定位置

| 来源 | 核查定位 |
| --- | --- |
| [Sobahi 等，ResTransNet，10.1007/s42235-026-00928-4](https://link.springer.com/article/10.1007/s42235-026-00928-4) | [Springer 正式 PDF](https://link.springer.com/content/pdf/10.1007/s42235-026-00928-4.pdf)：p2577 摘要、引用来源；pp2579–2580 两数据定义；pp2584–2586 测试协议及图6–8；pp2587–2588 表4–10；p2591 表12和讨论。 |
| [原生图6](https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs42235-026-00928-4/MediaObjects/42235_2026_928_Fig6_HTML.png)、[原生图7](https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs42235-026-00928-4/MediaObjects/42235_2026_928_Fig7_HTML.png)、[原生图8](https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs42235-026-00928-4/MediaObjects/42235_2026_928_Fig8_HTML.png) | Springer正式聚合矩阵；纵轴印 True class，横轴印 Predicted class。图7顺序癌／正常，图6正常／癌。 |
| [吉林大学正式主办说明](https://news.jlu.edu.cn/info/1306/61359.htm) | 校方新闻中心，《仿生工程学报》由教育部主管、吉林大学主办；论文团队单位另见原刊首页。 |
| [Rahman 等，10.1016/j.dib.2020.105114](https://www.sciencedirect.com/science/article/pii/S2352340920300081) | 摘要／Specifications：230 人、1,224 图，×100 正常89、癌439，×400 正常201、癌495。 |
| [de Assis 等，NDB-UFES 数据论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10139872/) · [Mendeley V4 官方发布页](https://doi.org/10.17632/bbmmm4wgr8.4) | 正式母资源，237 父组织图、3,763 二次标注图块。 |
| [de Lima 等，10.1016/j.imed.2023.01.004](https://www.sciencedirect.com/science/article/pii/S2667102623000050) · [期刊主办说明](https://cs.medjournals.cn/en/im/about/about-the-journal) | 原始配套应用和材料出处；中华医学会主办 *Intelligent Medicine*。 |
| [Maia 等，10.1016/j.eswa.2023.122418](https://www.sciencedirect.com/science/article/pii/S0957417423029202) | 早期 P-NDB-UFES 工作；摘要 DenseNet121 91.91%；实验部分为开发内五折与约六分之一测试的设计。 |
| [Ganie 等，10.3389/fonc.2026.1957542 §3.1.2／表2](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2026.1957542/full#T2) | 预先给定的 627 张测试分集：癌187／有异型增生322／无异型增生118；全文另说明开发、验证及图块推论。 |
| [基准作者派生项目固定版本 README](https://github.com/beamaia/ndb_ufes_data_organizer/blob/e20f8913b5ebf4e575b28507e175a1a64a68219c/readme.md) · [项目公开旧折汇总说明](https://beamaia.github.io/ndb_ufes_data_organizer/old-folds/) | Git 提交 e20f8913b5ebf4e575b28507e175a1a64a68219c，2026-12-16，文档 old-folds.md 与 README。数字只取其公开聚合表。 |
| [Bray 等，GLOBOCAN 2022，10.3322/caac.21834](https://acsjournals.onlinelibrary.wiley.com/doi/full/10.3322/caac.21834) | 表1，Lip, oral cavity 及 All cancers 两行原始数。 |
| [Yan 等，10.1038/s41368-025-00346-y](https://www.nature.com/articles/s41368-025-00346-y) · [正式 PDF](https://www.nature.com/articles/s41368-025-00346-y.pdf) · [国内出版平台卷期](https://journal.hep.com.cn/ijos/EN/2025/17/1) | p4 图3及读者计算规则；p5 图4；p8 Patient cohort、Preparation of tissue slides；p9 Model implementations；p10 Data availability。 |
| [四川大学期刊简介](https://journal.scu.edu.cn/qkdh1/yxlqk/gjkqkxzz_ywb_/qkjj.htm) | *International Journal of Oral Science* 由四川大学主办。 |
| [Li 等，10.1111/odi.15231](https://pubmed.ncbi.nlm.nih.gov/39815649/) | 相邻方法论文的 15 人／30 组织／240 区；单列于先例，对象相同与否不参与本报告结论。 |

## 校验快照

| 本地文件名 | 正式快照 SHA-256 |
| --- | --- |
| restrans.pdf | cf04411f6a2ea7b878da89743c37cf8293c5e3b4ee906216755e7544c9b4e0df |
| re-fig6.png | bda1ffe1b77bef31989b4405e723f01f8d5a9be2895ad05bb51d5a61cb318a77 |
| re-fig7.png | 1dff4f9a29dd271297a9f6538ff0a9d932c5f3128366fe2e59c9c7b239463605 |
| re-fig8.png | cd19a375172c099e8bf19c35dfc2756f50312b1a7ca96a71a6d4c408d5f22e1f |
| yan.pdf | b6c26d20cb62b3ba5442d36e87e4abb6e7701f761f3822e8dd37760789f04b75 |
| maia-readme.md | 3945200bf901309e23c4d3726e250fb20e28a5d1e1e146b9988f37a1b10f2a94 |
| maia-old-folds.md | a747a23349b741e13b541e3618f67ca5f9b3ce14a08c7bcfd0159abe9f373101 |

期刊原图是汇总计数图；原稿 PDF 和项目源文档通过上述入口获取。仓内仅保存转录的聚合量、来源定位和重跑脚本。
