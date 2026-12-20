# 原始来源与复算入口

| 源 | 发布位置 | 复查范围 |
|---|---|---|
| 黄琪等，中华核医学与分子影像杂志 44(5):266–272，DOI 10.3760/cma.j.cn321828-20240129-00040 | [中华医学会核医学分会当期目录](https://chinanm.cma.org.cn/art/2024/5/16/art_1509_56600.html) · [已出版的论文 PDF](https://chinanm.cma.org.cn/attach/0/f4ab86ed13c343288e9198053172c9c9.pdf) | 第267页分组，第268–269页公式1–4及图1–2，第270–271页表2–4。 |
| Klunk 等，2015 | [原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4300247/) · [DOI](https://doi.org/10.1016/j.jalz.2014.07.003) · [GAAIN 官方入口](https://gaain.org/centiloid-project) | Table 1，§1.3.2、Eq.1.3a、Figure 3B；§2.3.1–2.3.2 分列相关与相对方差。 |
| Navitsky，2018；Matsuda，2023 | [Navitsky 原刊](https://doi.org/10.1016/j.jalz.2018.06.1353) · [Matsuda 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10338776/) | Florbetapir 标准全小脑参考直接公式；Matsuda Methods §2 与 Results §3.1 明示 GAAIN 46 对及其所用公式。 |
| Salvadó 等，2019 | [原刊全文及表2、附表S4入口](https://link.springer.com/article/10.1186/s13195-019-0478-z) | 原阈值对照、不同 CSF 参照及分队列结果。 |
| IBM SPSS Exact Tests | [IBM 正式说明第151–152印刷页（物理第161–162页）](https://public.dhe.ibm.com/software/analytics/spss/documentation/statistics/22.0/en/client/Manuals/IBM_SPSS_Exact_Tests.pdf#page=161) | Unordered R×C Contingency Tables，Eq. 10.5–10.6。 |
| 2023 年淀粉样 PET 专家共识 | [中华医学杂志页面](https://cs.medjournals.cn/article/doi/full/10.3760/cma.j.cn112137-20230909-00433) · [可公开校对的原刊版面](https://medtion-image.medtion.com/uploads/1/file/public/202312/20231207184036_8qwpvko69l.pdf#page=7) | 页3621右栏定量分析、页3626参考文献〔80〕，及[2024 年本刊正式更正](https://doi.org/10.3760/cma.j.issn.0376-2491.09.103)（脑淀粉样血管病段与专家单位）。 |
| 2026 年 AD 一体化 PET/MRI 指南 | [《中华医学杂志》正式全文](https://rs.yiigle.com/cmaid/1676564) · [MedNexus](https://cs.medjournals.cn/article/doi/full/10.3760/cma.j.cn112137-20251222-03384) · [PubMed](https://pubmed.ncbi.nlm.nih.gov/42049518/) | 导言及参考〔4〕；图像判读 → Aβ PET → 半定量评估，及〔27〕Klunk、〔28〕AMYPAD、〔29〕林等。 |
| Jack 等，2024；Collij 等，2024 | [工作组诊断分期正刊](https://doi.org/10.1002/alz.13859) · [协会正式发布](https://www.alz.org/news/2024/revised-alzheimers-diagnostic-staging-criteria) · [AMYPAD](https://doi.org/10.1002/alz.14336) | Jack §4.1/Box 2 及检验性能限制；AMYPAD 引言无界定义、按参照对象的阈值。 |
| 王静楠等，2026，中华核医学与分子影像杂志 46(7):435–439 | [核医学分会期次](https://chinanm.cma.org.cn/art/2026/9/29/art_1509_60748.html) · [正式 PDF](https://chinanm.cma.org.cn/attach/0/8129465b4c6e46dd859df620fb7d5d8f.pdf) | 页435–436定义与图1；文末〔7〕。 |
| 林等，2025，DOI 10.1007/s00259-025-07279-y | [Springer 公开摘要和图3](https://link.springer.com/article/10.1007/s00259-025-07279-y#Fig3) | 摘要 Methods/Results 按组；图3B 仅用于公开阶梯统计。 |

### 原件版次和命令

以下是本轮阅读时的学术出版文件摘要，公开包只保存审计文本及聚合输入/输出。原件以同名放入指定目录。HTML 是动态快照。

| 本地复核输入文件名 | SHA-256 |
|---|---|
| huang.pdf | 769a63a868f82550daeb114716d2fbb7a78ca52e975007890a082fddd8cf89b3 |
| consensus2023.pdf | 0e0286701f880b567ad5806712adfca49f132582fe6a1dcd385753c7db0cb75a |
| guideline-rs.html | 27061dc9be3b22506d718cfd8d20eb863ab18f4eaf8a4038927ab37d517f196e |
| review2026.pdf | c5813c6dc58ee2addd72d7f888bef52e7c0e9af4ea7513d01f07d66e76cc6553 |
| lin-fig3.png | 27feaa95e39337d90d49773758e0d1e66142f86d0771b1874cbb3976597b45f2（Springer 图3原尺寸，2056×843） |

基本计算只用 Python 3 标准库。可选原件校对 `python3 verify-audit.py --source-dir PATH | cmp - audit-results.json` 另需 Poppler 和 Pillow。在可选模式中必需黄原刊；其他文件存在时核对正文关键字或公开图指纹。黄原刊图2B 为物理第4页；正文和表4先从 PDF 逐页目读。图形读取的坐标仅用于图框、坐标轴和色差保护线，输出均为聚合数字。
