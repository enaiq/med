# 鼻咽癌放疗后坏死：影像病灶范围与死亡结局的四格表复核
**核查日期：2026-12-18 UTC。** 结论：2013 年一项单中心 67 人回顾性研究中，论文报告的病灶范围比较 P=0.005，按论文列出的患者数和卡方方法重算为 **P=0.1587**。这改变该行是否达到作者设定阈值（0.05）的判断。其他两行的显著性标记与数据吻合。

## 定位与来源
Chen 等，*Chinese Journal of Cancer* 32:533–538，[论文 DOI](https://doi.org/10.5732/cjc.012.10252)、[期刊 PDF，第 535 页方法与正文](https://www.cancercommun.com/cn/entopdf.asp?idno=20360&ly=CJC#page=3)、[第 537 页表 2](https://www.cancercommun.com/cn/entopdf.asp?idno=20360&ly=CJC#page=5)、[PMC 正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3845539/)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/23816556/)。当时的 *Chinese Journal of Cancer* 后更名为 *Cancer Communications*；见[编辑部沿革](https://doi.org/10.1186/s40880-018-0270-7)。核查的是文献中印刷的汇总数字，不涉及患者档案。

[PMC 收录的期刊 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC3845539.1/PMC3845539.1.pdf) 共 918,758 字节，SHA-256 `66e951ce6803ee31d4bd85e968e0ebae304700e9a9c71e629b855b6d8e3cacb1`；[JATS XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC3845539.1/PMC3845539.1.xml) SHA-256 `881f615b09e41fcc229aff0c5ad69b1d234cca4f24904e54a5af72e27e3f413d`。两种格式的四格数字、方法和 P 值相符，是同一发表记录的两种载体。

## 复算
各行的 A、B 同列给出“存活、死亡”人数。Pearson、Yates 与双侧 Fisher 的结果由核查者计算。

|表 2 变量；A 对 B|A|B|刊载 P|Pearson P（df=1）|Yates P|Fisher P|
|---|---:|---:|---:|---:|---:|---:|
|病灶范围：广泛 对 局限|26,23|13,5|0.005|0.158675|0.258419|0.177258|
|放射性骨坏死：有 对 无|13,25|26,3|<0.001|0.000005138|0.000016392|0.000004344|
|颈动脉暴露：有 对 无|9,24|30,4|<0.001|0.0000004235|0.000001507|0.0000003700|

方法一节明确指定卡方检验；结果段同时明确给出 23/49 对 5/18 和 P<0.01。病灶范围的两组死亡比例确为 46.9% 与 27.8%（相差约 19.2 个百分点），最小期望格数为 18×28/67≈7.52。按印刷数字，Pearson χ²=1.986813。进一步固定表 1 的行合计 49/18 与列合计 39/28，穷举全部 19 张可能的四格表：在相同自由度下，没有一个 Pearson P 值能舍入到三位小数的 0.005。后一点仅适用于这组边际以及所述的检验。

**解释边界。** 差异方向仍存在；该样本的四格检验不足以支持正文所称的统计显著性。原因可能包括表格、检验结果或分析说明的差错。公开材料不足以判断哪项记录反映原始分析，亦不足以判断研究者的意图或否定病灶范围具有临床意义。另两项影像指标不受这一处重算推翻。归因或临床决策需要独立资料。

## 下游记录和排重
[后续 2019 年列线图研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC6626898/)讨论引用该文中骨坏死和颈动脉暴露两组的死亡比例 65.8% 与 72.7%；二者来自上面能复现的两行，不能把此处异常归给其预测模型。欧洲 PMC [引文接口](https://www.ebi.ac.uk/europepmc/webservices/rest/MED/23816556/citations?format=json&pageSize=1000)于本次查询返回 45 条引用记录，不等于 45 项使用了此 P 值。下游影响只陈述能够直接核对的具体语境。

该 DOI 未在[Blacklight 公开的随机数种子数据清单](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)命中（下载文件 SHA-256 `b885a8e1ece0b5789f99e44347743cffccbcb5ef58812b45375a1f444bd3d0b7`）；清单不覆盖所有类型的统计报告问题。方法参照 [Handmer 的原始审计](https://science.caseyhandmer.com/alzheimers/)，本项目自行提取四格数据并独立重算。[Crossref](https://api.crossref.org/works/10.5732/cjc.012.10252) 关系字段和 [Europe PMC](https://europepmc.org/article/MED/23816556) 已查记录未列勘误；以 DOI 和统计量检索，未找到已发表的同项复算。PubPeer 直接查询返回 HTTP 403，排重仍有盲区。此报告不主张全球首次发现或正式认定科研不端。

## 复现
运行 `python recompute_npc.py`（Python 3 标准库）会下载校验指定版本 XML、提取并断言三张表，再打印 [机器输出](table2-results.txt) 和固定边际枚举。也可将相同 XML 的本地路径作为首个参数离线运行。整数超几何权重得出 Fisher 双侧精确概率，df=1 的卡方上尾用 erfc 表示。另用 SciPy 的 chi2_contingency 和 fisher_exact 独立核对。
