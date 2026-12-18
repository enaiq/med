# 鼻咽癌放疗后坏死：影像病灶范围与死亡结局的四格表复核

## 核实的问题

**病灶范围比较的 P 值：**[表 2，第 537 页](https://www.cancercommun.com/cn/entopdf.asp?idno=20360&ly=CJC#page=5)列 0.005；以广泛组 26 存活/23 死亡、局限组 13 存活/5 死亡重算 Pearson P=0.158675、Fisher P=0.177258。[仓库复算输出](table2-results.txt)。

**核查日期：2026-12-18 UTC。** 对象为 2013 年单中心 67 人回顾性研究；同表其余两行均重算为 P<0.001。

## 定位与来源
Chen 等，*Chinese Journal of Cancer* 32:533–538，[论文 DOI](https://doi.org/10.5732/cjc.012.10252)、[期刊 PDF，第 535 页方法与正文](https://www.cancercommun.com/cn/entopdf.asp?idno=20360&ly=CJC#page=3)、[第 537 页表 2](https://www.cancercommun.com/cn/entopdf.asp?idno=20360&ly=CJC#page=5)、[PMC 正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3845539/)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/23816556/)。当时的 *Chinese Journal of Cancer* 后更名为 *Cancer Communications*；见[编辑部沿革](https://doi.org/10.1186/s40880-018-0270-7)。核查的是文献中印刷的汇总数字。

[PMC 收录的期刊 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC3845539.1/PMC3845539.1.pdf) 共 918,758 字节，SHA-256 `66e951ce6803ee31d4bd85e968e0ebae304700e9a9c71e629b855b6d8e3cacb1`；[JATS XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC3845539.1/PMC3845539.1.xml) SHA-256 `881f615b09e41fcc229aff0c5ad69b1d234cca4f24904e54a5af72e27e3f413d`。两种格式的四格数字、方法和 P 值相符，是同一发表记录的两种载体。

## 复算
各行的 A、B 同列给出“存活、死亡”人数。Pearson、Yates 与双侧 Fisher 的结果由核查者计算。

|表 2 变量；A 对 B|A|B|刊载 P|Pearson P（df=1）|Yates P|Fisher P|
|---|---:|---:|---:|---:|---:|---:|
|病灶范围：广泛 对 局限|26,23|13,5|0.005|0.158675|0.258419|0.177258|
|放射性骨坏死：有 对 无|13,25|26,3|<0.001|0.000005138|0.000016392|0.000004344|
|颈动脉暴露：有 对 无|9,24|30,4|<0.001|0.0000004235|0.000001507|0.0000003700|

方法一节明确指定卡方检验；结果段同时明确给出 23/49 对 5/18 和 P<0.01。病灶范围的两组死亡比例确为 46.9% 与 27.8%（相差约 19.2 个百分点），最小期望格数为 18×28/67≈7.52。按印刷数字，Pearson χ²=1.986813。进一步固定表 1 的行合计 49/18 与列合计 39/28，穷举全部 19 张可能的四格表：在相同自由度下，舍入至三位小数所得 0.005 的表格数为 0。

## 下游记录和排重
[后续 2019 年列线图研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC6626898/)讨论引用该文中骨坏死和颈动脉暴露两组的死亡比例 65.8% 与 72.7%；二者来自上面能复现的两行。欧洲 PMC [引文接口](https://www.ebi.ac.uk/europepmc/webservices/rest/MED/23816556/citations?format=json&pageSize=1000)于本次查询返回 45 条引用记录。

## 复现
运行 `python recompute_npc.py`（Python 3 标准库）会下载校验指定版本 XML、提取并断言三张表，再打印 [机器输出](table2-results.txt) 和固定边际枚举。也可将相同 XML 的本地路径作为首个参数离线运行。整数超几何权重得出 Fisher 双侧精确概率，df=1 的卡方上尾用 erfc 表示。另用 SciPy 的 chi2_contingency 和 fisher_exact 独立核对。

## 证据边界与说明

**解释边界。** 差异方向仍存在；该样本的四格检验不足以支持正文所称的统计显著性。原因可能包括表格、检验结果或分析说明的差错。公开材料不足以判断哪项记录反映原始分析，亦不足以判断研究者的意图或否定病灶范围具有临床意义。另两项影像指标不受这一处重算推翻。归因或临床决策需要独立资料。

该 DOI 未在[Blacklight 公开的随机数种子数据清单](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)命中（下载文件 SHA-256 `b885a8e1ece0b5789f99e44347743cffccbcb5ef58812b45375a1f444bd3d0b7`）；清单不覆盖所有类型的统计报告问题。方法参照 [Handmer 的原始审计](https://science.caseyhandmer.com/alzheimers/)，本项目自行提取四格数据并独立重算。[Crossref](https://api.crossref.org/works/10.5732/cjc.012.10252) 关系字段和 [Europe PMC](https://europepmc.org/article/MED/23816556) 已查记录未列勘误；以 DOI 和统计量检索，未找到已发表的同项复算。PubPeer 直接查询返回 HTTP 403，排重仍有盲区。此报告不主张全球首次发现或正式认定科研不端。

固定边际枚举只适用于该表的边际及所述检验；引文计数不是对该 P 值引用次数的估计。
