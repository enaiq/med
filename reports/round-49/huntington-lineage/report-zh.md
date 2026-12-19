# 亨廷顿病 CAPZA1：同一队列的两种血液芯片与外部复核

## 核查结果

1. **《南方医科大学学报》把同一批31人的双平台血液测量称为两个独立人群队列。** 毛莹等原刊前言与讨论两次明确这一单位。原始研究把同一批全血的 Affymetrix 与 CodeLink 检测分成两个档案：12人已现症、5人处于较晚的症状前阶段、14人为健康对照。两个 GEO 档案各31条记录，31条公开代码逐一对应。图1K的唯一共同上调基因 CAPZA1 来自同一批5位症状前携带者与14位对照的跨平台比较。[毛等正式 PDF，印刷2623、2626–2627](https://www.j-smu.com/CN/article/downloadArticleFile.do?attachType=PDF&id=19836#page=2)；[Borovecki 等源研究，Results、图1A/B](https://pmc.ncbi.nlm.nih.gov/articles/PMC1182457/#f1)；[GSE1751](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1751)；[GSE1767](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1767)。
2. **同篇图1J把18和41个下调基因归到了相反的平台。** 正文印刷2625页和图1A/E同读为 GSE1751 18、GSE1767 41；图1J在两个平台标题下依次画41、18。图1A内嵌标题写已现症对健康对照（HD vs N）；英文图注同一位置把 N 称为症状前携带者，同时列第三个面板 C 为已现症对症状前携带者（HD vs P）。[正式 PDF，图1及图注](https://www.j-smu.com/CN/article/downloadArticleFile.do?attachType=PDF&id=19836#page=5)。
3. **真正另取样的外部 RNA 测序图1O可精确复算；加入源研究采用的血细胞组成指标后，名义 P 从0.0377变为0.0643。** 在 GSE51799 33位对照、27位症状前携带者上，校正年龄和性别得到 logFC 0.2970605、双侧经验贝叶斯 P 0.0377250，四舍五入与图1O相同。加入血红蛋白标签比例，估计为0.2532709、P 0.0642620；再加测序仪器，估计0.2564533、P 0.0631458。按仪器分别拟合，GAIIx 为 +0.477（27对照、21携带者），HiSeq 2000 为 −0.470（各6人）；共同年龄/性别斜率模型的组别×平台项 P 0.010599。[毛等图1O](https://www.j-smu.com/CN/article/downloadArticleFile.do?attachType=PDF&id=19836#page=5)；[GSE51799](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51799)；[原数据论文 Methods，印刷1350](https://pmc-oa-opendata.s3.amazonaws.com/PMC4592077.1/PMC4592077.1.pdf#page=2)。

## 验证一：31人、62条阵列记录

原始源文的微阵列比较从17位携带者和14位对照取全血，Affymetrix 和 CodeLink 分开出图。对应至 NCBI 两档，登记号各异，病例和对照公开标签、组织、核酸类型逐一相合。五名症状前者在源论文明确属于较晚的症状前组；该源稿另有更早的一组，这是独立的分层实验。GEO 正式探针编号 208374_s_at、NM_006135.1_PROBE1 指向同一基因 CAPZA1。用两档公开归一化强度取 log₂后，从症状前至对照的组均值差分别为1.727和1.569，显示两种测量各自支持这个方向；它们共享供者。探针在全31人的 Pearson r 为0.937，限定五位症状前携带者为0.201；分组影响与个体一致性是两个量。原源稿图2B也早已列 CAPZA1，2020年的既有分析进一步明确将它列入症状前候选。[源稿图1–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC1182457/)；[2020年既有分析](https://pmc.ncbi.nlm.nih.gov/articles/PMC7582902/)。

| 原刊图号 | 标题/正文的比较 | 图上读数 |
|---|---|---|
| 1A | GSE1751，HD vs N | 上调229，下调18 |
| 1E | GSE1767，HD vs N | 上调90，下调41 |
| 1J | 左 GSE1751，右 GSE1767 | 左41，右18 |
| 1K | 两平台症状前对健康对照的上调清单 | 左单独21，共同1（CAPZA1），右单独6 |
| 1O | GSE51799，27症状前对33对照 | 年龄和性别调整 logFC 0.297、P 0.0377 |

图证固定在原 PDF 第5页、原嵌图2031×2821，完整 JPEG SHA-256 为 a04110d8d2fa4c653ec16b601ebc927c4012498d413aacf98c4c7624543647cf。脚本在固定坐标 OCR，并将A/E与J的图头、图数逐项核对。K和O保留为读图正对照。

## 验证二：可复现的测序结果对模型和仪器敏感

GSE51799 作者标准化数据有16,657基因、124样本。其公开 per-sample 条目提供分组、运动分、年龄、性别、仪器和血红蛋白标签比例。以全部33个对照及运动分≤5的27名携带者固定分析队列。该比例是源研究使用的网织红细胞含量代理；本轮沿用其协变量意图，比较同一60人的年龄/性别模型，同时保留各仪器内方向。正式全基因、等残差自由度、默认 limma 方差收缩复算图1O P 值，不把这个单基因检验另解释为全基因FDR。

| 同一 RNA 档重算，携带者减对照 | logFC | 双侧 P |
|---|---:|---:|
| 年龄＋性别（原图） | 0.29706 | 0.037725 |
| 年龄＋性别＋仪器 | 0.30097 | 0.036286 |
| 年龄＋性别＋血红蛋白标签比例 | 0.25327 | 0.064262 |
| 年龄＋性别＋仪器＋血红蛋白标签比例 | 0.25645 | 0.063146 |
| 仪器间效应差（组别×仪器项，控制年龄＋性别） | −0.88403 | 0.010599 |
| 同上并加入血红蛋白标签比例 | −0.85538 | 0.009601 |

独立人源全血 [TRACK-HD 原始登记 GSE135589](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE135589) 提供跨来源对照。以源数据标记的近、远症状前两组为合并携带者，使用 GPL570 两条 CAPZA1 探针，在第1年35对24（校正年龄、性别、中心）的平均效应为 +0.03826，普通双侧 P 0.70468；第3年30对20为 −0.08111，P 0.38666。两时间点按原作者描述存在纵向重复，分别列示。此前不同队列曾得到不同复验结果，正向例见 [Lovrecic 等2009](https://pubmed.ncbi.nlm.nih.gov/19844910/)，其它队列见 [Runne 等2007](https://pubmed.ncbi.nlm.nih.gov/17724341/) 及 [Mitchell 等2020](https://doi.org/10.1093/braincomms/fcaa172)。

## 同类脑组织旁证：404条芯片是203个组织键

[Hodges 等原研究](https://pubmed.ncbi.nlm.nih.gov/16467349/) 报44位 HD 供者、36位对照，涵盖多个脑区。[GSE3790](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3790) 的201条 U133A 与203条 U133B 阵列登记，201条组织键的脑区、诊断及源注释在两边逐一相合，另2条见 U133B。源头诊断读数为 A 114 HD/87对照、B 114 HD/89对照。[Dash 等正式原刊](https://mdpi-res.com/d_attachment/applsci/applsci-15-08286/article_deploy/applsci-15-08286.pdf) §2.1 列100 HD/101对照和101 HD/102对照；§2.2 把两平台作为两个研究输入并以 Fisher 法结合 P，§2.4 按列随机划分。按该文选取的 [GSE26927](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26927) 10 HD/10对照相加，源数据档为238 HD/186对照、424条；§3.3 则印238正常/186 HD，总426，另列训练339、测试87。出版者[补件图S2](https://mdpi-res.com/d_attachment/applsci/applsci-15-08286/article_deploy/applsci-15-08286-s001.zip) 的柱高给出训练190 HD＋149对照＝339、测试48 HD＋37对照＝85，类别及总数与三源 GEO 一致。另一个人源外验 GSE33000 源登记为157 HD、157非痴呆对照（另有310条 AD），非AD两组合计314，原稿§2.1合计栏写304。图表分母和独立性是两项结果；训练/测试实际名单需由作者对应。

## 可复验资料

[来源清单](sources.json) 固定原档下载链接、版本哈希和图号定位；[结果](results.json) 和 [程序](verify.py) 只保存聚合，[范围](registered-scope.md) 说明各分母。[查重记录](prior-checks.json) 保存公开更正、同行评论、Blacklight、Metascience Observatory 等检查。运行需要 Python 的 NumPy、SciPy、Pillow，以及 Poppler 与 Tesseract：

    OPENBLAS_NUM_THREADS=1 python verify.py --cache ./hd-source --out recomputed.json

## 解释边界

主发现是毛等原刊与源档之间的人群独立性用语、图中文字和统计规格差异。同样本跨技术的验证允许确认检测方向，它不能代替第二个独立人群。GSE51799 正式外部结果已成功复算；模型敏感性和平台异质性并非机制反证，平台小组较小，仪器、样本组成和其它相关因素未分离，图1O也未被认定为无效。TRACK-HD 检查是跨独立来源的方向敏感性检查而非等效检验，不否定其它人群结果。脑组织芯片是技术测量，组织和供者是不同分母；在缺少下游实际训练个体列表时不推定交叉率或作者意图。源稿复用及 CAPZA1 初始候选非本轮首报，历史公开论文已有说明；本轮指向国内论文明确写法及原图、原数重算。公开索引的查重检索有覆盖界限，非期刊调查结论。
