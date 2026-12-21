# JMDB：两处转引中的组织学亚组范围

## 已核实的刊载差异

1. **《Journal of Thoracic Disease》把腺癌的总生存结果标成“非鳞癌组”。** 2013 年综述的中文和英文刊面均把 **12.6／10.9 月、HR 0.84［0.71–0.99］、P=.03** 连到非鳞组，两页的参考文献 [13] 均为 Scagliotti 等的 2008 年首报。首报摘要将这对中位数列给 **847 人的腺癌亚组**。FDA 表 12 的**完整非鳞组为 1,252 人**，中位数 **11.0／10.1 月**，HR 同为 **0.84**，区间 **［0.74–0.96］**。中英两页合计一条刊载差异。[中文刊面 L110、[13]][CNJ]；[英文刊面 L120、[13]][ENJ]；[原作者摘要][ORIG]；[FDA 表 12][FDA]。
2. **《肿瘤防治研究》把无进展生存 5.3／4.7 月标给“非鳞NSCLC”。** 讨论段 [2] 直接引同一首报，并写 **5.3／4.7 月**。NIHR 发布的证据评审摘要表 1 把这对中位数列给**腺癌或大细胞癌合计 1,000 人**，把含 252 人未另分型亚组的**完整非鳞 1,252 人**列为 **5.3／5.0 月**。两个层次的 PFS HR 分别为 **0.90［0.79–1.02］**、**0.95［0.84–1.06］**。同一中文段落将 **12.6／10.9 月**正确标给腺癌的总生存。[国内原刊，§3 讨论及 [2]][CRPT]；[NIHR 评审摘要表 1][HTA]。

## 人数与先刊

JMDB 为 `NCT00087711`。首报两臂 **862／863**，合计 **1,725**；FDA 组织学分层 **847＋153＋252＝1,252**，再加鳞癌 **473** 与随机总数闭合。[首报摘要][ORIG]；[FDA 表 12][FDA]。2017 年 *American Journal of Respiratory and Critical Care Medicine* 综述亦将 **10.9→12.6 月**写给非鳞组，并直接引同一首报 [77]，为在先同类刊载。[该综述正文及书目][AJR]。

## 证据范围

源文只核对成人公开人群汇总。第二项 PFS 分层来自 NIHR 证据评审表，和首报公开摘要各有出处；评审表 PFS 列未刊具体 P 值。本次限于转引标签与公开估计量；原始数据、临床实施和意图属于本次范围之外。固定树、在先公开检索及门限见 [evidence.json](evidence.json)。复算：`python3 verify_jmdb.py`。

[CNJ]: https://jtd.amegroups.org/article/view/1524/46372
[ENJ]: https://jtd.amegroups.org/article/view/1524/html
[ORIG]: https://pubmed.ncbi.nlm.nih.gov/18506025/
[FDA]: https://www.accessdata.fda.gov/drugsatfda_docs/label/2022/208419s004lbl.pdf#page=27
[CRPT]: https://html.rhhz.net/ZLFZYJ/html/8578.2015.07.010.htm
[HTA]: https://njl-admin.nihr.ac.uk/document/download/2035646#page=4
[AJR]: https://pmc.ncbi.nlm.nih.gov/articles/PMC5439022/
