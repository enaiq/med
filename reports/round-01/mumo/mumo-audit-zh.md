# 胃癌 MuMo 队列：公开数据中的总生存计时起点

## 核实的问题

1. **总生存期的日期起点：**[原文方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC11345439/)定义为诊断日到死亡或末次随访；[公开工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC11345439.1/41392_2024_1932_MOESM3_ESM.xlsx)的 385/390 条 OS 等于抗 HER2 治疗首日到终点的日数，明确二线及以上的记录为 78/80 条。
2. **事件日期顺序：**同一[工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC11345439.1/41392_2024_1932_MOESM3_ESM.xlsx)中，一条记录同时标记进展与死亡，进展日比死亡日晚 11 天。
3. **Lauren 分型：**[表 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11345439.1/PMC11345439.1.pdf)列肠型 17/271（63.84%）；17/271=6.27%，173/271=63.84%。[S1/S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11345439.1/41392_2024_1932_MOESM1_ESM.docx)与工作簿中肠型的计数差分别为 21 和 9，等于各表的分型空白数。

**范围。** [原文](https://doi.org/10.1038/s41392-024-01932-y)发表于由[四川大学华西医院主办](https://www.nature.com/sigtrans/partner)的 *Signal Transduction and Targeted Therapy*。这是一项包含 429 人、三家医院的治疗反应预测研究。两张数据表覆盖北京大学肿瘤医院 271 人与 119 人；研究另含 39 人的外部验证队列。核查日期：2026-12-18 UTC。

## 1. 生存时间复算

从[原文方法及表1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11345439/)与[出版商发布的源表（PMC 副本）](https://pmc-oa-opendata.s3.amazonaws.com/PMC11345439.1/41392_2024_1932_MOESM3_ESM.xlsx)读取定义和数值。两表的 L 列为抗 HER2 治疗开始日期、Q 列为死亡/随访终止日期字段 `Dead time`（删失由 E 列区分）；D 列为发表的 `OS`。将完整日历日差 Q−L 与 D 逐条比较，仅保留汇总：

| 工作表 | 可解析的记录 | OS = Q−L | 明确二线及以上记录中的相等数 |
|---|---:|---:|---:|
| anti-HER2 | 271 | 268 | 46 / 47 |
| anti-HER2+Immunotherapy | 119 | 117 | 32 / 33 |
| 合计 | 390 | 385 | 78 / 80 |

后来线判断只纳入 M 列明确编码为 2、3 或 3+ 的记录。其余 5 条也可解析（第一表 3 条、第二表 2 条）。[作者公开仓库同版本工作簿](https://github.com/czifan/MuMo/blob/3a4d33fbba57c1421af442fd116936e294caca05/4-Data.xlsx)与期刊补件逐字节相同。作者的[数据加载代码](https://github.com/czifan/MuMo/blob/3a4d33fbba57c1421af442fd116936e294caca05/data_loader/dataset.py#L36-L67)读取输入文件的 OS 字段；[验证代码](https://github.com/czifan/MuMo/blob/3a4d33fbba57c1421af442fd116936e294caca05/train_and_eval.py#L28-L37)用该字段计算一致性指数。

**另一项逐日核对。** 方法将无进展生存（PFS）定义为自治疗至进展、复发或死亡中最早者。在联合免疫组，一条记录标明进展及死亡均发生；进展日期晚于死亡日期 11 天，B 与 D 两个时长字段也相差同样天数。可核实的是工作簿内部的时间顺序。

**汇总敏感性复算。** 保持死亡/删失标记，分别用 D 和 Q−L 在未分层的两组重算 Kaplan–Meier 中位 OS，两种算法均得 455 天和 807 天。将上述一条 PFS 截至死亡日，联合组中位 PFS 仍为 334 天。

## 2. Lauren 分型：表 1、分组附表与工作簿的交叉核对

* 原文[印刷 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11345439.1/PMC11345439.1.pdf)和网页表 1 均列：271 人组肠型为 17（63.84%）。17/271=6.27%；173/271=63.84%。源表 AC 列代码 0、1、2 与空白的频数分别为 173、34、43、21。
* [补充表 S1、S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11345439.1/41392_2024_1932_MOESM1_ESM.docx)给出训练/验证拆分。肠型两部分相加为 155+39=194 和 69+22=91，对应源表代码 0 的 173 和 82；差额 21 和 9 恰等于各自 AC 列空白数。另两分型的计数逐组一致。[公开编码函数](https://github.com/czifan/MuMo/blob/3a4d33fbba57c1421af442fd116936e294caca05/data_loader/utils.py#L332-L343)把缺失编码为全零、肠型编码为不同向量。

## 3. 随机数流筛查

顺序、生成器、种子、窗口、阈值在检视数值结果前锁定。分别在两张工作表的 PFS、OS、肿瘤相关淋巴细胞比例和肿瘤比例列，按原始行序取 12 个连续有效值。省略有缺失或少于 6 种数值的窗口；禁止排序、拼接缺失或按条件寻找子序列。只比对 Python `random.Random`、NumPy `RandomState` 和 `default_rng` 的均匀及标准正态输出；各用 0、1、42、123、1234、2020、2024、2025 八个种子、前 32 个输出（21 个窗口）。对每种组合拟合一次线性缩放和平移，命中要求最大绝对残差除以实测极差 ≤ 10⁻⁹。

共 754 个实测窗口 × 1,008 个候选窗口 = 760,032 次比对，命中 0 个。两个临床时间列各贡献 260+108 个窗口；两个病理比例列在第一表各有 9 个合格窗口，在第二表均为 0。种子 42、偏移 3 的合成阳性对照唯一命中，在其中一值加 0.02 后为 0。

另检查同刊[食管鳞癌细胞图谱](https://doi.org/10.1038/s41392-025-02446-x)：[其原始质谱流式数据 OMIX011914](https://ngdc.cncb.ac.cn/omix/release/OMIX011914)为受控访问。期刊补件主要为图、分类资料和试剂表。

## 4. 来源版本、排重与复核入口

* 胃癌 XLSX：87,632 字节，SHA-256 `3c4cc940b3c228c074b3efcaa12746be0a998b9947d866fdf94c0549bc7ff103`。PDF 为 `0f1192d78137f2c18507f37b7c1b72f9976d5b319e4f2f09c4a1b0c141858d26`；含 S1/S2 的 DOCX 为 `56acb28b9a086ca17ea1bf987be267f8096825fc716c0c01a1f85b227b532c12`。工作簿使用 Strict OOXML，按 XML 关系解析，按含值行计数。

* [复算脚本](check_mumo.py)：Python 3.12.16、NumPy 2.3.5，运行 `python check_mumo.py`。可传入本地源 XLSX 作为唯一参数；设置 `CHECK_SUPPLEMENT=1` 另核对 S1/S2（下载约 83 MB）。脚本仅输出汇总。原理参见 [Handmer 的原始方法与局限](https://science.caseyhandmer.com/alzheimers/)及 [Blacklight 的首发说明](https://blacklight.science/posts/papers-report-rng-data/)。

## 证据边界与说明

工作簿无诊断日期。

这些代码展示实现，并非发表图表实际运行的记录。

更正哪一项须查源记录。未发布任何个人日期或行记录。

这只检验 5 个时长差和 1 个倒序案例；缺少诊断日期及公开工作簿相匹配的风险分组，不能用组级中位数判断原文风险分层曲线、AUC 或主要结论的稳健性。

重复但相关的窗口不作为独立统计试验。日数和病理比例经离散化，本筛查对四舍五入、打乱顺序、其他生成器等情形灵敏度有限。

该队列未纳入数值流筛查，亦不算作阴性。

* [Blacklight 全表](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) 500 条；[Metascience Observatory 全表](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) 409 个唯一 DOI（取回的两个快照均为 2026-12-17）。这两篇的 DOI 标识、PMID、PMCID、题名片段均未命中。以上两表针对随机数问题，不能覆盖其他性质的既有讨论。以胃癌 DOI、题名和主要差异检索，未定位讨论上述问题的已发表更正；[Crossref 的 DOI 记录](https://api.crossref.org/works/10.1038/s41392-024-01932-y)当时无相关更新字段。PubPeer 直接接口返回 HTTP 403。结论限于独立复算与上述检索范围。

**建议核实的问题：** 图 4 使用的 OS 起始事件究竟是确诊还是抗 HER2 治疗首日？第一时间点与实际绘图输入、缺失分型规则能否用分组汇总及版本信息加以核对？原始个案资料不是公开回复这些问题的前提。

逐例校核覆盖上述 390 人。工作簿缺少诊断日，无法区分同日诊治、字段定义差别或计时起点差别。公开材料不足以判定图 4 的实际输入、风险分层、AUC 或研究者意图。173 可作为待作者核实的排印修正；公开编码区别缺失和肠型，汇总差异不能证明模型将缺失当作肠型。
