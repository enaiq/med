# 肺癌公共验证：脑转移病例复用与 HIF1A 数据编号错配

## 核查发现

1. **中国期刊《Translational Cancer Research》将肺鳞癌生存曲线的编号写为 GSE7477。** 方法、结果、图 4F 和图注均使用此编号；NCBI 将该编号登记为细菌表达数据。人类肺鳞癌 **GSE74777** 的 107 例记录复得图中 HR **0.29（0.14–0.60）**、**P<0.001**。
2. **同篇 TCR 的图 4E 用验证队列自己的生存结局选择阈值。** GSE157009 的名义 log-rank **P=0.0431**；固定中位阈值 **P=0.0522**，把阈值搜索纳入 20,000 次置换的 **P=0.1431**。
3. **国际期刊对照：肺腺癌 PSMD12 的验证集复用了 86/116（74.1%）发现病例；9 例脑转移中有 7 例来自发现集。** Li 等将 GSE13213 列为独立验证并报告图 3E 的 AUC **0.737**。按正文的探针聚合和 GEO 公开标签复算，完整队列 AUC 为 **0.685**；只用新增的 30 例，AUC 为 **0.464**。

## 1. 从肺腺癌基础病例到 PSMD12 验证

[Takeuchi 2006](https://doi.org/10.1200/JCO.2005.03.8224) 的 [GSE11969](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE11969) 含 90 例肺腺癌。 [Tomida 2009](https://doi.org/10.1200/JCO.2008.19.7053) 的 [GSE13213](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13213) 含 117 例，其中 87 例标为 `dataset I`，另 30 例标为 `dataset II`。两个 Agilent 平台的 GSM 编号各自独立，例如 [GSM302996](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM302996) 与 [GSM333673](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM333673) 对应同一公开病例码 `AD001`。两库 87 例的公开病例码、分期、总生存日数、生存状态、复发部位和多项分子及临床字段逐例吻合。逐项映射见 [公开 GEO 编号对照](sample-crosswalk.csv)。

[Li 等 2025](https://link.springer.com/article/10.1186/s12967-025-06680-3) 以 GSE11969 的 89 例筛选发现标志物，并用 GSE13213 的 116 例做分组验证。按两库公开的复发字段及复发部位，将均为 `Unknown` 的同一例排除后，逐组重建论文 43/39/7 和 58/49/9 的人数。GSE13213 的 116 例中有 86 例是发现集患者，余下 30 例由 18 例无转移、10 例其他转移和 2 例脑转移组成。

按论文所述方法，从 [GPL6480 平台](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6480) 取 Gene ID 5718 的 `A_23_P77876`、`A_32_P12639` 两个探针，平均其 GEO 原矩阵数值，按脑转移病例表达较高的方向计算 AUC（并列计半分）。

| 病例范围 | 脑转移 / 其他 | 有利比较 / 总比较 | AUC |
| --- | ---: | ---: | ---: |
| 完整验证集 | 9 / 107 | 660 / 963 | 0.685358 |
| 与发现集共享的病例 | 7 / 79 | 433 / 553 | 0.783002 |
| GSE13213 新增病例 | 2 / 28 | 26 / 56 | 0.464286 |

完整验证集只有 **56/963** 个病例对的双方都来自新增子集。仅用一个探针时，新增病例的 AUC 分别为 **0.4732** 和 **0.4464**；新增子集共有 435 种两例脑转移的标签组合，双侧置换统计 **392/435=0.9011**。[图 3 原件](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC12175416.1/12967_2025_6680_Fig3_HTML.jpg)与[图 3E 复算](verify-psmd12.py)分别保存原报告值与重算结果。

国内的 [Wang 等 2022，《Journal of Thoracic Disease》](https://jtd.amegroups.org/article/view/68560/html)也将含这两库的 12 组 GEO 数据合并后随机切分为 1,084 条训练、354 条测试记录，随后另取 TCGA 作验证。按 GEO 原始组织学和 I–II 分期取数，两库各有 65 和 92 条早期肺腺癌记录，含 **62 对同一患者**。若这些病例全部进入论文的 GEO 样本且按记录均匀切分，期望约 **23.0 对**落在切分两侧。原文的另一个 TCGA 验证集与这一步为不同评估。

## 2. 反查 TCR 图 4F、4E 的来源和阈值

[Chen 等 2026，DOI 10.21037/tcr-2026-2375](https://tcr.amegroups.org/article/view/127807/html)发表在[中国香港出版的 TCR](https://www.ncbi.nlm.nih.gov/nlmcatalog/101585958)。[论文 PDF](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC13834624.1/PMC13834624.1.pdf)第 4、8、10 页和[图 4 的原文件](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC13834624.1/tcr-15-11-808-f4.webp)均标注 [GSE7477](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE7477)；该记录的物种字段为大肠杆菌。[GSE74777](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE74777)则为 107 例早期人类肺鳞癌；[GPL17586](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17586) 将 `TC14002197.hg.1` 匹配到人类 HIF1A。按文中每组至少 40% 的规则重选截点，得到低/高表达 **47/60** 例及 **9/33** 个死亡事件、HR **0.2853 [0.1353,0.6014]**；三处图示数值与此重算一致。按 30.4375 天折月，最长随访 **165.19 个月**，也与图 4F 的横轴范围相合。

| GEO 记录 | 本库择点 HR | 本库择点后普通 log-rank P | 固定中位点 P | 置换中重新择点 P |
| --- | ---: | ---: | ---: | ---: |
| GSE74777（107 例） | 0.2853 | 0.000460 | 0.00750 | 0.00190 |
| GSE157009（249 例） | 0.7156 | 0.04309 | 0.05220 | 0.14309 |

图 4E 刊出 HR **0.71 [0.52,0.99]**、**P=0.044**；GSE157009 的 HIF1A 探针 `200989_at` 复得低/高 **122/127** 例和 Cox Wald **P≈0.044**。同一队列用结局选择阈值、随后做普通 log-rank，与事先固定阈值的验证不同。置换检验每次重复同样的 40%–60% 阈值搜索，保留公开随访和删失记录。

## 复算

`python verify-psmd12.py` 复查两套病例资料、探针、AUC 与去重后置换值；可加 `--crosswalk` 输出公开 GEO 编号，或加 `--verify-publications` 检查 PDF、图件与 XML 的摘要。`python verify-hif1a.py` 用 NumPy/SciPy 复算 TCR 的两个公开人类队列。网址、字节数与摘要见 [sources.json](sources.json)，检索记录见 [prior-checks.json](prior-checks.json)。

## 既有证据与核查边界

[2014 年研究](https://doi.org/10.1186/1471-2407-14-40)已提醒两套日本队列可能复用病例；[CanPAS](https://wangjin93.github.io/CanPAS/news/index.html)已登记 87 例。新增部分是发表论文的具体分组、病例与结局交叉、公开探针及去重复算。对所列 DOI 的 Blacklight、Metascience Observatory 与公开检索结果未显示同项核查。PSMD12 的重算仅对应已公开的探针注释和矩阵，作者的分析快照未核到；30 例新病例仅有两例脑转移，不能据此判断标志物的总体效用。TCR 的编号错配呈现为人类数据可重现的来源错误，不证明数值伪造。GEO 随机切分的期望不等于实际跨组人数，统计核查不推断作者动机。
