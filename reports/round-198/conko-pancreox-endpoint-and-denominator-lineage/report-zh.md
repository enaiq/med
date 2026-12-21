# 晚期胰腺癌二线证据：CONKO‑003 与 PANCREOX 的终点、引文和分析人群

## 已核事实

1. **两个刊载来源都把 CONKO‑003 的疾病进展时间列成无进展生存。** 《协和医学杂志》§1.2 引用 [23]，把 **2.9／2.0 月，P=.019** 写成中位无进展生存（PFS）。《世界胃肠病学杂志》表 1 列 **2.9／2.0 月**，同一栏题为 PFS。所引 Oettle 原刊摘要把同一组数及 P 值标作**至疾病进展时间（TTP）**；北大肿瘤医院同期编译也写疾病进展时间。[协和原刊 §1.2 及 [23]][CX] · [WJG 表 1][WJG1] · [Oettle 原刊摘要][CONKO] · [北肿机构原页][BJC]
2. **北大肿瘤医院把 54.1 月的中位随访写成平均随访。** 原刊摘要列 **54.1 月为中位数**，院方《全球肿瘤快讯》同数标作**平均**。这篇快讯同段把 **168** 名随机与 **160** 名分析分开；WJG 的 CONKO‑003 表格使用 **160**，与主要分析人群对应。[北肿公开原页][BJC] · [原刊 Results][CONKO] · [WJG 表 1][WJG1]
3. **WJG 表 1 把两个独立试验挂到同一本书目。** PANCREOX 和下一行 NAPOLI‑1 都印 **[37]**，实际 **[37] 是 Gill 的 PANCREOX**；该刊自己把王等的 NAPOLI‑1 原著列作 **[23]**。相邻 CONKO‑003 的 **[36]** 对应 Oettle 原著。[WJG 表 1][WJG1] · [同刊参考文献 23、36、37][WJG] · [《协和医学杂志》相邻实际引文][CX]

## 人群复算及正对照

| 统计角色 | 正式来源及对位 |
|---|---|
| CONKO‑003 随机和主要分析 | **168／160**，相差 **8 人**。FDA 2015 年审评已分别列此二数及分析人群口径。用原著公开的两臂 **29 (38.2%)**、**6 (7.1%)** 按一位小数反求，第一组候选 **76**，第二组候选 **84 或 85**；两组加总限定 **160** 时唯一为 **76＋84**。这是公开格作解析集正控。[Oettle 摘要][CONKO] · [FDA 审评相应段][FDA] |
| PANCREOX 同文阳性对照 | 《协和医学杂志》相邻 [24] 的中位 PFS **3.1／2.9 月、P=.99** 和中位 OS **6.1／9.9 月** 与 Gill 首报摘要吻合；后者明确把 **PFS** 定为主要终点，另外列 OS **P=.02**。CSCO 2016 正式学会页面也分开两项临床结局。[协和 §1.2 与 [24]][CX] · [Gill 正式摘要][PAN] · [CSCO 原页][CSCO] |
| PANCREOX 早期申办方缓解分母 | 独立公开统计摘要列随机 **54／54**、安全 **49／53**。同页 ORR **5（13.2%）／4（8.5%）**、DCR **22（57.9%）／30（63.8%）** 逐项反演均唯一给同组 **38／47**。将同两组分子直接除以随机 **54／54** 会得 ORR **9.3%／7.4%**，DCR **40.7%／55.6%**。整数分母是按字面反推，角色保留为该摘要的比例分母候选。[Sanofi OXALI_L_04918，公开统计摘要 pp.1–2][CSR] |
| 同一 PANCREOX 的两种发布 | 申办方摘要列 PFS P＝**.8283**、OS **6.0／9.8 月，P=.0355**；2016 首报公开摘要列 PFS P＝**.99**、OS **6.1／9.9 月，P=.02**。二者各自保留；早期摘要的 **3.0／2.8** 明写在疾病进展时间句。[申办方结果段][CSR] · [首报摘要][PAN] |

[出处定位](sources.md) · [原数](source-values.json) · [公开先例与固定版排重](prior.json) · [离线复算](verify.py) · [结果](results.json)。在本目录执行 `python3 verify.py | diff - results.json`。

## 范围

本案核查正式载体中已公开的群体汇总、书目与终点标签；这些证据不用于判断人员意图或原始数据真实性。TTP 与 PFS 的文字差异本身不能证明删失处理或重新估计结果；两期 PANCREOX 数字各隶独立发布文本，未推定参加人数差或统计模型。既有 FDA 审阅与学界公开讨论另列；外部排查覆盖具名检索，不作全球首见保证。访问受限的同源全文及等效渠道、图、个人记录和临床实施内容均未进入证据包。

[CX]: https://xhyxzz.pumch.cn/cn/article/id/3de8d542-3b0f-4a81-8a02-ff483357757f
[WJG1]: https://www.wjgnet.com/1007-9327/full/v27/i17/1847-T1.htm
[WJG]: https://www.wjgnet.com/1007-9327/full/v27/i17/1847.htm
[CONKO]: https://pubmed.ncbi.nlm.nih.gov/24982456/
[BJC]: https://www.bjcancer.org/Hospitals/Journals/ArticleIndex/800
[FDA]: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2015/207793Orig1s000CrossR.pdf#page=10
[PAN]: https://pubmed.ncbi.nlm.nih.gov/27621395/
[CSCO]: https://www.csco.org.cn/cn/ncontent.aspx?oid=7775
[CSR]: https://www.sanofi.com/assets/dotcom/content-app/clinical-studies/pharma/Letter-O/oxali_l_04918-summary.pdf#page=2
