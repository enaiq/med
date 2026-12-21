# COLUMBA：中文传播中的非劣效、PFS 与受试人数

## 已核的刊载差异

1. **企业公告将 COLUMBA 与另外两项试验并列，并合述 PFS 和 ORR“得到显著改善”。** 公告所引 COLUMBA 会刊把总缓解率（ORR）作为预设共同主要非劣效终点之一。正式初报两组为 **108／263、96／259**（复算 **41.1%／37.1%**），相对风险 **1.11（95% CI 0.89–1.37）**。无进展生存（PFS）是主要次要终点；两组中位数 **5.6／6.1 月**，首次报告及终版的风险比区间均含 1。[杨森中国公告][SP]及[同稿参考1][SPREF]；[作者会刊 8005][ASCO]；[作者初报][INIT]；[作者终版][FINAL]。
2. **梅斯医学资讯把 263／259 人写为两组“接受”治疗的人数。** 原作者将 **263／259** 列作随机分派；FDA 跨学科审评把 **260／258** 列为实际受治者，合计 **518** 人。梅斯同段的 **41.1%／37.1%** 则与原随机疗效人群的 **108／263、96／259** 对应。[梅斯资讯，COLUMBA 段][CN]；[作者初报][INIT]；[FDA 审评 PDF 第119页][FDA]。

## 两个随访截次

| 作者报告 | 随访中位数 | 中位 PFS，SC／IV | PFS HR（95% CI） |
|---|---:|---:|---:|
| 2019 ASCO 8005 | 7.5 月 | 5.6／6.1 月 | 0.99（0.78–1.26） |
| 2022《Haematologica》 | 29.3 月 | 5.6／6.1 月 | 0.98（0.81–1.19） |

COLUMBA 登记号为 **NCT03277105**，也是公告中的 **MMY3012**。作者终版 Methods 保留 ORR 的共同主要非劣效角色，并把 PFS 列在主要次要终点顺序中。表中组名仅作识别， 两个 PFS 估计各归所属随访。[作者会刊][ASCO]；[作者终版 Endpoints and analyses、Efficacy][FINAL]。运行 `python3 verify_columba.py` 可复算人数和精度。

## 范围

第一项只核企业合句能否逐项用于 COLUMBA，不评价另外两项试验或整份公告。第二项核资讯的分析集标签。两处属于企业和资讯传播，并非两篇同行评议论文。原刊存在勘误题录（DOI `10.1016/S2352-3026(20)30296-9`）；受阻正文与等价入口停止，本报告不判断勘误全文内容。公开查重范围与实际所见录于 [evidence.json](evidence.json)。这些结果不判断动机，也不构成临床建议。

[SP]: https://www.xian-janssen.com.cn/en/node/1669
[SPREF]: https://www.xian-janssen.com.cn/news/1670
[CN]: https://www.medsci.cn/article/show_article.do?id=d732193564a3
[INIT]: https://pubmed.ncbi.nlm.nih.gov/32213342/
[ASCO]: https://ascopubs.org/doi/10.1200/JCO.2019.37.15_suppl.8005
[FINAL]: https://haematologica.org/article/view/10587
[FDA]: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2020/761145Orig1s000MultidisciplineR.pdf#page=119
