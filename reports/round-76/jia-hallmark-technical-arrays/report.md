# GSE7803 宫颈癌外验：31条公开评分中三张为同组织的技术附加测量

1. 厦门大学附属中山医院 Jia 等（PLOS ONE, 2026）称锁定模型在 GSE7803 外验使用 **24 张浸润癌、7 张 HSIL**。作者 [S3 实际评估清单及预测][s3]将 GEO 标为 **Test Sample** 的 **3 张技术附加测量**同计为浸润癌；三个测量的名称分别关联原21份癌活检清单内的 **两个组织键**，其中两张来自同一肿瘤的不同处理、另一张是另一原病例RNA的不同用量；[建库原始说明的 Special Arrays 段][geo-readme]逐一确认。原建库论文主组及 GEO 验证档 GDS3292 均列 **21 浸润癌＋7 HSIL＋10正常**；GSE7803 的 41 项里把这三项另列为试测。[Jia 原刊 §§样本选择和外部验证、表1、表3][jia]；[GSE7803 原档][geo]；[Zhai 建库原文][zhai]；[GDS3292][gds]。
2. 按作者公开预测和原阈 **0.438915629075025**：31项表3 AUC 复得 **137/168＝0.815476**，排除三张附加试测后 28项为 **120/147＝0.816327**；准确率 **23/31＝74.19% → 21/28＝75.00%**，灵敏度 **16/24 → 14/21** 均为 **66.67%**，特异度均为 **7/7**。DeLong 95%区间分别为 **0.66481–0.96614**、**0.65915–0.97350**。[作者 S3][s3]；[独立复算][out]。

## 可复验台账

- Jia DOI `10.1371/journal.pone.0356465`。§Methods 写以 GSE63514 开发、以 GSE7803 做锁定外验，并固定 `0.4389156`。S3 ZIP 的 `GSE7803_metadata_analytic.csv`、`GSE7803_predictions.csv`、`GSE7803_threshold_metrics.csv` 提供实际标签、概率及阈值。对照作者 [S2 程序][s2] 的 05 脚本，公开矩阵的选列直接使用 S3 预指定清单。
- GEO源矩阵共有41张，原样本级类别是 **frank carcinoma 21、intraepithelial lesion 7、normal 10、Test Sample 3**。三张附加测量都出现在 S3 的癌类，原阈把其中 **2 张预测为癌、1 张为 HSIL**。使用 GEO 表头的源级分类直接决定排除条件；所有预测和阈值保持冻结。两组重复的实际原始组织名称及访问编号留在官方原件，公开报告仅给聚合。
- [2017年来源纳入表][prior]也把 GSE7803 的主癌分析写为21份，作为历史正控。“三张进入 Jia 的实际预测”及其固定阈值敏感性为本次具体核对结果。
- 源摘要：GSE7803 gzip `fc4e59f5f7f9fe48d15c89f81d88a562e986d7d15d76ee2919eb64fbb71b5282`；S3 ZIP `b613a353580614a849d0088450d505be4dac952b44c07111d64f9ccfc2404e4e`；建库说明 `4ee73b8395ed5601ba04303e2ac911d3996d028b6ba47b737ca489bf6d226544`。
- `python3 verify-audit.py | cmp - audit-results.json` 可冷取两公开原件；离线加 `--source-dir`，使用文件名 `GSE7803.gz` 、`jia-s003`、`GSE7803-readme.txt`。程序逐预测复得作者三位 AUC 及原 DeLong区间，再对排除对照做等规则复算。

## 解释边界

这是外验内部技术重测与样本计数的问题，非 GSE63514 训练接触 GSE7803 的证据。原库的技术附加样本基于浸润癌活检可有合理的技术一致性用途，折入以独立活检为统计单位的外验则改变权重。排除前后 AUC 差极小、临床估计不确定性仍较大。作者已公开可直接复核的分数、代码与阈值，并在原文明确限制临床解读。2026-12-19 UTC 查 DOI、题名、GSE7803＋Test Sample及期刊更正、[PubPeer][pubpeer]、Blacklight、Metascience 和 med 默认分支 DOI 索引，未见同一实测分析，范围限于当时可检索来源。

[jia]: https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0356465
[s2]: https://doi.org/10.1371/journal.pone.0356465.s002
[s3]: https://doi.org/10.1371/journal.pone.0356465.s003
[geo]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE7803
[geo-readme]: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE7nnn/GSE7803/suppl/GSE7803_Readme.txt
[zhai]: https://pubmed.ncbi.nlm.nih.gov/17974957/
[gds]: https://ncbi.nlm.nih.gov/sites/GDSbrowser?acc=GDS3292
[prior]: https://www.oncotarget.com/article/22689/text/#T1
[pubpeer]: https://pubpeer.com/search?q=10.1371%2Fjournal.pone.0356465
[out]: ./audit-results.json
