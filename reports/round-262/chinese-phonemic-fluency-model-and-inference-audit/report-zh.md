# 音位流畅性：诊断指南的模型转引与普通检验复算

## 核查发现

1. **《中华医学杂志》指南把81%／84%／5.1列在COWAT与RAVLT两项测试的合用句。** 实引[131]的原刊结果与表2给出三个模型变量：英语字母流畅性COWAT、RAVLT再认和受教育年限。原作者把英语流利列为该结果适用人群的条件之一。指南在同段分别介绍中文任务及这组准确性数字。[国内指南，COWAT节及参考文献131][G]；[Tierney原刊，Results、表2、Comment][J]。
2. **北京协和队列表3音位流畅性印P=.127；同列均值、SD和人数给普通双侧Welch P=.03041、等方差P=.02528。** 两列为101人5.2±2.1、75人6.0±2.6。容许各输入在一位小数范围内变动，普通两组检验的保守P上界分别为.06476和.05484。[协和原刊，统计方法及表3][P3]。

## 数值对照与版本

- Tierney原刊摘要列 probable AD 31人、SIVD 31人。若同一阈值下用这两个完整整数分母，81%和84%各有一个人数候选：25／31与26／31。由候选精确比例得阳性似然比5.0；用已印的0.81和0.84再做商为5.0625，按一位小数即5.1。这两种复算分开保留；原刊明确将教育协变量计入。同一段的英语证据与中文版任务介绍分别标注。[Tierney原刊][J]
- 协和原刊另列音位的二分结果4／101与1／75。普通Pearson χ²=1.076143，P=.299562，复得表4印数.300；它是与表3分数比较有别的正对照。原刊整体病例年龄27–75岁、语言范围为普通话，且明确允许分布不满足时使用非参数分析。参考文献17实引石等2009年《词语流畅性测验对阿尔茨海默病的诊断价值》；CN-NORM共识的参考文献23亦实引此文。这两个条目用于辨认中国流畅性文献谱系。[协和原刊，方法及文献17][P]；[协和表4][P4]；[CN-NORM正文及文献23][N]。

同目录 `inputs.json` 记录已印聚合；运行 `node verify.js` 可复现 `results.json`。近邻排重见 `prior-checks.json`。

[G]: https://cmab.yiigle.com/uploads/guide_html/%E4%B8%AD%E5%9B%BD%E7%AE%80%E7%9F%AD%E8%AE%A4%E7%9F%A5%E6%B5%8B%E8%AF%95%E5%9C%A8%E7%97%B4%E5%91%86%E8%AF%8A%E6%96%AD%E4%B8%AD%E7%9A%84%E5%BA%94%E7%94%A8%E6%8C%87%E5%8D%97.html
[J]: https://jamanetwork.com/journals/jamaneurology/fullarticle/780627
[P]: https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0137921
[P3]: https://journals.plos.org/plosone/article/file?id=10.1371%2Fjournal.pone.0137921&type=printable#page=5
[P4]: https://journals.plos.org/plosone/article/file?id=10.1371%2Fjournal.pone.0137921&type=printable#page=6
[N]: https://jogha.org/documents/issue201902/jogh-09-020320.htm

## 证据边界

指南的同段编排不等于它明确声称这组数字由华语人群验证；英文模型结果、中文任务说明与中文应用各自有独立范围。整数候选和双舍入只是相容性演算。协和表3逐行采用的具体检验未从刊面确认；非参数、缺失或另行调整单位可以改变P值。石等原刊全文入口未打开，本报告只用正式引文辨认作品。公开索引检索只覆盖已记录的查询；这些出版核对不判断作者意图、原始记录真伪或个人诊疗。
