# 中文 C-AGS 证据链：同一 391 人验证记录的对象、量尺与信度

## 已核事实

1. **同一条验证记录在两刊对应不同人群。** [《中国医药导报》王诗源等 2026 年综述 §1.1、表1](https://www.zgyydb.ac.cn/zgyydb/article/html/202613006) 将辛大君 2017 年 C-AGS 的 391 名参与者列为痴呆症患者照顾者；同篇 §3.3 将该原验证对象写为癌症患者主要照顾者。[同第一作者的 Frontiers 综述表1](https://www.frontiersin.org/journals/psychology/articles/10.3389/fpsyg.2026.1709822/full) 也把这 391 人列为癌症患者照顾者。两刊的 C-AGS 总 α 同为 **.896**。
2. **27 项与 31 项对应同一论文中的两种工具。** [国内综述表1、§3.3](https://www.zgyydb.ac.cn/zgyydb/article/html/202613006) 对 C-AGS 分别刊载 **7 域／27 项**和 **7 域／31 项**。[Frontiers 表1–2](https://www.frontiersin.org/journals/psychology/articles/10.3389/fpsyg.2026.1709822/full) 将前者列为 C-AGS（391 名照顾者、27–135 分），将后者列为 C-PGAC（388 名晚期癌症患者、0–93 分）。
3. **分域 α 的刊载下端相差 .081。** [国内综述 §2.3.4](https://www.zgyydb.ac.cn/zgyydb/article/html/202613006) 将纳入研究各工具总体和各维度的 α 概括为均 ≥.70；[Frontiers 表2](https://www.frontiersin.org/journals/psychology/articles/10.3389/fpsyg.2026.1709822/full) 对同一辛氏 C-AGS 列七个分域 α 范围 **.619–.856**。下端末位上界 .6195，与 .70 相距 .0805。
4. **筛选范围和同一纳入条目的出版类型相异。** [国内综述 §2.1、总结、参考文献 [12]](https://www.zgyydb.ac.cn/zgyydb/article/html/202613006) 把辛文列入 12 项研究，同时陈述检索限中英文期刊文献；书目 [12] 将辛文标为 **学位论文 [D]**，[Frontiers 参考文献](https://www.frontiersin.org/journals/psychology/articles/10.3389/fpsyg.2026.1709822/full) 也写作西南医科大学硕士论文。

## 定位与复算

- **两项工具共享书目，分母、对象和量尺分别列示。** 王诗源等《中国医药导报》2026;23(13):36–42，DOI 10.20047/j.issn1673-7210.25110206，表1辛 [12] 行与表2 C-AGS 行同连到辛大君《晚期癌症患者及其家属悲伤反应研究》（泸州，2017）。Shiyuan Wang 等 DOI 10.3389/fpsyg.2026.1709822，在表1同一作者年下紧邻列两个人群，表2对应两种计分和 α：C-AGS 为 27 项、7 域、总 α .896；C-PGAC 为 31 项、7 域、总 α .919。计分端点复算正对照：27×[1,5]=[27,135]，31×[0,3]=[0,93]。国内表1的 391、27、7 域及国内表2的 α .896 均与 Frontiers 的照顾者行闭合。31 的吻合仅是字段对应。[国内原刊](https://www.zgyydb.ac.cn/zgyydb/article/html/202613006)；[Frontiers 原刊](https://www.frontiersin.org/journals/psychology/articles/10.3389/fpsyg.2026.1709822/full)
- **对象筛选和国内实际应用。** 国内综述以成年痴呆患者主要照顾者为资格，其 §3.3 另引用张雪芹、王卫红 [26]。《现代临床护理》2021;20(1):8–13 的[期次公开摘要](https://xdlchl.boyuancb.com/Magazine/GetIssueContentList/?Issue=1&PageSize=12&Year=2021) 报告对 238 名老年痴呆患者主要照顾者使用 AGS 调查，得总分 88.38±15.97。该摘要把 AGS 放在现况调查中，辛氏来源是综述单独列出的测量学证据。公开筛选流中，902−651=251；6 项开发验证＋6 项翻译验证＝12 项。
- **共同登记号与范围。** [国内综述 §1.1](https://www.zgyydb.ac.cn/zgyydb/article/html/202613006) 与 [Frontiers 综述注册及资格段](https://www.frontiersin.org/journals/psychology/articles/10.3389/fpsyg.2026.1709822/full) 均写 PROSPERO **CRD42024624205**。前者公布痴呆主要照顾者资格，后者的资格涵盖慢性病患者及其照顾者，并在表1分列癌症与痴呆来源。共同号仅定位两刊自己的声明。先行广范围综述已公开 C-AGS 和 C-PGAC 的区分，本案复核其后国内综述的具体字段。

## 复现

运行 `node verify.js`，同 [results.json](results.json) 对读。各页位置、公开索引查重和固定仓库近邻见 [sources.json](sources.json)、[prior-checks.json](prior-checks.json)。

## 限制与解释

本报告核查两刊各自的公开转录；未取得辛氏学位论文原文及可核的登记条文，不把两个综述当作两份独立原始验证，也不据相同注册号判断协议版本或推断双重发表。两类样本各有公开人数标签；其参与者之间的关系、纳入学位论文的具体检索途径均待原材料确认。国内 2021 应用仅取已公开的期次摘要及确切引文，不能据此认定特定版本已在该痴呆队列独立验证。C-AGS 是照顾者预期性悲伤工具；本案和 R187 的照顾者内疚感 CGQ，以及国内本刊 [21] 另称的 Caregiver Grief Questionnaire 均区隔。本报告不替代 COSMIN 再评级，不推断编辑或分析流程及作者意图；不含量表原题、个体和受限来源。
