# R51｜境内期刊《Precision Radiation Oncology》：口咽癌外验分母与 ICC 选模

## 已核事实

1. **HN137 的 74 例与 TCIA 仅按口咽位置和 AJCC III–IV 筛选逐格对应，其中手术字段为“yes”有 3 例。** 官方 137 人中有 88 名口咽原发；分期筛得 74，男女 **57/17**、III/IV **14/60**、治疗类别 **37/11/26**，均和原刊表1相同。两个公开版本中符合分期且手术字段为“no”的均为 **71**；源字段的 74 人中位年龄 **58.5**，刊表为 **62**。[正式原文 pp8–9、表1](https://journal.hep.com.cn/pro/EN/10.1002/pro6.70056)｜[TCIA HN1 数据及字典](https://www.cancerimagingarchive.net/collection/head-neck-radiomics-hn1/)
2. **MDACC 的 473 人可由该公开临床表仅取 III–IV 精确复得。** 公开 492 行取分期后，与表1年龄中位数 **57**、男女 **411/62**、分期 **67/406** 及四个治疗人数 **46/257/46/124** 逐项同。473 条中的 **67** 条也在 TCIA 已公示的 Atlas 重用名单；其中 **3** 条在两档均标死亡，Atlas 的原因均为 **Non cancer related**。当前 HNSCC 总目录可配 **472** 条 CT、**458** 条兼具 CT 与 RTSTRUCT，单列口咽影像子目录为 **395／386**。[原刊纳入标准](https://journal.hep.com.cn/pro/EN/PDF/10.1002/pro6.70056)｜[TCIA MDACC 两份正式来源与映射](https://www.cancerimagingarchive.net/collection/hnscc/)
3. **§2.4 用 HN137 与 HNSCC 上的 OS 模型表现决定最优 ICC 阈值；同两队列在 §2.5 和表3–4 作为外部评估列。** 表3使用高／低 ICC 特征的对照是阈值选择后在两队列上的表现。表4中整合模型相较单纯放射组学，HN137 三年 SVM AUC **.6682 vs .6689**，HNSCC 三年 LR AUC **.7379 vs .7516**；其余六个外验配对在这种对比下为增益。[原刊 §2.4–2.5、表3–4](https://journal.hep.com.cn/pro/EN/PDF/10.1002/pro6.70056)

## 来源与复算

DOI [10.1002/pro6.70056](https://doi.org/10.1002/pro6.70056)，Yongqiang Wang 等，2026。原刊纳入条件为 III–IV 期原发口咽癌、未手术，并排除死于非癌因者；其文同时以癌症相关死亡定义所称 OS。HN1 [官方数据字典](https://wiki.cancerimagingarchive.net/download/attachments/52762760/Data_dictionary_for_HEAD-NECK-RADIOMICS-HN1_Clinical_data%20July%2029%202020.txt?api=v2) 明确 `cancer_surgery_performed` 是治疗过程中是否做过手术；公开临床文件提供总死亡事件而无死因字段。MDACC 正式 Radiomics 临床表提供生命状态，Atlas 子档及官方 70 人重用清单使其 67 条阶段候选可对照死因。Atlas 与 Radiomics 四条生命状态不同，报告的三条均经两档共同判为死亡。TCIA 的 [2022 临床端点时长更正](https://www.cancerimagingarchive.net/analysis-result/oropharyngeal-radiomics-outcomes/) 是既有公告；本包仅核临床行数和字段本身，旧新文件的时长单位、起算点及处理可能不同，数值位置变化不直接转换成论文终点变化。

[取件清单](SOURCES.md)｜[聚合结果与源指纹](cohort-results.json)。仅核官方开放临床表和公开系列目录，全体统计以备复查。

## 解释边界

表1多字段精确的公开筛法用于识别发表分母的来源候选，作者没有公布实际纳入名单；手术发生时点、原因认定或历史影像访问版本可以解释部分差异。当前影像目录的 CT/RTSTRUCT 是物理可见系列计数，RTSTRUCT 存在亦不保证目标轮廓可用。真实机构分离和阈值选择独立是两件事；两档仍是不同机构来源。AUC 的点差异不能单独判断统计显著性，更不能判断作者动机。
