# 第四轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与仓库复核 |
|---|---|---|
| FAMILY 乳腺癌 III 期试验 | 同一主要 PFS 的 HR 0.63、下限 0.47、P=.003，图 2 与表 2 区间上限为 0.99，图 4 总行为 0.86。四个 ORR/CBR 组内区间均有别于方案指定精确二项区间，图 4 的 Ki67 一行阈值符号与表 1 相反。 | [图 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/41392_2026_2720_Fig4_HTML.jpg) · [分案](family/report-zh.md) · [证据](family/evidence.json) |
| Brock 肺结节模型中文公式 | 原式对毫米直径作递减非线性变换，两篇中文论文将负系数直接乘毫米直径。按 2023 验证的分组统计构造保守上界，照印刷式所得 AUC 至多 0.66874，论文列 0.833；四模型表 3 的预测值与似然比行名对调。后续荟萃补表收录 0.833，以及另一诊断任务中的两条自建模型 AUC。 | [2013 原式](https://pmc.ncbi.nlm.nih.gov/articles/PMC3951177/#T2) · [2023 原文](https://doi.org/10.3971/j.issn.1000-8578.2023.22.1209) · [分案](brock-formula/report-zh.md) · [复算](brock-formula/results.json) · [下游附查](brock-formula/meta-followup-zh.md) |
| 全国 CHARLS 痴呆归因比例 | Chen 2023 表 1 列 60.1%。按方法的权重 1−共性复算 50.1435%，全部表值舍入下为 49.9145%–50.3720%；以共性直接作权为 60.0945%，可按发布精度重现全部 12 项。Zhou 2025 沿用 12 个共性及 60.1% 作为比较基准。 | [原刊公式](https://pmc-oa-opendata.s3.amazonaws.com/PMC10410793.1/PMC10410793.1.pdf#page=2) · [分案](charls-paf/report-zh.md) · [复算](charls-paf/results.json) · [勘误版本附录](charls-paf/version-chain-zh.md) |
| CONTINUUM 与 DIPPER 鼻咽癌标志物 | 正文与补表写阈值 0.0577；两份作者数据的分组人数按 0.577% 重现。DIPPER 公开 EFS 记录复算低组 HR 0.30825、P=.009261，高组 HR 1.24063、P=.567847，吻合图 6d；补表 10 给另一组 HR 和 P。 | [补表 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11496634.1/41392_2024_1988_MOESM1_ESM.pdf#page=11) · [分案](treg-dipper/report-zh.md) · [复算](treg-dipper/results.json) |
| 肿瘤靶向肽器官分布 | 作者工作簿中，肾脏及脾脏给药后 12 小时的同序九值逐一相同；六组织的 75 个跨器官向量比较中，这是唯一完整匹配。原图两组织的三个均值对应这组数。 | [原刊图 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC13216350/#Fig3) · [分案](peg-biodistribution/report-zh.md) · [复算](peg-biodistribution/results.json) |
| 食管鳞癌预后模型队列与 ROC | JTD 的训练 177 人、所谓外部验证 117 人来自同一 179 人 GEO 入口，公开人数保障至少 115 人交叠；按公开随访筛选可重建 117 人全部重叠。三个队列的九项 AUC 对应两组时间标签，其中六项标签不同。 | [期刊正文与图 6/7](https://jtd.amegroups.org/article/view/121070/html) · [分案](escc-cohort-roc/report-zh.md) · [复算](escc-cohort-roc/results.json) · [风险集附录](escc-cohort-roc/tcga-time-grid-addendum-zh.md) |
| EXELOX 计数模式的独立对照 | 冻结样本中五篇共 64 个可复算比较，58 项与常规患者列联表的显示精度相符，五篇达到预设复现标准的为 0。 | [筛查记录](event-table-screen/report-zh.md) · [冻结名录](event-table-screen/sampling.json) · [逐项数据](event-table-screen/published-rows.json) |
| 胃癌 SDCBP2-AS1 队列与分期 | RT-qPCR 比较在图 1A 标 198 人，摘要、方法和图 1B/C 列 132 人。调整后 pTNM 行的 95% CI 跨 1，而 P=.046；同一双侧 Wald 推断的反算区间约 1.003–1.370。 | [原刊](https://doi.org/10.1002/cac2.12367) · [分案](sdcbp2-as1/report-zh.md) · [字段与复算](sdcbp2-as1/results.json) |
| 胃癌转移图版配准筛查 | 1,634 对跨篇正文整图均低于候选门槛；1,248 对补图层比较的候选包括文字、重复版式与分通道显示。四对原刊明示的全景／局部取得 80–137 个几何内点，作为阳性对照。 | [原刊对照](https://pmc-oa-opendata.s3.amazonaws.com/PMC11337928.1/PMC11337928.1.pdf#page=7) · [筛查报告](gastric-image-screen/report-zh.md) · [筛选清单](gastric-image-screen/selection.json) |

核查日期：2026-12-18（UTC）。各分案保存原版出处、数据字段及复算程序。

## 证据边界与说明

痴呆 PAF 是按原表与所刊公式复算，原始载荷和代码仍用于区分权重取法与表头问题。鼻咽癌分组复算识别的是数值尺度和人数组合；真实身份、阈值程序及补表的分析版本需原始记录确认。证据限于各分案所列指标与来源。

FAMILY 核对主要终点的印刷区间与方案指定方法。Brock 的 AUC 上界针对印刷式和所刊分组；实际运行代码仍需核对。器官分布核查确认源表两种组织的数值相同，具体转录原因需原始记录。

食管癌病例重叠量以公开 GEO 与论文的筛选规则为限；实际训练清单和逐时点预测尚需核对。列联表对照是有限固定样本，覆盖特定计数模式。

胃癌 SDCBP2-AS1 的人数与区间问的是出版标注及推断口径。图版筛查的结果限于列明的原件、比较窗口和算法阈值。
