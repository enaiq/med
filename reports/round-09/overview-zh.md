# 第九轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与仓库复核 |
|---|---|---|
| FURLONG 与国内肺癌脑转移指南 | 疾病控制率 23/23 对 31/37，常规 logistic 出现准完全分离；刊载 Wald P=.9420，双侧 Fisher=.073321。颅内 PFS 图集 127，摘要和指南报 133。吉非替尼 24/37 的精确区间 47.46%–79.79%，正文和指南列 56%–86%。 | [颅内分析原刊](https://doi.org/10.1016/j.jtho.2022.07.1143) · [分案](furlong-cns/report-zh.md) · [复算](furlong-cns/evidence.json) |
| CLEAR-AD 与国内血液标志物指南 | 公开表 30 个双截断值均有唯一整数解，实测两侧均低于所标 90% 或 95% 目标；指南实际所引有症状组的六项低阈值也可锁定。另有固定阈值三行的低侧计数差。 | [作者原工作簿](https://ars.els-cdn.com/content/image/1-s2.0-S2095927326008844-mmc2.xlsx) · [分案](clear-ad-thresholds/report-zh.md) · [复算](clear-ad-thresholds/results.json) |
| 结直肠癌公开验证来源 | hLife 的四个相关验证标签合计 519 条行，按公开随访至多 234 个独立病例；以父系列替代该组后原首选模型降至第 5。JUSTC 图示 415，公开癌症随访拼接上限 409。 | [hLife 原刊](https://www.sciopen.com/article/10.1016/j.hlife.2025.02.001) · [分案](crc-validation-lineage/report-zh.md) · [复算](crc-validation-lineage/results.json) |
| CSOmap 肝癌成像的配对数 | 图 5a 显示 21 个命名类对，直接读图的秩相关约 .405，放宽读图误差后上界 .464，图印 .54。改变一个零点的排序并使每点重复两次，可同时逼近所刊相关和 P 值。 | [出版社原图](https://www.nature.com/articles/s41422-020-0353-2/figures/5) · [分案](csomap-hcc-pairing/report-zh.md) · [复算](csomap-hcc-pairing/results.json) |
| 食管鳞癌 miR-515-3p 生存图 | 正式图与 PDF 的高低组 50% 交点约 73.1／14.4 月；正文写 57.0／22.4。肿瘤高表达图约 20、表 21、正文 22 例；癌旁高表达比例吻合 32/70。 | [正式图 1](https://www.nature.com/articles/s41392-020-00275-8/figures/1) · [分案](mir515-escc-survival/report-zh.md) · [复算](mir515-escc-survival/results.json) |
| 宫颈癌分期与 427 例验证 | CACA AJCC 表漏列 T1b2 对应的完整区间，并把 T1b2 标到 >4 cm。国内放疗附录五处端点沿用 FIGO 勘误前口径；验证表两个 Cox 行可用交换三列同时对齐 HR 和 P。 | [CACA 原刊](https://www.china-oncology.com/zh/article/doi/10.19401/j.cnki.1007-3639.2021.06.06/) · [分案](cervical-staging-provenance/report-zh.md) · [复算](cervical-staging-provenance/results.json) |
| DAWNA-1 与 PRIME 转引 | DAWNA-1 国内解读将首次后续化疗或死亡的 14.2 月标作 PFS；研究者 PFS 为 7.2 月。PRIME 两版指南的同一亚组简称分别对应 127 人（含检测不确定 42 人）和明确阴性 85 人。 | [DAWNA-1 会议原表](https://ascopubs.org/doi/10.1200/JCO.2021.39.15_suppl.1002) · [分案](trial-guideline-controls/report-zh.md) · [复算](trial-guideline-controls/evidence.json) |

## 证据边界

精确检验用于核对公开计数；常规 Wald 失效与疗效结论是不同问题。

诊断阈值的数值差可以来自经验 ROC 插值或相等值归类；验证标签的来源合并以公开集为准。图形秩重建与用于出图的真实统计脚本是两项待分开的证据。

宫颈癌分期对照只映射文件规则与已发表分组；无法凭表格推算临床实际受影响人数。
