# 第八轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与仓库复核 |
|---|---|---|
| 2025 医保公示与肝癌 C301 | 16 份癌症单抗申请中，五个列为系统评价或荟萃的栏实际各摘录一个随机比较。C301 筛查 609/607，随机 346/353；缓解率和致死事件比例各有一处表文差异。 | [医保公示索引](https://www.nhsa.gov.cn/art/2025/8/12/art_152_17558.html) · [分案](nhsa-oncology/report-zh.md) · [复核](nhsa-oncology/evidence.json) |
| CHIGER 认知干预及综述 | 下游荟萃图的负界让抽样可同时进入优效及劣效；原图三组双色宽合计约 139%–159%。CHIGER 登记、原文招募日不同，12 项执行功能复合分的公开汇总与连线用时反号一致。 | [综述原刊](https://doi.org/10.1007/s00415-026-13918-7) · [分案](chiger-nma/report-zh.md) · [复算](chiger-nma/nma-results.json) |
| 乳腺癌公开队列复用 | TCR 同列的 236 和 249 条记录共享 232 名病例。国际传播对照 QPRT 将同一批 60 人的两种取材计为两行；两行合计权重 17.9%，保留一行后 P 由 .00941 变为 .02947–.03118。 | [TCR 原文](https://tcr.amegroups.org/article/view/48770/html) · [分案](breast-cohort-reuse/report-zh.md) · [复算](breast-cohort-reuse/results.json) |
| HMGB1 胰腺癌生存图 | 图 3A 两组曲线最后仍在约 80% 或更高，图注各写中位 12 周。按图中风险阶梯，IgG 对 H3 的双侧 log-rank 最小 P=.004165，图标 <.001；图 4A 图内 n=10、图注 n=5。 | [出版社原图](https://www.nature.com/articles/cr201751/figures/3) · [分案](hmgb1-survival-pancreatic/report-zh.md) · [复算](hmgb1-survival-pancreatic/results.json) |
| 胃癌模型来源及公开表达分母 | 国内刊所用 YC-C055 与 ATCC HeLa 8 个核心 STR 位点相同，产品手册标示 HeLa 污染。公开 Xena 与 GDC 表达分层的亚洲正常分别为 8 与 7；刊出图画 17 列。 | [JBR 原刊](https://doi.org/10.7555/JBR.39.20250238) · [分案](gastric-model-provenance/report-zh.md) · [复算](gastric-model-provenance/results.json) |
| ENO2 胰腺癌表达 | 图写相对 β-actin，方法写 FPKM，公开原件是 Affymetrix RMA。GSE15471 三个 ACTB 探针下配对 P=.0586–.1448，直接 ENO2 原值 P=4.03×10⁻⁸。 | [出版社原图](https://www.nature.com/articles/s41392-020-0146-6/figures/1) · [分案](eno2-geo-pdac/report-zh.md) · [复算](eno2-geo-pdac/results.json) |
| scATAnno 基底细胞癌验证口径 | 公开教程以原研究的簇身份做投票，两样本 1,737 个原细胞中评分的 806 个对应 14 个原簇。92.9% 为 13/14 类的等权召回，97.1% 为按细胞权重得到的结果。 | [原刊](https://doi.org/10.1093/gpbjnl/qzaf108) · [分案](scatanno-bcc-clusters/report-zh.md) · [复算](scatanno-bcc-clusters/results.json) · [原簇对应补证](scatanno-bcc-clusters/cluster-mapping-addendum-zh.md) · [图 2B 读数](scatanno-bcc-clusters/figure2-addendum-zh.md) · [参考库供者复核](scatanno-bcc-clusters/reference-atlas-addendum-zh.md) |

## 证据边界

企业申报表的标签与主管部门的临床判断分开；论文分母、流程和用药人群以各自定义为准。

荟萃图复算保留原合并效应，改读正阈值依据原图的红色条带定义；精确概率需原始后验样本。

细胞系比对限于公开产品和参考谱，论文实际批次需原始检测；图示生存复算只覆盖所画窗口及分母。芯片归一化和给定原分组的簇标注分别是已指定统计口径下的复核。
