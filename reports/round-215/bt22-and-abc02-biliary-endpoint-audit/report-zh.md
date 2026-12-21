# BT22 与 ABC‑02：胆道癌共识的结局标签与统计口径

## 已复核的问题

1. **BT22 的 5.8／3.7 个月：国内附表写无复发生存，原报写无进展生存。** 2022 年《中国专家共识》附表 5 的 BT22 行连接到 Okusaka 等 2010 年原刊，给出 11.2／7.7 个月总生存、5.8／3.7 个月无复发生存和 19.5%／11.9% 客观缓解率。原刊的同一组 5.8／3.7 个月对应 PFS；11.2／7.7 个月与两项缓解比例逐项对上。[国内附表 5](https://boyuancaibian.oss-cn-beijing.aliyuncs.com/Issue/202012140001/2022/10/2022101314114948474630.pdf#page=19)；[BT22 原刊摘要及讨论](https://www.nature.com/articles/6605779)；[原作者早期正式会报](https://ascopubs.org/doi/10.1200/jco.2009.27.15_suppl.4579)。
2. **同一 BT22 行为三项结果共列“P均<0.05”；原报 OS、PFS 的 95% 区间均跨 1。** 原刊 OS HR **0.69［0.42，1.13］**，PFS HR **0.66［0.41，1.05］**。作者另发分析列 BT22 两臂 **41／42** 人；依此把 19.5%／11.9% 还原为各臂唯一的一位小数整数解 **8／41、5／42**，普通双侧 Fisher 精确检验 **P=.38049248**。[国内附表 5](https://boyuancaibian.oss-cn-beijing.aliyuncs.com/Issue/202012140001/2022/10/2022101314114948474630.pdf#page=19)；[BT22 原刊讨论](https://www.nature.com/articles/6605779)；[原作者另发联合分析，表 2](https://www.annalsofoncology.org/article/S0923-7534%2819%2936458-0/fulltext)。
3. **ABC‑02 的 11.7／8.1 个月：中文译本写平均生存期，英文共识与母试验均写中位数。** 《临床肝胆病杂志》2015 年 31(10):1588–1591 的译文公开转载在 ABC‑02 段落用“平均生存期”修饰同一两值；英文 HPB 同段标 median survival，ABC‑02 原作者摘要标 median overall survival。三处均指同一 410 人试验。[中文译文公开转载](https://oncol.dxy.cn/article/504236)；[HPB 原共识](https://www.sciencedirect.com/science/article/pii/S1365182X15312478)；[ABC‑02 原作者摘要](https://pubmed.ncbi.nlm.nih.gov/20375404/)。

## 核算与版本

- **人群角色。** BT22 早期正式会报报 84 人随机、83 人评估；原作者另发联合分析分列 BT22 41＋42、ABC‑02 204＋206，合计分析人数 493。按两个独立试验登记／入组角色相加为 494。国内表题聚焦肝内胆管癌，BT22 同行另列胆道不同解剖部位的汇总构成。[早期会报](https://ascopubs.org/doi/10.1200/jco.2009.27.15_suppl.4579)；[作者联合分析](https://www.annalsofoncology.org/article/S0923-7534%2819%2936458-0/fulltext)；[国内附表 5](https://boyuancaibian.oss-cn-beijing.aliyuncs.com/Issue/202012140001/2022/10/2022101314114948474630.pdf#page=19)。
- **缓解率复算。** 从打印百分数规定 19.45%–19.55%、11.85%–11.95% 的半开舍入窗，枚举 0 到各臂分母的计数；8／41＝19.512195%、5／42＝11.904762%。固定边际的超几何精确检验给双侧 .38049248；以首臂较高为方向的单侧为 .25793022。以印刷 HR 与对数区间作普通双侧 Wald 尺度检查，OS 约 .14166、PFS 约 .08327。[录入值](source-values.json)；[复算](verify.mjs)；[输出](results.json)。
- **旧案和公开先例。** 固定审阅树共 9638 路径；实读 8 份最邻近报告，包括 R36 的 TOPAZ‑1／KEYNOTE‑966 和 R194 的肝门解剖诊断。BT22 的 OS 区间早有日本专业学会正式指南刊载；ABC‑02 已公开勘误涉及原刊方法措辞。按试验号、DOI 与中文字段查了既有公开记录，清单及固定案号见[查重记录](prior.json)。[日本学会指南](https://karger.com/lic/article/11/4/290/828611/Liver-Cancer-Study-Group-of-Japan-Clinical?searchresult=1)；[NEJM 正式勘误](https://www.nejm.org/doi/full/10.1056/NEJMx100038)。

## 证据边界

本报告仅比较成人临床汇总的出版文字、终点标签和人数。Fisher 与 Wald 是按所列条件的独立复算，不冒作原作者 P 值。BT22 原刊和 ABC‑02 正式全文后遇访问错误，此后原件与等价路径停止；仅保留此前正常可见的正式原文或作者摘要，以及作为独立发表物的早期会报、联合分析及 HPB 共识。此处查重只及[列明范围](prior.json)；所述差异不判定形成原因、作者意图或学术不端。详见[来源和定位](sources.md)。
