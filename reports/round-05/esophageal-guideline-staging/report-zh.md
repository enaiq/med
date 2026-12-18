# 2022 年中国食管癌诊疗指南：中英文版的分期与治疗条目对照

## 核实的问题

1. **Ⅱ期食管鳞癌正文把第二条的 N1 写成 N0。** [国家卫健委中文版第 46 页](https://www.nhc.gov.cn/yzygj/c100068/202204/0c1f7d3aca0545abbeb02030ce255930/files/1732863055411_46079.pdf#page=46)分别把 cT2N0M0 放在手术优先一条，把 **cT2N1M0** 与 cT3N0M0 放在新辅助治疗联合手术一条。[英文原刊第 330 页 §3.6.3](http://article.cjcrcn.org/fileZGAZYJ/journal/article/zgazyj/2022/4/PDF/cjcr-34-4-Esophageal-cancer.pdf#page=23)两条均写 **cT2N0M0**。[对应原件和字段](fields.json)
2. **鳞癌临床Ⅲ期表把一行的 N2 改成 N1。** [中文版附录 C 第 56 页](https://www.nhc.gov.cn/yzygj/c100068/202204/0c1f7d3aca0545abbeb02030ce255930/files/1732863055411_46079.pdf#page=56)及 [AJCC 第八版专家表](https://pmc.ncbi.nlm.nih.gov/articles/PMC5387145/#t2)均列 **T1–3 N2 M0**；[英文表 A3](http://article.cjcrcn.org/fileZGAZYJ/journal/article/file/f0150b02-c8b6-4da8-8737-ae4f83858882.pdf#page=3)列 **T1–3 N1 M0**。以 T1–3 × N0–3 的 12 个 M0 组合逐格检查，英语表中的 T1N1、T2N1 各有两个不同的分期，T1–3 的三个 N2 组合均空缺。[逐格结果](results.json)
3. **食管腺癌病理 IB 期的分化程度从 G1–2 改成 G2–3。** 对 pT1b N0 M0，[中文版第 58 页](https://www.nhc.gov.cn/yzygj/c100068/202204/0c1f7d3aca0545abbeb02030ce255930/files/1732863055411_46079.pdf#page=58)与 [ICCR 获授权的 AJCC 表 6](https://www.iccr-cancer.org/docs/ICCR-Oesv2-PathStaging.pdf#page=2)列 **G1、G2 或 GX**；[英文版表 A4](https://pmc.ncbi.nlm.nih.gov/articles/PMC9468017/#TableA4)列 **G2、G3 或 GX**。英文表同时保留“T1 N0 M0 G3”为 IC 期，故 pT1b 的 G3 同时进入 IB 和 IC，G1 则空缺。[逐格结果](results.json)
4. **食管胃交界部的注释改变了相邻条件的逻辑关系。** [中文版第 59 页注释 3](https://www.nhc.gov.cn/yzygj/c100068/202204/0c1f7d3aca0545abbeb02030ce255930/files/1732863055411_46079.pdf#page=59)对胃侧 2 cm 内、交界部未受累者列胃癌分期；[英文附录 C 第 4 页注释 4](http://article.cjcrcn.org/fileZGAZYJ/journal/article/file/f0150b02-c8b6-4da8-8737-ae4f83858882.pdf#page=4)用“or”把累及交界部和胃侧 2 cm 内并列为两种进入食管癌分期的条件。原 [ICCR 部位标准](https://www.iccr-cancer.org/docs/ICCR-EROesv2-Tumsite.pdf#page=2)将交界部未受累的胃贲门肿瘤列入胃癌分期。[四个构造输入](results.json)

## 证据定位与影响范围

- **同一版次的两个出版入口。** 原文件见 [国家卫健委 2022 年 4 月通知](https://www.nhc.gov.cn/yzygj/c100068/202204/0c1f7d3aca0545abbeb02030ce255930.shtml)。[《中华消化外科杂志》中文版](https://doi.org/10.3760/cma.j.cn115610-20220726-00433)印刷页 1262／1266／1267 保留中文原件的治疗、分期与交界部内容。[《Chinese Journal of Cancer Research》英文版](https://doi.org/10.21147/j.issn.1000-9604.2022.04.01)的正文、同刊另发的附录 PDF 和 [PMC 可检索表](https://pmc.ncbi.nlm.nih.gov/articles/PMC9468017/#TableA3)显示对应英文条目；它们是同一译稿的不同载体。
- **临床Ⅲ期表的两个问题不同。** 例如 T2N1M0 的 Ⅱ 和 Ⅲ 两处重叠，而 T3N1M0 在Ⅲ期内重复两次。英文表 A2 与中文都定义了 N1 和 N2 对应的不同淋巴结数范围；[AJCC 专家在美国外科医师学会的第八版材料第 39 页](https://www.facs.org/media/wjuhip30/esophagus-8th-ed.pdf#page=39)将 cT1–3N2 列为Ⅲ期。治疗正文和临床分期表是两项不同记录。
- **交界部的两个构造例。** 肿瘤中心在胃侧 1 cm、交界部未受累时，中文指向胃癌分期，按英文注释的条件字面可进入食管癌分期；中心在胃侧 3 cm 且累及交界部时，中文指向胃癌分期，英文同一注释的前后两句可分别命中食管和胃癌分期。此处比较的是文档逻辑。
- **另一个整数边界。** 中文第 59 页关于取检区域淋巴结数的注释是 **≥15**；英文附录第 4 页注释 2 为 **>15**。恰好 15 个时两条文字判定不同。
- **已发表评论与检索范围。** [同刊 Feng、Wu 述评](https://doi.org/10.21147/j.issn.1000-9604.2022.06.11)讨论的是区域淋巴结分站与新辅助方案种类；[查找记录](prior.json)列出针对本报告逐项争点的定向查找、跨库 DOI 命中与版本关联。

[字段清单](fields.json)列出八个原件的来源、页码、文件长度及 SHA-256。运行 `python verify.py` 展开受影响的行；`python verify.py --verify` 还下载原件并检查页面字段（需要 Poppler 的 `pdftotext`）。使用归档原件可运行 `python verify.py --verify --directory 原件目录`。[完整输出](results.json)包括每个构造组合命中的分期及原件校验结果。

同批发布的[肺癌版跨语种附查](lung-followup-zh.md)另列隐匿癌代码、5 mm 边界和 PERCIST 阈值；两个癌种的规则分开复核。

## 证据边界与说明

这是对 2022 年版文本、排版和分期逻辑的核对，不是患者管理建议。计数以所示决策表组合为单位，并非病例数、发生率或患者结局；实际使用过的表、重分期数量及实际医疗影响均不能据此推算。报告按肿瘤类型、临床与病理分期及第八版口径分别比较，不将相邻句的差异归因于某个人或推断动机。既有记录查找受数据库覆盖与索引限制，不能确立全球优先权。
