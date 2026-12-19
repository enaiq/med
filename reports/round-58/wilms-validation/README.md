# Wilms 肿瘤公共基准：三基因生存统计、外验代码、复发标签

## 可核事实

1. **《南方医科大学学报》同一三基因风险分组的摘要和图5D给出两组生存统计量。** 高志强等的中英文摘要印 **HR 1.814，log-rank P=.002**；原 PDF 第735页图5D两组各68人，印 **HR 1.767，95% CI 1.207–2.585，log-rank P=.00338**。图中3、5、7年 AUC **.718、.804、.817** 位于面板E。[期刊原文](https://www.j-smu.com/CN/10.12122/j.issn.1673-4254.2024.04.15)；[原版 PDF](https://www.j-smu.com/CN/article/downloadArticleFile.do?attachType=PDF&id=19090)。
2. **Huang 等的 SVM 验证图10d恰对应 TARGET–GTEx 的 52 条内部留出观测。** 红色曲线重建为 **37 阳性、15 阴性，U=470，AUC=470/555=.84684685**，精确复得印刷值 .847。期刊附件的验证脚本对 TARGET–GTEx 做 70:30 标签分层、在前组重新拟合、预测后组；该附件默认读 XGB 变量重要性文件并拟合 **xgbDART**。[原刊 10.1186/s12911-024-02716-8](https://link.springer.com/article/10.1186/s12911-024-02716-8)；[原图10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11536559.1/12911_2024_2716_Fig10_HTML.jpg)；[原代码附件3](https://pmc-oa-opendata.s3.amazonaws.com/PMC11536559.1/12911_2024_2716_MOESM3_ESM.zip)。
3. **Yang 等的两个复发分析输入共享 76 个 NWTS-5 归档肿瘤键，其中 71 对解压 CEL 完全相同；四对字节相同的 CEL 跨档复发标签改变。** 两档的 GEO 样本号各自独立；标题原试验编码给出 **224+144−76=292** 个不同标本键。四个差异都沿同一方向：GSE10320「复发」→GSE31403「未复发」。Yang 的 Scissor+ 流程取这两条 GEO 逻辑回归结果与 TARGET Cox 结果的交集。[杨等原刊 §2.1、§2.3、§3.3、图3A](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1539897/full)；[GSE10320](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE10320)；[GSE31403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31403)。
4. **《四川大学学报（自然科学版）》的 53 瘤、5 正常对比中，来源号本身给出 .962–1.000 的仅用来源区分样本的算术 AUC。** 按两档原标签，5 个正常均属 GSE11151；53 个肿瘤中 GSE53224 贡献 49–53 个。按 GSE53224 全部53瘤比 GSE11151 全部5正常的构造，与 GSE11151 内部4瘤比同5正常相比，**PMCH 固定高表达方向 AUC .392→.850，CCR5 .464→.750**。[许接天等，2018, 55(2):415–418，期刊存档英文摘要](https://journal.scu.edu.cn/info/1104/7214.htm)；[GSE11151](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE11151)；[GSE53224](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53224)。

## 原件定位和复算

### A. 纸面生存结果与同项目标本分母

- 《南方医科大学学报》§1.7、表2及图5D 的总量均为136。§1.7 对单基因使用 DFS 或 OS，图3D–G 图例人数依次 **136、127、127、136**；§1.9 将预后筛选所得基因送入 LASSO。图5D 标明 overall survival，图5E 的三个 95% CI 依次 **.628–.808、.712–.896、.708–.925**。图5C是风险排序、D是 KM、E 是 ROC；正文 §2.5 和图注把 KM 和 ROC 各指向了前一面板。用D的置信区间逆算 log-HR 标准误并做 Wald 检查，P 约 **.003388**，与图印 P=.00338 数字接近。
- [NCI GDC TARGET-WT](https://portal.gdc.cancer.gov/projects/TARGET-WT) Release 46.0（2026-08-10）的公共 STAR 索引经病例键与标本键两层去重：**272 文件、136 标本、125 病例**。136 标本含124原发、5复发、1转移与6实体正常；6正常与原发共人，5复发与原发共人。GDC API 精确投影链接在 JSON。[较早的136序列记录](https://pmc.ncbi.nlm.nih.gov/articles/PMC6978231/)明分为130肿瘤和6正常；[原项目 dbGaP](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000471.v23.p8)亦说明跨样本类型与高风险择样。136总量可来自不同单位，主体证据仍为同刊两处印刷统计。
- 原文另有本地配对组织和细胞的表达验证，它与 TARGET 生存模型评估是不同实验与终点。

### B. 外部矩阵实际参与的角色

- 原刊 Methods 的 TARGET–GTEx 池为 **124 原发阳性、6 TARGET 正常、45 GTEx 正常**；Results 将 .847（95% CI .732–.942）归于在该组合中验证 SVM。附件3的 20.model.txt 从 GEO 表拟合 svmRadial 等模型；22.testROC.txt 则用 test.normalize.txt 再次分层、拟合、预测。即使切换该脚本至 SVM 分支，也会重新拟合。
- [caret 分层实现](https://github.com/cran/caret/blob/master/R/createDataPartition.R)对每类取 ceiling(n×.7)，故拟合 **87阳+36阴**，留出 **37阳+15阴**。独立于附件代码，原图10d红线的水平阶梯，以阴性误报累计为横坐标，为 **(0→1,17)、(1→3,25)、(3→4,28)、(4→6,31)、(6→11,34)、(11→12,35)、(12→15,36)**；纵坐标为累计真阳性。水平长度乘高度求和，再除以 555。脚本从原始 JPG 像素提取红色水平段。[GSE2712 始发设计](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2712)为15个 WT 组织，归档标题有18个 WT 测量、15个标本前缀及3组重复测量；论文后续拆分归属是另一层。
- 只令 TARGET 得分高于 GTEx，在175条全池可计算 **AUC .9412**；15 阴性的留出集合视其中 TARGET 正常条数，可为 **.800–1.000**。这是来源/结局共线的算术对照，不是对作者模型输入的推断。

### C. 复发证据的级别和删重复算

- [Trink 等 2018 正式稿](https://pmc.ncbi.nlm.nih.gov/articles/PMC6076422/)已明确对四份 COG 数据去重；[附带代码和标注表](https://pmc-oa-opendata.s3.amazonaws.com/PMC6076422.1/mmc4.zip)将 GSE10320 的这些76条全部标记为 Duplicate，另保留68条。**同源为在先结果**；本轮追踪的是 2025 年特定论文的实际输入角色、跨档标签差异和已发表标志基因的去重敏感性。
- 从 [GSE10320 原始 TAR](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE10nnn/GSE10320/suppl/GSE10320_RAW.tar) 与 [GSE31403 原始 TAR](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE31nnn/GSE31403/suppl/GSE31403_RAW.tar)读并解压144、224个CEL。全量文件指纹交集是71；71对全在同名键内，另5对字节有差异。76对均携带复发字段：**52 同为未复发、20 同为复发、4 从复发到未复发**；这四对的整份CEL均完全相同。两档共有键里 GSE31403 标全身IV期11条；[Huang/Perlman 原队列方法与表2](https://aacrjournals.org/clincancerres/article/15/5/1770/74683/Predicting-Relapse-in-Favorable-Histology-Wilms)定义归档的III为局部分期，明确容纳全身IV。
- Yang 图4K把 TGFA 高表达定位为风险方向。固定方向，对平台三个 TGFA 探针分别计算二元复发 AUC。主探针 **205016_at**（GPL96 对应 RefSeq NM_003236）在 GSE10320 的53复发/91未复发全档为 **.6614**，去掉全部76同键后29复发/39未复发为 **.6247**；在 GSE31403 的61/163全档为 **.5815**，删同键后41/107为 **.5690**。辅助探针与共享子集结果见 JSON。Yang 图4F的 .900/.938/.987 属 TARGET-WT 118例内部拆分中的35例，与这里两路 GEO 参与 Scissor 的分工分开。

### D. 同平台同归档敏感性

两档都使用 GPL570；GSE11151 的5正常为3成人肾、2胎肾，并有4个 Wilms 标本及其它肾瘤。GSE53224 的53条全为 Wilms。以来源为二分分数，GSE53224 得高分，源内同分记半对，至少49个肿瘤得高分，故 AUC 下界 51/53。复算按官方 [GPL570 注释](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570)，只取两档皆有的精确符号匹配探针，MAS5 信号取 log2 后逐样本平均。固定“高表达指向肿瘤”：

| 基因 | GSE53224 53瘤 / GSE11151 5正常 | GSE11151 4瘤 / 5正常 | GSE11151 4瘤 / 3成人正常 |
| --- | ---: | ---: | ---: |
| PMCH | .392 | .850 | .833 |
| CCR5 | .464 | .750 | .750 |
| CCR7 | .272 | .350 | .000 |
| RGS1 | .642 | .750 | .583 |
| KNG1 | .015 | .100 | .000 |

同一批正常与同归档或另归档肿瘤比较，直接考察来源结构的敏感性。4比5的精确重枚举 P 留在 JSON。

## 核验入口和先例范围

见 [verify-audit.py](verify-audit.py)、[audit-results.json](audit-results.json)、[audit-with-raw-cel.json](audit-with-raw-cel.json)。需要 Python 3.10+、Pillow、Poppler 的 pdftotext。下载并运行：

    python3 verify-audit.py --fetch --cache ./originals
    python3 verify-audit.py --fetch --cache ./originals --raw-cel

第二条额外读取约 914 MiB 原件；有对应快照时省略 --fetch。JSON 记录官方来源 URL 与文件 SHA-256；GDC API 和期刊 HTML 是动态入口，GDC 访问日为2026-12-19。图5D/E按原版 PDF 目验，图10d定位原图红阶梯。附件只保存汇总，病人或标本键及逐行交叉表留在原始数据源。

2026-12-19 查询四篇主体 DOI/标题与 correction、erratum、retraction、勘误；对应 DOI/标题限 [PubPeer](https://pubpeer.com/)、[Blacklight](https://blacklight.science/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)，以及 GSE10320/GSE31403 overlap/duplicate、22.testROC/.847 和 Gao 2024/1.767。已识别的先例是 Trink 的母批去重和较早136份序列说明；本次索引范围内，未定位到其余具体数字与代码流程的同题核查或正式更正。与本仓 R34 的 Gao 2026 临床审计属不同 DOI、不同模型。

## 解释边界

GDC 当前清单与 Gao 2024 实际入模表的等同性待历史快照、病例级拆分和终点版本确认；摘要和图的模型版本可能各异。Huang 的附件体现公开默认路线，最终模型与预测文件需作者核定。Yang 的删重 TGFA 是单探针敏感性，完整 Scissor 选细胞和多基因模型删重仍待重跑；两条 GEO 复发字段的有效定义需训练协议与随访日期判定。许等的最终逐样本清单和批次校正仍待原文件，4例同归档对照只核可分辨性。此证据包记录出版、数据和代码之间可复核的对应关系，不判定作者动机或科研不端。
