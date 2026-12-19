# AML 公共预后基准：同一病人的两套 RNA 档、同一芯片的训练与外验，以及 C-index 排序

## 可核事实

1. **Bao 等选模使用的两条“独立”RNA 验证队列，实际共享 237 个原试验研究键和相同的生存记录。** 原始 GSE106291 有250条、GSE146173有246条，按原题录键归并为 **259条**，共享组 **237/246＝96.34%**。237 对的年龄、性别、OS天数及生死字段全部一致；197属 AMLCG-2008、40属 AMLCG-1999。[Bao 2025 正式原刊](https://link.springer.com/article/10.1186/s12885-025-13658-3)；[GSE106291](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106291)；[GSE146173](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146173)。
2. **同篇的补图S1“Mean C-index”含 TCGA 训练列。** StepCox[forward] 的三验证平均 **.564667**，加训练列平均 **.61625**，图印 **.616**；论文最终采用 CoxBoost ＋ StepCox[forward]，其三验证平均 **.569667**，加训练列 **.61250**，图印 **.613**。这四个入围模型按外部三列计均值后，StepCox 单模型由原表第1变为四者第4，作者选定的组合由列示第4变为第1。[正式附件2、图S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11830216.1/12885_2025_13658_MOESM2_ESM.docx)。
3. **Li 等117DPS和 Tang 等 STAT5 的训练与外验跨用了同批实测芯片。** 在 GSE37642-GPL96 与 GSE12417-GPL96 的官方记录中，133 对不同 GSM 的解压 CEL 字节完全相同。133对里132对有两档OS日数，3对天数一致；两档状态齐的132对中116对一致。两文都从前档422项中使用417项拟合，从后档使用163项做验证；依各文分母，至少 **128/163** 验证项有同一实测芯片进入训练。STAT5 正式系数与源档复得全163项 log-rank **P=.012819**，论文为 .0128；移除字节相同的 133 项后余 30 条，**P=.123096**。[Li 2022 方法与图4B](https://link.springer.com/article/10.1186/s12967-022-03556-8)；[Tang 2022 方法与表1](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2022.785899/full)；[GSE37642](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37642)；[GSE12417](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12417)。
4. **《中华老年医学杂志》代琪等的筛选/建模源分属两层。** 原刊摘要将 GSE146173 和 GSE37642 用于基因筛选、BeatAML 用于 Cox/LASSO 拟合，报告1/3年 AUC **.82/.78**。GSE146173 的246条有 **115条≥60岁、131条<60岁**，原档明载205条来自 AMLCG-2008、41条为 AMLCG-1999 耐药病例。原始年龄和队列结构是定义论文老年筛选分母的可核对照。[《中华老年医学杂志》2026;45(6):935–942 正式摘要](https://cs.medjournals.cn/article/doi/full/10.3760/cma.j.issn.0254-9026.2026.06.011)；[GSE146173 原始设计](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146173)。

## 证据链和数字对照

### 1. AMLCG 两个 RNA 归档与 Bao 的验证排序

两个 GEO 的 GSM 集彼此分开。对各自 series matrix 标题中的研究前缀作规范化，GSE146173 的237条普通研究键全在 GSE106291 中；另9条用另组专用键，GSE106291 额外13条。四项临床值由两个档案各自的样本元数据独立提取。对应 [GSE106291 原始 HTSeq counts TAR](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE106nnn/GSE106291/suppl/GSE106291_RAW.tar) 和 [GSE146173 原始基因 counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/GSE146173/suppl/GSE146173_GEO_raw_gene_counts.txt.gz)，采用 [HGNC 当前官方映射](https://www.genenames.org/download/archive/) 对18,608个共同符号作测量版本对照。237对 log2(1+count) Pearson **.9298–.9623**，中位 .9473；计数精确一致的基因比例中位 **32.68%**，显示档案里是同临床记录配不同计数表达版本。同一人和终点的硬证是原键与四临床字段，非仅表达相似。

Bao 原刊 Methods 把 Beat AML、GSE106291、GSE146173 称三个独立数据集，并将三路平均 C-index 和模型基因数用作选模标准；Results 列四个入围模型。补充DOCX内第一张原始 TIFF 读取如下：

| 补图S1入围模型 | TCGA 训练 | GSE106291 | GSE146173 | Beat AML | 印平均 | 四栏重算 | 三外部重算 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| StepCox forward | .771 | .546 | .537 | .611 | .616 | .61625 | .56467 |
| Enet α=.1 | .755 | .560 | .549 | .594 | .614 | .61450 | .56767 |
| Enet α=.4 | .755 | .561 | .546 | .592 | .613 | .61350 | .56633 |
| CoxBoost＋StepCox forward | .741 | .550 | .548 | .611 | .613 | .61250 | .56967 |

印平均与含训练的均值在三位显示精度内，与只用三外部列的差为 .043–.051。等权三外部在档案层给两条高重叠 GEO 2/3 权重；若把两个 GEO 的均值视作一个来源分支、与 Beat 分支各给1/2，四个入围模型按新均值为 **.58000、.57625、.57425、.57275**（顺序：CoxBoost＋StepCox、StepCox、Enet .1、Enet .4）。这是对补图已印分数的权重敏感性，和逐人去重后重训是不同的估计。原刊另给14基因系数；用源 counts 的固定 log2(1+CPM) 复算与删除共有记录的结果完整留在 JSON，去重后独占集合仅 **13 与 9**。

### 2. AMLCG 两个芯片归档的观测级复用与固定分数

候选生成：GSE12417/GSE37642 的 GPL96 矩阵使用共同探针的固定 CRC32 模5分片，跨序列保留4,454个非恒定完整探针。各系列按探针标准化，逐样本计算 Pearson，取双向第一且 r>.75 的133对。确认：逐份从各 GSM 在矩阵上列出的官方 NCBI 附件取原 CEL，解压后比较全部字节的 SHA-256。最终确认 **133** 对；同属 AMLCG-1999 是原登载信息，而不同 GSM 的字节相同是另一步核验。GSE37642-GPL96 的422项中有417项携带完整OS；即便仅知原作者筛去5项，外验重用下界为 **128**。132对的新版减旧版日数有123正、6负、3零，中位 +3天；状态由早档存活变晚档死亡15对，由死亡变存活1对，另1对晚档缺状态。版本随访更新是比较的一条必要轴。GSE37642 的 GPL570 和 GPL96 标题键相交为0，作为同一档号可合法另组的对照。

- 117DPS 论文以 GPL96 验证项报告 log-rank **.044**，模型含6基因，并另列 TCGA、Beat、其他 GEO 验证；本证据只针对 GSE12417-GPL96。其作者表达预处理/分组阈值未被本次公开矩阵复算精确重构，固定系数的敏感性独立保留在 JSON。
- STAT5 论文把这两个档和另6个档都用于先按结局挑基因，后以 GSE37642-GPL96 拟合并报告 GSE12417-GPL96 的验证。审计只按官方 GPL96 精确符号匹配探针取均值、用论文6系数算风险，评估各原组内部的中位分组 log-rank 与边际删失 IPCW AUC。163项的一年 AUC **.7264**，复得刊 .726；三年 **.6687**，与刊 .668 相差千分位内。严格删重后的一年/三年 AUC **.7613/.7368**；终点 P 与 AUC 对删重可沿不同方向变化，余样本量影响解释。
- [GEO GSE122505](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122505) 的在先项目已经披露在综合阵列重分析里排除重复样本，并列有这两个系列。该记录与 AMLCG 原试验说明均作为在先归因。新增的是上述两篇实际训练/外验的指纹测量、下界与发表分数敏感性。

### 3. Beat AML 版本正控与境内用法的区分

[Beat AML 2.0 原刊](https://doi.org/10.1016/j.ccell.2022.07.002)已公开将新增 waves 3/4 与旧 waves 1/2 合并，项目官方临床表有805人、942条标本；其 COHORT 列 **649旧、270新、23 Both**。[项目的数据与键映射入口](https://biodev.github.io/BeatAML2/) 与 [cBioPortal](https://www.cbioportal.org/datasets) 的旧研究发布表为562人、672标本；两 cBio 版本的直接患者字符串相交为0；按原作者工作簿把旧版 patientId 与新版 dbGaP subject ID 连接，则旧 **562/562** 人都有新版记录。此处按官方来源表识别同体，而非将命名空间差异作独立证据。

《中华老年医学杂志》文章使用同一公共生态，但其可见摘要把两 GEO 的筛选、BeatAML 拟合和下游评估分作不同操作，原归档族与真正模型分折应分别核验。另一国内团队论文 [Chang 等 2023 原刊 Methods/Discussion](https://www.degruyterbrill.com/document/doi/10.1515/med-2023-0847/html) 把 Beat AML 399条称儿童模型的外验，同时披露 BeatAML 的儿童信息有限并保留未按儿科筛选的外验源。旧版 cBioPortal AGE_AT_DIAGNOSIS 经数值化有556条已知、17条<18岁、六条缺年龄；如外验399人为旧源的独立人且按这个年龄口径，至少 **376** 条为≥18岁。使用不同发布快照时，这一条件下界随源表更新。

## 可重复核验与先例范围

[verify-audit.py](verify-audit.py) 在 Python 3.10+ 使用 NumPy、openpyxl、Pillow。正式快照、输入URL和SHA见 [audit-results.json](audit-results.json)。胞阵列候选的URL从系列作者公开列的样本附件字段动态重建。无需发布病例身份字段或逐行交叉链接。

    OPENBLAS_NUM_THREADS=1 python3 verify-audit.py --fetch --cache ./originals --raw-cel

已有原件时省略 --fetch；--raw-cel 单独核实原芯片，完整下载需约数百MB。补图四个入围行由原 TIFF 目验抄录，脚本校验图像的字节与算术。

2026-12-19 按主体 DOI、准确题名和 GSE106291/GSE146173 及 GSE12417/GSE37642 组合查询 [PubPeer](https://pubpeer.com/)、[Blacklight](https://blacklight.science/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings) 与校勘、纠正和撤稿索引。已知源级继承和汇编去重如上单列；在本次索引范围内，未定位到相同 Bao 图S1均值复核、上述两篇确证重用下界与正式STAT5分数结合的先例。与仓内 Golub、CML、HematoMap 和 APL 临床既办线分开。

## 解释边界

Bao 的原图排序纳入训练列与两外验证的同人重叠可由公开材料核对；任一模型在真独立前瞻样本中的效能、实际代码版本和作者动机仍是另外的问题。芯片相同确认的是同一个物理测量的复用；删除重条的复算只衡量切割/分母影响，不能推出所有外验队列都共享。儿科人数下界只适用于指定旧快照和每人唯一口径；国内老年论文可见材料是原刊摘要/引言，实际年龄阈值、拆分和预测值需要完整方法与病例台账。所有结论限于出版报告、公开队列与数值复算之间的对应关系。
