# 胶质瘤单细胞图谱：生存区间、细胞分类与原档来源

**2026-12-19｜R57**

## 核实事项

1. **GBmap 的四项 Cox HR 全部低于各自刊载的95%区间下界。** [Ruiz-Moreno 等 *Neuro-Oncology* 原刊](https://doi.org/10.1093/neuonc/noaf113) 的[正式附表 S7](https://pmc-oa-opendata.s3.amazonaws.com/PMC12526130.1/noaf113_suppl_supplementary_tables_s1-s5.xlsx) 给出 β、SE、HR、P 与两端点。标准 Wald 区间由 `exp(β±1.95996398454×SE)` 得出；对正确上下界再次取 exp，可复得四行八个刊载界值，最大绝对差 **2.69×10⁻⁷**。正确的性别、MGMT 区间包含1，原刊对应 P 分别 .99972、.07199；刊区间均从1以上起算。
2. **PTPRZ1 对恶性与正常 OPC 的检出率分别为82.7%、99.4%。** [姜笑昆等《首都医科大学学报》2026](https://doi.org/10.3969/j.issn.1006-7795.2026.02.005) 公布三例本院 GBM 的肿瘤/癌旁单细胞数据，并以原档 [GSE131928](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131928) 作独立标志验证；原文公开摘要列 T、巨噬、恶性、少突胶质四组。[GBmap S4 原表](https://pmc-oa-opendata.s3.amazonaws.com/PMC12526130.1/noaf113_suppl_supplementary_tables_s1-s5.xlsx) 在粗分层中给恶性82.7%、其余9.0%，并在细分层明确分出成熟少突胶质细胞、正常 OPC 和 OPC-like 恶性。正常 OPC 的检出率99.4%，相对其余 avg log₂FC +2.382；OPC-like 恶性亦高（89.4%/89.5%，按3/4级）。
3. **一篇论文报告的18人44区与其引文的队列闭合，数据声明指向不同的 Neftel 队列。** [Khan 等 *Nature Communications* 2024](https://doi.org/10.1038/s41467-024-46193-z) Results 及引文34对应 Abdelfattah 人体原始研究的 18 人、44 块组织，2 低级别、11 初诊 GBM、5 复发 GBM；[该原研究](https://doi.org/10.1038/s41467-022-28372-y) 公布其人体序列 [GSE182109](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE182109)。下游 Methods 和 Data Availability 写 [GSE131928](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131928)，后者是 Neftel 的 IDH 野生型队列，24,131细胞、两种测序；归档临床口径与前者不同。
4. **年龄图谱同篇刊出9/13与10/13两种患者分母，图2B/C图注的分组角色互换。** 厦大团队的 [Wu 等 *Frontiers in Immunology* 2023](https://doi.org/10.3389/fimmu.2023.1028775) 表1为成人10、老年13；[图2A](https://pmc-oa-opendata.s3.amazonaws.com/PMC9903136.1/fimmu-14-1028775-g002.jpg) 示意写9、13；[图3D](https://pmc-oa-opendata.s3.amazonaws.com/PMC9903136.1/fimmu-14-1028775-g003.jpg) 原图有10、13条个体柱。图2B实际显示数据来源、2C实际显示细胞类型，图注恰相反。年龄分析的六位同属 Neftel 的供者都进老年组，按表1占该组细胞 **39.77%**。按感兴趣的免疫细胞内 MDM 比例数字化，老年减成人原差 **+14.47 个百分点**；同来源分层后 **+5.71 个百分点**，420 种条件置换的双侧 P=.3381。

## 1. 附表 S7 Cox 复算

从同表 β 和 SE 重算双侧正态 Wald P；与刊载 P 一致至其给定精度。计算 `exp(β)` 闭合原 HR。下表仅对端点换回 HR 尺度：

| S7 列出的项 | 刊 HR | 刊95%区间 | 正常 HR 尺度95%区间 | 刊 P |
|---|---:|---:|---:|---:|
| 模块 LOW | 0.577421 | [1.435190, 2.516396] | [0.361297, 0.922828] | .021694 |
| age_scale | 1.777300 | [3.411333, 13.120669] | [1.227103, 2.574189] | .002344 |
| sexmale | 1.000084 | [1.870190, 4.941207] | [0.626040, 1.597610] | .999720 |
| MGMT 未甲基化 | 1.542548 | [2.616933, 11.863137] | [0.962003, 2.473436] | .071992 |

八端点满足“正确 HR 尺度端点再次指数化”而非简单舍入。首两项的原 P 对应校正区间仍排1；后两项的原 P 对应区间包括1。原文的模型使用 TCGA-GBM 生存，协变量为年龄、性别和 MGMT；年龄按原列名 age_scale 表示尺度。原始文件名称为 s1-s5，实际工作簿含 S7；复算按工作表名定位。

## 2. 单细胞外验的比较参照

姜笑昆等期刊原摘要将 GSE131928 作为独立数据验证，并把措辞落在恶性细胞的高表达和特异性。此处对照的是[原图谱正式分类与分层表达](https://doi.org/10.1093/neuonc/noaf113)，其中 OPC（非恶性脑常驻谱系）区别于 OPC-like malignant（恶性表达状态）。以原表所用的非零表达作为单基因阳性判据，GBmap 恶性对其余总体的检出为82.7%对9.0%，对应粗分层其他细胞阴性率91.0%；专看正常 OPC，阴性率为0.6%。两者分别是不同阴性分母下的描述。GBmap 的来源附表 S1 披露已纳 Neftel 两种技术，故它是来源部分重叠的注释/参照敏感性检查。

GSE131928 公开的[原始细胞表](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131928/suppl/GSE131928_single_cells_tumor_name_and_adult_or_peidatric.xlsx) 分列每个细胞的 assay、供者键、成人/儿童。原档分 SMART-seq2 7,930（28个供者键）与 10× 16,201（9个供者键）。按公开附表的供者列和已披露的别名归并，两技术交集为6、并集31个归档键；原档系列一句话称28；[已有独立分析](https://doi.org/10.3389/fcell.2026.1967483) 同样报告跨技术6个同键，并保留官方临床口径。这里的31是键并集，区别于31位独立患者。以 GEO series matrix、来源工作簿及 Cell 原稿为准，数据范围与 Abdelfattah 不同。Abdelfattah 的人档44条 GSM 按类型为低级别4、初诊GBM22、复发GBM18，标题合并后分别2、11、5个供者键。Abdelfattah Data availability 将 GSE182109 列为本研究产生的原始人体单细胞数据，另将 GSE131928 列为借用自 Neftel 的外部数据。

另一个原档口径核验：[SCP50](https://singlecell.broadinstitute.org/single_cell/study/SCP50/single-cell-rna-seq-analysis-of-astrocytoma) 是 **10 份 IDH 突变型星形细胞瘤、6341 个 Smart-seq2 细胞**，对应 [GSE89567](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89567) 与 [Venteicher 等 *Science*](https://doi.org/10.1126/science.aai8478)。它被直接列在 [Wang 等 2023 合并的“GBM samples”](https://doi.org/10.3389/fimmu.2023.894853) 的 GEO/SCP 名单中，也是年龄图谱图2B的不同来源之一。此处区分来源库完整组成与实际按论文处理后保留的组份。

## 3. 来源和年龄图形的复验

年龄图谱的表1有成人专属组、老年专属组和三组含两年龄层。图3D 的单位是每个绘制样本的免疫细胞内构成，不是图3E中的全部肿瘤微环境细胞。RGB 程序从原版图3D定位每个堆柱、读取底层 MDM 红段，以图头分组与可见来源前缀确定顺序；输出仅总体、各来源汇总与条件置换，不写样本键。原图每个柱的231像素归一，横向位置与颜色阈值变化作为量化误差检查。共享来源的固定来源比较在每个来源内保持原成人/老年个数，用样本量权重合并，在三层中完全枚举。原图成人15.80%、老年30.27%；未经分层的 Welch P=.00323。具备两年龄组的三个来源分别为成人/老年 3/1、5/2、1/4。分别比较后以 n₁n₂/(n₁+n₂) 加权，得到 +5.71 个百分点。像素变体给未分层 +14.43～+14.62、分层 +5.71～+5.92 个百分点，条件 P=.312～.345。

档案对物种的正控：[GSE163120](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163120) 的顶层附件可先见鼠系列，官方 GPL20301 的 GSM4972210—12 是人，其他平台有鼠；该项目是 [Antunes 等](https://pubmed.ncbi.nlm.nih.gov/33782623/) 的跨物种项目，作为来源检查时以具体样本记录为准。它区别于 Abdelfattah 的 GSE182109。

## 重跑

Python 3、openpyxl；栅格复算另需 Pillow、NumPy、SciPy。首次使用 --download，已有公共文件目录可离线运行。

    python3 verify-audit.py --download --cache ./source-cache | cmp - audit-results.json
    python3 verify-age-figure.py --download | cmp - age-figure-results.json
    python3 verify-prior.py > checked-prior.json

## 原创范围与边界

GBmap 已公开其包含 Neftel、Darmanis 等来源，既有 [GBMPurity](https://pmc.ncbi.nlm.nih.gov/articles/PMC12309721/) 明示从训练中排除同源验证样本；[TEAD3](https://pmc.ncbi.nlm.nih.gov/articles/PMC13858831/) 已发布具体细胞交叠。[6 个跨技术同键](https://doi.org/10.3389/fcell.2026.1967483)也有公开先例。这些是来源和排重正控。这里的新核验是 GBmap S7 的八个错误尺度端点、对指定国内论文所列比较类别的已发表标志实测、18/44 数据声明冲突、以及上述年龄图的原件与分层计算。检索范围有限，记录随包保存。

国刊的三例本院样本与外部归档是两套来源；本次检查外验比较对象，并未核原文临床入组或体外实验。标志富集与细胞、组织、供者层面的诊断特异度是不同量。年龄图数字化针对已发表堆柱的分项，无法代替原分析细胞计数与作者预先定义的图3A/E；分层置换对来源内可交换性敏感。Cox 复算纠正区间尺度，无法重建原个体 Cox 拟合。档案号码错置不单独确定执行时读取的是哪份文件或作者意图。
