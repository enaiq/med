# 胸腺肿瘤：339 份对照的器官来源、生存图事件上界与国内 ChART 原表

## 可复核发现

1. **Chen 等图 5A 所列“339 份 GTEx 正常胸腺”，在指定 Xena 来源及 GTEx v8、v10 的胸腺条目数均为 0。** Xena Toil 共同档案实际有 **337 份 GTEx 全血**和 **2 份 TCGA 胸腺瘤项目的实体组织对照**，相加正好为 **339**；337 份全血逐条匹配到同平台有 YTHDF1 值的全血集合。2022 年与 2025 年的两个研究也印有 119 肿瘤／339 对照，其中后者公开脚本直接读取前者同名输入。 [Chen 原文](https://link.springer.com/article/10.1007/s13205-026-04956-z)；[UCSC Toil 样本信息](https://toil.xenahubs.net/download/TcgaTargetGTEX_phenotype.txt.gz)；[GTEx 官方样本档](https://gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression)；[Lai 研究表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9732137/)；[PALADIN 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11988181/)。
2. **同刊图 5B 的高表达组曲线需要至少 12 个死亡；公开 TCGA 胸腺瘤数据整组为 9 个死亡。** 图起始风险表写 **60／60**，正文写 **119 人**。高组在横轴 1000 的风险集为 **8**，同图总生存率约 **0.39**；以 9 个死亡计，普通 Kaplan–Meier 此处下界为 **8/17≈0.471**。用同一公开结局与两种 Xena 表达版本重算，高组分别 **2/59**、**2/59** 例死亡；低组为 **7/60**、**6/59**，双侧 log-rank 分别 **P=.13901、.13009**，方向与原图相反。 [正式原图 5B PDF 第 8 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13369092.1/PMC13369092.1.pdf#page=8)；[TCGA 生存表](https://pancanatlas.xenahubs.net/download/Survival_SupplementalTable_S1_20171025_xena_sp)。
3. **中国主办期刊 ChART 的 1,047 人表 1 中，印刷的 217 和同栏百分比、P 值分别来自两套计数。** 照原表 554、217 对 154、93，第一组是 **71.9%／28.1%**，Pearson **P=.004723**；把 217 换为 **221** 时，同时复现印出的 **71.5%／28.5% 和 P=.007**。 [Gu 等国内期刊原文](https://jtd.amegroups.org/article/view/6962/html)；[出版者表 1 图版](https://cdn.amegroups.cn/journals/pbpc/files/journals/2/articles/6962/public/6962-PB7-4757-R1.jpg)。
4. **另一篇论文把源档的胸腺类癌组写作胸腺癌表达验证。** CD247 研究结果将 GSE177522 图 6D 解读为胸腺癌（*thymic carcinoma*）验证。同文图注明确列 **11 胸腺类癌、2 胸腺瘤、6 正常胸腺**，与官方逐样本登记一致。 [CD247 原文图6与结果](https://pmc.ncbi.nlm.nih.gov/articles/PMC9237438/)；[GEO GSE177522](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE177522)。

## 1. 339 如何在公开资源与研究间流转

Chen 2026 所指的是统一处理的 **UCSC Xena TCGA/GTEx** 表达集合。GTEx v8 官方 SampleAttributesDS 逐行检查 **22,951** 行、55 个细分组织标签，v10 为 **48,231** 行、70 个细分标签；主标签与细分标签的胸腺计数均为 0。两版均读到名字相近但不同的甲状腺，以及脾和全血。Xena Toil GTEx 专属表为 9,783 条组织记录，其中有 456 条标作全血，但进入 Xena 共同档案的是 337 条。对专属表所列 456 条全血请求 YTHDF1 时，API 返回数值的 337 条与共同表的 337 条完全同一集合。共同表另列 119 个 TCGA 胸腺瘤原发与 2 个实体组织对照；另一个 TCGA 专属表达版本列 120＋2。不同版本的肿瘤人数另行记录。

这一精确的数量和材料候选与多篇图表中的分母对应：2024 GALNT6 图 1B 和 2025 ABCA1 图 1C 都写 118／339，后者在同一图还报告 DLBC 对照 337。作为已公开的另一种匹配实例，一个独立的通用 [TCGA/GTEx 工作流公开标签](https://github.com/cmutd/TCGA_GTEx/blob/0132fa8b853ac3d9e60bb79b275ec5e938c68545/data/GTEx_pheno.txt) 将 595 个 GTEx 记录挂于 THYM；逐条回到 UCSC Toil 档为 456 个全血与 139 个 EBV 转化淋巴细胞。它不是编号 339 的清单。旧论文的数目并非本次新发现；新核对的是所称组织与官方逐样本档的对应，以及 337 全血和 2 TCGA 实体组织对照的确切构成。 [GALNT6 正式图 1B](https://pmc.ncbi.nlm.nih.gov/articles/PMC11104441/pdf/#page=5)；[ABCA1 正式图 1C](https://pmc.ncbi.nlm.nih.gov/articles/PMC12034663/)；[PALADIN 的公开固定版 Rmd](https://github.com/Alessio-Galimi/PALADIN/blob/0367186b83bc126b0a452bf09e9c80e1dd8ae2ae/PALADIN.rmd)。

## 2. 当图里剩 8 人时，死亡数约束生存率

### 原图的两种独立读法

正式 PDF 第 8 页内嵌图对象 **xref 28，2032×622**。图 5B 高表达组在横轴 1000 的 x[843,847) 像素附近有连续水平段，红线中心约 y257；概率 1 与 0 的刻度约 y74/y373。风险表在该位置印高风险 **8**，低风险 **23**。四个 RGB 差异阈值维持红线在约 .39，按宽余量取 S<.42。还有 13 个可分离的红色稳定阶梯区，从 y≈92 到 y≈308，提供至少 12 个下跳的像素层对照；坐标与各阈值见 [聚合输出](results.json)。

设距时点前仍在风险集 8 人，此前共 D 个死亡。各死亡前的风险集包含这 8 人及之后、该时点以前的死亡者，把每个风险分母压到这个极限即得 `S(t−) ≥ 8/(8+D)`。失访者允许在此前任意安排，仍不能突破这一界。若全队列仅 9 死，则即使全赋给高组，图在该时点前的高组生存率最低也为 8/17≈.471；要低于 .42，至少需 12 个高组死亡。该处为平稳段，比较的是时点左侧生存率；同日删失的分母口径不会降低这一界。这个对照不需要从公开数据库重建基因分组。

### 用公开的独立材料复算

| 公开表达版本，与 TCGA PanCancer OS 联合 | 完整病例 | 高／低组人数 | 高／低组死亡 | 双侧 log-rank P |
|---|---:|---:|---:|---:|
| TCGA-THYM HiSeqV2，中位数并列归低 | 119 | 59／60 | 2／7 | .139008 |
| TCGA-THYM HiSeqV2，中位数并列归高 | 119 | 61／58 | 2／7 | .125333 |
| Toil 原发癌 RSEM TPM，同一 OS | 118 | 59／59 | 2／6 | .130088 |

只在公开版本间用同一病例键内部读取、聚合；源矩阵的受试者列和表达值不输出。HiSeqV2 中位并列低规则在 1000 天的在险数为 35／35，而原图为 8／23。前者联合样本 119 与正文人数相同；后者更接近论文声明统一重处理的 Toil 表，120 个候选中 119 有有限 TPM、再与 OS 交得 118。两种表达版本都复算得高表达组观察死亡数较低。 [Xena HiSeqV2](https://tcga.xenahubs.net/download/TCGA.THYM.sampleMap/HiSeqV2.gz)；[UCSC Xena Toil](https://xenabrowser.net/datapages/?hub=https%3A%2F%2Ftoil.xenahubs.net)；[TCGA Pan-Cancer Clinical Data Resource 说明](https://doi.org/10.1016/j.cell.2018.02.052)。

图 5C 的红线在末端排名 100 约为 ES=1。标准完整基因列表的 GSEA 运行和是归一化累计命中项减归一化累计未命中项，走完全榜时两项各为 1、差为 0。图上方向和数值对应的实际排序、截取方式或统计量需另列。 [GSEA 原方法](https://doi.org/10.1073/pnas.0506580102)；[Chen 原刊图5C](https://pmc-oa-opendata.s3.amazonaws.com/PMC13369092.1/PMC13369092.1.pdf#page=8)。

## 3. 国内 ChART 及胸腺组织分类：两套明确对照

Gu 的中华团队早期手术原刊表 1 为 796／251 两组。辅助治疗只有两行，第一组公开人数总和 771。给定未做辅助 554 和另一组 154／93，寻找整数有辅助人数，使两个比率保留一位小数后为 71.5／28.5，同时以 Pearson 检验保留三位为 .007，只得到 **221**。按刊载 217，双侧 Fisher P=.005424，Yates 修正 P=.006034；二者也与印刷 .007 不同。性别和 Masaoka 分期的 Pearson P 分别为 .370996 与 .125798，和原表 .371、.126 一致，作为同表局部口径正对照。R0／R1 行 786／10 对 247／4，原表 .267，按相同计数 Pearson .684949、Fisher .752558。两个读法都在 .05 以上。这个原表中另明确把 **Carcinoid + Ca** 合并为一行，表注分组清楚，可对照 CD247 论文在文字中从“类癌”改称普通“胸腺癌”的情形。

同一 ChART 出版专辑的版本对照：1992–2012 分期论文从 2,370 条取最终 1,198 例；1994–2012 早期术式论文从 2,104 条取 1,047；1994–2012 术后化疗论文从 2,306 条取 1,700。这三个母池和分析数不能互换。分期原刊 [表 2／3／5](https://jtd.amegroups.org/article/view/7011/html) 另以 1,198 为总生存率可计的总数、1,171 为粗复发分母、1,060 为 R0 中复发分析分母，是区分终点风险集的内部对照。 [术后化疗稿](https://jtd.amegroups.org/article/view/6964/html)；[ChART 国内期刊整期](https://jtd.amegroups.org/issue/view/174)。

## 复现与公开排重

- `python -m pip install pymupdf numpy scipy lxml pillow` 后运行 `python verify.py --cache ./_cache --out ./rerun.json`。 [来源清单](sources.json) 记原件 URL、位置、字节数和 SHA-256；两条按 Xena 官方公开读取接口取回的查询只在本地生成样本键，输出只留 [聚合结果](results.json)。 [范围与对照](registered-scope.md) 记录不同研究各自的定义。
- [排重记录](prior-checks.json) 复核各发表编号公开勘误、PubPeer、Retraction Watch、Blacklight 和 Metascience Observatory 清单。群别指纹、图像台阶和国内原表复算，与已刊图的旧分母分开。

## 解释边界

339 只是相同计数时不能证明任一文章真用了全血；337 个全血加 2 个 TCGA 实体组织对照是明确可执行的候选构成。要证明原图实际输入，仍需样本清单、预处理和数据代码。生存的逻辑界以普通未加权 Kaplan–Meier、图示时间和在险定义为条件；复算使用作者所称资源可公开取得的两个版本，不替代原稿的未公开表达变换或患者排除规则。图 5C 的末端若是截取后的横轴、归一化改写或其他评分，应披露代码和完整坐标。ChART 的 221 是反推唯一同时匹配公开百分比与 Pearson P 的整数，不能取代原始记录；不同分析母池的差别也不能只由总数判定为病例复用异常。此核查限公开数据、组织和统计表示，不追索个体身份或推定意图。
