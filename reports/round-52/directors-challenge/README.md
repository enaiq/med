# Director’s Challenge 肺腺癌基准：技术参考、诊断方向与生存分母

## 已查实的问题

1. **《中国肺癌杂志》葛等的19例“正常组织”对应19张 Stratagene 技术对照芯片。** [葛等，2024，表1、§1.1、§2.3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10895292/) 将 GSE68465 的443个肿瘤和19个对照都计入809份样本，其中149份称为正常组织。以官方原始材料类别重分这149份：**130份肺组织样本、19张技术对照芯片**。原 caArray 的 `Controls.sdrf`、导出 `jacob-00182.sdrf` 与 GEO 三方的19个原始 CEL 附件键集合完全相同。
2. **葛等图4B的风险人数与其刊载 P 值分别由两种互异的中位值处理精确复得。** 按明确的放疗病例口径，剔除中位表达者后复得图中全部12个风险人数（基线32+32），log-rank **P=0.029160**；将该样本归入低表达组，复得图印 **P=0.037**（精确0.037429），基线变32+33。图4A的全部10个风险人数和原印 P 可在同一流程中复得，作为对照。
3. **张等的“独立诊断验证”使用上述19张技术对照；CDH5 的判别方向反转。** [Zhang 等，2025，图3A/B/I](https://www.spandidos-publications.com/10.3892/etm.2025.12991) 以 GSE31210 做发现、GSE68465 做外验，报告 CDH5 的 AUC 分别为0.969及0.999。固定 GSE31210 的“表达低判为肿瘤”规则，GSE68465 的 CDH5 AUC 实算 **0.000119**；允许方向在目标集合根据标签翻转，AUC **0.999881**。CAV1 用同一公开双探针均值规则，按同一方向精确复得论文的两组3位 AUC：**0.979、0.963**。
4. **He 等把该基准的技术材料作为差异发现的正常肺对照。** [He 等，2026，Methods 与 Results](https://www.spandidos-publications.com/10.3892/ol.2026.15852) 写442份含肺腺癌和肺鳞癌的 NSCLC、20份正常肺，同一档被用于筛出754个差异基因。GEO实际提供的是443张标为肺腺癌的芯片与19张 Stratagene 技术对照，原文 ROC 的数据源表述同时给出 TCGA 和该 GEO accession。

## 原档身份和阳性、阴性对照

- [NCBI GEO GSE68465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68465) 的病例组织来自 MI、HLM、MSKCC、DFCI；数值表共462列，其中443张标为肺腺癌。443张中442张有可用 OS 时间与状态，439张随访至少1个月。
- [Shedden 等，《Nature Medicine》2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2667337/) 的研究对象是442例肺腺癌，设计是跨中心盲验证的**预后**问题。对应[GEO保存的原 caArray 包](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68465/suppl/GSE68465_caArray_jacob-00182.tar.gz)中，19个专门列在 `Controls.sdrf` 的 CEL 均由 Stratagene 提供，源材料类型 `cell`、提取物 `total_RNA`、标记后 `synthetic_RNA`；原导出 SDRF 的疾病与组织字段为空，后来的 GEO 矩阵标记为 `Normal`。GEO对19列提供的 OS 时间为0条可用记录。
- [MAQC 原档 GSE5350](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5350) 把商业 Stratagene Universal Human Reference RNA（UHRR，740000）记为A、Ambion脑参考 RNA 记为B，两种配比混合为C、D，各30次。对三档共同的22,277个探针逐芯片按 `log2(max(1, x))` 居中、归一后，与四个参考中心比较。GSE68465 技术对照19/19最近A，中位相关0.8998，最近备选C中位0.8759。真实肺组织对照 GSE31210 20/20最近C，对A中位相关0.7611。GSE68465 的肿瘤中430/443也最近A，但其对A中位相关0.7738：材料归属凭原 SDRF/CEL 键，中心近邻是分子佐证，相关强度和四个参考排名分别列出。
- [GSE31210原档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31210) 是226份肺腺癌、20份冻存正常肺组织；正常样本的原始材料描述中有**15份可直接按同一诊疗编码与肿瘤样本标题对接**。这也修正了张等 Methods 对两套集合的统一非配对描述。
- 对照组织来源另由 [GSE18842](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18842)（46/45）、[GSE19188](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19188)（91/65）和 [GSE33532](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33532)（80/20）矩阵重计。GSE33532的**80个肿瘤观察等于20人×每人4个空间取材点**，每人另有一份远端正常肺。原本同一肿瘤均值减正常均值的 TRIP13 探针差都是1.94448。阵列层80:20独立 Welch 得 P=1.07×10⁻¹⁰，先取每人4张肿瘤片均值再20:20配对得 P=1.33×10⁻⁵。处理病例层相关后，方向与幅度保留。

## 生存：合格病例、切点和验证谱系

葛等的 GSE68465 分布标签见表1；差异发现正文明确使用 GSE18842、GSE19188、GSE33532，图4验证的是肿瘤患者的 OS。以公开 GPL96 的 TRIP13 探针 `204033_at`、矩阵字段 `months_to_last_contact_or_death` 与 `vital_status` 复算下表。风险人数使用到达各图示时间时仍处于风险集合的病例数。

| 同一探针与结果 | 图印基线高/低 | 复算基线高/低 | 图印 P | 复算 P |
|---|---:|---:|---:|---:|
| 图4A，以443肿瘤芯片算中位、等值归低，之后筛OS完整 | 220/222 | 220/222 | 0.0007 | 0.000695910 |
| 图4A，同样切点但删等于中位的病例，再筛OS完整 | 220/222 | 220/221 | 0.0007 | 0.000744637 |
| 图4B，放疗亚组，等于亚组中位的病例剔除 | 32/32 | 32/32 | 0.037 | 0.029159529 |
| 图4B，放疗亚组，等于亚组中位的病例归低 | 32/32 | 32/33 | 0.037 | 0.037429098 |
| 放疗亚组，固定总体完整OS病例中位切点 | 32/32 | 37/28 | 0.037 | 0.215672227 |

图4A的首行在五个时间点两组各项与原图全同；图4B的第三行在六个时间点两组各项全同；第四行只在基线低表达数相差1。原刊表3进一步给出放疗亚组多因素 TRIP13 的 P=0.068，将单因素与调整后结果分列。

葛等先在 KM Plotter 按生存关联从候选基因中筛选，随后以 GSE68465 辅助验证。[KM Plotter 原始肺癌平台文献，表1及参考17](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0082241#pone-0082241-t001) 的合并库将 GPL96、462份的 caArray 指向 Shedden 2008；[现站的 Dataset 入口](https://kmplot.com/analysis/index.php?p=service&cancer=lung) 直接列出 GSE68465（n=462）。这是**基础来源层的重复可用性**；论文实际历史查询版本、勾选、过滤与导出记录仍是精确重建进入图3A人数的所需证据。在放疗组，图3A与图4B刊载基线各为65和64；仅凭相近总数不推定个案集合相同。

## 诊断：从真实组织到技术参考后的量化

采用带平局半权的 Mann–Whitney 排序 AUC；`高→瘤` 为从高分判入肿瘤时的 AUC，其反向为 `1−AUC`。CAV1 在各档将 `203065_s_at` 和 `212097_at` 按各自发布矩阵内同量纲取均值；CDH5 取 GPL96 / GPL570 共有的 `204677_at`。三个数据集分别在各自内部计算，真实肺和商业参考均不跨批次拼在同一 ROC。

| 标记与规则 | GSE31210 真实肺20/瘤226 | GSE68465 技术参考19/瘤443 | GSE19188 真实肺65/NSCLC91 |
|---|---:|---:|---:|
| CAV1，低→瘤 | 0.979425 | 0.962576 | 0.964835 |
| CDH5，低→瘤，按发现固定 | 0.969248 | **0.000119** | 0.965342 |
| CDH5，高→瘤 | 0.030752 | **0.999881** | 0.034658 |

张等 Fig. 3B 已记录 CDH5 在 GSE68465 与另外两档方向相反。这里证明比较材料来源与固定方向结果：改为在真实组织队列内比较以后，GSE19188给出与 GSE31210 同一方向。CAV1 两组精确按3位吻合，CDH5发现吻合；GSE68465 CDH5 最后一位与论文0.999有0.000881的差，视为近似而非原管线精确复现。论文独立采用50例配对临床组织的 RT-qPCR。

作为不同终点的校验，He 等在 Methods 以同一 GSE68465 做初筛并安排 ROC，Results 的 ROC 亦写成 TCGA LUAD（GSE68465）。在公开两类 GEO 全量临床/技术材料上，HLA-DRA 两个探针的判别力恰为1、CCL4为0.997861、HBZ按低表达判瘤为1；原文单基因ROC报0.805、0.633、0.632。此处证实原始病例/对照构成与论文写法不同，以及全量公开探针的结果；以最终实际验证矩阵、子集和代码确定其印刷ROC来源。较早的[2020 SPP1 原刊，图3A](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2020.00547/full) 同样明确称该 accession 的比较组为正常肺，留下可检查的跨年用法记录。

## 复验

Python 3.11+、NumPy、SciPy。官方输入与链接写进程序；`--download` 实时取得档案，后续可用同一缓存离线重跑。GEO与 caArray 下载约0.5 GB，暂存输入均保持在仓库外。数据文件只发布汇总、输入散列、公开出处与复算代码。

```sh
export OPENBLAS_NUM_THREADS=2
python3 verify-audit.py --download --cache geo > rerun-audit.json
python3 verify-provenance.py --download --cache geo > rerun-provenance.json
cmp audit-results.json rerun-audit.json
cmp provenance-results.json rerun-provenance.json
python3 verify-prior.py > rerun-prior.json
```

参见 [表达矩阵结果](audit-results.json)、[原始对照及生存风险表结果](provenance-results.json) 和 [有限公开先例检索快照](prior-results.json)。不同版本的浮点实现可能出现末位差，核对组别、秩统计、病例人数、ROC方向及数值容差；动态索引快照按结果字段比较。

## 结论适用范围与先例

原有 Director’s Challenge、MAQC、GEO 材料表及 KM Plotter 的合并设计都有公开出处；本核查的新增部分是上述具体论文用途的交叉查证、相同 CEL 键追溯、固定方向诊断复算与逐格风险人数复算。2026-12-19 用所列目标 DOI、题名、GSE68465/jacob-00182 匹配当时可访问的 Blacklight RNG 500条，以及 Metascience 四份表的418、26、38、38条，均零命中；同日查期刊/DOI、可检索 PubPeer 及网页中的这些具体比较，结果只覆盖已检索来源。Crossref 对葛等中文 DOI 返回404，原刊 PubMed/PMC 记录提供独立定位。材料证据支持 Stratagene 技术对照；原档未给每张芯片具体商品货号或批号。用于重复测量的 GSE33532 检验是敏感性分析，稿件未提供其原 limma 设计矩阵。各项结果支持模型或文献层面的可复核核查，不能据此判定作者意图，也不能替代对原代码、验证批次和实验底稿的审查。
