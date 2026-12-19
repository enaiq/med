# 乳腺新辅助化疗表达基准：筛选、重复芯片与召回率

**2026-12-19｜R56**

## 核实事项

1. **两套被列为专属外验的队列标签进入特征筛选。** [Li 等，*Frontiers in Oncology* 2026](https://doi.org/10.3389/fonc.2026.1829672) §3.2 将 GSE20194 与 GSE32646 写为 15 基因模型专属外验；同文 §2.2、§2.4、§3.1 与 [原版图1A–C](https://pmc-oa-opendata.s3.amazonaws.com/PMC13489880.1/fonc-16-1829672-g001.webp) 列出三队列分别按 pCR/RD 筛选，三者交集含 15 个下调和 20 个上调基因，共 35 个候选进入模型。作者 [LASSO 输入脚本](https://github.com/chenjinhao-nb/CCND1-paper-code/blob/eadbf5f84260ed7ab9222a2fe9acfa64d18c6939/scripts/04_LASSO_Signature_ModelLASSO_data_prep.txt#L7-L18) 先读交集名单，再合训练标签。
2. **训练与验证有 64 对解压全字节相同的 CEL；同基名匹配合计 187 对。** 原刊 488 训练列来自 [GSE25066](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25066)，278 验证列来自 [GSE20194](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE20194)；187 对含 31 pCR、156 RD，源标签逐对一致；其中 64 对解压全字节相同，其余 123 对另有归档表达指纹对照。GSE20194 的 30 对后缀重复列折叠为病例标题键后，278 列共有 248 个标题键。原刊图1H对 GSE20194 刊 AUC=.809。用刊补15系数回算先逐组复得 **.823/.809/.876**；对 GSE20194 去187同源列后 **.706**，再按同病例键去整组及取一列后 **.649**（61个标题键，19 pCR、42 RD）。
3. **国刊 Recall 公式推得 60.47%，四项正文数值对应 78.79%。** [张巧生、李杰，《智能计算机与应用》2019年第9卷第6期，21–23页](https://computing.hit.edu.cn/_upload/article/files/81/f7/2185f05d41d0bbfeae38d882065c/25955b20-abf7-4989-8a1c-3a94173d1cbb.pdf) 第22页式(3) 为 TP/(TP+TN)。原文从 99 pCR 与下采样的 99 RD 中按 2:1 分层，测试各33；第23页的准确率65.15%、召回率78.78%、精确率61.90%、F值69.33%，按召回率截断、其他三项四舍五入时，对应唯一矩阵 **TP=26、FN=7、TN=17、FP=16**。由印刷公式得 **26/43=60.47%**；由标准定义得 **26/33=78.79%**（截断78.78%）。
4. **更早的独立测试描述亦包含可追到训练档的原芯片。** [Zeng 等，*Frontiers in Pharmacology* 2019](https://doi.org/10.3389/fphar.2019.00574) 列 GSE25066 的488例训练，四套614列作独立测试；其中 GSE20194 有187同原CEL基名，[GSE20271](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE20271) 有75同原CEL基名，合计至少 **262/614（42.67%）测试列**可按基名与训练列对照。GSE20271 的75对包括10 pCR、65 RD，标签全部相符。两验证档合有 **76/614（12.38%）列**与训练档解压 CEL 全字节相同。

## 原件与复算

### 两层验证分离：病例与开发用途

Li 等 §2.2 把输入称为 RNA-seq count data。原始三档均为 Affymetrix 微阵列：GSE25066、GSE20194 是 GPL96，[GSE32646](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32646) 是 GPL570；作者公开 [预处理 R1 第17–53行](https://github.com/chenjinhao-nb/CCND1-paper-code/blob/eadbf5f84260ed7ab9222a2fe9acfa64d18c6939/scripts/R1.txt#L17-L53) 同样加载 GEO 芯片矩阵并做阵列间归一及 GPL96 探针映射。[拟合脚本第25–38、85–89行](https://github.com/chenjinhao-nb/CCND1-paper-code/blob/eadbf5f84260ed7ab9222a2fe9acfa64d18c6939/scripts/04_LASSO_Signature_ModelLASSO_model_train.txt#L25-L89) 以 10 折调 λ，随后用同批 x 的回代值作训练 ROC。图1G/H/I 原刊 AUC 分别 .823/.809/.876；图1E 的十折调参曲线为另一项指标。固定种子123是作者公布的调参设置。

同式 GEO GSM 键精确校核，GSE25066 是两子档无交并集：[GSE25055](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25055) 310列（57 pCR、249 RD、4未给二元结局），[GSE25065](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25065) 198列（42、140、16），合508；保留明确二元结局即488（99/389），闭合两篇原刊的训练分母。

两库身份以 GEO 链接内 CEL 附件的基名匹配，仅去该档附加 GSM 前缀及折叠大小写；再取两个压缩原件解包作数据指纹检查。全查三个 TAR 的 508、278、178 个 CEL 附件；187/75/34 个同基名对都在 TAR 内找到，对应解压全字节相同为 **64/12/34** 对；12份在三档均全字节相同。GSE25066—GSE20194 的187对在 22,283 个共有探针的按队列残差表达相关最小 .91338，表达佐证与原字节完全相同为两层。

| 原始 GEO 两两对照 | 同 CEL 基名 | 解压全字节相同 | 二元标签相符 |
|---|---:|---:|---:|
| GSE25066—GSE20194 | 187 | 64 | 187 |
| GSE25066—GSE20271 | 75 | 12 | 75 |
| GSE20194—GSE20271 | 34 | 34 | 34 |
| GSE25066—GSE32646 | 0 | 共同档案钥匙阴性对照 | 0对 |

### 固定已发表 15 个系数后的删除敏感性

从 [正式附表 XLSX](https://pmc-oa-opendata.s3.amazonaws.com/PMC13489880.1/Table1.xlsx) S4 读取 15 个系数。按 GPL96/GPL570 单基因探针映射，分别用首探针和均值、原归档尺度和矩阵内无标签分位归一算线性分数；同一版本的全组、删除同 CEL 基名、删除同病例键比较沿用同一方向和权重，non-pCR 为正类。Mann–Whitney AUC 对并列分数记半。

分位归一＋无歧义探针均值与三个发表 AUC 精确到显示的三位小数。其余三个公开输入变体也分别复算。

| 分区 | pCR/RD | 分位归一＋均值 AUC | 四种公开预处理范围 |
|---|---:|---:|---:|
| GSE25066 训练分母 | 99/389 | .823375 | .8234–.8254 |
| GSE20194 全组 | 56/222 | .809363 | .8072–.8107 |
| GSE20194 与训练同原 CEL 基名 | 31/156 | .859595 | .8544–.8596 |
| GSE20194 剔直接训练匹配列 | 25/66 | .706061 | .7061–.7115 |
| GSE20194 剔198列同源病例组、其余各组取一列 | 19/42 | .649123 | .6454–.6604 |
| GSE32646 全组 | 27/88 | .876263 | .8695–.8771 |

严格标题键剔除与保留的所有版本均从同一次计算的分数取子集，过程保持模型不变。首个探针为归档矩阵中的第一条无歧义映射，均值版本等权聚合全部无歧义探针。

### 国刊的整数排误

第22页 §1.3 明说两份用于选择与训练、一份测试；§3 明说两类各99。枚举测试两类各33的 34×34 个混淆矩阵。准确率 43/66=65.1515%，精确率 26/42=61.9048%，F值 52/75=69.3333%。四项均按通常两位四舍五入时零解，改召回率为截断时上述解唯一。原页视觉核对定位 p22 式(3)、p23 实验结果。

### 复验

Python 3 依赖 NumPy、SciPy、openpyxl。使用已有公共缓存可省略 --download；原始 CEL 审计另读三个约2.7 GB合计的公开 TAR，只写聚合。

    OPENBLAS_NUM_THREADS=2 python3 verify-nac.py --download --cache ./source-cache | cmp - nac-results.json
    OPENBLAS_NUM_THREADS=2 python3 verify-score.py --download --cache ./source-cache | cmp - score-results.json
    python3 verify-raw.py --download --cache ./source-cache | cmp - raw-results.json
    python3 verify-prior.py > checked-prior.json

## 原创范围与解释边界

2014 [MDACC-701](https://doi.org/10.1186/s13073-014-0080-8) 已整合去除跨库重复患者；2015 [EMBO Journal](https://doi.org/10.15252/embj.201490379) 描述过 CEL 杂交日期和患者重复，含 GSE22093 部分来自 GSE20271；2026 [PLOS ONE](https://doi.org/10.1371/journal.pone.0355652) 已作严格 TNBC 身份核验，另一 [PLOS 原研究](https://pubmed.ncbi.nlm.nih.gov/42986837/) 明确报告 GSE25066—GSE20194 187 对。它们是来源正控；本次新增为所列具体论文的分折角色、国刊公式与整数四格闭合、附件解压比较及固定权重按训练暴露和病例键的敏感性。公开索引检索为有限范围。

作者仓库快照附训练脚本及配置；README 同时说明部分输入为本地文件。固定权重 ROC 量化对公开矩阵的预处理敏感性，区别于原作者尚待确定的跨平台转换和逐样本输出。图文差异不用于识别作者意图或临床效益，国内论文公式行允许排字错误的解释。
