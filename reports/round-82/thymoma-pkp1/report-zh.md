# 胸腺瘤 PKP1：免疫组化分母、公开训练批号与癌旁对照

## 可复核发现

1. **固定版作者仓把免疫组化写成 25 个胸腺瘤／8 个癌旁、P<.001；发表图 6C 的定量是 4／4，随文表 S5 恰有 8 条面积百分比。** 四个高值和四个低值完全分开，精确双侧 Mann–Whitney 检验 **U=16、P=.028571**，与图 6C 的一颗星一致。同页 **P<.001** 的图 6D 来自另一套 **15／11** 的蛋白质组。 [作者仓固定版本 README 第 30 行](https://github.com/we8879/Thymoma-Multi-Omics-Biomarker-Discovery/blob/3fff1112a4a599dbb072d396d939132ddbebb57a/README.md#L30)；[期刊图 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC13701948.1/biomedicines-14-02151-g006.webp)；[正式附件表 S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC13701948.1/biomedicines-14-02151-s001.zip)。
2. **训练标签表的七条记录在批次列均写 GSE158997；官方 run→experiment 键逐条归入 GSE177522。** 七条为五份胸腺组织、两份胸腺瘤组织，其中一份标神经内分泌分化。另一批 16 条实际属于 GSE79978，并包含一条 WHO C 型；图 4 将训练正类合称 15 份胸腺瘤。 [固定标签表](https://github.com/we8879/Thymoma-Multi-Omics-Biomarker-Discovery/blob/3fff1112a4a599dbb072d396d939132ddbebb57a/data/Training_class.txt)；[NCBI GSE177522](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE177522)；[GSE158997](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158997)；[GSE79978](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE79978)。
3. **作者附表的 TCGA 测试有 122 个组织样本，归入 120 个病例前缀；两个癌旁各有同一前缀的原发癌也列在测试集中。** 以公开训练原矩阵两个来源共同的方向固定比较，六个验证 AUC 均复得表 S3 的三位小数。逐一保留一个对照时，PKP1 为 **.933/.950**，PBX1 为 **.342/.750**。 [正式表 S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13701948.1/biomedicines-14-02151-s001.zip)；[固定 TCGA 矩阵/标签](https://github.com/we8879/Thymoma-Multi-Omics-Biomarker-Discovery/tree/3fff1112a4a599dbb072d396d939132ddbebb57a/data)；[GDC 条码说明](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/)。

## 1. 同一发表材料的三套数字

河南大学团队 Li 等，国际期刊 *Biomedicines* 2026，DOI [10.3390/biomedicines14102151](https://doi.org/10.3390/biomedicines14102151)。§2.8 与 §3.5 将 **25／8** 作为获得并染色的材料。图 6C 的图注指定 **4／4**、单星和双侧 Mann–Whitney；S5 的两组面积均值约为 **12.508% 与 .471%**。按图与表的分组，4×4 个跨组比较全为癌组更高。等大小无并列时共有 70 种分组，观察到的完全分离处于分布两端，精确双侧 P=2/70。图 6D 的图注使用独立蛋白质组、15／11 及三颗星。

“染色过的材料”“图 6C 发表的定量子集”与“图 6D 的独立蛋白质组”分别保留。作者仓 README 串连前两种口径时写 25／8 和 P<.001；发表的 4／4 数据可以支撑单星对应的数值。

## 2. 训练批次与外验角色

GSE158997 是真实存在的另一份 Affymetrix 表达数组档，9 份材料（6 肿瘤及 3 旁组织）。固定作者脚本实际从 GSE177522 文件读入那 7 列、从 GSE79978 读入另一批。依据 GSE177522 的 SRX 与 NCBI SRA 官方 [RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRP323826) 的对应，校验七条批号的实际来源与临床标签；代码以两个输入对象建 ComBat 批次，作为区分标签表错误与实际输入对象的正对照。

对外验，每个癌样本与每个癌旁样本比较表达顺序，平局计半分。固定方向取两个公开训练原始计数矩阵内肿瘤相对对照的中位差号；KRT1 方向为低表达偏癌，其他五项方向为高表达偏癌。删除两个同前缀的癌样本、保留两个癌旁的复算另列在结果中，逐一保留一个癌旁也分别复算。这两种删减检验回答的是不同分母问题。

| 单基因 | TCGA 全表重复 AUC | 一次保留 1 个癌旁对照的两种 AUC |
|---|---:|---:|
| IRF6 | .796 | .792／.800 |
| TRIP6 | .900 | .867／.933 |
| PKP1 | .942 | .933／.950 |
| CDH1 | .742 | .675／.808 |
| PBX1 | .546 | .342／.750 |
| KRT1 | .958 | .917／1.000 |

正式补充表 S2 与作者仓 56 组合表的两个 AUC 列逐值全等。按 TCGA 排序的唯一首名为 glmBoost＋Elastic Net α=.1，训练原样本和 TCGA AUC 均为 .98333；有 17 个组合的原样本 AUC 更高，其中 13 个为 1。 [脚本的 TCGA 排序及固定选择](https://github.com/we8879/Thymoma-Multi-Omics-Biomarker-Discovery/blob/3fff1112a4a599dbb072d396d939132ddbebb57a/R/06_Machine_Learning_Analysis.R#L266-L359)。原刊 §2.1 将择模列为训练专属；§2.4 与 §3.3 另记 TCGA 用于择模，§3.3 也保留“独立外部验证”表述。[随刊公开同行评议](https://www.mdpi.com/2227-9059/14/10/2151/review_report) 已公开指出择模、外验仅两对照、KRT1 排位等，作者回复并公布嵌套交叉验证 .900；这些是本核对的在先记录。新核对限于前三项的公开材料对应、精确复算及单对照敏感性。

## 复现与边界

装 Python 3.10+ 与 openpyxl 后运行 `python3 verify-pkp1.py --inputs ./_source_pkp1 | cmp - audit-results.json`；若已有源件，加 `--offline`。只输出聚合计数、建模角色、来源 URL 和 SHA-256。搜索日期 2026-12-19；按 DOI、原题名与上述具体结果检索原刊勘误、PubPeer、Retraction Watch、Blacklight、Metascience Observatory 和随刊评议。公开评议中已提出的择模和样本数举例保留为在先；此次检索没有找到同一份 S5 精确复算、训练标签溯源或逐一保留癌旁的公开核查。

25／8 可能另有本次公开包以外的定量表；4／4 的计算只适用于可见图与表。若定量的 4／4 来自同一四人四对，完全同向的精确双侧符号检验最小 P=.125；S5 未提供该配对映射。病例号只用于归并公开目录；逐个对照的 AUC 不是独立外部性能，病例前缀也不等于一份样本。以上复核以公开版本为对象，不推定作者动机。
