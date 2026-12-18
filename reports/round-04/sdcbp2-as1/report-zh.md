# 胃癌 SDCBP2-AS1 预后研究：队列人数、分期统计与外部验证

## 核实的问题

1. **RT-qPCR 样本人数有两种记载。** [原刊图 1A](https://pmc-oa-opendata.s3.amazonaws.com/PMC9648392.1/PMC9648392.1.pdf#page=9)将癌与非癌组织的 RT-qPCR 比较标为 **198 位患者**；[摘要、临床样本方法和表 1](https://spj.science.org/doi/10.1002/cac2.12367)列 **132 位患者及其配对组织**，图 1B–C 各列 132 位。
2. **表 2 的调整后 pTNM 分期行并列 HR=1.172、95% CI=0.416–1.785、P=0.046。** 所列区间包含 **1**，所列 P 低于 **0.05**；按同一双侧 Wald 检验，由 HR 和 P 反算区间约为 **1.003–1.370**。[原刊表 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC9648392.1/PMC9648392.1.pdf#page=10)；[复算与来源指纹](results.json)
3. **外部生存图的终点和探针：** 图 1D 写作 DFS、OS；[胃癌 KM Plotter 当前界面](https://kmplot.com/analysis/index.php?p=service&cancer=gastric)列 OS、首次进展（FP）与进展后生存。按现行符号检索，**239248_at** 是 SDCBP2-AS1 的返回项，**11/11** 个探针的 25 碱基序列精确命中原文所用的 [NR_040047.1](https://www.ncbi.nlm.nih.gov/nuccore/NR_040047.1)。[复算](results.json)

## 图、表与原始文件

Han 等，《Cancer Communications》，2022，42:1141–1161，[DOI 10.1002/cac2.12367](https://doi.org/10.1002/cac2.12367)，[PubMed](https://pubmed.ncbi.nlm.nih.gov/36209503/)，[原刊 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC9648392.1/PMC9648392.1.xml)。同一团队的[参考文献 17（Huang 等，2019）](https://pubmed.ncbi.nlm.nih.gov/31814681/)报告 198 位胃癌患者的配对**微阵列**发现队列；2022 年论文将其引作候选 RNA 的前期研究。2022 年图 1A 使用的是 RT-qPCR 标签。两篇文章的方法、图版和人数可分别复查。

原表的 SDCBP2-AS1 本身的调整后 HR 为 **0.547**，95% CI **0.318–0.944**，P **0.030**。分期行的复算针对调整模型的另一项协变量。在 Wald 模型下，先以报告区间宽度在对数尺度估计标准误，再用所列 HR 为点值，得双侧 P 约 **0.669**；两端的几何中心为 **0.862**。[源表和公式输出](results.json)

## 外部验证的来源链

[GEO GSE22377](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE22377&targ=self&form=text&view=quick)列 43 个各异的样本号，均属 [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570) 平台，与图 1D 的 43 位对应。平台注释列四个探针集：[Affymetrix 原序列经 Bioconductor 打包的探针表](https://bioconductor.org/packages/release/data/annotation/html/hgu133plus2probe.html)分别与上述 RefSeq 的两个方向逐条作 25-mer 精确比对。

| GEO 探针集 | 与 RefSeq 原向一致 | 与 RefSeq 反向互补一致 |
|---|---:|---:|
| 233530_at | 0/11 | 0/11 |
| 236520_at | 0/11 | 0/11 |
| 236669_at | 0/11 | 2/11 |
| 239248_at | 11/11 | 0/11 |

作为转录本对照，[补充表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9648392.1/CAC2-42-1141-s002.xlsx)的临床 RT-qPCR 引物按相对方向匹配该 RefSeq，两结合位点给出 **338 bp**，与补充表给出的长度一致。原图 D 对两张曲线列出 HR 与 P。队列、当前工具返回探针和论文所指转录本均可追溯。运行 `python verify_han.py` 复核（依赖 PyMuPDF、rdata、openpyxl，约 22 MB 原始资料）；[数据来源、计算与原件 SHA-256](results.json)保存在仓库。

## 证据边界与说明

人数差异可以由图注沿用前期发现队列人数或使用另外样本而产生，需要配对样本清单和两图取样规则区分。95% CI 与 P 的数值一致性测试以同一双侧 Wald 推断为条件；文中如使用不同推断方法，需要逐列说明，现有材料不能指定错误列。图 1D 的存档运行参数、历史探针映射与筛选规则未给出；当前网页和 239248_at 的验证是复现候选，不能证明历史输入或其 FP 病例定义与论文 DFS 的对应关系。精确匹配计数针对指定 RefSeq 和方向，不排除其他转录本、间接探针测量与旧注释。以上支持澄清报告定义，不足以推断数据来源的故意歪曲。[按题名、DOI、图表及关键词检索](prior-checks.json)返回原刊和相关研究；公开检索有覆盖边界，不主张全球首报。
