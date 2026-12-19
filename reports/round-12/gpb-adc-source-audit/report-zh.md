# GPB 肺腺癌 35 基因模型：训练原始芯片重复及验证输入尺度

1. **补充表 S1 的两个训练系列共享 100 份逐字节相同的原始表达芯片。** GEO 的 GSE28571 有 100 个 CEL，GSE37745 有 196 个；在 19,600 个候选配对中，前者 100 个 CEL 全部与后者一一对应，两个系列合起来有 196 份独特 CEL。两系列各自公布的样本键也逐对吻合。S1 报出的 1,916 个训练样本位置中，这 100 个位置属于额外重复拷贝，占 5.22%；按 S1 全量计，至多对应 1,816 份不同原始 CEL。[论文](https://doi.org/10.1016/j.gpb.2019.02.003)；[表 S1 原件](https://pmc-oa-opendata.s3.amazonaws.com/PMC8242334.1/mmc6.docx)；[GSE28571](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28571)；[GSE37745](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37745)。
2. **100 对相同原始芯片中，8 对在两个训练来源使用不同病理标签。** 旧系列的 4 个大细胞癌在新系列标为腺癌，3 个大细胞癌标为鳞癌，另 1 个鳞癌标为腺癌。GSE37745 的原始论文在 *Patients and tissue samples* 明确记载了 8 例病理标签重注，并追溯既往的同源病例；本核查用完整原始 CEL 识别这一旧/新标签并列关系，并定位到后来的 GPB 训练表。[原始队列论文](https://aacrjournals.org/clincancerres/article/19/1/194/77776/Biomarker-Discovery-in-Non-Small-Cell-Lung-Cancer)；[两系列复算结果](overlap-results.json)。
3. **Aichi 外部验证的原始矩阵为有符号 log10 比值，145/163 个样本至少有一个签名基因的双探针值异号。** 在 ADC 组，异号覆盖 85/90。以 26 个精确映射基因、在日志尺度取算术均值后做队列标准化，三项诊断比较和 90 例 ADC 的单变量 Cox 结果复现刊载数值或界限。按日志尺度聚合等价于先在正比值尺度取几何均值再取 log10。[GSE11969](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE11969)；[GPL7015](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL7015)；[原始样本处理协议](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-GEOD-11969)；[表 S2 原件](https://pmc-oa-opendata.s3.amazonaws.com/PMC8242334.1/mmc7.docx)。

论文：Wang 等，*Denoising Autoencoder, A Deep Learning Algorithm, Aids the Identification of A Novel Molecular Signature of Lung Adenocarcinoma*，*Genomics, Proteomics & Bioinformatics* 18(4):468–480。论文按 13 个 GEO 系列合并表达输入，从隐层节点构造 35 基因诊断和预后签名。Results → *Constructing the DA model*（刊页 470）明确全体所列芯片的探针表达用于训练；随后两段将病理组比较和预后 Cox 用于隐节点筛选。[全文与图表](https://pmc.ncbi.nlm.nih.gov/articles/PMC8242334/)。

## 原始芯片复核

- 对 [GSE28571_RAW.tar](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE28nnn/GSE28571/suppl/GSE28571_RAW.tar) 和 [GSE37745_RAW.tar](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE37nnn/GSE37745/suppl/GSE37745_RAW.tar) 中的所有 CEL 解压计算 SHA-256，再逐块比较 100 对。两套归档各自有 100、196 个不同文件哈希。示例 [GSM707333](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM707333) 与 [GSM1019160](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1019160) 的原始 CEL 均为 13,565,542 字节、SHA-256 `d58ebbe0e4adc523c64a852af43e1a3c7a772de56b4daefa6d641afbabcfe3fd`，逐字节相同；改用另一 GEO 芯片 GSM1019161 时结果相异。
- 两份 GEO 源表重新读出的病理交叉表：ADC→ADC 50，SCC→SCC 27，LCC→LCC 15，LCC→ADC 4，LCC→SCC 3，SCC→ADC 1。对较大系列中简记的 `large` 统一为 LCC，依据该队列论文的病理类别。GSE28571 的原始设计选入 53 名短生存及 47 名长生存受试者；两个系列合计会给这类极端病例提供两份原始阵列位置。[GSE28571 设计段](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28571)；[GSE37745 原始病理说明](https://aacrjournals.org/clincancerres/article/19/1/194/77776/Biomarker-Discovery-in-Non-Small-Cell-Lung-Cancer)。
- 先以 S1 的 13 个训练系列和正文 4 个完整验证系列做样本登录号交叉查对：1,916×803 个训练/验证候选对，登录号交集大小为 0。再固定 GPL570 每系列最前 4,096 条合格探针，取共同的 1,127 条作样本内秩比较；与同平台 Duke 的 212,676 个训练/验证比较中最高 Spearman 约 0.747。两瑞典训练系列在这一步有 100 对超过 0.98，其它训练系列配对最高约 0.922。原始 CEL 的全字节结果用于最终判定。[筛查矩阵出处和分母](geo-screen.json)。

## Aichi 输入与结果复算

- GEO 平台对签名 35 个名称中的 26 个提供精确符号匹配。匹配到的四个双探针基因是 CCNB2、NR3C2、PTHLH、SCN7A，异号样本数依次为 65、68、53、84。以 CCNB2 为例，Series Matrix 第 5 列（含首列 `ID_REF`）的探针行 `1121` 与 `14044` 值为 `0.04689903` 和 `-0.960668832`；直接在两值上取乘积再开平方会得到非实数。对照 Duke/GSE3141 和 Moffitt/GSE72094 的精确符号多探针组，负值样本计数均为 0。
- 使用文章诊断图的 4 类共 148 个样本标准化，双侧 Welch 对照为正常组织 (P=0.00258192)、SCC (P=5.82341×10^{-16})、LCC (P=1.32587×10^{-8})，刊载为 0.003、<10⁻¹⁰、1.3×10⁻⁸。于 90 名 ADC 内标准化后做 Efron 单变量 Cox，HR 1.03883、95% CI [1.01692, 1.06121]、Wald (P=0.000459828)，分别舍入为 1.04、[1.02, 1.06]、4.6×10⁻⁴，与表 1 相符。
- 作为尺度对照，在正比值尺度聚合后直接标准化、跳过取 log10，LCC 对比 (P=6.93×10^{-7})，同一 ADC Cox (P=1.90×10^{-4})。这一分离使对数尺度选择可以检验。[完整计算](acc-results.json)。

## 复算入口

- `python3 verify_overlap.py` 流式检查官方源码归档（约 1.4 GB），也可预下载 `GSE28571-raw.tar` 和 `GSE37745-raw.tar` 后以 `--cache-dir <目录> --compare-bytes` 逐块比较。`overlap-results.json` 储存归档指纹与聚合交叉表。
- `python3 verify_acc.py --controls` 复算签名对照；`python3 verify_screen.py` 复算 17 个 GEO 系列筛查。两脚本依赖 NumPy 与 SciPy，显示匿名聚合和原始可回查的公开文件链接。

## 证据边界与公开查重

原队列论文已披露部分既往数据的同源关系和八例病理重注；Jabs 等的[后续原数据分析](https://pmc.ncbi.nlm.nih.gov/articles/PMC5675410/)也追溯了相同队列的旧 SNP 研究。本件新增的是对后发表的 GPB 论文训练表、完整 100 对 CEL 及其标签交叉表的原件核对。按论文 DOI、两个 GEO 编号及重复术语检索公开讨论、Blacklight、Metascience Observatory 和勘误入口，检索结果以原文和队列来源为主。

1,816 是原始 CEL 上限，样本组织数量与独立病例数量另有区别。公开设计给出 1,916 位置和两个原 CEL 系列，原始 CEL 相同不等同于分批归一化后矩阵逐值完全相同；实际运行时的去重、标签协调、逐样本质控和最终输入清单仍需作者确认；该证据无法定量估计去重对签名或外部表现的影响，也无法判断作者意图。GEO 登录号筛查的覆盖范围限于公开键与同平台的探针秩，无法排除其它跨平台重复采样。Aichi 的三项诊断和 Cox 是公开数据上的近似舍入复现，解释了如何处理日志输入；未取得作者实际逐个探针映射和转换代码，精确符号缺项可有历史别名或其它映射。
