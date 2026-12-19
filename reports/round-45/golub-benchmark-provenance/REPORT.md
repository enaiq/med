# Golub 白血病表达基准：《软件学报》测试标签预筛及两个派生任务的样本谱系

## 核实的问题

1. **《软件学报》刊载的流程先在全体样本上按类别标签筛选探针，后划出训练与测试。** 谢娟英、高红超第 2051 页把全数据 Filter 列为第 1 步，训练/测试划分列为第 2 步；第 2052 页图 1 显示相同顺序，第 2052–2053 页给出按类别计算 Pearson 和 Wilcoxon 的公式。其 ALL/AML 实验沿用 Golub 原分割：**38 条训练记录、34 条测试记录**。按文中 700 探针复算，把带标签的预筛范围从 72 条收缩到训练 38 条，**Pearson 更换 281 个、Wilcoxon 更换 269 个**。只重排测试集的 34 个标签时，全集预筛的名单随之改变，训练限定名单保持 700 个。
2. **“患者／健康人”标签与引文和公开基准各有差异。** Hengyi Zhang 在 2021 年论文第 2 页将 Leukemia1 的 72 条、7,129 探针版本描述为患者和健康人，表 1 给二类 47/25；该条所引 Sun 等 2019 原刊表 2 实为 **72 条、11,225 探针、三类**。与 Zhang 所列尺寸和二类人数相符的 ASU 公开版本，经 Golub 原表逐行对齐，对应 **47 条 ALL、25 条 AML**。同文写作 Leukemia2 的 72 条、5,327 探针 B-ALL/T-ALL/AML 版本，和 GEMS 命名为 Leukemia1 的归档版本相符；GEMS 发布矩阵有 **383,544/383,544** 个表达值与 Golub 账本逐项完全相同，72 条记录来自原 38＋34 的全集。
3. **重复运行沿用同一测试样本集合。** 《软件学报》第 2060 页按每个基因子集规模使用既定分割重跑 200 次；第 2062 页图 8 统计取得 100% 的运行次数，第 2064 页表 3 列达到 100% 的子集规模。每个固定规模的 6,800 个测试预测位置对应同一套 **34 条原测试记录**。

## 主要原件

- [谢娟英、高红超，《软件学报》25(9):2050–2075](https://doi.org/10.13328/j.cnki.jos.004644)；[期刊 PDF](https://rjxb.alljournals.cn/jos/article/pdf/4644)。定位：§1 流程第 1、2 步及图 1；§1.1.1–1.1.2 公式 (1)–(3)；§1.3.1–1.4.1 聚类及全预筛面板的绝对 SVM 权重；§2.1–2.2 最大最小标准化、保留 700、线性核 C=20；§2.2.2、图 8、表 3 固定分割和满分运行。PDF SHA-256：eb64d2a245df6481ce3dcd48cdb961d570dd5cf906d3915285ed77cfef605b80。
- [Golub 等，Science 286:531–537](https://doi.org/10.1126/science.286.5439.531)；[GenePattern 原研究数据索引](https://www.genepattern.org/datasets/)、[Bioconductor 样本与标签说明](https://www.bioconductor.org/help/course-materials/2002/Summer02Course/Labs/basics.pdf)。计算输入为 [原作者三张表的教学镜像](https://www.kdnuggets.com/data_mining_course/data/ALL_AML_original_data.zip)，含原训练、独立测试表达表及当年样本标签表。[ASU Feature Selection Repository](https://jundongl.github.io/scikit-feature/datasets.html)列 ALLAML 二分类下载。
- [Statnikov 等 GEMS 原刊](https://doi.org/10.1016/j.ijmedinf.2005.05.002)、[原作者 PDF](https://ccdlab.org/paper-pdfs/IJMI_2005.pdf) 表 1、表 4 和第 500–501 页区分两个白血病来源：[原 GEMS 下载索引存档](https://web.archive.org/web/20180625075744/http://www.gems-system.org/)、[Leukemia1 归档矩阵](https://web.archive.org/web/20180625075744id_/http://www.gems-system.org/datasets/Leukemia1.mat)、[Leukemia2 归档矩阵](https://web.archive.org/web/20180625075744id_/http://www.gems-system.org/datasets/Leukemia2.mat)。另查 [深圳大学项目镜像固定提交](https://github.com/SZU-AdvTech-2022/271-An-Evolutionary-Multitasking-based-Feature-Selection-Method-For-High-dimensional-Classification/tree/3401299d49c92c9f04e83da3e73f1cc47c6fd0f7)的 Leukemia1.mat。
- [Hengyi Zhang，Frontiers in Genetics](https://doi.org/10.3389/fgene.2021.631505)，[原刊 PDF](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2021.631505/pdf)，§Datasets 第 1、2 条与表 1，二分类与三分类表现见表 2、4、5。该条的参考 Sun 等 2019a 可直查 [Entropy 原刊表 2](https://doi.org/10.3390/e21020138)，其 Leukemia 记为 72×11,225、三类，和 GEMS Armstrong 数据维数相符。Zhang 的作者单位为西北农林科技大学，刊物为国际期刊。PDF SHA-256：a70da912f19833555c2e4622f5a5a9076ebbf4b7cd9a96ed060c63ea61719bdb。
- 国内二分类表述对照：[袁松，《运筹与模糊学》2023](https://doi.org/10.12677/orf.2023.136725)，[原刊 PDF](https://pdf.hanspub.org/ORF20230600000_88940549.pdf)第 7381 页直接指向 ASU 发布，明确给 47 ALL、25 AML；同段随后把标签 0 写成“未患……ALL”，标签 1 写成 AML，两句需要按该段的 ALL/AML 二类定义校对。国内方法比较中的已分训练/测试口径与国际多任务基准口径分别记录。

## 样本及矩阵复算

| Golub 原样本角色 | B-ALL | T-ALL | AML | 合计 |
|---|---:|---:|---:|---:|
| 原训练 | 19 | 8 | 11 | 38 |
| 原测试 | 19 | 1 | 14 | 34 |
| 合计 | 38 | 9 | 25 | 72 |

训练/test 原样本数字键互斥。ASU 版本采用所有 7,129 个探针的行指纹，用中心化相关双向检查 72 个匹配以及所有备选中的最强错配，再比较标准化残差。GEMS 5,327 个探针以跨 72 条样本排序后的完整强度向量定位母表探针，然后经完整数值逐格配准识别样本。两个输入文件的真实版本、错配最大值、原训练及原测试各匹配数量和标签交叉表均在结果 JSON。复核代码只公开聚合数，样本位置与临床元数据留在原出处。

ASU 矩阵 72×7,129 的 **513,288 个值**与原表按每探针样本标准差做 Z 标准化后的数值在 **5×10⁻⁷** 内，正配相关约 1，最强备选错配相关 **0.55449**。GEMS Leukemia1 的 5,327 个探针完整强度向量逐一匹配；正确样本对 5,327 列全等，任一错误配对最多巧合同 30 列。深圳大学镜像与原 GEMS 归档按原行列次序表达值全等，标签 **72/72** 全等。阴性对照 GEMS Leukemia2 是另一个同为 72 条记录的 Armstrong 数据，11,225 条探针在此逐值匹配中命中 **0**。

## 预筛顺序的实测影响

| 排序 | 全体带标签 72 对仅训练 38，前 700 的交集 | 只置换测试标签时仍留在原前 700 的数量 | 仅训练标签控制 |
|---|---:|---:|---:|
| Pearson 绝对相关 | 419 | 225–424 | 700 |
| Wilcoxon 公式 (2)、(3) | 431 | 256–432 | 700 |

Wilcoxon 复算直接用原刊公式 (2) 的“小于或等于”计数、公式 (3) 的双端较大值，固定 ALL 为 N0、AML 为 N1；并列按原探针顺序。置换控制只打乱测试标签，保留测试集类别总数，训练样本、标签及所有表达值固定。

独立实现采用期刊所述 Weight 分支：用训练 38 条对预筛出的 700 列拟合线性 SVM C=20，以绝对权重从每个 K-means 簇选一列，再对原来 34 条测试。K 固定为 1、9、11、16；K=9 和 K=11 分别是表 3 的 Wilcoxon/Pearson Weight 满分子集规模，K=1 是确定性对照，K=16 对应文中大于 15 的区间。K>1 用 0–199 的固定初始化；同一比较两边用同一组随机种子。比较全样本筛选与仅训练筛选，另把标准化范围固定为训练集，以隔离预筛标签范围这一因素。Python 实现的汇总如下。

单元格顺序为“测试平均准确率；34/34 的运行数／总运行数”。

| 排序 / K | 全量筛选＋全量缩放 | 全量筛选＋训练缩放 | 训练筛选＋训练缩放 |
|---|---:|---:|---:|
| Pearson / 1 | 70.59%；0/1 | 70.59%；0/1 | 70.59%；0/1 |
| Pearson / 9 | 88.46%；3/200 | 87.22%；0/200 | 91.65%；1/200 |
| Pearson / 11 | 90.15%；10/200 | 88.49%；1/200 | 91.74%；2/200 |
| Pearson / 16 | 92.31%；22/200 | 90.26%；11/200 | 91.79%；12/200 |
| Wilcoxon / 1 | 70.59%；0/1 | 70.59%；0/1 | 70.59%；0/1 |
| Wilcoxon / 9 | 91.91%；11/200 | 88.09%；3/200 | 87.49%；2/200 |
| Wilcoxon / 11 | 93.85%；29/200 | 89.41%；6/200 | 89.03%；3/200 |
| Wilcoxon / 16 | 95.88%；53/200 | 91.50%；12/200 | 92.76%；34/200 |

若一回在真正独立的 34 条测试记录上判对 34 条，二项 Clopper–Pearson 95% 下限为 89.72%；该数只说明病例分母，200 次使用同一组记录是对运行结果的重复评价。

## 复查与先例

运行依赖为 Python 3.12、NumPy、SciPy 和 scikit-learn 1.8.0，模型阶段使用单线程。

    curl -fL 'https://www.kdnuggets.com/data_mining_course/data/ALL_AML_original_data.zip' -o original.zip
    curl -fL 'https://jundongl.github.io/scikit-feature/files/datasets/ALLAML.mat' -o allaml.mat
    curl -fL 'https://codeload.github.com/SZU-AdvTech-2022/271-An-Evolutionary-Multitasking-based-Feature-Selection-Method-For-High-dimensional-Classification/zip/3401299d49c92c9f04e83da3e73f1cc47c6fd0f7' -o szu.zip
    curl -fL 'https://web.archive.org/web/20180625075744id_/http://www.gems-system.org/datasets/Leukemia1.mat' -o gems1.mat
    curl -fL 'https://web.archive.org/web/20180625075744id_/http://www.gems-system.org/datasets/Leukemia2.mat' -o gems2.mat
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify-golub.py original.zip allaml.mat szu.zip gems1.mat gems2.mat > rerun.json
    cmp golub-results.json rerun.json
    python3 verify-prior.py
    sha256sum -c SHA256SUMS

[Ambroise 与 McLachlan，2002 原刊](https://doi.org/10.1073/pnas.102102699)已研究包括 Golub 在内的表达数据在基因筛选中的选择偏差；GEMS 对两套血癌源的说明也早已公开。此处新增核验集中在《软件学报》明确刊载的步骤顺序、原筛选式下固定分割的数值变化，以及 2021 下游论文标签描述和对应公开表达文件的逐样本实测。结合全文题名、DOI、泄漏、勘误、PubPeer、Blacklight 等关键词查先例；Blacklight 及 Metascience 的五份公开索引响应合计 1,020 行，精确 DOI／题名的文字扫描命中为 0；GitHub 默认分支索引按两文 DOI、ALLAML 和中文题名片段查询亦返回 0。查询范围与 Crossref 各请求状态见 [prior-results.json](prior-results.json)。国内主案 Crossref 接口返回 404，版本和 DOI 由《软件学报》官网原件确认。

## 解释边界

《软件学报》实际保存的 Matlab R2012a 参数、聚类初始点和逐个原预测尚未获得，因此固定种子结果是公开数据上的独立复算，不是对原图数值的逐点还原。两种范围得到的正确率变化随 K、筛法和标准化口径而异，报告不把一个对照的变化全归于同一因素。Zhang 所述两项以任务标签定义与尺寸追溯公开版本，公开资料不足以核验其未归档运行是否读取完全相同文件。共享样本可以用于两个不同任务，但不能计为两个独立病例队列；Armstrong 阴性对照的无精确探针对应只描述矩阵指纹，不能单凭这一项排除任意人的跨研究身份关系。索引检索覆盖有限；以上事实不推断作者动机。
