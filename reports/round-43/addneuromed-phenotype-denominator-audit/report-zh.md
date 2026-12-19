# 阿尔茨海默病血浆模块：认知变化、脑萎缩与检验分母

Xu 等，*Translational Neurodegeneration*（2020），DOI [10.1186/s40035-020-00215-0](https://doi.org/10.1186/s40035-020-00215-0)。[上海交通大学期刊目录](https://qk.sjtu.edu.cn/en/journal/11377)

## 发现

1. **图 2a、3a 的 185 格认知或 MRI 检验与全组 415、411 人一致；表 1 的实际可用上限是 144／132、127／120 人。** 脂质图五行的 100 格共享 Pearson 检验样本量可行区间 **410–420**；蛋白图五行的 85 格共享区间 **408–414**。两幅图中，分别至少 **15 格、7 格** 刊载的 P 明确低于本刊 Bonferroni 门槛；按表 1 可用样本上限，并把每格显示的相关系数朝最有利方向放宽半个末位，重新过线的格数分别为 **0／100、0／85**。[表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7504646/#Tab1) · [图 2a](https://pmc-oa-opendata.s3.amazonaws.com/PMC7504646.1/PMC7504646.1.pdf#page=7) · [图 3a](https://pmc-oa-opendata.s3.amazonaws.com/PMC7504646.1/PMC7504646.1.pdf#page=9)
2. **图 2a、3a 的“病例–对照”行也与全组分母一致。** 逐格反推的公共区间为脂质 **408–418**、蛋白 **406–412**；按 Methods 所写 AD 对照健康组、使用表 1 人数，上限分别为 **375、307**。按这两个上限和公布的相关系数重算，文章列出的两项主要诊断相关依然低于原 Bonferroni 门槛。以两类样本确实参加相应比较为条件，本项区分了诊断相关与认知／MRI 相关的影响。[Methods 与表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7504646/)
3. **表 1 中发现队列是 411 和 415 人，Methods 相应为 402 和 410。** 表 1 按 AD／MCI／对照为 **210／104／97** 和 **185／40／190**；Methods 是 **201／104／97** 和 **185／40／185**。按表 1 两组与 Methods 公布的重合 240 人，发现集合恰为 **586** 人；若外部 ART 249 人独立于发现集合，三组共有 **835** 人。Discussion 在写“总共 586 人”的同一句列出了 ART 的 249 人。[Results 前的队列定义及 Discussion](https://pmc.ncbi.nlm.nih.gov/articles/PMC7504646/)

## 临床相关及舍入复算

所有数字来自期刊原图。主图 2a 固定 **20 模块×6 行**，主图 3a 固定 **17 模块×6 行**；另转录图 4a、S12a、S12b 共 75 格作正对照。[原图转录表](published-correlations.tsv) 含 297 格及逐格定位。对每个刊载相关系数 $r$ 用普通双侧 Pearson 检验
$$
t=|r|\sqrt{\frac{n-2}{1-r^2}},\qquad P=2\Pr(T_{n-2}\ge t).
$$
把显示的 $r$ 与 $P$ 分别看成 2 位与 1 位有效数字的舍入区间；同时按实际印出的最后一位做宽松复算。固定枚举整数分母 $n=3,\ldots,1500$，两端用 $P$ 对 $n$ 及 $|r|$ 的单调性核相容性。全组 415／411 分别吻合 100／100 和 85／85；以表 1 对应样本量为上限，分别只有 3／100 和 1／85 个粗舍入格仍有个别可行值。区间约束是对印刷数值的反推，原分析程序的具体整数参数属于另一层证据。[WGCNA 的 Pearson P 参数说明](https://search.r-project.org/CRAN/refmans/WGCNA/html/corPvalueStudent.html)

| 图、刊载格 | 刊载 r | 刊载 P | 表 1 可用上限 | 相同 r 在该上限的双侧 P（约） |
|---|---:|---:|---:|---:|
| 图 2a，脂质 tan–认知变化率 | −.24 | 5×10⁻⁷ | 144 | .00376 |
| 图 2a，脂质 orange–右内嗅皮层 | −.28 | 7×10⁻⁹ | 132 | .00115 |
| 图 3a，蛋白 lightcyan–左海马 | −.23 | 3×10⁻⁶ | 120 | .01150 |
| 图 3a，蛋白 lightcyan–右海马 | −.24 | 1×10⁻⁶ | 120 | .00828 |

脂质与蛋白论文门槛分别为 $0.05/120$ 和 $0.05/102$。允许每格相关系数在印刷末位内取最有利值，所有非诊断格的最小可能 P 分别仍为 **0.0009256**（脂质）与 **0.0069971**（蛋白）。图 2a 与 3a 的病例–对照上限复算也重新评估关键诊断格：脂质 green 的 $r=-0.19$、蛋白 lightgreen 的 $r=0.21$ 分别按 375 和 307 人给出约 $2.15\times10^{-4}$、$2.11\times10^{-4}$，两项低于各自门槛。Methods 把认知变化率描述为 MMSE 每日变化，表 1 按年列值；统一乘以一个正的换算常数会保留 Pearson 系数及固定人数的 P。[原刊第 4–5 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC7504646.1/PMC7504646.1.pdf#page=4)

**散点及诊断字段对照。** 公开补图 S6g（脂质 brown–认知变化率）在原栅格宽阈值下读到 130 个深色点团，聚合相关为 **−0.22015**，与主图该格的 −.22 一致；表 1 为 144 名有 ROD 的病例。这是公开曲线的形状对照，点的叠盖与抗锯齿会改变点团数。表 1 的三队列性别与 APOE ε4 六个 Pearson 卡方 P 均按发布计数复现到展示精度，后者的分母分别 **405、409、229**，与同表组总人数有清楚区分。[原附录 S6/S7/S10](https://pmc-oa-opendata.s3.amazonaws.com/PMC7504646.1/40035_2020_215_MOESM1_ESM.docx)

## 外部验证的对象

ART 被用于检验的是**模块成员特征共现**。S3c 两个方向的边际数各为 **1,016 个蛋白特征**；在给定边际数的单尾超几何检验下，核对的 6 / 6 个配对 P 复现。例如 ANM grey60 和 ART turquoise 共同 118 个特征（两组分别 159 和 118 个），相应 $P=1.596\times10^{-119}$。MRI／ROD 模块关联的 Methods 明确写在**数据集 1**上评估。外部模块构成重现与外部临床结局重现是两种不同检验。[附图 S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC7504646.1/40035_2020_215_MOESM1_ESM.docx) · [原刊第 5–6 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC7504646.1/PMC7504646.1.pdf#page=5)

图 4a 的全配对及补图 S12 的分组给出独立的计算正对照：整组公开配对 $n=240$，AD $n=147$，对照 $n=83$，三个分母均分别与所在版面 25／25 格的印刷 P 相容。作为对“关联主要出现在 AD 组”的直接组间敏感性检验，使用两组独立的 Fisher $z$ 比较 25 对公布相关系数；最小两侧 $P=0.004325$（midnightblue–yellow），对应 BH $q=0.10813$，朝最有利舍入端点移动的最小 $P=0.003776$。这区分了各组内的相关与两组相关的差值。[图 4a](https://pmc-oa-opendata.s3.amazonaws.com/PMC7504646.1/PMC7504646.1.pdf#page=11) · [附图 S12](https://pmc-oa-opendata.s3.amazonaws.com/PMC7504646.1/40035_2020_215_MOESM1_ESM.docx)

## 复算与查重

~~~sh
python -m pip install numpy scipy pymupdf pillow
OPENBLAS_NUM_THREADS=1 python verify.py > reread.json
diff -u results.json reread.json
# 也可用 --source-dir 指向按来源清单命名的冻结原件目录
~~~

[原件、SHA-256 与页码](sources.json) · [主图逐格数值](published-correlations.tsv) · [复算结果](results.json) · [查重范围](prior-checks.json)。证据采用公开论文、原生图像和附录的聚合读数，查重覆盖本库相应公开树、Blacklight、Metascience 与出版勘误索引。

[补核：WGCNA 教程调用的合成对照](pairwise-addendum/wgcna-addendum-zh.md)。

## 解释边界

分母冲突针对论文所写的普通 Pearson 检验及公开有效病例上限。若另有表型插补、重复访视记录或不同权重，需由原作者说明其样本定义与计算；Methods 在此明确说明组学缺失值的处理，MRI 和认知分母以 Table 1 为公开依据。读图并不认定具体的程序调用或作者意图。疾病诊断、混合组、各方向的特征保存以及临床相关须分别核实。样本并集的算术不证明 ART 与发现集合实际共享病例；总数 586 也可能专指两个发现组学。原病例资料受许可限制；本核查没有取得或发布病例级记录。
