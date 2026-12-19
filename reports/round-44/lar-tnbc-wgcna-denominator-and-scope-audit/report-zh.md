# 三阴性乳腺癌 LAR-S 的模块筛选：图 4H 人群与公开 P 值

## 发现

1. **图 4H 写“LAR 亚型内”，10 个簇却各给出了一个 Subtype 相关；70 格中 63 格的 Pearson 数值与全 RNA 队列 360 例相容。** 补表 S1 的 360 例由 **81 例 LAR、279 例非 LAR** 组成。若 Subtype 指原文同一定义，单一 LAR 亚型内该列恒定，其 Pearson 相关的分母为零。对 63 个相容格做联合反推，既适配刊载 r 又适配 P 的共同整数样本量为 **356–366**。[原文与图注](https://pmc.ncbi.nlm.nih.gov/articles/PMC13059881/) · [图 4H 原刊第 384 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13059881.1/PMC13059881.1.pdf#page=11) · [补表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13059881.1/cbm-23-03-374-s001.pdf#page=1)
2. **七格与 360 人的普通 Pearson 检验分开，其中 Yellow–RFS_status 的 .11 与 .001 对应至少 760 例。** 该下界已允许每格按显示末位向最有利方向舍入，仍大于包括转录组资料与其他病例的**全临床队列 465 例**。同一 RFS_status 列其余 9 格与约 360 的分母相容。Age 列四个例外所需样本量分别为 149–185、107–154、17–18、28–33。[图 4H](https://pmc-oa-opendata.s3.amazonaws.com/PMC13059881.1/cbm-23-03-374-g004.jpg) · [逐格复算](results.json)
3. **补表 S1 的淋巴结比较印作 $P<0.001$；发布列联表的双侧 Fisher 为 $P=0.002993$。** 原计数为 LAR **44／81** 阳性、非 LAR **99／278** 阳性（另 1 条标 NA）；普通 Pearson 卡方为 0.002472。相同 Fisher 复算吻合 S1 其余五个临床特征的展示值或阈值。[附表 S1 原件](https://pmc-oa-opendata.s3.amazonaws.com/PMC13059881.1/cbm-23-03-374-s001.pdf#page=1)

## 证据与复算

Zhao 等，*Cancer Biology & Medicine*（2026），DOI [10.20892/j.issn.2095-3941.2025.0691](https://doi.org/10.20892/j.issn.2095-3941.2025.0691)。Methods 与 Results 把图 4H 的 WGCNA 限定为 LAR 肿瘤转录组；图 4 图注明确用 Pearson 及对应 P；Results 又把这些临床关联模块置于后续预后特征池之前。公开图列为 Subtype、Age、Tumor size、Lymph nodes、Grade、Ki67、RFS_status。S1 中 LAR 的 Age、Size、LN 有 81 条可用，Grade、Ki67 各有 74 条；RFS 的完整人次上界取 81。图 4H 的两个独立发布载体（正文 PDF 嵌入图块 224 及 PMC 图 4 单图）显示相同的这组格值。

复算普通双侧 Pearson：给定 $r,n$，以 $|r|\sqrt{(n-2)/(1-r^2)}$ 求 $t_{n-2}$ 双侧尾概率。固定枚举 $n=3,\ldots,3000$；分别按有效位数和字面末位构造舍入区间，留存可与印刷值相容的整数。七个 360 人例外在两种取整口径下相同。

| 图 4H 格 | 刊载 $r$ | 刊载 $P$ | 容许字面舍入的 $n$ |
|---|---:|---:|---:|
| Magenta–Age | .16 | .04 | 149–185 |
| Blue–Age | .23 | .01 | 107–154 |
| Green–Age | .50 | .04 | 17–18 |
| Red–Age | −.42 | .02 | 28–33 |
| Yellow–Subtype | .53 | .02 | 18–20 |
| Yellow–Ki67 | .42 | .03 | 25–29 |
| Yellow–RFS_status | .11 | .001 | 760–1,095 |

以原图 $r=.11$ 固定，Yellow–RFS_status 按 360 例、81 例分别是 **0.036962、0.328281**；这不是从个体病例重估的相关系数。对照上，完整的 Lymph nodes 行 10／10 与 360 例相容、与单个 LAR 队列上限 81 全部有差距；Age 列中其余 6 格与 360 例相容。补表 Fisher 对照分别为年龄 $5.70\times10^{-8}$、绝经 $0.0002212$、肿瘤大小 $1.000$、分级 $0.0003736$、Ki-67 $0.0003781$。数字组合将检验对象（LAR 或整个转录组）与少数逐格不一致分开。图 4H 的 RFS_status 是图示结局字段；核查限于原刊相关与 P 的算术配对。[WGCNA 对 P 函数所需样本数的定义](https://search.r-project.org/CRAN/refmans/WGCNA/html/corPvalueStudent.html)

~~~sh
python -m pip install numpy scipy pymupdf
OPENBLAS_NUM_THREADS=1 python verify.py > reread.json
diff -u results.json reread.json
# 也可用 --source-dir 指向按 sources.json 文件名保存的公开输入
~~~

[原件与 SHA-256](sources.json) · [70 个公开汇总格](published-fig4h.tsv) · [复算结果](results.json) · [查重记录](prior-checks.json)。

[补核：LAR-S 模型排序、风险阈值和分母方向](model-addendum/model-addendum-zh.md)。

## 解释边界

有效样本量是给定普通双侧 Pearson 模型、展示精度和原标题下的反推，不是病例名单。其他亚型编码、分层、重复观测、插补和相异 P 值程序可以提出可核的替代解释，需逐格说明。显示的星级、模块成员或图版差异本身不证明人为修改，也不直接推翻未用这些模块重新拟合的预后或其他结论。本核查仅处理公开统计、图版和汇总样本量。
