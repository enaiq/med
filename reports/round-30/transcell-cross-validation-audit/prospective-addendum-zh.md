# TransCell 附录：前瞻细胞系基因效应评分的零输入基准

## 核实结果

1. **公开发布可构造 36 个双重留出的完整评估对象。** DepMap 20Q1 有 733 个细胞系同时登记表达和基因效应，38 个在 19Q3 表达表中为新增；再排除旧基因效应表已有的 1 个、2,000 个目标全部缺值的 1 个，得到 36 个。[DepMap 19Q3](https://figshare.com/articles/dataset/DepMap_19Q3_Public/9201770/3) · [DepMap 20Q1](https://figshare.com/articles/dataset/DepMap_20Q1_Public/11791698/3)
2. **仅用 19Q3 的 621 个旧细胞系算一个固定逐基因均值，对这 36 个对象得到 33/36 的 Spearman ρ>0.7，中位数 0.81316。** 各待测对象使用同一个参考向量；逐基因中位数与打乱基因对照见 [复算结果](prospective-results.json)。[图 6A](https://pmc-oa-opendata.s3.amazonaws.com/PMC11378636.1/qzad008f6.jpg) 的七根柱分别为 1、3、6、6、11、8、1，右侧从 0.70 起的四根柱合计 26/36，图示中位数落在 0.75–0.80 一档。

## 方法与控制

本附录为 Yeh 等 *Genomics, Proteomics & Bioinformatics* [DOI 10.1093/gpbjnl/qzad008](https://doi.org/10.1093/gpbjnl/qzad008) 的独立复核。原文以同一待测细胞的 2,000 项基因效应预测与实测的跨基因 Spearman 相关作为前瞻指标，报告 36 份数据中超过 70% 高于 0.7。冻结的作者 [筛选清单](https://github.com/Bin-Chen-Lab/transcell/blob/2237672b1b0c6096a1c7d60d652bc3f8f05079f7/code/gene%20effect%20score/scale_up_transcell/gscore_name.csv) 与 [对应汇总输出](https://github.com/Bin-Chen-Lab/transcell/blob/2237672b1b0c6096a1c7d60d652bc3f8f05079f7/output/gene%20effect%20score/avg_tansfer_gscore_ks5000_scaleup2000.csv) 各含 2,000 个基因，集合精确一致；根据公开表头去除末尾 Entrez 编号后，两季基因效应文件各有完整的 2,000 项对应。

19Q3 的表达表有 1,210 行、19,144 列，与论文所述表达矩阵维度一致；两季基因效应表均有 18,333 个测量项。表达与基因效应按稳定的 DepMap 行号连接。用 19Q3 两表交集中的 621 个细胞系估计每个目标的均值，然后对每个测试对象计算此固定向量与其真实结果的跨基因相关。20Q1 表达数据在这里仅用于判断评估资格，未输入表达值。程序记录样本筛选计数、目标覆盖数以及逐细胞相关系数的总体分位数；库内只有聚合结果。

| 评估域 | 原始分母 | 可计算 | 逐基因均值达到 ρ>0.7 |
| --- | ---: | ---: | ---: |
| 新旧两季比较，新增表达–基因效应配对 | 112 | 108 | 93 |
| 旧版缺少表达，而新版有完整配对记录 | 38 | 37 | 34 |
| 旧版两种数据均缺席，新版目标完整 | 36 | 36 | 33 |

同一 36 个对象，改以旧版逐基因中位数为参考向量，维持高相关；将均值按固定种子在基因间打乱，达到阈值的数为 0。此控制区分了按目标排序的共享信息与按细胞输入的预测信息。

## 复算

[四份官方数据和作者清单的 URL 与 SHA-256](prospective-sources.json) · [聚合结果](prospective-results.json)。Python 3.11+，依赖 pandas、NumPy、SciPy。四份官方原表合计约 1 GB，可在冻结源文件目录中运行：

```sh
OPENBLAS_NUM_THREADS=1 python verify_prospective.py --source-dir /path/to/frozen-sources | cmp - prospective-results.json
# 或从清单下载正式源文件后复算
OPENBLAS_NUM_THREADS=1 python verify_prospective.py --source-dir /path/to/downloads --fetch | cmp - prospective-results.json
```

## 证据边界

按公开规则得到同样的 36 例分母，不能证明该候选名单与作者未公布的名单逐一相同；同维度的旧版表达表也不能证明它就是实际训练的完整数据。图 6A 只给直方图，≥0.70 的分箱计数与逐条严格大于 0.70 有边界区别。这里检验的是该尺度的跨基因相关能否单独证明对个体表达的利用，不是对论文自身预测改作逐病例胜负比较；若取得同行的真实值和原预测，可在相同病例上并列报告固定逐基因基线及其残差的表现。
