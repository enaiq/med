# 壶腹腺癌亚型预后：TNM 分层与两套聚类说明

## 发现

1. **按公开 TNM 五级分层，三蛋白组簇的 OS $P$ 从 0.011654 变为 0.150313，三免疫簇从 0.048142 变为 0.539450。** 两次比较都使用原图对应的 **198 人、55 起死亡**、原簇标签与原随访；变化来自先在各分期内部比较风险，再把各层的观察减期望及协方差汇总。[S1a](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM1_ESM.xlsx) · [图 6](https://www.nature.com/articles/s41421-024-00742-4/figures/6) · [图 7](https://www.nature.com/articles/s41421-024-00742-4/figures/7)
2. **两张聚类补图的图注均称 K-means、1,000 次重抽；原文 Methods 对两套聚类均写 PAM／Spearman，蛋白组另写 10,000 次。** 补图 S7 与 S10 图注均列 k=2 至 6。Methods 在两处都将三个簇的生存关联写在选定 k=3 的说明中。版本 1.48.0 对两者调用独立函数；向原始数据矩阵的 km 分支传入字符型 spearman，源码会改用欧氏距离。[蛋白组方法](https://www.nature.com/articles/s41421-024-00742-4#Sec46) · [免疫方法](https://www.nature.com/articles/s41421-024-00742-4#Sec51) · [S7 图注，PDF 第 15 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM6_ESM.pdf#page=15) · [S10 图注，PDF 第 22 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM6_ESM.pdf#page=22) · [Bioconductor 1.48.0 源码](https://bioconductor.org/packages/3.9/bioc/src/contrib/ConsensusClusterPlus_1.48.0.tar.gz)

## 同一公开轨迹的分层复算

| 风险集口径 | 全 198 蛋白簇 | 全 198 免疫簇 | 186 个 AMPAC 蛋白簇 | 186 个 AMPAC 免疫簇 |
|---|---:|---:|---:|---:|
| 不分层 | .011654 | .048142 | .008903 | .061809 |
| 病理类型内 | .023780 | .078335 | .016688 | .094823 |
| TNM 五级内 | .150313 | .539450 | .122567 | .669805 |
| TNM 两级内（TIS/I/II 与 III/IV） | .146034 | .542916 | .128534 | .693025 |
| 病理类型 × TNM 两级内 | .194849 | .594403 | .141366 | .682834 |

分组固定为 S1a 的 `Proteomic Cluster` 和 `Immune Cluster`，OS 使用 `OS STATUS` 和 `OS TIME`。186 人行仅纳入肠型、胰胆型、混合型。普通多组 log-rank 在每层累加 $U_{js}=d_{js}-d_j p_{js}$ 及并列事件协方差，最后按簇数减一给出自由度。全样本分期边际人数为 TIS/I/II/III/IV **30／15／30／69／54**；分期本身的普通 log-rank $P=0.0004072$。原图无分层 $P$ 是复算阳性对照；四病理及两级分期用同一数据和统计量作为敏感性对照。

```sh
python -m pip install numpy scipy openpyxl pymupdf
OPENBLAS_NUM_THREADS=1 python verify_stage.py > reread.json
diff -u stage-results.json reread.json
# 可用 --source-dir 指向按来源清单命名的冻结文件
```

[源文件、位置与哈希](stage-sources.json) · [按总体汇总的结果](stage-results.json)

## 解释边界

分层结果是对本刊开发队列的补充检验，不是原文拟合或独立队列复现；分期既可能与亚型、结局同时关联，也可能在其作用路径上。共识分组和临床分期各有测量误差，分层后还会损失检验能力。原稿不同处打印的算法或抽样次数可能对应不同批次；凭末端标签、图像和文字只能查明口径差异，无法判定哪次程序生成了最终分组，也无法量化选择 k 时使用结局的程度。
