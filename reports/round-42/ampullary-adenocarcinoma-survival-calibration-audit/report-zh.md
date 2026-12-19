# 壶腹腺癌蛋白基因组图谱：公开终点、四组生存曲线与阈值复算

## 发现

1. **补图 S5a 四组总生存印为 (P=0.017)，同四组、同 198 人的公开补表复算为 (P=0.168160)。** 曲线图例为肠型 96、胰胆型 82、混合型 8、十二指肠 12；用补表的 55 起死亡重跑得到 χ²(3) = 5.050175。在图上读取的 11 个组别–固定月平台与补表重建的总生存率最大相差 **0.50 个百分点**。相邻的四组 PFS 图 S5b 印 (P=0.012)，按发布的 PFS 列复算 (P=0.012467)。[论文](https://www.nature.com/articles/s41421-024-00742-4) · [补图 S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM6_ESM.pdf#page=10) · [S1a](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM1_ESM.xlsx)
2. **11 个 OS 死亡在同一公开记录时长下于 PFS 列记为 `living`。** 198 人里 OS 死亡 55 起、原 PFS 事件 59 起；把这 11 条同时点记录加入“进展或死亡”口径，事件数为 70，四组 log-rank (P) 从 **0.012467** 变为 **0.030476**。原状态表的交叉人数为：两列皆事件 44、仅 PFS 15、仅 OS 11、两列皆删失 128。[S1a，第 Q–T 列](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM1_ESM.xlsx)
3. **免疫分数 (P=0.04) 可由同批病例上的先选阈值、后做普通 log-rank 精确复现。** 198 个分数的 160 个许可切点中，历史秩法选择 164.03645，分出 **29／169**，与图 7e 一致。所选切点的名义 (P=0.039543)；对每次置换重做整套选点的 (P=0.3402)，仅在四病理类型内置换为 (0.3822)。固定中位数的普通 log-rank (P=0.584374)。[图 7e](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/PMC11704194.1.pdf#page=15) · [S5c](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM5_ESM.xlsx) · [survminer 0.2.4 历史源码](https://cran.r-project.org/src/contrib/Archive/survminer/survminer_0.2.4.tar.gz)
4. **同一免疫分数层的方法与附件写了两个输入来源。** 原刊 Methods 写转录组；S5c 文件表头写蛋白组。S5c 的 198 个分数全部连回 S1a 病例，其中 **131** 个病例在 S1a 的 `RNA_T` 列标为 `NA`，其余 67 个有肿瘤转录组键。WES 的 133 个公开键另包含 125 个壶腹癌和 8 个十二指肠癌；补表 S2 的索引行则将 133 称作 AMPAC。[原刊 Methods](https://www.nature.com/articles/s41421-024-00742-4#Sec51) · [S1a](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM1_ESM.xlsx) · [S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM2_ESM.xlsx) · [S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM5_ESM.xlsx)

## 证据与对照

**曲线与检验对象。** 各事件时刻用当时的风险集 (n_j) 和事件总数 (d_j)；各组分量 (p_j) 取在险人数占比，协方差增量为 `d_j·(n_j−d_j)/(n_j−1) × [diag(p_j)−p_j·p_jᵀ]`。删去最后一个冗余分量后计算多组 log-rank。S5a 光栅对照用三列固定时间点（60、90、126 月）上可读的四色平台；平均绝对差为 **0.41** 个百分点，换用同组 PFS 列作对照为 **6.67** 个百分点。图 4b 只显示肠型和胰胆型两组（96、82），原印 (P=0.035)，公开表两组复算 (P=0.033739)。其半值 (0.016870) 在事先指定方向的单侧口径下接近 S5a 的数字；原 Methods 声明双侧。仅保留 186 个 AMPAC 的三病理组 OS (P=0.079787)。[图 4b 与统计方法](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/PMC11704194.1.pdf#page=9)

**终点交叉。** PFS 时间在 S1a 全部早于或等于 OS 时间；两列均为事件的 44 行全部先记 PFS。以常见的“首次进展或死亡”定义作状态敏感性，把与 OS 死亡有相同公开记录时长且原为删失的 11 行切为事件，时点、分组与随访集合保持原值。肠型与胰胆型两组 (P) 从 0.001653 变到 0.003804；四组名义检验仍低于 0.05。[FDA 对 PFS 与 TTP 的区别，§III.B.4](https://www.fda.gov/media/71195/download?attachment=#page=13)

**免疫分数的双重使用。** 复算冻结了 `survminer` 0.2.4、`maxstat` 0.7-25 和 `exactRankTests` 0.8-35 的源码；`surv_cutpoint` 的历史调用用 `pmethod="none"`。最小比例 0.10、上界 0.90 按旧实现向下取整，低组范围 19 至 178。秩分数使用同一时点并列的整数秩；在已排序免疫分数的每个分割取标准化累积分数的绝对最大值 (M=2.105202)。普通 log-rank 扫描也选中 29／169。保持 OS 时间与事件轨迹同行，以固定种子 421013 置换免疫分数，9,999 次后用 ((b+1)/(B+1))：最大值的超越次数 3,401，按病理分层为 3,821；只检验事先固定在该切点的秩统计量为 351 次（(P=0.0352)，程序正对照）。[maxstat 源码](https://cran.r-project.org/src/contrib/Archive/maxstat/maxstat_0.7-25.tar.gz) · [exactRankTests 源码](https://cran.r-project.org/src/contrib/Archive/exactRankTests/exactRankTests_0.8-35.tar.gz)

**聚类与源标签。** S4a 三个蛋白组簇、S5b 三个免疫簇分别与 S1a **198／198** 一致。图 6b 的四个 P 均复现到展示精度（总体 0.011654；三个成对值 0.046111、0.007706、0.321544）。图 7c 总体 0.048142；成对 **M1–M2 0.155318、M1–M3 0.180169、M2–M3 0.013347**。图中括线对应 0.16、0.18、0.013；正文图注两次写 M2–M3，分别对应 0.18 和 0.013。免疫分数的 `StromalScore + ImmuneScore` 与 `ESTIMATEScore` 最大差 (1.1	imes10^{-11}) 以内，发布纯度复算吻合余弦变换。按全部 198 的 S5a、S5c 复算，巨噬细胞分数相关 (
ho=0.687685, P=4.57	imes10^{-29})（常规 (t) 近似），与图 7f 点位吻合；仅取有肿瘤 RNA 键的 67 人则为 (
ho=0.649054, P=2.84	imes10^{-9})。原文的 Yachida、Gingras 比较对应突变频率与肿瘤突变负荷；这里的生存复跑对应本刊 Fudan 队列。[图 1](https://www.nature.com/articles/s41421-024-00742-4/figures/1) · [图 6](https://www.nature.com/articles/s41421-024-00742-4/figures/6) · [图 7](https://www.nature.com/articles/s41421-024-00742-4/figures/7)

**两个附带对照。** S5e 胰胆型图上写 54.3%（(n=82)），补表为 44／82 = 53.66%；按整数枚举，82 人分母对应的 44 与 45 人分别为 53.66% 与 54.88%。肠型 29／96 = 30.21% 与图一致。两侧 Fisher 按 S1a 为 0.002153，Yates 校正 χ² 为 0.002547；后一值按显示精度为图上 0.0025。Del4q 方面，正文 (P=0.019)，明确标作 Wald 的 S2b 为 0.037，补图 S3a 标作 log-rank 为 0.035；三处应分别对应各自检验及分析组。[补图与图注](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM6_ESM.pdf#page=10) · [S2b](https://pmc-oa-opendata.s3.amazonaws.com/PMC11704194.1/41421_2024_742_MOESM2_ESM.xlsx)

## 复算与检索

```sh
python -m pip install numpy scipy openpyxl pymupdf
OPENBLAS_NUM_THREADS=1 python verify.py > reread.json
diff -u results.json reread.json
# 或把公开原件按 sources.json 的文件名保存在本地后
OPENBLAS_NUM_THREADS=1 python verify.py --source-dir /path/to/frozen-sources > reread.json
```

[来源与 SHA-256](sources.json) · [逐项汇总结果](results.json) · [查重范围](prior-checks.json)。发布内容由汇总及复算口径组成。DOI、标题、PMID、PMCID 和数据项目号已与本库截至所记 Git 树、Blacklight 500 行及 Metascience 两个公开导出（418、26 行）比对；Crossref、出版页和公开索引另查更新。PubPeer 直接页返回 403，采用公开索引作为可见范围。

[补核：TNM 分层和聚类说明](stage-addendum/stage-addendum-zh.md)。

## 解释边界

标准 log-rank 复算针对公开列、固定病例集合与普通未加权的双侧检验；图 S5a 的像素读数仅验证曲线平台近似吻合，无法辨别未公开的截尾规则、分层权重或内部分析版本。PFS 的死亡处理是明确口径的敏感性分析；若研究拟报告仅进展或复发的时间，可另定义并注明死亡删失规则。免疫阈值校准冻结公开的单一分数与 OS，零假设置换依赖相应可交换性；它既未覆盖候选分子的上游筛选，也不替代独立验证。缺少公开 RNA 键不等于没有额外测量或跨模态估计；同样，三处分属不同模型的 4q (P) 可以合理不同。图表、附件和方法的可验证差异不说明作者意图，也不评价治疗效果。
