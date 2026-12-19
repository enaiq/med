# Warburg 前作补件：正常 T 细胞分母与相关区间

## 核实结果

1. **调节性 T 细胞（Treg）的正式表写 32 个激活样本；12/12 个相关检验与 31 个样本相容，其中 10 个只与 31 相容。** 公开数据确为两套 19 个计划时刻，其中第一套 120 分钟芯片缺失。按 0–40 分钟／60–360 分钟分层，可读到 Treg **6／31**、效应 T 细胞（Teff）**6／32**。Teff 的 12/12 项与 \(n=32\) 相容，10 项只与 32 相容。
2. **正常组的蛋白酶体与 ATP6V0B 在两类细胞中的刊载相关为正且大。** 表 S7 给 Treg \(r=0.911\)、Teff \(r=0.847\)，对表内 53 项正常组检验作 BH 调整后 \(q=5.62\times10^{-11}\)、\(2.54\times10^{-8}\)。同表逐项有 **9/53** 项在这一调整下低于 0.05。
3. **两处癌症相关系数落在自己的表列置信区间外。** LUAD 的 SLC26A6：\(r=-0.222\)，区间 \([-0.206,-0.136]\)；KIRC 的 SLC9A2：\(r=0.220\)，区间 \([0.036,0.203]\)。两差分别为 0.016、0.017，均大于末位舍入尺度。
4. **图 5 的纵轴为基因表达标准分；将 PRKAA1 转录本表达解释为 ATP 浓度所引的第 40 篇，报告的是另一种细胞中的 cAMP 和胰岛素释放。** [人类 RefSeq 基因记录](https://www.ncbi.nlm.nih.gov/gene/5562)把 PRKAA1 注释为 AMPK 催化亚基，描述的是激酶活性对 AMP／ATP 比值的感应。

## 出处与复验

目标为 [GPB 2019，DOI 10.1016/j.gpb.2018.12.006](https://doi.org/10.1016/j.gpb.2018.12.006) 的[正文表 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC6818181.1/PMC6818181.1.pdf#page=11)、[表 S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC6818181.1/mmc9.docx)、[表 S7](https://pmc-oa-opendata.s3.amazonaws.com/PMC6818181.1/mmc10.xlsx)及[图 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC6818181.1/PMC6818181.1.pdf#page=9)。癌症区间定位为 `K14:K16` 和 `H26:H28`；NPC 的 Treg 位于 `78–89` 行，Teff 位于 `90–101` 行。

[GSE11292 原始系列](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE11292)、[正式公共矩阵](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11292/matrix/GSE11292_series_matrix.txt.gz)和[GPL570 探针注释](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz)可复核 81 个数组：两类时间序列 37＋38 个、另 6 个其他设计。原始 [He 等 2012](https://doi.org/10.1038/msb.2012.56) 显式记载首套 Treg 时间序列的 120 分钟芯片丢失，原研究分析以 100／140 分钟插值。GEO 公开矩阵保留的是实际芯片；0、20、40 分钟是时间分层，20／40 分钟已在刺激之后。给定印刷的 \(r\) 小数点后三位区间 \([r-0.0005,r+0.0005]\)，以 \(t=|r|\sqrt{(n-2)/(1-r^2)}\) 的双侧 \(P\) 逐个枚举 \(n=5\) 至 100。这里只反推该 Pearson 公式的有效输入行数。

以公开 MAS5 数值、官方探针符号、各基因全系列平均表达最高的探针，给定表 S6 的 39 个 PSM 基因中可映射 37 个。对这些基因的 \(\log_2(1+x)\) 取等权均值作蛋白酶体分数，ATP6V0B 与该分数在两类细胞分别 \(r=0.9067,0.9135\)。扣除线性时间与重复试验指标后分别 \(r=0.8147,0.8766\)；只对两个试验的匹配时间差量相关，分别 \(r=0.8319,0.8838\)，有 15／16 个同刻度配对。这三种是本审核的聚合对照，用于验证正常组具体关联的方向与量级。

文章在讨论癌症的方向结构后概括正常细胞对比。上述两个已刊正相关及其他正常组相关，是可定位的具体对照。原文用于说明 PRKAA1 表达和细胞 ATP 的[参考文献 40](https://pubmed.ncbi.nlm.nih.gov/12635849/)题为 *Cyclic AMP production and insulin releasing activity of synthetic fragment peptides of glucose-dependent insulinotropic polypeptide*；它的细胞和测量对象均与图 5 不同。

```bash
# 同主案依赖，并需 numpy。
python verify_warburg_controls.py > rerun-warburg-controls.json
python verify_warburg_controls.py --source-dir /path/to/frozen-official-inputs > rerun-warburg-controls.json
```

[汇总 JSON](warburg-control-results.json)只记录时点计数、原表公开统计及聚合复算，包含源哈希。独立 Pearson 的反推和 BH 是检查而非对作者完整过程的断言；31／32 个数组分别来自每类两套重复时序，不能视为对应人数。原研究的插值不表明 2019 年具体如何处理缺失。对照的 PSM 聚合不是原作者已发布源码，个别相关不等于普通细胞与癌细胞整体机制相同；基因转录量也不能直接代替 ATP 浓度或 ATP 通量。
