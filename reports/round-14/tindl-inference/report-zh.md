# TINDL：14 种药物的相关性复算与潜在距离度量

1. **正文的跨药物相关性写为 Spearman $r=-0.17,\ P=0.0393$；以图 3 的 14 种药物为单位，常规双侧 $P$ 约为 0.561。** 容许刊载 $r$ 的两位小数舍入时，药物层级双侧 $P$ 范围为 0.5496–0.5730；在无并列秩的精确排列检验中，两个可舍入至 −0.17 的相关系数分别给出 0.5526、0.5629。图 3 图示另有 10 次随机初始化构成的误差线；正文数对与常规双侧算法的 139–156 个观察值相容。[原文结果与图 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10787192/)；[正式图 3 原图](https://ars.els-cdn.com/content/image/1-s2.0-S1672022923000323-gr3_lrg.jpg)。
2. **作者归档的 TINDL 架构保留相同预测时，原始 Ward 潜在距离可按正比例改变。** 将最后一层 ReLU 的权重和偏置乘以 16，再将线性输出权重除以 16，归档架构的合成对照中全部预测差为 0，Ward 链接距离变为 16 倍，组间合并造成的平方和增量变为 256 倍。反向缩放将链接距离改为 1/16，而预测保持相同。[正文距离定义](https://pmc.ncbi.nlm.nih.gov/articles/PMC10787192/)；[固定源码 model/model.py 第 10–22 行](https://github.com/ddhostallero/tindl/blob/1f66a502a616aaabeabd3cf6aa0cf325e7fbd995/model/model.py#L10-L22)。
3. **最终重训的监控折取自同一批全量训练细胞系，并参与早停判断。** 归档先用全部合格的 GDSC 行构成训练集，再取第五折作为 dummy validation，把其误差传给训练函数。用于停止迭代的条件比较这个子集的损失和训练损失之比。[归档 main_train.py 第 43–74 行](https://github.com/ddhostallero/tindl/blob/1f66a502a616aaabeabd3cf6aa0cf325e7fbd995/train/main_train.py#L43-L74)；[trainer.py 第 120–142 行](https://github.com/ddhostallero/tindl/blob/1f66a502a616aaabeabd3cf6aa0cf325e7fbd995/train/trainer.py#L120-L142)。

论文：Hostallero 等，*Preclinical-to-Clinical Anti-Cancer Drug Response Prediction and Biomarker Identification Using TINDL*，*Genomics, Proteomics & Bioinformatics* 21(3):535–550，DOI [10.1016/j.gpb.2023.01.006](https://doi.org/10.1016/j.gpb.2023.01.006)。论文以临床前细胞系训练，评估人类癌症样本的 14 种药物反应，并把临床与临床前嵌入距离用于解释预测性能。

## 相关性计算的单位

- 位置：刊页 540，Results → *TINDL outperforms alternative methods in prediction of CDR* 末段；同段以跨药物的距离和 AUROC 解释规律。图 3A 的三个比较以每种药物为一个标记，误差线来自每方法 10 个初始化。图中另行公布的 Wilcoxon 单侧 $P=6.10×10^{-5}$ 与 $4.27×10^{-4}$ 分别对应 14 对条件下的精确尾概率 $1/2^{14}$ 与 $7/2^{14}$，作为药物单位的同图对照。
- 使用[正式图 3](https://ars.els-cdn.com/content/image/1-s2.0-S1672022923000323-gr3_lrg.jpg)第一子图中 14 个标记的保守垂直像素区间，并用[表 S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC10787192.1/mmc16.xlsx)中的 TINDL AUROC 排名，逐一枚举区间允许的 1,440 种距离次序。相关系数在 −0.3231 至 +0.0462，最小双侧精确 $P=0.2597$。这一步用的是图上均值的排序约束，逐药区间和原图坐标保存在 [drug-stats.json](drug-stats.json)。
- 在通常的双侧近似下，$n=140,r=-0.174415$ 会给出刊载数对；如果使用单侧近似，相容的样本数范围为 102–114。这些是按印刷精度反推的数学兼容范围。

## 潜在空间尺度与归档训练

令最后一层隐藏向量为 $h=\mathrm{ReLU}(W_3u+b_3)$，预测为 $W_4h+b_4$。对任意正数 $a$，用 $aW_3,ab_3,W_4/a$ 代替原参数，则隐藏向量变为 $ah$，预测函数保持原值；推断时源码把 Dropout 设为评估状态。Ward 合并代价的平方和增量与 $a^2$ 成比，链接距离与 $a$ 成比。因此距离的绝对大小可与相同的预测结果同时改变。[Ward 原始方法](https://doi.org/10.1080/01621459.1963.10500845)。合成对照采用作者同一末层结构，[逐值验证结果](software-checks.json)提供比例与最大预测差。

训练归档的临床 TCGA 输入另由按药物预先保存的均值和标准差归一化；正文方法明确用当药测试之外的同组织无结局样本估计这些参数。本核查区分该临床归一化与最终重训使用训练子集做早停监控。模拟源码的门槛显示，在相同 60 epoch 上限下，合成监控轨迹可于第 32 epoch 或第 60 epoch 结束。

## 多药统计对照

表 S1 的病例×药物成员总数为 1,317，正文明确纳入治疗过程中曾使用多药的患者。用表 S2 原始逐药 $P$ 复算，TINDL 的 Fisher 合并 $P=2.76863×10^{-10}$，名义门槛 .05 命中 10/14；Holm 校正下为 3/14。Bonferroni 最小值检验给出与药物间任意依赖相容的全局 $P=0.00890$（以逐药 $P$ 有效为前提）。表 4 的 GAT 在 Fisher 尺度为 $2.75×10^{-11}$，名义命中数为 7/14；两个汇总指标排序不同，也各自区别于两模型性能差异的直接检验。[表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC10787192.1/mmc15.xlsx)；[表 S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC10787192.1/mmc16.xlsx)。

## 复算与证据边界

- 运行 **python3 verify_drug_stats.py** 核实图、表、正文哈希与精确秩枚举（NumPy、SciPy、openpyxl、Pillow）；运行 **python3 verify_model_scale.py** 核实固定作者归档并运行合成对照（NumPy）。结果分别为 [drug-stats.json](drug-stats.json) 和 [software-checks.json](software-checks.json)；[公开查重](prior-checks.json)记录所查范围。
- 图上读出的 14 个距离是药物级近似，精确排列概率按无并列秩计算；正文没有公开用于相关性的逐运行记录，不能据数字反推作者实际使用了 140 次运行或某一特定误差。多个名义药物信号下的病例重叠范围仍待确切验证队列，本文仅保留药物成员总数与原方法的多药说明。
- 潜在尺度反例针对已刊原始距离定义，若分析另做全模型共同的尺度校准，应据该实现重算。源码监控说明最终轮数可以受训练子集影响，并不表示临床测试响应进入训练，也不证明作者最终所有运行都提前停止。核查指向统计单位、尺度及公开流程，无法判定作者意图。
