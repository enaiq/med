# FAMILY 乳腺癌 III 期试验：主要终点置信区间与缓解率区间

## 核实的问题

1. **同一个主要终点出现两种 95% 置信区间上限：0.99 和 0.86。** 两张图均显示全分析集两组各 105 人，HR 0.63、下限 0.47、P=0.003。[图 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/41392_2026_2720_Fig2_HTML.jpg) 将上限写作 **0.99**，与[摘要、结果及表 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/PMC13194736.1.pdf#page=7)一致；[图 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/41392_2026_2720_Fig4_HTML.jpg) 的总行则为 **0.86**。[两幅原图和转录](evidence.json)
2. **表 2 四个组内比例的 95% 区间与附录指定的 Clopper–Pearson 区间均有差异。** 氟维司群和卡培他滨的客观缓解率分子、分母分别为 12/105 和 8/105，临床获益率为 101/105 和 92/105。原刊列出区间依次为 5.2–17.6%、2.5–12.8%、92.5–99.9%、81.2–94.0%；按附录方法复算为 **6.0–19.1%、3.3–14.5%、90.5–99.0%、79.8–93.2%**。[表 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/PMC13194736.1.pdf#page=7)｜[方案第 11 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/41392_2026_2720_MOESM3_ESM.pdf#page=11)｜[逐组复算](verify.py)

3. **图 4 的 Ki67 阈值符号和表 1 相反。** 两组 79 人、74 人的类别在[表 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/PMC13194736.1.pdf#page=4)写作 **≥20%**，在[图 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/41392_2026_2720_Fig4_HTML.jpg)写作 **≤20%**；另一行 26 人、31 人在两处均为 <20%。[原版字段](evidence.json)

## 原始资料与复核

Wu 等，*Signal Transduction and Targeted Therapy* 2026，11:191，[DOI 10.1038/s41392-026-02720-6](https://doi.org/10.1038/s41392-026-02720-6)。[FAMILY / NCT04263298](https://clinicaltrials.gov/study/NCT04263298)在中国 22 家医院随机比较两种乳腺癌一线化疗后的维持方案。[期刊简介](https://www.nature.com/sigtrans/journal-information)列国内刊号 CN 51-1758/R 及与四川大学华西医院的关联。主文报告 2025 年 3 月 1 日为数据截止日，210 人全分析集中发生 80、90 个无进展生存期（PFS）事件。

### 主要 PFS 风险比的印刷范围

原刊[第 5 页图 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/PMC13194736.1.pdf#page=5)与[第 6 页图 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/PMC13194736.1.pdf#page=6)分别是主要 PFS 的生存图和亚组森林图；图 4 的比较是总行，而非其中某个亚组。原刊另有从化疗起始计算的总 PFS（tPFS），其[图 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/41392_2026_2720_Fig3_HTML.jpg)显示另一个区间，本文的对照单位是**从随机分组开始的主要 PFS**。原刊方法列分层 Cox 模型用于估计 HR 和区间，列 log-rank 用于组间比较。

按通常的对数 Wald 区间，HR 应取两端的几何均值。把两位小数的最宽舍入范围纳入后，0.47–0.99 要求几何均值至少为 **0.6768**；打印成 0.63 的值至多为 **0.635**。0.47–0.86 的几何均值范围约为 **0.6305–0.6410**，与打印为 0.63 的取值范围有交集。[R survival 的区间计算](https://github.com/therneau/survival/blob/master/R/summary.coxph.R)｜[舍入范围复算](verify.py)

还可检验一种允许区间不对称的替代方法：若 Cox 模型仅有一个二元治疗系数，且使用通常的 Breslow 或 Efron 并列处理，每项风险集的对数分母都是 `log(A+B exp(β))`，分层后仍相加。令负对数部分似然的曲率为 `J`，则每项有 `|d log J / dβ|≤1`，总曲率也满足此界。于是距最优系数 `d` 的似然损失，除以最优点曲率后，介于 `d−1+exp(−d)` 与 `exp(d)−1−d`。按最宽舍入范围，0.47 一端的损失上界为 **0.0540**，0.99 一端的损失下界为 **0.0837**。同一似然比区间两端采用同一损失阈值。[公式复算](verify.py)｜[R survival 方法说明](https://cran.r-project.org/web/packages/survival/survival.pdf)

### 缓解率和临床获益比例

[随文方案 PDF 第 11 及 32 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13194736.1/41392_2026_2720_MOESM3_ESM.pdf#page=32)均指定 ORR 和 CBR 使用 [Clopper–Pearson 方法](https://stat.ethz.ch/R-manual/R-patched/library/stats/html/binom.test.html)。本次以表 2 的组内人数作分母，分别反解二项分布上下尾的 2.5% 概率，并用独立的 SciPy 实现核对。

| 结局 | 组别 | 分子／分母 | 原刊 95% CI | Clopper–Pearson 95% CI | 普通 Wald 95% CI |
|---|---|---:|---:|---:|---:|
| 客观缓解 | 氟维司群 | 12/105 | 5.2–17.6% | 6.0–19.1% | 5.3–17.5% |
| 客观缓解 | 卡培他滨 | 8/105 | 2.5–12.8% | 3.3–14.5% | 2.5–12.7% |
| 临床获益 | 氟维司群 | 101/105 | 92.5–99.9% | 90.5–99.0% | 92.5–99.9% |
| 临床获益 | 卡培他滨 | 92/105 | 81.2–94.0% | 79.8–93.2% | 81.3–93.9% |

组间 ORR 和 CBR 的 0.347、0.023 可以由常规 Pearson 二分类比较重建，与组内置信区间是两回事；按 12/105 对 8/105、101/105 对 92/105，不加连续性校正的 Pearson χ² 得 0.347051 和 0.022791。[复算](verify.py)

## 仓内复现与既有记录

[evidence.json](evidence.json)保存数据转录、页码、原版下载地址、字节数、SHA-256 及查询记录。`python verify.py` 复算比例和舍入界限；`--scipy` 核对精确二项区间；`--sources` 验证图版、原刊 XML/PDF 与公开方案，并重提取表 2 和方案关键字（需 `pdftotext`）。两幅图注值均经人工对图。

截至 2026-12-18 UTC，已检查[原刊](https://www.nature.com/articles/s41392-026-02720-6)、[Crossref 更正关联](https://api.crossref.org/works?filter=updates:10.1038%2Fs41392-026-02720-6&rows=5)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/42168151/)、[Handmer](https://science.caseyhandmer.com/alzheimers/)、[Blacklight 清单](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings) 和 [Evidence Guide](https://evidence.guide/paper-checks?scheme=doi&value=10.1038%2Fs41392-026-02720-6)，以及按图表数字和试验编号发起的公开检索。[检索记录](evidence.json)

## 证据边界

图 4 的总行可能来自另一拟合；作者应明确两处模型设置和采用的区间构造，并给出主要终点的对应输出。Ki67 标签差异具体定位于图表，实际分组仍以分析代码为准。本文的似然比界只适用于单一二元系数的常规部分似然；后续可用模型代码验证实际设置。给出计算条件不代表已从汇总数据恢复个体事件。表 2 的组内区间差异不能单独确定实际软件过程，也不重新检验主要终点或判定动机。公开检索有覆盖边界，尤其 PubPeer 只取得网页外壳。
