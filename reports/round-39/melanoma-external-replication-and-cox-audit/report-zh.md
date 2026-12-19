# 泛黑色素瘤蛋白基因组：图 7 的外部验证与 Cox 结果复核

1. **图 7d 的两项外部验证共享 116 份标本。** 原刊图注并列 Harel 2019 的 116 份和 Beck 2021 的 185 份，后者的 185 份由前者全部 116 份与新增 69 份组成。按 Beck 质控后的 174 份计，即使剔除的 11 份都来自 Harel，仍至少共用 105 份；Beck 初始抗 PD-1 样本 79 份，其中 74 份来自 Harel。
2. **图 7m 的 Harel PRKDC 比较标一颗星；Harel 原始公开表复算为 P＝0.8293。** 隔离抗 PD-1 治疗组后，全部 74 例 P＝0.1026，限治疗前 72 例 P＝0.1055。Harel 全组另含 42 例 TIL 治疗。
3. **表 S2 的病理分期 HR 为 1.99，列出的 95% CI 为 1.83–1.92。** 表内 8 项多变量结果有 6 项的 95% CI 与 P 值给出相反的 0.05 阈值判断。PRKDC 多变量结果为 HR 2.37、CI 0.02–8.15、P＝0.0153；主图 2f 同名指标的位置约为 HR 1.89、CI 0.98–3.62。
4. **两处病例描述可由原图原表补齐。** 图 7a 的 27 例分为肢端 18、皮肤 6、黏膜 2、葡萄膜 1 例，正文列出前三型、合计 26 例。表 S1 肢端组标题为 81 例，pT 四行合计 94；同组 AJCC 四行合计 81。

## 外部队列与 PRKDC 复算

原刊是 Xiang 等《Proteogenomic insights into the biology and treatment of pan-melanoma》，[Cell Discovery 正式版及图 7](https://www.nature.com/articles/s41421-024-00688-7#Fig7)。期刊由[中国科学院和中国细胞生物学学会共同主办](https://www.nature.com/celldisc/journal-information)。

[Harel 论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7993352/)的 116 份主要来自两个明确疗法：TIL 42、抗 PD-1 74。[Beck 原刊，第 2075 页](https://aacrjournals.org/clincancerres/article-pdf/27/7/2074/3089309/2074.pdf#page=2)把 Harel 116 份与新增 69 份合成 185，并报告质控留 174。其[第 2077 页](https://aacrjournals.org/clincancerres/article-pdf/27/7/2074/3089309/2074.pdf#page=4)给出三种疗法的初始样本数：TIL 86、抗 PD-1 79、抗 CTLA-4 20。在 Fig. 7d 标注的 185 份口径下，62.7% 来自图中另一个比较；它们是嵌套外部证据。若只看质控前的抗 PD-1 层，74/79 来自 Harel（93.7%）；Beck 新增 69 份只含 5 份抗 PD-1（另 44 份 TIL、20 份抗 CTLA-4）。Xiang 团队另收的 27 人自有队列是另外一层证据。

从 [Harel 期刊附表 S1](https://ars.els-cdn.com/content/image/1-s2.0-S0092867419309006-mmc1.xlsx)的 S1A 读取疗法、RECIST 与采样时点，从 S1B 的基因名单行读取 PRKDC。病例键统一下划线与空格后，连接由 85/116 增至 116/116，均有 PRKDC 值。原刊另一套处理后矩阵 S1C（TIL 42 例）、S1D（抗 PD-1 的 CR/PR/PD 67 例），PRKDC 值与 S1B 分别 42/42、67/67 精确相同。以下是双侧 Wilcoxon 秩和检验的正态近似（连续性校正）。CR/PR 为 R，PD 为 NR；SD 分别列入 NR 或排除。各病例键与观测值保留在官方原件中。

| 比较 | SD 归入 NR：R/NR、P | 排除 SD：R/NR、P |
| --- | --- | --- |
| Harel 合并两种疗法 | 61/55，0.8293 | 61/48，0.6714 |
| 抗 PD-1，仅此疗法 | 40/34，0.1026 | 40/27，0.1578 |
| 抗 PD-1，仅治疗前标本 | 38/34，0.1055 | 38/27，0.1642 |
| TIL，仅此疗法 | 21/21，0.2576 | 21/21，0.2576 |

原表的抗 PD-1 比较中 R/NR 中位数为 0.193/0.304（含 SD）；TIL 比较为 −0.500/−0.550。这是外部公开表在明确疗法、时间点和分组规则下的复算，另外标出了不同治疗层的方向。图 7d 的 CD8 xCell 分数与图 7m 的 PRKDC 蛋白是两个不同结果；共享分母证据针对前者，秩和复算针对后者。

## Cox 表与病例核查

[表 S2](https://static-content.springer.com/esm/art%3A10.1038%2Fs41421-024-00688-7/MediaObjects/41421_2024_688_MOESM3_ESM.xlsx)工作表 `2.` 的 E9:F9 是病理分期两格，E46:F46 是 PRKDC 两格。多变量分析中相反判断的六行是病理分期、蛋白分类、SBS7a、PRKDC、MTHFD2、TYMS；病理分期区间整体高于 1 而 P＝0.1175，其余列出跨 1 区间而 P＜0.05。单变量 PRKDC 的 HR 2.34、CI 1.16–4.72、P＝0.0171 提供同表方向和舍入的对照。[结果](results.json)列出各行按 Wald 区间宽度和 HR 反算的 P 值与舍入界；这是诊断同一检验口径的复算。

[原刊 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11263678.1/PMC11263678.1.pdf)内嵌图 2f 的横轴按六个整数刻度校准，PRKDC 点在约 1.892；三组灰度阈值得到下端 0.979–0.990、上端 3.611–3.622。图列 BRAF V600E 与 KIT 突变，表中多变量行另列免疫和蛋白分类等指标，因而保留两套模型可能各自拟合的解释。图 7a 则按同图图例直接分类，15/12 响应和完整 RECIST 色块的对应为 27/27；这验证了逐列读图口径。[表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11263678.1/41421_2024_688_MOESM2_ESM.xlsx)工作表 `1. Clinical information` 的 D27:D30 是肢端 pT 四级，D41:D44 是相同分组 AJCC 四级。

复算：安装 Python 3、PyMuPDF、NumPy、SciPy、openpyxl 和 curl，执行 `python verify.py | cmp - results.json`；手持冻结原件时加 `--source-dir 原件目录`。[来源清单](sources.json)标记 Beck 原刊提供的汇总数为手工抄录，其余复算输入附 SHA-256。2025 年[作者更正](https://www.nature.com/articles/s41421-025-00846-5)处理图 4m、补充**图** S2h、图 5k 的图像，是本次核查之外的已公开事项。[检索记录](prior-checks.json)保存新发现与既有公开结果的范围。

## 适用边界

Beck 的样本沿用由 Beck 已披露；本报告针对 Xiang 图 7d 并列其与 Harel 后，独立证据如何计数。若图中实际另挑了 Beck 新增子集，需要提供子集和与图注 185 的差异。图 7m 的复算使用原源矩阵公开行和明确分组，作者另行加工的矩阵、样本筛选和检验设置需要原分析确认。Cox 表的 P 值和置信区间可因检验种类或模型而异；同列点估计越过区间、图表结果如何对应及各行纳入人数，仍需作者提供原始模型工件解释。此核查不判定意图。
