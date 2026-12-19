# 肾透明细胞癌：TCGA 生存候选筛查与图 2f／3a 的公开复算

1. **同一 TCGA-KIRC 队列承担候选基因筛查与四条生存曲线。** 原刊表 S6 列 49 个候选转录因子。作者归档程序对表达矩阵中匹配到的候选逐项计算总生存，再由原刊图 3a 展示四项。533 例肿瘤、175 个死亡的公开复算在刊载精度下还原四项 log-rank P、HR 和区间。以表 S6 的 49 项为同一家族做 Bonferroni，OTP 和 VENTX 两项通过 .05；HOXC5 和 ISL1 分别为 .1274 和 .539（按刊值）。
2. **同一图 2f 的分组方向取决于表达汇总尺度。** 用可逐名匹配的 46 个候选、按作者程序取标准化计数的 `log2(count+1)` 后等权平均，公开复算得 P=.011115、低组对高组 HR=.67785，8/8 个印刷风险人数一致。先在线性计数量纲平均的对照得 P=.028513、低组对高组 HR=1.39473，两种尺度的方向相反。
3. **转录组质控的阈值文本与保留表达式写为相反方向。** 原刊方法在筛选标准中明列线粒体含量 `>10%`；历史程序四个保留条件均写 `percent.mt < 10`。
4. **表 S6 的 48 个 323.31 对应表 S5 的零值显示转换。** 肿瘤页 870 条 motif 中有 340 条调整后 P 保存为 0；以最小正双精度数替代零再取 −log10，连同 TF 字符串和两位小数 log2FC，精确接回 S6 的 49/49 行。

Long 等，2022 年 7 月 19 日发表于 *Cell Discovery*（[期刊合作主办方](https://www.nature.com/celldisc/partner)）。原文：[期刊](https://www.nature.com/articles/s41421-022-00415-0)、[PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC9296597/)。DOI：`10.1038/s41421-022-00415-0`。

## 一、候选筛查、单项还原与复验口径

原文 Results 的 *Tumor-specific regulatory elements in ccRCC* 段与 *Identification of tumor-specific transcription factor* 段、[图 2f](https://pmc-oa-opendata.s3.amazonaws.com/PMC9296597.1/41421_2022_415_Fig2_HTML.jpg)、[图 3a](https://pmc-oa-opendata.s3.amazonaws.com/PMC9296597.1/41421_2022_415_Fig3_HTML.jpg)、[表 S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC9296597.1/41421_2022_415_MOESM7_ESM.xlsx) 分别给出候选、总分和四条曲线。发布日前最后可定位的作者提交为 `27eabe261515840b4c0a0c9fc09f6546e9939a06`。[主程序](https://github.com/Dragonlongzhilin/RenalTumor/blob/27eabe261515840b4c0a0c9fc09f6546e9939a06/ATAC/AnalysisPipeline/5.2.motif.analysis.R#L225-L229) 第 228 行以 `tumor.specific.TFs$Name` 同时调用总分和单基因分支；[生存函数](https://github.com/Dragonlongzhilin/RenalTumor/blob/27eabe261515840b4c0a0c9fc09f6546e9939a06/Functions/analysis.diff.survival.TCGA.R#L74-L122) 第 75–78 行双向按键对齐，第 82–89 行汇总候选，第 97–120 行遍历每项，用严格“大于中位数”分高组。图中的 HR 以高组为参照，第 159–175 行因子顺序与 Cox 模型支持此方向。

由 [Broad Firehose 2016 KIRC 的公开 RSEM 原始计数](https://gdac.broadinstitute.org/runs/stddata__latest/data/KIRC/20160128/) 重建表达。按[作者计数程序](https://github.com/Dragonlongzhilin/RenalTumor/blob/27eabe261515840b4c0a0c9fc09f6546e9939a06/ATAC/Functions/TCGA-data.R#L17-L74) 每三列取一次 `raw_count`，移除 `?` 及指定重复 `SLC35E2`，用 72 个正常和 533 个原发肿瘤的整数计数作 DESeq2 默认中位比规模规范化。[主程序第 82–83 行](https://github.com/Dragonlongzhilin/RenalTumor/blob/27eabe261515840b4c0a0c9fc09f6546e9939a06/ATAC/AnalysisPipeline/5.2.motif.analysis.R#L80-L85) 转成 `log2(count+1)`。临床端点取 UCSC Xena 的公开 KIRC `OS` 和 `OS.time`，样本类型 `01`，每位供者一条；OS 时间以日计，计算 0、50、100、150 月风险集时用 30.4375 日/月。各项 P 用 log-rank，HR 用 Efron 并列处理的一元 Cox，区间为 Wald 95%。

| 图 3a | 刊载 P | Firehose + Xena P | 复算低/高 HR（95% CI） | 49 项 Bonferroni（刊载 P） |
|---|---:|---:|---:|---:|
| HOXC5 | .0026 | .0026257409 | .63162 (.46705–.85419) | .1274 |
| VENTX | .00017 | .0001703147 | .56310 (.41573–.76271) | .00833 |
| ISL1 | .011 | .0111925859 | .63776 (.44921–.90546) | .539 |
| OTP | <.0001 | .0000207025 | .52073 (.38352–.70703) | <.0049 |

刊值四舍五入的保守区间乘以 49 后，HOXC5 为 .12495 至 .12985，VENTX 为 .008085 至 .008575，ISL1 为 .5145 至 .5635；.05 判定在这些范围内稳定。限制为 46 个可匹配候选时，按 Bonferroni 依然是相同两项。Firehose 原样本正控：ISL1 的中位数为 0，438 人同值，因此分成高 95、低 438；OTP 分为高 254、低 279。另以 **Xena 提供的现成标准化表达**改换计数输入，OTP 和 ISL1 保留全部显示指纹，而 HOXC5、VENTX 的 P 分别变为 .001064、.001834，区分两种表达来源。

### 图 2f 的可识别输入

表 S6 的 `AC0125311`、`NKX63`、`NKX62` 在两套公开表达矩阵均缺逐字对应；复算遵守作者函数的交集运算，使用其余 46 项。刊载高/低人数依次是 266/267、99/101、18/21、0/0。Firehose 规范化再逐基因取对数的版本全部命中，复算 CI .50115–.91686 对应刊值 .50–.92；线性计数的负对照在 50/100 月得到不同风险集（109/91、20/19），方向亦相反。此正对照把“表达平均”具体落实到作者归档程序的对数量纲与稳定基因名交集。

## 二、线粒体含量的两处边界

原刊 Methods 的 *scRNA-seq data processing* 以 200–6000 基因和 UMI >1000 连同线粒体 `>10%` 描述移除低质细胞的标准。[历史脚本](https://github.com/Dragonlongzhilin/RenalTumor/blob/27eabe261515840b4c0a0c9fc09f6546e9939a06/RNA-seq/AnalysisPipeline/1.preProcessData.R#L98-L145) 第 101、115、129、143 行写相同的保留筛选：`nFeature_RNA > 200`、`nFeature_RNA < 6000`、`nCount_RNA > 1000`、`percent.mt < 10`。因此低质方向与保留方向应在文字标明；若原文的 `>10%` 表示排除，恰好 10% 时仍与脚本的严格保留式有边界差异。

## 三、重复数值的正负对照

[表 S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC9296597.1/41421_2022_415_MOESM6_ESM.xlsx) `Tumor` 页 A2:G871 的第 6、7 列分别是调整后 P 和基因。作者[主程序第 99–103 行](https://github.com/Dragonlongzhilin/RenalTumor/blob/27eabe261515840b4c0a0c9fc09f6546e9939a06/ATAC/AnalysisPipeline/5.2.motif.analysis.R#L95-L104) 对零作正数代换，给出 `4.940656e-324` 注释，并将 −log10 舍入两位。采用 `nextafter(0,1)`，−log10=323.306215…；S6 B4:B52 的 48 个 323.31 全部与其相符。将零改成 `1e-300` 的对照只恢复 1/49 行。这解释固定重复值的来源与有效精度。

## 复算与既有记录

环境：Python 3.11 或更新版本。

```bash
python -m pip install numpy scipy openpyxl
OPENBLAS_NUM_THREADS=1 python verify.py --firehose > replay.json
```

`--firehose` 下载约 152 MiB；轻量运行省略该开关，仅给 Xena 变换对照、作者源码锚点和补表指纹。已有原件时可指定 `--cache PATH --offline`。所有文件的精确 URL 和 SHA-256 在 [sources.json](sources.json)，[results.json](results.json) 为全量运行的汇总。查重截至 UTC 2026-12-19；DOI、PMID、PMCID 和标题在三份公开清单的查得条数均为 0；更正元数据、仓库扫描和 PubPeer 的访问状态见 [prior-checks.json](prior-checks.json)。

## 解释边界

图 3a 的原刊文字明确把预后候选筛查放在 TCGA。此处量化的是同一数据中的单基因结果与多重检验口径，区分探索性筛查、家族错误率和独立验证。若控制的是 46 项的 FDR 而非家族错误率，公开 Firehose/Xena 复算中四项均可通过 BH .05；发表原曲线也在刊载精度下可复现。图 2f 分析的是候选集合的汇总，与同队列四基因的选后推断是两件事。采用独立 Xena 临床整理版；作者本地临床文件和各步细胞保留清单并未公开核实。当前工作未重处理原始测序读段、复验湿实验或判断作者动机。查重结论限于可访问快照及索引。
