# CBioProfiler 补件：肺腺癌外部图表时间单位与风险重估

## 核实结果

1. **图 7E 把可以逐格复现的 30 天月尺度标作天。** 对正式附件 S6 的 497 个 TCGA-LUAD 唯一病例键，使用 TCGA 官方分析衍生的 CDR 总生存端点，0、50、100、150、200、250 六个刻度乘 30 天，图中四个亚型风险表 **24/24** 格吻合。直接按天只吻合 4 个起点格；共同倍率的精确可行区间为 **(29.98, 30.02] 天／图示单位**。亚型 2 在图示“50 天”有 **47** 人仍在风险集中；实际上 50 天有 **365** 人，1,500 天为 **47** 人。训练图 7D 的天尺度则 **20/20** 格吻合。
2. **公开亚型“外部验证”ROC 在验证队列上拟合该队列的 OS，再对同一队列评分。** 代码直接执行 `coxph(Surv~Subtype,clinical)`，随后在同一份 `clinical` 上预测并画 ROC。用刊载 226 个训练标签和 497 个外部标签复算：训练队列的 4 个 AUC 逐点重现；外部队列本地重拟与刊值最大差 **0.00066**，把训练系数冻结后最大差 **0.00991**。
3. **通用流程的两种独立性问题可直接重放。** 用公开的单变量 Cox 筛选函数，在固定模拟队列里只改测试结局，若先全队列筛，前 60 个基因有 **14 个被替换**；若只在训练内筛，**60/60** 个保持。在公开列名为 C-index “bootstrap” 的函数里，15 个相同评估子样本上冻结风险分数与各自重新拟合得到的 C-index 均值约为 **0.102／0.898**。
4. **公开 AUC 函数对 600 天以下的天数据自动用了月。** 函数以最大生存时长是否超过 600 决定使用 365 或 12 个输入单位作一年。对最长随访 500 天的独立模拟数据，用公开自动路径算出的“一年” AUC 实际在 **第 12 天**，为 **0.750**；显式传入 **365 天** 为 **0.333**。

## 来源与复算

论文 [DOI](https://doi.org/10.1093/gpbjnl/qzae045)，[终版 PDF 第 11 页图 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC11464420.1/PMC11464420.1.pdf#page=11)；[正式附包](https://pmc-oa-opendata.s3.amazonaws.com/PMC11464420.1/qzae045_supplementary_data.zip)中的 `Table S5-done.xlsx`、`Table S6-done.xlsx`、`Figure S17.tif`。源端点：[GSE31210 官方矩阵](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE31nnn/GSE31210/matrix/GSE31210_series_matrix.txt.gz)、[TCGA CDR 原始论文](https://doi.org/10.1016/j.cell.2018.02.052)、[UCSC Xena 提供的 TCGA CDR 表](https://pancanatlas.xenahubs.net/download/Survival_SupplementalTable_S1_20171025_xena_sp)，及[较早的 Xena LUAD 临床表](https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap%2FLUAD_clinicalMatrix)作第二版本对照。只按官方 GEO GSM 或 TCGA 病例键匹配，风险输出均为汇总。

### 图 7：风险表

训练（原图单位天）按 GEO 标注的生存日至死亡／删失重放，226 人风险表 20 格全部复现，log-rank P 为 **0.00014031**，原图写 0.00014。外部图所用 497 人在原始 TCGA CDR 有完整 OS，最大生存时长 **7,248 天**；TCGA CDR 较新与 Xena 旧临床表的本地 P 为 0.005504 和 0.005484，原图 0.0054。风险表如下：

| 图 7E 亚型 | 图刊 0／50／100／150／200／250 | 按天直读 | 以 30 天换算 |
|---|---|---|---|
| 1 | 7／0／0／0／0／0 | 7／7／7／7／7／7 | 7／0／0／0／0／0 |
| 2 | 375／47／9／2／2／0 | 375／365／353／342／327／318 | 375／47／9／2／2／0 |
| 3 | 84／15／4／1／0／0 | 84／80／79／77／74／74 | 84／15／4／1／0／0 |
| 4 | 31／10／3／3／1／0 | 31／28／28／28／27／27 | 31／10／3／3／1／0 |

刊方图 7 是矢量 PDF。脚本从两个面板对应坐标读风险表文字，直接比对源时长，不依赖低分辨率目测。以风险数 (n) 确定排序位置，对 20 个正刻度格分别求使风险集人数成立的倍率区间，再取交集；两端最窄约束来自亚型 2 的 50 刻度格。外部图所用病例标签来自两个来源之间的分配步骤；公开[亚型分配函数](https://github.com/liuxiaoping2020/CBioProfiler/blob/6a7129734e1940cf151ba09194f0b0d6f91420fc/inst/app/server/cba.R#L589-L640)只用训练表达和标签计算质心、以表达分配外部亚型。这一点与后续用外部 OS 拟合风险分数是两个步骤。

### 图 S17：风险评分

[外部 ROC 源码第 93–105、144–157 行](https://github.com/liuxiaoping2020/CBioProfiler/blob/6a7129734e1940cf151ba09194f0b0d6f91420fc/inst/app/server/cbaSurvROC.R#L93-L157)在所选队列过滤记录、拟合本组 Cox 风险后立即计算本组 ROC。按文章注明的 [survivalROC 1.0.3](https://cran.r-project.org/src/contrib/Archive/survivalROC/survivalROC_1.0.3.tar.gz) 用同样的 NNE 参数 `span=0.25*n^(-0.20)` 比对（R 4.5.0）：

| 输入与评分 | 1 年 | 3 年 | 5 年 | 7 年 |
|---|---:|---:|---:|---:|
| 图 S17A：训练刊值 | 0.777 | 0.671 | 0.721 | 0.755 |
| GEO 训练／原始 OS／公开算法 | 0.777027 | 0.670548 | 0.720509 | 0.755047 |
| 图 S17B：外部刊值 | 0.574 | 0.577 | 0.581 | 0.611 |
| TCGA 外部／原始 OS 换算月／外部重拟 | 0.573673 | 0.577656 | 0.581543 | 0.611128 |
| TCGA 外部／相同 OS／冻结 GEO 系数 | 0.568096 | 0.574135 | 0.590912 | 0.620130 |

外部本地重拟的 1、7 年吻合刊载三位小数，3、5 年与三位印刷舍入边界相差约 0.00016、0.00004。两版本 TCGA 外部 OS 结果接近；替换为 PFI、DSS，或把 NNE 换作 KM 估计器，得到不同的轨迹。训练的 22 个来源标注“原研究预后分析排除”的病例保留时重现图；按原提交者标注排除后为 0.785／0.684／0.747／0.778。这是定义与筛选的对照，并非新排除标准。

两套 Cox 系数对四亚型的顺序均为 3＜4＜1＜2，但间距不同。NNE 的对称窗口会随分数间距变化；冻结与重拟评分在同组 KM 型 ROC 恰恰一致，是顺序不变而 NNE 可变的对照。外部重拟的结果并非在所有预测时点都比冻结结果高。

### 源码层面的两个数据流与一个单位对照

- [结局筛选全输入](https://github.com/liuxiaoping2020/CBioProfiler/blob/6a7129734e1940cf151ba09194f0b0d6f91420fc/inst/app/server/unicox.R#L39-L86)、[把筛选结果交给 CV/nCV](https://github.com/liuxiaoping2020/CBioProfiler/blob/6a7129734e1940cf151ba09194f0b0d6f91420fc/inst/app/server/nestr.R#L135-L166)。说明书的 METABRIC 示例也先描述同一发现队列的 60 个 OS 基因，然后作 85:15 与 10 折。独立的合成对照固定 160 行表达和前 136 个训练行，使用源码 `unicox` 排序，仅循环改变后 24 行的结局。在全样本筛选流程，两个前 60 列表相交 46；只看训练行则相交 60。首次筛选与正式 METABRIC 划分的可核对记录仍需作者提供。
- [列名为 bootstrap 的源码第 2222–2239 行](https://github.com/liuxiaoping2020/CBioProfiler/blob/6a7129734e1940cf151ba09194f0b0d6f91420fc/inst/app/funcs.R#L2222-L2239)实际以 `replace=FALSE` 抽出评估子样本，并在每次抽样后重新拟合 Cox。40 行合成对照选择了大体反向但有交叉的固定预后分数；同样 15 次 80% 子样本上，重拟函数得到较高 C-index，而对已冻结并保持原风险顺序的分数计分得到互补结果。用对立方向的冻结分数，全样本的 C-index 为 0.89744，原冻结方向为 0.10256。结果展示函数允许评估标签重定向已发布分数，实际图 S8 的效应大小未据此推算。
- [时间单位源码](https://github.com/liuxiaoping2020/CBioProfiler/blob/6a7129734e1940cf151ba09194f0b0d6f91420fc/inst/app/funcs.R#L4163-L4186)以 `max(time)>600` 作隐式单位判别。使用 8 名合成病例的天数据，原代码计算“1年”时用 12 天。以同一风险向量和结局只改评价日到 365 天的对照，AUC 可从 0.75 变为 1/3。该合成测试验证代码行为，区别于图 7E 上的错误文字标签。

## 运行与范围

```bash
# Python 需 numpy、scipy、pandas、openpyxl、pymupdf；R 需 survival 和 survivalROC 1.0.3
python verify_validation.py > rerun-validation.json
python verify_validation.py --source-dir /path/to/public-inputs > rerun-validation.json
```

[`validation-results.json`](validation-results.json)含病例总数、风险表、AUC、源链接和文件哈希；合成重放与官方原件匹配只输出汇总。

亚型标签在外部队列的出现及其关联可独立陈述；锁定后评分的外部区分度与用当地结局重新估分的区分度应分别陈述。公开 GitHub 入口与论文出图运行的完全同一性仍待原始日志；外部 S17 的两处小数差和相近但有别的 log-rank P 均保留。代码测试与报告矛盾不证明研究者动机。
