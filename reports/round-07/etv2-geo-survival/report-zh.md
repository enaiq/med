# ETV2 胶质瘤生存图：分组阈值与病例来源

## 查证结果

1. **原图标注的 22 A.U. 与曲线重现所用的 49.1653 A.U. 给出不同结果。** Zhao 等《Signal Transduction and Targeted Therapy》（2018）[图 2c](https://www.nature.com/articles/s41392-018-0007-8/figures/2) 标注高、低表达组以 22 A.U. 为界，图示双侧 log-rank （P=0.0159）。按[补充表 S3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41392-018-0007-8/MediaObjects/41392_2018_7_MOESM2_ESM.xlsx) 的原始表达值切分，22 分成 50/25 例、（P=0.087487）；样本均值 49.1653 分成 30/45 例、（P=0.015941），并重现图示中位数 67.5/123 周。复算的红、蓝曲线中心线各有 100% 的像素距原图同色像素 ≤4 像素。
2. **图注写 TCGA、77 例；图内与补充表对应 GEO 的 75 例。** 图注明列 30/47 例，图面印有 `n=75`，正文给出 30/45 例。补表 75 个 GEO 样本编号及其 ETV2 表达值，逐项匹配早期 MDA/UCSF [GEO 数据集 GDS1815（GSE4271）](https://www.ncbi.nlm.nih.gov/sites/GDSbrowser?acc=GDS1815) 的探针 `215510_at`。

## 原件与复核

期刊由[四川大学华西医院主办](https://www.nature.com/sigtrans/partner)。

- [正式论文 DOI 10.1038/s41392-018-0007-8](https://doi.org/10.1038/s41392-018-0007-8)。[出版商 PDF](https://www.nature.com/articles/s41392-018-0007-8.pdf) 第 2 页 Results 的预后段、第 4 页图 2c 及图注、第 10 页 Methods “Human brain tumor tissue samples and clinical data”。PDF 与 [PMC 开放档案](https://pmc-oa-opendata.s3.amazonaws.com/PMC5837107.1/PMC5837107.1.pdf) 的 SHA-256 相同。图注另声明采用样本平均 ETV2 表达；与均值分组复算相合。
- [出版商原始整图 JPG](https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41392-018-0007-8/MediaObjects/41392_2018_7_Fig2_HTML.jpg) 为 1500 × 1698，左上为原点。图 2c 曲线比较框 (x=704–1285，y=1159–1580)，剔除红蓝图例框。黑色坐标轴的 0/600 周像素中心为 (x=707.5/1281.5)，0/100% 轴为 (y=1574.5/1165.5)。代码记录阈值、坐标、双向距离、颜色条件及原件哈希。
- [原始补充表 XLSX](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41392-018-0007-8/MediaObjects/41392_2018_7_MOESM2_ESM.xlsx) 的 `Table S3`：A 列 GSM，C 列 `Value`，D 列 `Rank`，O 列随访周，P 列删失。按 `GSM` 行标纳入 75 个不同样本；P 列的 `YES`/ `yes` 为删失，`NO` 为事件。C 列两种单元格样式分别为 30 与 45 行，其分组与原始值均值切分一致。原件与 [PMC 开放档案](https://pmc-oa-opendata.s3.amazonaws.com/PMC5837107.1/41392_2018_7_MOESM2_ESM.xlsx) 的 SHA-256 相同。
- [GEO 原始 SOFT 下载](https://ftp.ncbi.nlm.nih.gov/geo/datasets/GDS1nnn/GDS1815/soft/GDS1815.soft.gz)：GDS1815 表头含 100 个样本，探针行识别为 ETV2，补表 75 个子集的最大表达值绝对差为 0。原文参考文献 19 对应 Phillips 等 2006 年 [原始研究](https://doi.org/10.1016/j.ccr.2006.02.019)。

| 分组依据 | 高/低组 | 双侧 log-rank (P) | 中位生存（高/低，周） | 原图同色像素在复算曲线 4 像素内（红/蓝） |
|---|---:|---:|---:|---:|
| C 列原值 > 49.1653 / ≤ 49.1653 | 30/45 | 0.01594146 | 67.5/123 | 98.68% / 97.78% |
| C 列原值 > 22 / < 22 | 50/25 | 0.08748698 | 78/150 | 29.01% / 31.79% |
| D 列 Rank > 22 / ≤ 22 | 30/45 | 0.01148844 | 63.5/123 | 84.96% / 89.83% |

以 C 列严格大于阈值为高组，区间 [47.7, 50.4) 产生同一分组。D 列阈值高组与 C 列均值高组共有 27 个样本；等于 22 的一行另做纳入高组和排除两种复算。代码按风险集构造两样本 log-rank 和 Kaplan–Meier 阶梯；高组在 65–70 周的平台恰为 50%，按 [GraphPad 的中位数规则](https://cdn.graphpad.com/faq/2/file/Prism-7-Statistics-Guide.pdf#page=512) 取 67.5 周。

运行 `python verify.py`（需 NumPy、Pillow、SciPy），生成与 [results.json](results.json) 同结构的汇总数值；脚本核对每项原件哈希，保存原件到本地缓存，输出仅含组级统计与图像比对。 [既有记录检索](prior-checks.json)。

## 解释与证据边界

正文、方法、图内和补表支持同一个 75 样本分析，分组和图像复算锁定的是补表 C 列均值所形成的分组。若图中 22 对应另行转换的尺度，可补充该尺度与 GEO 原值的对应关系。资料支持核对图内阈值、图注的病例来源与样本数，以及索取绘图工作簿；不据此判断作者意图或临床效果。检索范围见附表。
