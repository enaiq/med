# 胶质母细胞瘤空间图谱：270 条取样、37 名供者、两种取样设计

1. **Yang 等图 3C 的七个分组逐项对应 Ivy 数据库的两项研究并集。** 图上 CT/HBV/IT/LE/MVP/PNZ/PAN 为 **111/22/24/19/28/26/40**，合计 270 条激光显微切取的 RNA 记录，对应 **37 个肿瘤、37 名供者**。其中 122 条来自按形态学取材的 10 个肿瘤，148 条来自按标记表达选区的 34 个肿瘤，重叠 7 个。**PNZ 26 条和 HBV 22 条均来自第二项研究。** 论文 Methods 将其写为 270 个 cases；原始资源全集涉及 42 个肿瘤、41 名供者。
2. **GSE141383 的九份公开矩阵合计 29,415 个细胞列；Yang 等 p.2 记作 29,451 个细胞、63 个胶质瘤。** 源库概要的 63 个来自合并多项研究的 86,279 个细胞；源论文最终版按跨项目合并给出 66 个胶质瘤、98,015 个细胞。
3. **同一形态学取材研究中，SPP1 的 PAN–CT 比较对统计单位敏感。** 比较两组的 24 条和 30 条取样，未配对双侧 P＝0.01834；按 8 名供者配对计算，精确双侧 P＝0.640625，4/8 供者的方向为 PAN＞CT。换作 PAN–LE，6/6 名配对供者的方向为 PAN＞LE，精确双侧 P＝0.03125。

## 七个印刷分母与原始表逐一对勘

核查对象为 [Yang 等，《Cancer Communications》2026，10.34133/cancomm.0007](https://spj.science.org/doi/full/10.34133/cancomm.0007)。以 [NLM 归档 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12857759.1/PMC12857759.1.pdf) p.2 的方法与 p.9 的 Fig.3C–F 为准；[图 3 归档图版](https://pmc-oa-opendata.s3.amazonaws.com/PMC12857759.1/cancomm.0007.fig.003.jpg)可直接查看。PDF p.9 的原嵌入图像对象 xref 241，5633×3948 px，SHA-256 `feb8e63df0edd5586558e0fd7bfbdd9e1572aac31c492ca2cd767113184203bd`。C 面板窗口约为 `[2132,0,2925,1332]`，以左上为原点。

分别核对 [Puchalski 等《Science》原始研究 10.1126/science.aaf2666](https://doi.org/10.1126/science.aaf2666)、[GSE107559 的官方取样表](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107559/suppl/GSE107559_ivygap_columns-samples.xlsx) 与 [Allen 原始取样详情](https://glioblastoma.alleninstitute.org/api/v2/gbm/rna_seq_samples_details.csv)。用 GEO 的 `rna_well_id` 对 Allen `sample_id` 连接，270 个标识全部匹配，肿瘤标识逐条一致。只输出供者、肿瘤和取样的聚合数字。

| 解剖标注 | 形态学取材 | 按标记表达选区 | GEO 并集 | Yang 图 3C 印刷 |
|---|---:|---:|---:|---:|
| CT：细胞性肿瘤 | 30 | 81 | 111 | 111 |
| HBV：增生血管 | 0 | 22 | 22 | 22 |
| IT：浸润性肿瘤 | 24 | 0 | 24 | 24 |
| LE：浸润前缘 | 19 | 0 | 19 | 19 |
| MVP：微血管增生 | 25 | 3 | 28 | 28 |
| PNZ：坏死周边带 | 0 | 26 | 26 | 26 |
| PAN：坏死周围假栅栏样区域 | 24 | 16 | 40 | 40 |
| 合计 | 122 | 148 | 270 | 270 |

形态学取材组为 122 条、10 个供者；标记表达选区组为 148 条、34 个供者；两组共同覆盖 7 个供者。PNZ 的 26 条来自 19 个供者，HBV 的 22 条来自 18 个供者。按解剖缩写将两项研究折叠后，PAN、CT、MVP 内部同时含两种取样定义；PNZ/HBV 同 IT/LE 的比较同时跨取材设计。Allen 的现行下载表还列 9 条标记表达选区记录；图 3C 的七个数字逐一锁定的是 GEO 的 270 条版本。

### 两侧统计控制

从 [GEO 归一化 FPKM 表](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107559/suppl/GSE107559_ivygap_fpkm_table.csv.gz) 与[基因索引](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107559/suppl/GSE107559_ivygap_rows-genes.csv.gz)读 SPP1 和 SLC38A2；先限制到同一参考形态学取材设计。在同一供者、同一区域有多条记录时取其中位数；用共同供者形成对，再做双侧精确 Wilcoxon 符号秩检验。对照计算把 RNA 取样当作独立观测的双侧 Mann–Whitney U。

| SPP1 对比 | 取样层的样本数和 P | 供者配对 | 配对中位差（归一化 FPKM） | 供者层精确 P |
|---|---|---:|---:|---:|
| PAN–CT | 24 对 30；0.018336 | 8 | −45.84 | 0.640625 |
| PAN–LE | 24 对 19；0.00000222 | 6 | +5,621.45 | 0.03125 |

该对照重建分析层级，区分 **相对于 CT 的差异**与**相对于 LE 的差异**；同一假栅栏区用不同参照得到不同证据强度。

## 单细胞来源：三种版本和两层范围

Yang p.2 将 29,451 个单细胞转录组与 63 个胶质瘤一起归给 GSE141383，Fig.1D 标为所列 GSE 的细胞全景。对 [GSE141383 官方原表](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141383/suppl/GSE141383_RAW.tar) 的九份 gzip 矩阵，逐文件读取表头，扣除 GID 和基因符号两列，核对一条数据行宽度和单份矩阵列名唯一性，再按 GSM 汇总。结果恰等于 [Chen 原版补表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC8136167.1/13073_2021_906_MOESM1_ESM.xlsx) 的 `Summary` 中 `New Data` 行（C5＝9、D5＝29,415）：

| 版本或分析范围 | 瘤／登录记录 | 细胞数或矩阵列数 |
|---|---:|---:|
| GSE141383 当前下载的本研究新增矩阵 | 9 个 GSM | 29,415 列 |
| GSE141383 登记概要（合并既有发表数据） | 63 个胶质瘤 | 86,279 个细胞 |
| [Chen 等最终发表版](https://doi.org/10.1186/s13073-021-00906-x) GBM 专项分析 | 9 个新增＋41 个既有病例 | 79,968 个单细胞转录组 |
| Chen 等最终发表版摘要（不同胶质瘤合并） | 66 个胶质瘤 | 98,015 个细胞 |
| Yang Methods 归给 GSE141383 | 63 个胶质瘤 | 29,451 个细胞 |

两侧数字差 36 个细胞列；病例数字另存在来源范围变动。当前矩阵的 9 条 GSM 和源文的本地/既有来源拆开后，两层口径均可逐条复查。作为报告内对照，Yang 对 [GSE117891](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117891) 所陈述的 6,148 个细胞、13 名胶质瘤患者与 1 名脑转移患者与源登记吻合；源细胞表可复核 6,148 个细胞和 14 个患者编码。

## 独立空间图像校准：Qi 的 4,322 个空间点对

[Qi 等，同刊 10.34133/cancomm.0066](https://spj.science.org/doi/10.34133/cancomm.0066) 对 Ivy 采用有参考形态学的五个区域，Methods 列 LE、IT、CT、MVP、PAN。复算 SLC38A2 在 MVP 的中位 FPKM 为 55.76，为该五组最高；形态学组 PAN–CT 八名共同供者均为正差，精确双侧 P＝0.0078125。

同文 Fig.2D 的切片源自 [GSE286413](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286413)。该公开库的两张来源切片均列 4,992 个阵列位置；按 `in_tissue=1`，ST1（GSM8727282）为 **4,322** 点，ST2（GSM8727283）为 **3,626** 点。Fig.2F 明印 **4,322 点对**。对[归档图 2 全幅](https://pmc-oa-opendata.s3.amazonaws.com/PMC13778286.1/cancomm.0066.fig.002.webp) 以 `[52,845,382,1165]` 裁 Fig.2D 背景，对原 GEO 两张 H&E 分别做低通形态配准。ST1 最优归一相关 **0.840**，ST2 对照 **0.438**；ST1 对应源像素窗口约 `[119,500,1055,1439]`，大块斜裂隙与侧缘分支吻合。点数和切片纹理独立指向 **ST1 单张切片**。此处的配对单位是每个空间点上的两个标量指标。

## 复核入口

`python verify.py --cache ./source-cache --output ./results.local.json` 从出版方、GEO 和 Allen 下载上述公开底本，以 SHA-256 定位版本。[复算结果](results.json) 保存各源链接、校验和、图窗、七区分母、独立组织配准和所有重算细节；[冻结范围](registered-scope.md)记录冻结范围。首次需下载公开参考档案约 385 MiB；脚本只输出聚合值，不输出患者属性或细胞条码。

## 排重与边界

2026-12-19 UTC 用 DOI 和 accession 检索期刊更正、PubMed 关联记录、PubPeer、Crossref Retraction Watch、Blacklight 与 Metascience Observatory 的公开索引，证据列于[先例核查](prior-checks.json)。公开检索不能覆盖所有既有或未公开讨论，原资源已披露取样结构，本报告的新内容为把其结构逐项对回后续发表图上的分母、细胞数字和推断层级。

上述核查不能由取样单位混用直接推断研究者动机；公共矩阵和印刷数字之间的 36 列差可能反映未标出的历史文件、过滤口径或末两位数字换序。SPP1 的敏感性复算以公开归一化 FPKM 与共同供者中位数为定义，不声称复现作者的全套后处理或图中每条校正后的 P 值。PAN–LE 对照与其他样本内现象在本轮仍存在，不能据此推断病理机制失效。单张示例组织中的空间点不等价于独立患者；同一组织中空间相关的存在限制点数在跨患者解释中的意义，不否定该切片内描述。
