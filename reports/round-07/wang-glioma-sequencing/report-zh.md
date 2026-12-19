# 人神经干细胞胶质瘤模型：测序平台与公开归档深度

## 查证结果

1. **WES 平台：论文方法列 NovaSeq 6000；指定 BioProject 的 26 次 WXS 运行中，20 次标为 HiSeq X Ten，6 次标为 NovaSeq 6000。** 例如 [WES_TNP-M2-4](https://www.ebi.ac.uk/ena/browser/api/xml/SRX7502702) 标为 HiSeq X Ten，[WES_TN-End-1](https://www.ebi.ac.uk/ena/browser/api/xml/SRX7785169) 标为 NovaSeq 6000。见 Wang 等 2021 年 [原刊 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC8169837.1/PMC8169837.1.pdf#page=15) 印刷第 698 页和 [PRJNA597654 原始 SRA 目录](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA597654)。
2. **Bulk RNA-seq 深度：论文方法列每样本平均 6500 万 reads（SD 700 万）；归档时间序列的 38 个样本平均 2280 万 spots，即 4561 万条两端 reads。** 同一编号下全部 54 个 RNA-seq 样本平均 2144 万 spots，即 4288 万条两端 reads。例：[Vector 终点 V-End-2](https://www.ncbi.nlm.nih.gov/sra/SRR10801890) 归档 580,574 spots，即 1,161,148 条两端 reads。见[原刊 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC8169837.1/PMC8169837.1.pdf#page=16) 印刷第 699 页及 [NCBI BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA597654)。

## 原刊、归档与对照

期刊由 [Springer Nature 与中国科学院分子细胞科学卓越创新中心合作出版](https://www.nature.com/cr/aims)。

- 论文：[Sequential fate-switches in stem-like cells drive the tumorigenic trajectory from human neural stem cells to malignant glioma](https://doi.org/10.1038/s41422-020-00451-z)，*Cell Research* 31:684–702。印刷第 698 页 “Bulk WES sequencing and analysis” 给出 150 bp 双端、NovaSeq 6000、161M reads（SD 21M）；第 699 页 “Bulk RNA sequencing and analysis” 给出 150 bp 双端、HiSeq 2500、65M reads（SD 7M）；印刷第 700 页 “Data and code availability” 将 WES 和 bulk RNA-seq 原始数据指向 PRJNA597654。
- 按公共 [NCBI SRA 运行目录](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA597654) 和欧洲核苷酸档案 [ENA 项目目录](https://www.ebi.ac.uk/ena/browser/view/PRJNA597654)，80 个 Run 的样本标签、策略、运行号、spots/碱基数量均可一一对应。两库记录同一 INSDC 提交，是对同一归档记录的交叉核对。每条运行的 `spots_with_mates` 等于 `spots`、每 spot 对应 300 个碱基，据此分别呈现双端片段数和两端 reads 总数。
- RNA 时间序列筛选使用样本别名 `(TNP|TN|V|WT)-(M0|M1|M2|End)(-数字可选)`；正文用 T0/T1/T2，[作者数据说明](https://api.datacite.org/dois/10.6084/m9.figshare.11610870) 将 M0/M1/M2 对应这三个时间点。其余 16 条 RNA 运行带分项实验别名，用全 54 条作敏感性核验。按任一统计口径，已归档 RNA 数量低于文中均值。
- **同档对照：** WXS 的 26 条平均 160.79M spots（样本 SD 20.37M），与论文 WES 所述 161M（SD 21M）接近；此为 WXS 的量级对照。RNA-seq 的 54 条运行均由资料标为 HiSeq 2500，符合论文的 RNA 仪器描述。

| 目录范围 | Run 数 | 平均 spots/百万 | SD spots/百万 | 平均两端 reads/百万 |
|---|---:|---:|---:|---:|
| 时间序列 RNA 样本 | 38 | 22.80 | 18.69 | 45.61 |
| 时间序列 RNA 样本，去除四个 M0 | 34 | 17.82 | 11.79 | 35.63 |
| 同编号所有 RNA-seq 样本 | 54 | 21.44 | 16.22 | 42.88 |
| 同编号所有 WXS 样本 | 26 | 160.79 | 20.37 | 321.57 |

### 终点样本构成的解释性对照

印刷第 685 页正文称 bulk RNA-seq 比较包括 6 个 TN、11 个 TNP HGG；出版商[主图 2f](https://www.nature.com/articles/s41422-020-00451-z/figures/2) 将 TNP 明分为 bulk 和 single-cell，bulk 行显示 #1–#7。出版商[补图 S2 第 1 页 e 面板](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41422-020-00451-z/MediaObjects/41422_2020_451_MOESM2_ESM.pdf#page=1) 的 TNP_End 组共 11 行，其中 7 行为 #1–#7，另 4 行注明 `-Sc` 或 `-SVZ-Sc`。归档名为 `TNP-End-1` 至 `TNP-End-7` 的 bulk 运行共 7 条；相应 TN 名有 6 条。正文的 11 与图中呈现的 11 个分析条目吻合，图面同时标出了所用材料类型。

运行 `python verify.py`（Python 标准库），将产生[复算汇总](results.json)。脚本下载两份官方目录并逐项核对；[来源核对表](prior-checks.json)记录检索日期。主图、补图、期刊原文哈希在结果中，可对原件复核。

## 解释与证据边界

平台记录可能反映测序批次的仪器差异或归档仪器栏的填写差异；测序中心的样本—仪器清单可区分。方法明确有两步宿主处理：先用人鼠联合参考比对，再将纯人源读段转为 FASTQ；若公开归档接收的是人源部分、其他处理后子集或部分测序批次，公开深度与上机深度可以同时成立。需要公开 65M 计算阶段和上传文件的对应表；现有证据只界定期刊描述和所指归档之间的差异，不判断材料真伪或作者意图。
