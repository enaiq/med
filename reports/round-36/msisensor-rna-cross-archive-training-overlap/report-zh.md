# MSIsensor-RNA：126 个 RNA 等份同时出现在论文所列训练集与外部测试集

**126 个原发肿瘤 RNA 等份在补表 S8 同时有一条 TCGA 训练记录和一条 ICGC 测试记录。** 公开注册表将两侧连到相同供者、相同组织样本和完整相同的 28 字符 TCGA 等份条码。重合占 ICGC 测试的 **126/141（89.4%）**、正文所称 247 个独立 bulk RNA-seq 测试标本的 **126/247（51.0%）**。141 个 ICGC 测试记录全部属于 TCGA 项目。

| 癌种 | S8 的 ICGC 测试条目 | 同一训练供者 | 同一训练组织样本 | 同一训练 RNA 等份 |
|---|---:|---:|---:|---:|
| 结直肠癌 | 60 | 52 | 52 | 52 |
| 胃腺癌 | 30 | 26 | 26 | 26 |
| 子宫内膜癌 | 51 | 48 | 48 | 48 |
| 合计 | 141 | **126** | **126** | **126** |

**胃癌表 S9 的 ICGC AUC=1.000 对应 30 个测试标本中的 26 个训练等份，4 个 MSI-H 全在这 26 个重合等份内。** 移去重合后，另外 4 个胃癌标本全为 MSS，单独计算该验证层 AUC 所需的阳性数为零。126 个匹配中，125 对两侧标签相同；另 1 对在 TCGA 训练处记 MSI-H、ICGC 测试处记 MSS。两个模型的公布分数同时逐格相同的有 8 对。

## 如何复查

1. [GPB 正式论文](https://academic.oup.com/gpb/article/22/3/qzae004/7515254)，DOI `10.1093/gpbjnl/qzae004`，方法列 1,428 个 TCGA 训练标本，结果将 141 个 ICGC 与 106 个 CPTAC 合计称为 247 个独立 bulk RNA-seq 标本。定位 [PMC 原始补件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12016039.1/qzae004_supplementary_data.zip)，S1A 与 S8 第 4–1678 行；S8 A 是标本标识、D 是数据库、E 是参照标签、G/I 是两个模型分数、M 标出训练状态。S8 显示 1,428 个 TCGA `Yes`（1,406 个供者、1,420 个组织样本条码）和 247 个 `No`；ICGC 行用 UUID、TCGA 行用条码。
2. [ICGC 官方开放存储说明](https://docs.icgc-argo.org/docs/data-access/icgc-25k-data)指向 [PCAWG 样本目录 v1.4](https://object.genomeinformatics.org/icgc25k-open/PCAWG/data_releases/latest/pcawg_sample_sheet.v1.4.2016-09-14.tsv)。用 S8 的 ICGC A 列对该目录 `aliquot_id` 做精确匹配，141/141 各匹配唯一一条记录；记录的文库策略为 RNA-Seq，标本类型为原发实体肿瘤。项目构成为 COAD-US 45、READ-US 15、STAD-US 30、UCEC-US 51。
3. 用 [NCI GDC 公开元数据接口](https://docs.gdc.cancer.gov/API/Users_Guide/Search_and_Retrieval/)的四个 TCGA 项目记录进行第二次独立查找。PCAWG `submitter_donor_id` 与 GDC `case_id` 在 141/141 行精确对应，同时同一 PCAWG 等份 UUID 在 GDC 的组织—等份层级匹配 141/141；GDC 路径的病例与 PCAWG 病例键逐行一致。按 [NCI 条码层级说明](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/)比较病例前三段、组织前四段和完整等份条码。126 个三层同时命中 S8 训练侧；其余 15 个在三层均为零命中，构成反向对照。

## 对发表验证的影响

| S8 的分析范围 | 标本（MSI-H） | 癌种专用模型 AUC | 通用模型 AUC |
|---|---:|---:|---:|
| 全部 ICGC | 141（23） | 0.996131 | 0.976050 |
| ICGC 中移去 126 个已匹配训练等份 | 15（3） | 0.972222 | 1.000000 |
| CPTAC | 106（24） | 0.997967 | 1.000000 |

按 S9 原来分层（ICGC 三癌型、CPTAC 结直肠癌）重算两个模型，**8/8 AUC 在 10⁻¹² 内一致**。表中前两行的 AUC 是依 S8 原标签和分数跨癌种合并的描述性重算。建议按供者、组织和等份同时去重，逐癌种报告留出的阳性分母，并冻结特征选择、模型和阈值。

## 原件与复算

[来源清单与指纹](sources.json) · [复算代码](verify.py) · [聚合结果](results.json) · [公开先例检索](prior-checks.json)。Python 3.9+、`openpyxl`；以 `python verify.py | cmp - results.json` 重核。也可将四件原始公开输入按清单文件名置于本地同一目录，使用 `--source-dir`。GDC 按链接层级排序后的内容核哈希，排序变化和返回包装元数据变化与结果无关。脚本输出仅含聚合结果。

[指标口径增补](metric-addendum-zh.md)另核正文与 S7/S9 的 AUC 输入定义、模式标签和灵敏度／特异度顺序。

[单细胞增补](singlecell-addendum-zh.md)另按组织、供者和细胞复核 S11/S12 的分母与判定阈值。

## 核查边界

同一生物等份与同一算法数值是两回事；不同来源可对同一等份进行不同测量、预处理或标签判定。复算沿用各侧发表标签，既不选择那一对不同标签中的正确方，也不据此推断处理原因。CPTAC 在原表使用另一套样本编号，本核查未进行跨库身份连结，因此 126/247 是已证实重合的下限。剩余 15 个 ICGC 样本仍来自 TCGA、仅 3 个 MSI-H；这组描述性 AUC 不能单独量化可泛化性能或推算重合造成的偏差大小。核对对象是发表的训练和测试记录及结果，而非作者未公开的执行日志、原因或意图。
