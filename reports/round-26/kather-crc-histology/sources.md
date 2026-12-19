# 第 26 轮来源与复跑清单

核查日期：2026-12-19 UTC。公开原文、发布元数据、归档文件及版本锁定代码均用只读方式核对。精确匹配是文件完整性和内容对照，不作受试者身份再识别。

| 来源 | 版本／定位 | 本轮用途 |
|---|---|---|
| [《电子学报》中文原刊](https://www.ejournal.org.cn/cn/article/doi/10.12263/DZXB.20251079) · [英文入口原中文正文](https://www.ejournal.org.cn/en/article/doi/10.12263/DZXB.20251079) · [出版镜像](https://dzxua.publish.founderss.cn/cn/article/doi/10.12263/DZXB.20251079) | 10.12263/DZXB.20251079，54 (4):1705–1718。§2.1.1、表 1，§2.2.2、表 2，§2.2.3、表 3，表 4 与参考 30。在中文站的「HTML 全文」或「图(6)表(5)」查找表格。 | 原刊各位置选定数值逐格录入 [published-cells.csv](published-cells.csv)；国内原刊物类型和主办方见[期刊介绍](https://ejournal.org.cn/cn/aboutus/21563)。 |
| [Kather et al., PLOS Medicine](https://journals.plos.org/plosmedicine/article?id=10.1371/journal.pmed.1002730) | 10.1371/journal.pmed.1002730；摘要、方法 Patient cohorts and data availability、结果 Tissue classification、图 2 与图 5、[S6 图](https://doi.org/10.1371/journal.pmed.1002730.s006)、[S8 表](https://doi.org/10.1371/journal.pmed.1002730.s014)。 | 训练源、25 人、7,180 切块、94.3%、切块随机子集，以及预后端点正控。 |
| [Kather 正式 ZIP 记录](https://zenodo.org/records/1214456) · [记录 JSON API](https://zenodo.org/api/records/1214456) | DOI 10.5281/zenodo.1214456，版本记录；同条目提供标准化、未标准化、外验三包。 | 记录的 50 人描述与 PLOS 25 人逐项对照；档案目录、原生 TIFF 候选。 |
| [2016 Kather 源刊](https://doi.org/10.1038/srep27988) · [八类 ZIP 发布](https://zenodo.org/records/53169) | Scientific Reports 6:27988, `Kather_texture_2016_image_tiles_5000.zip`。 | 对照 8×625、原档版本。 |
| [MedMNIST v2 论文](https://www.nature.com/articles/s41597-022-01721-8) · [官方客户端 INFO](https://github.com/MedMNIST/MedMNIST/blob/main/medmnist/info.py) · [官方数据页](https://medmnist.com/) · [固定 PathMNIST 文件](https://zenodo.org/records/10519652/files/pathmnist.npz?download=1) | Scientific Data 9:653，PathMNIST Methods、Table 2；28×28 版本。MD5 `a8b06965200029087d5bd730944a56c1`，实际完整 SHA-256 `81823f52dc622e69db2db4c72f8e8e617938dd6864d3c1f23d4e49724a28ea72`。 | 各分区、类别和精确像素对照；方法来源说法及派生测试的单位。 |
| [Spanhol et al., BreaKHis](https://pubmed.ncbi.nlm.nih.gov/26540668/) · [原作者下载说明](https://web.inf.ufpr.br/vri/databases/breast-cancer-histopathological-database-breakhis/) | 原刊 DOI 10.1109/TBME.2015.2496264：7,909 图像、82 人；原数据表的 2,480 良性与 5,429 恶性相加为 7,909。 | 组织亚型标签检验，患者／图像单位区分。 |
| [PCam 官方挑战](https://patchcamelyon.grand-challenge.org/) · [发布者说明](https://github.com/basveeling/pcam/blob/master/README.md) · [CAMELYON16 原刊](https://doi.org/10.1001/jama.2017.14585) · [NCI TNM](https://www.cancer.gov/types/breast/stages/tnm-staging-system) | PCam 327,680 切块，96×96，阳性为中心 32×32 有肿瘤像素，来源为乳腺前哨淋巴结。 | 分类标签和远处转移 M 分期的口径区分。 |
| [Bhattacharya 等 ImmunoDiff v1](https://arxiv.org/html/2505.23675v1) | §2–3，肺癌免疫治疗应答；国内论文参考文献 30。 | 区分被引方法的原任务与国内表 2 切块比较。 |
| [PLOS 链接的预后数据记录](https://zenodo.org/records/1471616) · [GitHub v0.2](https://github.com/jnkather/deep-stroma-histology/tree/v0.2) · [冻结 R](https://github.com/jnkather/deep-stroma-histology/blob/97b5448/SCORE_APPLY_v1.R) · [冻结工作簿](https://github.com/jnkather/deep-stroma-histology/blob/97b5448/TCGA_MEASUREMENTS.xlsx) | 代码标记 v0.2，固定短提交 97b5448。R `allCuts`、`allWeights`、`medianTrainingSet`、Efron Cox 配置。 | 预后阳性对照，完整例与切点透明性。 |

Zenodo 数据 ZIP 发布 MD5（由目录记录提供）：`6fd702d11df6292bc054397ae038a464`（标准化）、`035777cf327776a71a05c95da6d6325f`（非标准化）和 `2fd1651b4f94ebd818ebf90ad2b6ce06`（外验）。审计脚本对 4 个 TIFF ZIP 取目录与候选原件，不重新传输整包；[archives-results.json](archives-results.json) 给出每对候选的两个原件与两个解码哈希。PathMNIST 则完整传输并校验。

## 原创性和既有来源检查

- [Casey Handmer 的源追踪方法](https://science.caseyhandmer.com/alzheimers/) 用于区分预设筛查、候选确认与原材料复核。本轮的两次 CRC+大小候选经原字节和像素排误，不作重复图证。
- [verify-prior.py](verify-prior.py)／[prior-results.json](prior-results.json) 核对本次 Blacklight 500 行结果与 Metascience Observatory 四份公开清单（418、26、38、38 行），对两个主 DOI、MedMNIST/2016 DOI、模型名、档案名及主要原文标识的逐字检索命中均为 0。Crossref 返回 PLOS、MedMNIST、2016 三条 DOI 的公开元数据且 update-to 为空；国内 DOI 的 Crossref 请求返回 404，该条以期刊发表页、[国家科技期刊平台](https://coaa.istic.ac.cn/openjournal/periodicalArticle/0120260901848654) 和题名／勘误检索核对。
- 并行口径：以 DOI、题名、DT-DPath、CRC-VAL-HE-7K 与 PubPeer／correction／勘误／撤稿检索，定位 [2023 个案研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC10517936/) 的 25 张切片说法，以及 [V7-DiVA](https://doi.org/10.1186/s12967-026-08794-8) 的 50 名口径；二者本身都是既有来源。后者明确 区分切块级验证和全切片模型验证。比较的原创部分为国内原刊表文及排名运算、四原档候选排误、PathMNIST 精确像素与类数、基于固定 TCGA 工作簿的阈值边界复算。有限索引覆盖并不等于全部公开讨论。
