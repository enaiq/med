# 伴案｜LGGC-Net 的“外部”多类测试下界

## 核查结果

[Sarker 等（Scientific Reports 2026；16:17790）][paper]的 Methods 与表 2 将 ISIC 2019 的 24,703 张合资格图全部分到训练、验证、内部测试，并把 HAM10000 全部 10,015 张列作七分类外部测试。文称该外部样本与训练、验证隔离。官方真值同 ID 核对及表内分母给出：外部样本**至少 3,270 张在训练、至少 6,112 张在训练或验证**。对应公开源病灶标识最少 **1,706、4,067**；两种图像界相当于外验的 **32.65%、61.03%**。

| ISIC 2019 类 | 开发全集 | 其中同 HAM 外验影像键 | 训练／验证／内部测试（原刊） | 外验与训练交集下界 | 外验与训练或验证交集下界 |
|---|---:|---:|---:|---:|---:|
| AK | 867 | 130 | 607／130／130 | 0 | 0 |
| BCC | 3,323 | 514 | 2,327／497／499 | 0 | 15 |
| BKL | 2,624 | 1,099 | 1,838／392／394 | 313 | 705 |
| DF | 239 | 115 | 167／36／36 | 43 | 79 |
| MEL | 4,522 | 1,113 | 3,167／677／678 | 0 | 435 |
| NV | 12,875 | 6,705 | 9,018／1,926／1,931 | 2,848 | 4,774 |
| VASC | 253 | 142 | 177／38／38 | 66 | 104 |
| 合计 | 24,703 | 9,818 | 17,301／3,696／3,706 | **3,270** | **6,112** |

[ISIC 2019 官方训练真值][truth]有 25,331 个不同图像 ID；与 [HAM10000 原始元数据][ham]有 10,015 个同 ID。HAM 原标签 327 个 AKIEC 中，官方 ISIC 2019 标 130 AK、197 SCC；其余六个类 9,688 张逐个保持同类标签。Sarker 七类开发池排除整个 SCC 类，故该分析的严格重合母池为 9,818 张。正式[官方竞赛测试][test]为 8,238 个不同图像 ID，与训练包及 HAM 源的 ID 交集分别为 0；[竞赛原论文][challenge]并记录训练与正式测试的病灶分离。Sarker 的 3,706 张内部测试与此 8,238 张官方测试是两个口径。

每类先按官方标签计 N 个开发池图像，其中 H 个也是 HAM 外验。给定该类训练 T、验证 V，包含排除得最小交集 max(0,T＋H−N) 与 max(0,T＋V＋H−N)。对留下所需的重合图像，在该类中按 HAM 原始病灶各自保有的匹配图从多到少取容量，直到覆盖最少图数，给出最少病灶数；本轮纳入的类别中，参与的 HAM 病灶键在类别间相互分离，可逐类相加。

## 审计作者公开代码的实际作用

作者的[公开 notebook 固定版本][code]第 4 个按文件顺序计的单元先设本地已有的 ISIC2019 `Train/Validation/Test` 目录，然后以 `flow_from_directory` 读取。代码中的两个 `seed=42` 属于生成器参数。第 11、15 单元都把 ISIC 内部 `Test` 设为活动路径、把 `ham-multiclass/ham10000_multi` 作为注释的替代路径，公开 notebook 无保存执行输出。以上文件说明代码会读入哪些类别目录以及可选的数据路径。`python verify-lggc.py` 负责独立重算；脚本只读取 notebook JSON。[证据输出](lggc-results.json)。

## 范围

下界对应论文表 2 的全域标准解释：每个官方 ISIC 2019 合格 ID 一次，互斥分区，HAM 外部使用整套官方 ID。这里用的是发表分区大小和公开 ID，未假定具体随机种子，无需推测哪些特定图进入了私有训练目录。版本或额外来源能改变前提时，需按真实成员清单核回。公开 notebook 中的注释不是原分析的执行日志；因缺逐图预测及目录清单，此处不估计 76.1% 指标的去重后值。此结论仅及七分类 ISIC 2019→HAM 设计，二分类 SKIN2025 分开。挑战组织者和其他论文早已披露 HAM 是 ISIC 2019 的源之一；本案的新量化限于具体论文及其全量分区下界。

[paper]: https://www.nature.com/articles/s41598-026-48724-8
[truth]: https://isic-archive.s3.amazonaws.com/challenges/2019/ISIC_2019_Training_GroundTruth.csv
[test]: https://isic-archive.s3.amazonaws.com/challenges/2019/ISIC_2019_Test_GroundTruth.csv
[ham]: https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/DBW86T
[challenge]: https://pmc.ncbi.nlm.nih.gov/articles/PMC9295694/
[code]: https://github.com/aminur-sarker6232/Skin-Lesion-Analysis-Using-CNNs/blob/94ff81a7d6251ad69d2de672a1dd7e37af0cd4fb/Skin%20lesion%20classification%20using%20ISIC2019%20dataset.ipynb
