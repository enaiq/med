# 肺结节 CT 基准 LUNA16：消融表溯源、官方分折与任务标签

## 核查结果

1. **《生物医学工程学杂志》赵宇督等的消融基线与历史比较行逐项重合。** 该刊表 3 的“Res18 3D”与表 1 署名 Liao 的“Deep leaky”共有 **7 个 FROC 灵敏度点和 CPM 共 8 项完全相同**；这组印值也与更早 DeepLung 作者发布的 3D RES 行逐项相同。表 1 署名 Bray 的下一行八项与 DeepLung 的 3D DPN 行逐项相同，链接的参考文献 [27] 是癌症全球发病及死亡统计。表 1 署名 Krizhevsky 的八项与 Zuo 等的 MRC_6loss 原表逐项相同，链接的 [28] 是 ImageNet 分类论文。[国内原刊表 1、3](https://pmc.ncbi.nlm.nih.gov/articles/PMC9927347/) · [DeepLung 作者表](https://github.com/uci-cbcl/DeepLung/blob/caa79ca248e0684bd2b2df844c868eb772cf5012/README.md) · [Zuo 等表 5](https://doi.org/10.1109/ACCESS.2019.2903587)
2. **LUNA16 所称患者级十折中，第 2 折与第 6 折出现同一患者的两次独立扫描。** 888 个源 CT 序列精确匹配 TCIA，归为 887 人；两次扫描来自不同 Study 与 Series，分别为 292/181 层，包含 1/2 个参赛参考结节。赵等 §2.3 按 9 个官方组训练、1 组测试；第 2 折和第 6 折各有一次测试扫描的同患者复查进入训练。[挑战原刊 §3.2](https://arxiv.org/pdf/1612.08012v4) · [TCIA 原档](https://www.cancerimagingarchive.net/collection/lidc-idri/) · [分折复算](benchmark-results.json)
3. **CACNNID 十折所印 AUC 是同一个分类阈值的平衡准确率。** 公开实现取 `torch.max` 后将预测类别而非连续概率传给 ROC；十折印值均与对应敏感度、特异度的均值在 0.005 个百分点内一致。可依 LUNA16 V2 逐折复算原刊全部类别分母。[Hao 等表 1、2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10940051/) · [作者固定代码 train.py L264–277](https://github.com/MIAinCS/CACNNID/blob/49b504424a2b77f40a7a0ade72b615c4c0baa8f8/train.py#L264-L277)
4. **国际对照 BMC 把 LUNA16 的 549,714 个“非结节候选”和 1,351 个“结节候选”写成“良性/恶性”。** 两数精确复得 V1 两个类的全部记录数；其方法的两类各 250，和图 4/11 主模型实际真值 **256/244** 并列，图示准确率 **72.6%** 与表 5 相符，图示精度 **72.973%**、表印 **72.3%**。另一段将图 11 的 MD-GAN 四个整数归给主模型，并对调两个错误格的名称。[原刊图 4、11、表 5](https://link.springer.com/article/10.1186/s12911-024-02820-9) · [挑战标签字典](https://luna16.grand-challenge.org/Data/)

## 国内原刊：同一串数字的不同归属

七个预设假阳性操作点为 0.125、0.25、0.5、1、2、4、8 次/扫描。以下是同一出版物多处的角色及最早查得相符来源；表内按印刷精度逐列比较，不以 CPM 一项判断同源。

| 赵等表及行 | 七个灵敏度点及 CPM | 对应公开行或实际引文 |
| --- | --- | --- |
| 表 3 基线 Res18 3D；同时表 1 Liao Deep leaky [26] | .662 / .746 / .815 / .864 / .902 / .918 / .932；.834 | Zhu 等 DeepLung 3D RES。赵等 [26] 链接 [Liao 的恶性度 noisy-or 分类](https://doi.org/10.1109/TNNLS.2019.2892409)。 |
| 表 1 Bray Deep Lung [27] | .692 / .769 / .824 / .865 / .893 / .917 / .933；.842 | Zhu 等 DeepLung 3D DPN。赵等 [27] 为 [Bray 等 GLOBOCAN 统计](https://doi.org/10.3322/caac.21492)，赵文引言已有独立的 DeepLung 引文 [8]。 |
| 表 1 Krizhevsky Deep CNN [28] | .672 / .694 / .714 / .739 / .766 / .787 / .822；.742 | [Zuo 等 MRC_6loss 表 5](https://ieeexplore.ieee.org/ielx7/6287639/8600701/08662660.pdf#page=10)（去括号列）；Zuo 原著为赵文的另一个文献 [22]。 |
| 表 1 Lin R-CNN [9]、Hu SE [31] | .838、.824 两行各 8 项全等 | 前者匹配 DeepLung 作者表的 DIAG_ConvNet，后者匹配 [Xiao 等表 3](https://www.mdpi.com/2076-3417/9/16/3261) 的 UACNN；参考条目分别是 Feature Pyramid Networks 与 Squeeze-and-Excitation Networks。 |

[DeepLung 原论文 §4.3、图 6](https://arxiv.org/abs/1801.09555)给 3D Res18 Faster R-CNN 与 3D DPN26 Faster R-CNN 的 CPM 为 .834、.842；逐操作点来自作者同期报告表。赵等 §2.6 将表 3 放在自身模块与顺序的消融叙述中。表 1 与表 3 的完整模型八项印值也完全相同，那是同一模型的同刊复报阳性对照；表 1 的 Dou [25] 行在作者历史表保有同一来源标注，是引文身份对照。国内论文自身 CPM .844 比其表列历史 DeepLung .842 高 .002；若要把其消融差 .010 解释为同等设置下的受控技术效应，应先核实基线是否来自同次训练和完全相同的验证规则。[复算及全部对照行](table-results.json)

## 分折及分母

- [Setio 等](https://doi.org/10.1016/j.media.2017.06.015) §3.2 原文注明 patient level。审计按 [TCIA 公共 NBIA](https://wiki.cancerimagingarchive.net/display/Public/NBIA+Search+REST+API+Guide) 中同一 PatientID，先用 LUNA SeriesInstanceUID 逐个关联，再以 [固定 10 个目录](https://huggingface.co/datasets/MedOtter/LUNA16/tree/fb396557c4e23feaf9c432cea7fc8426214648fb) 的 .mhd/.raw 配对确定折号，并与 [LIDC 镜像固定索引](https://huggingface.co/datasets/MedOtter/LIDC-IDRI/tree/6ddf7cab582ee2f9da278f996f3bc9c1940f57b2) 逐 UID 比较。1,018 个 TCIA CT 的 8 名多次扫描者中，1 人两次均进入 LUNA16，其余 7 人的两次均在挑战外。挑战每折 88/89 次扫描；同人跨折只出现于 2、6。移除两次的固定评分敏感度分母为 1,183 而非 1,186；固定预测、固定分数阈值下，总灵敏度绝对变化上界为 3/1,186（**0.253 个百分点**）。FROC 横坐标分母也由 888 改为 886；重新选阈或重训是不同的反事实。
- 父子关系及同一人二次扫描的存在有既有记录：[TCIA 公告](https://www.cancerimagingarchive.net/collection/lidc-idri/)披露父档 8 人重复，[Hendrix 等（2023）](https://pmc.ncbi.nlm.nih.gov/articles/PMC10611755/)方法及表注披露 LUNA16 的 888/887 及一人两扫。本次新增的是实际 **subset2/subset6** 两折的训练—测试身份与组合分母，以及国内原刊的直接使用。Hendrix 的外验来自另外医院，作负对照。已知 MONAI [负样本 FROC 讨论](https://github.com/Project-MONAI/tutorials/discussions/1582) 着眼另一指标问题。
- Hao 等报告的 92.64% 敏感度、98.71% 特异度和 95.67% AUC 算术相符；其 `validate` 明示由预测类二值计算 AUC。二值分数的 ROC 曲线只保留一个非平凡阈值；梯形面积恰为 `(TPR + TNR)/2`，独立的跨阈值排序信息须用原连续分数重算。两折跨人对应其表 1 的 V2 测试候选原行数为 2/914 和 9/831（结节候选/非结节候选）。公开脚本另逐 epoch 记录测试结果，但保存最佳模型条件由此前在训练集 loader 上计算的 AUC 设定，此处只报告代码可见数据角色。

## 国际对照：标签与图注

- Zenodo [挑战原记录](https://zenodo.org/records/3723295) 的 V1 候选 CSV 和参考标注 CSV 与固定镜像的 MD5 一致；V2 以发布方解压档镜像和 Hao 表 1 全部十折计数作复核。V1 的 549,714 / 1,351 属于探测候选标签，V2 对照为 753,418 / 1,557，1,186 为共识参考结节；均须分开。Saihood 的实验段称全部 LIDC 的已标注结节用于训练，此后用 LUNA16 作 unseen；实际 888/888 CT 源序列在 LIDC 父档，763 个源系列有 XML 恶性度评级。训练与测试的实际结节行尚不能由这两层成员关系推算。以官方 XLS 原始码 2/3（活检/手术）及恶性 2/3 给整名供者最宽归类，V1 1,351 个候选正行中至多 183 行可连到公开活检/术后恶性资料的供者。任何用这 1,351 正行无放回抽取 250 的集合，至少有 67 行连不到这种公开供者级组织学资料。归类还允许把同一供者所有候选点计入，因而是宽上界，非逐病灶确诊。
- [图 4](https://media.springernature.com/full/springer-static/image/art%3A10.1186%2Fs12911-024-02820-9/MediaObjects/12911_2024_2820_Fig4_HTML.png)和[图 11](https://media.springernature.com/full/springer-static/image/art%3A10.1186%2Fs12911-024-02820-9/MediaObjects/12911_2024_2820_Fig11_HTML.png)均按真实标签为行、预测为列；主模型 LUNA16 相同四数为 `[[189,67],[70,174]]`。图 11 上一行 MD-GAN 为 `[[142,98],[101,159]]`，讨论段以 TP/TN/FP/FN 142/159/98/101 解释主模型，同时翻转了 MD-GAN 两误差格的角色。图 4 的 LUNGx 对照 `[[25,9],[12,27]]` 复得准确率 52/73=71.23%，实际真值阳/阴 34/39，方法写 36/37。该国际文章为同基准标签语义的对照，国内原刊审计结论独立。

## 复跑和先例

```sh
python -m pip install xlrd
python verify-benchmark.py --source-dir input --fetch-missing > benchmark-local.json
# 需安装 Poppler pdftotext
python verify-tables.py --source-dir input --fetch-missing --benchmark benchmark-local.json > tables-local.json
python verify-prior.py > prior-local.json
```

[先例与版本关系记录](prior-results.json)：以论文 DOI、标题、算法名、官方折2/6和精确数串，检索 Blacklight、Metascience Observatory、PubPeer、公开勘误/争议，并把 Hendrix 原始披露及挑战派生关系列为既知。复核程序读取公开档对象，仓库仅留数表抄录、公开对象定位和聚合结果，具体供者键仅作即时复算。

## 解释边界

数值身份、来源错引、公开分折和代码行为是分开的事实。先前表中已经发表的基线可充当合法历史对照；现有材料不能判断来源错标是表格编排、软件复用或其他原因，也不能估计赵论文模型重训后的差异。检查的官方子集目录在固定公共镜像中读取，TCIA 身份是公开源编号；这不等同于核实每篇下游研究私下可能采用的过滤。BMC 若另有独立病理或抽样名单、分数平均，需用相应原始记录另验；公开病理表不枚举全部实际病理。有限公示索引无法覆盖未发布材料。以上事实不推断主观动机。
