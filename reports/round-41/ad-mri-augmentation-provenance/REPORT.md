# 四分类阿尔茨海默病 MRI：原图与训练增强图的逐字节谱系

## 核查结果

1. **公开训练档逐一包含全部 6,400 张测试原图的确定性派生图。** Uraninjo V2 的 6,400 张 `data/val` 灰度 JPEG 每张经同一个线性缩放、中心裁切和重新编码流程，完整字节精确重现 `data/train` 中一张同标签 JPEG，一共 6,400 个唯一训练文件，占 33,984 张训练图的 **18.83%**。四类匹配数为 896、64、3,200、2,240；裁切窗口右移一像素的对照匹配 0 张。V1 的 `OriginalDataset` / `AugmentedAlzheimerDataset` 与上述两目录逐一对应，两个版本的 40,384 个 JPEG 文件内容全部相同。[Kaggle V1](https://www.kaggle.com/datasets/uraninjo/augmented-alzheimer-mri-dataset) · [Kaggle V2](https://www.kaggle.com/datasets/uraninjo/augmented-alzheimer-mri-dataset-v2) · [归档复验](archive-results.json)
2. **GPTNeXt 的论文独立性声明与完全相同的归档清单给出相反结果。** §2.1.1 将两目录描述为来自各自来源，并声明作者排查过测试图及其增强图；表 1 的八个分组图数及仓库链接与 V2 精确对应。表 6 在 6,400 张图上给出 kNN **100.00%**。同一批单次预测口径下，表 7 的两组 McNemar χ² 印为 **10.24、7.11**，单边全胜所能产生的未校正数值为 **10、7**；对应精确双侧 P 为 **.001953、.015625**，刊载值为 **.0014、.0077**。[期刊原文 §2.1.1、表 1/6/7](https://www.mdpi.com/2075-4418/16/4/581)
3. **中国作者团队的 CVTC 公布脚本在五折前加载一次检查点，只对各折验证子集推理。** 脚本以增强档为输入，训练数据加载器的实际读取次数为 **0**；按其默认的顺序拆分，1–5 折分别覆盖 **1、2、2、2、1** 个类别，**107 组、452 条**全字节同图记录跨折。公开的 Kaggle 分类、加噪例程均指向原始图目录；期刊加噪实验 **13/13** 个准确率可由 6,400 张单次计数产生。[原刊，正文与数据可得性](https://www.nature.com/articles/s41746-025-02212-x) · [公布脚本固定提交](https://github.com/AMTLS-LY/CVTC/tree/2e21344b2f0f7937bff89aaa0625d8d8fe93930a) · [代码与统计复算](metric-results.json)
4. **境内《数据采集与处理》FEPN 的来源表和结果表使用了有待明确的评估口径。** 预处理表将中度组由 **64** 张扩至 **1,024** 张；总计 **4,656** 张、最小类别权重 **19.24%**。结果表给出的 FEPN 查准率 **.928**、召回率 **.895**、F1 **.905**、准确率 **.979**；同一混淆矩阵汇总的调和 F1 计算区间是 **.91070–.91170**。采用“四类宏平均召回＋合并准确率”定义时，结果表数值要求最小类别权重至多 **5.14%**。[石磊等，期刊 PDF §3.1–3.2、表 1/2](https://sjcj.nuaa.edu.cn/sjcjycl/article/pdf/202204002?special_id=20230109101718001)

## 1. 归档证据与对照

| 公开类别目录 | 测试原图 | 增强训练图 | 精确再编码匹配 |
| --- | ---: | ---: | ---: |
| MildDemented | 896 | 8,960 | 896 |
| ModerateDemented | 64 | 6,464 | 64 |
| NonDemented | 3,200 | 9,600 | 3,200 |
| VeryMildDemented | 2,240 | 8,960 | 2,240 |
| 合计 | 6,400 | 33,984 | 6,400 |

从 [V1 下载端点](https://api.kaggle.com/v1/datasets/download/uraninjo/augmented-alzheimer-mri-dataset) 和 [V2 下载端点](https://api.kaggle.com/v1/datasets/download/uraninjo/augmented-alzheimer-mri-dataset-v2) 直接取公开 ZIP；输入摘要在 [归档 JSON](archive-results.json)。按发表目录和文件相对路径配对，对成员散列、维度、像素类型与 JPEG 量化表进行交叉复核。增强档中 6,400 张 **180×180 RGB** 三通道相同，其余 27,584 张是 **200×190 RGB**。原始档都是 **176×208 灰度**，与增强图直接比对未变换的完整 JPEG 相交数为 **0**。

对每张解码原图用 OpenCV 的 `INTER_LINEAR` 缩放至宽 200、高 190，裁取 `x=10:190、y=5:185`（右边界排除），灰度复写至三个 RGB 通道。用 180×180 文件组共享的标准 JPEG 表和 4:2:0 色度抽样重新编码，先按标签、摘要配对，再比较整个输出字节；阳性结果如上。右移一像素在相同全档对照下的同标签匹配为 0。由此得到有父图可逐字节定位的训练子集；其余 27,584 张作为增强记录分开计数。

## 2. 三篇报告的对应关系

### 2.1 GPTNeXt：直接对应 V2 的发表清单

[§2.1.1、表 1](https://www.mdpi.com/2075-4418/16/4/581) 明确引用 Uraninjo V2 并列出原始测试、增强训练分组。报告区分特征选择阶段的训练/测试流程和输入来源的影像独立性：步骤执行的先后不改变已经存在的同源切片。

[表 6/7](https://www.mdpi.com/2075-4418/16/4/581) 按 n=6,400 和准确率四舍五入至两位百分数，正确数只有 LDA=6,390、kNN=6,400、SVM=6,393。按单次配对测试，kNN 全对，两组不一致计数只能是 (10,0)/(7,0)（互换格位置等价）。普通 χ² 为 10/7，连续性校正为 8.10/5.142857，精确双侧二项检验 P 为 .001953125/.015625。原刊一般描述同时提及训练交叉验证；附录的计算对应表 6/7 使用同一单次 6,400 张测试预测时的含义。

### 2.2 CVTC：训练来源、公布程序与有界复算

[Lu 等，npj Digital Medicine 9, 38](https://www.nature.com/articles/s41746-025-02212-x) 的 Data availability 将 Uraninjo V1 和作者发布的去颅骨档列为训练来源，将 Marco Pinamonti Kaggle、OASIS 和 ADNI 列为一般验证来源。公布代码中的[四分类/召回率脚本](https://github.com/AMTLS-LY/CVTC/blob/2e21344b2f0f7937bff89aaa0625d8d8fe93930a/Evaluate/test%20accuracy%20and%20recall.py#L332-L378) 读取 `OriginalDataset`、召回只统计标签 1；[加噪脚本](https://github.com/AMTLS-LY/CVTC/blob/2e21344b2f0f7937bff89aaa0625d8d8fe93930a/Data_augmentation/add%20noise.py#L372-L402) 读取同名目录，以所有加载图片作为准确率分母。其中 13 个刊载数全部与 6,400 的整数计数相容（例如 6,375/6,400 对应 99.61%），对照值 n=1,279、1,280 分别有部分数值与前述舍入规则相异。

[五折脚本 335–389 行](https://github.com/AMTLS-LY/CVTC/blob/2e21344b2f0f7937bff89aaa0625d8d8fe93930a/Evaluate/cross-validation.py#L335-L389) 先加载本机保存的单一检查点，再对按类别与文件名排序的 `ImageFolder` 使用默认不打乱的 `KFold(n_splits=5)`。仿真重复这一确定性排序：

| 折 | 图像数 | 实际类别计数 | 本折有全同 JPEG 跨折对应的行 |
| --- | ---: | --- | ---: |
| 1 | 6,797 | Mild 6,797 | 49 |
| 2 | 6,797 | Mild 2,163；Moderate 4,634 | 273 |
| 3 | 6,797 | Moderate 1,830；Non 4,967 | 108 |
| 4 | 6,797 | Non 4,633；VeryMild 2,164 | 15 |
| 5 | 6,796 | VeryMild 6,796 | 7 |

增强档总体有 195 个全字节重复组、657 条记录。此五折既不是 5 次从头训练，也不是分层；跨折重复描述的是 5 份验证子集彼此重叠的图像内容。论文 Methods 中的五折明确对应 ADNI，属于与这个 Kaggle 路径不同的叙述对象。另一[训练脚本](https://github.com/AMTLS-LY/CVTC/blob/2e21344b2f0f7937bff89aaa0625d8d8fe93930a/CVTC/CVTC_train.py#L333-L475) 对本机 `allin_file` 的 PNG 用首段文件名分组，并在每轮根据 `test_loader` 更换最优权重。归档原图 JPG 中，以源码同样规则取前缀有 430 个跨类别键（涉及 1,041 张）；这只是字符串碰撞对照，患者身份取决于另外的映射。

单独核对原刊表 1 的同权重统计：若 F1、P、R 为同一混淆矩阵，F1=H(P,R)；若对同一单位用同一非负权重平均，由 H 的凹性得 F1 ≤ H(P,R)。考虑两位百分数舍入后，ADNI-general 的上界 **99.2922%**（刊 **99.88%**），ADNI subtype 的上界 **99.3628%**（刊 **99.70%**）。两个原始 P/R 上界分别取各自舍入区间的上端。

### 2.3 FEPN：类别规模与指标的条件约束

《数据采集与处理》[正式 PDF](https://sjcj.nuaa.edu.cn/sjcjycl/article/pdf/202204002?special_id=20230109101718001)（DOI [10.16337/j.1004-9037.2022.04.002](https://doi.org/10.16337/j.1004-9037.2022.04.002)）§3.1 引用 tourist55 版；四类预处理前 3,200/2,240/896/64，之后 1,496/1,240/896/1,024；原文记录旋转、翻转和颜色处理。§3.2 从查准率、召回率定义 F1。表 2 同矩阵汇总的四行调和均给出较大结果；FEPN 行的精确舍入区间见首节。

若 rᵢ 为四类召回、pᵢ 为真实类别权重，合并错误率是 Σpᵢ(1−rᵢ)，下限为 4p_min(1−R_macro)。同时取有利于兼容的三位小数舍入端点，p_min≤.0215/[4(1−.8955)]≈.051435；如果 .979 实为四类 one-vs-rest 二元准确率的平均值，则合并错误率为其错误率的两倍，p_min 上限 10.29%。按预处理全档权重，合并准确率 .979 隐含宏召回至少 .97207。因此测试名单、增强次序和四个指标各自的平均方式是关键复验输入。

## 3. 现有工作与再跑方法

- [Santhoshkumar 与 Lanitha 的 Scientific Reports 接受稿](https://www.nature.com/articles/s41598-026-77108-1_reference.pdf) 已发表对派生 KAAD（`aryansinghal10/alzheimers-dataset-equal-and-augmented` 的 `combined_images`）及 OASIS 基准的精确/感知匹配和性能复验；记录 KAAD 取材于 Uraninjo V2。本件具体新增的是 V1/V2 官方训练与原始档的完整 6,400 份字节复现、同标签位移阴性对照，以及上述指定论文的对应结果和静态程序检查。
- [XRAI 原刊](https://www.mdpi.com/2075-4418/15/20/2559) 以训练增强来源的原图描述其评估材料；这是明示来源关系的文献正对照。上一轮次的 OASIS 病人级报告与本件 180×180 训练 JPEG 目标不同。
- [先例索引复查](prior-results.json) 保存 Blacklight、Metascience Observatory、DOI 更新关系的查询口径；另依 DOI、标题和数据路径检索公开 PubPeer 索引及出版更正记录。当前公开检索得到上述近邻先例；精确的 6,400/6,400 链及表格、程序复算以本件脚本为依据。

在本目录执行（需 Python 3、NumPy、Pillow、OpenCV、Poppler 的 pdftotext）：

~~~sh
python -m pip install numpy pillow opencv-python-headless
python verify-archives.py --source-dir input --fetch-missing > archives-local.json
python verify-metrics.py --source-dir input --fetch-missing > metrics-local.json
python verify-prior.py > prior-local.json
~~~

可将 `input` 替为已有原始归档目录并去掉 `--fetch-missing`，完全离线复算前两项。项目仅发布公开地址、整体校验摘要、汇总和脚本。

## 适用边界

MRI 证据单位是公开 JPEG 切片，不能推算患者人数，也不能说明实际模型记住了哪一幅图；全部名义测试切片有已证父子关系，原测试准确率与独立测试准确率的差值仍需在全新、按患者和来源隔离的测试集上估计。CVTC 检查点、其真实转换后 PNG 名单及 Marco/去颅骨档在此次核查中未绑定到公开原文件，本件不把文件名或准确率分母相容性写成对其 99.61% 结果实际泄漏的确认。FEPN 的 tourist55 原图未与 Uraninjo 图逐张直连，预处理后的分组名单也未公开；约束用于区分汇总定义，不单独证实跨折图像复用。CVTC 的 ADNI F1 若使用不同权重、测试样本或报告单位，上界不适用；GPTNeXt 若把表 7 用于另一预测集合、重抽样或非通常加权检验，应披露该定义。公开索引覆盖有限；这些结果不归因于作者意图，也不构成临床结论。
