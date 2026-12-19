# 第67轮：前列腺切片分级的重复 AUC 与评估分母

## 核查事实

1. **同一张表把六组完全相同的 AUC 均值及标准差列给两种模型。** 麦等《Quantitative Imaging in Medicine and Surgery》（QIMS，中国）PUMCH 表 3 中，Mean pooling 与 TransMIL 的六格 **12 个数字完全相同**。这行六均值的宏平均为 **88.4317%**。表 2 却分别列两模型总体 AUC **83.87±1.17%** 与 **88.43±1.39%**。原图 7B、7G 还给出不同的测试预测分布，例如真实 GG1 的 **30** 张切片分别有 **1** 张、**9** 张被预测为 GG1。[1]
2. **两篇论文的部分主模型 ROC 数字超出了各自所报五折分布能够容纳的单折范围。** 将图例和表格的显示舍入都计入，麦等 Fig. 5 对表 3–4 有 **7/12 个类×队列**，谢等 Fig. 4 对表 3–4 有 **2/12 个**。例如，麦文 PUMCH GG3 图印 **0.93**，表印 **84.23±0.48%**，图值最小 **92.5%**，同五折的单折上界 **85.205%**。谢文 PUMCH GG4 图印 **0.84**，表印 **69.79±1.42%**，图值最小 **83.5%**，同五折的单折上界 **72.645%**。谢文对 TransMIL 的 PUMCH GG4 正文另列 **47.16%**，表 3 列 **64.65±12.90%**。[1–2]
3. **麦文训练与测试分配图所印测试数为 377、1,031；两者约为各自全组的十分之一。** 图 4 正好覆盖 **3,775** 张 PUMCH、**10,333** 张 PANDA 的分层总数。以图示测试规模安排五次互斥测试最多覆盖 **1,885/3,775** 和 **5,155/10,333**。两篇方法都使用“五折”和约九比一切片划分的描述；麦文还分别把外层某一子集和其余数据的 10% 称作测试。[1–2]
4. **谢文的 PANDA 收录有三个公开口径。** 摘要与表 1 为 **10,616**，Methods 列剔除 **283** 张，从该数算余 **10,333**，Conclusion 将实际实验列为 **10,516**，相差 **183**。表 1 的 GG2/GG3 为 **1,342/1,243**：在公开开发标签上按 Gleason 组合重算完全吻合；按竞赛指定评分字段 `isup_grade` 则为 **1,343/1,242**。两字段全表只有 **1** 行规范化后相异，组合为 **4+3**（映射 GG3），公开 ISUP 字段为 **GG2**。[2–3]
5. **麦文解释 PANDA 试验时所引文献 44 是一套人物视频数据。** 文章列出的文献为 Wang 等 CVPR 2020 *PANDA: A Gigapixel-Level Human-Centric Video Dataset*；实际前列腺 PANDA 是由 Radboud 和 Karolinska 共同提供的 **2,113 人、10,616 张**公开开发切片。官方另设患者分离且对参赛模型团队盲法的评估组。[1,3–4]

## 原件与复算

- **[1]** 麦等，*Quantitative Imaging in Medicine and Surgery* 2025;15(4):3263–3284，DOI [10.21037/qims-24-1985](https://qims.amegroups.org/article/view/135642/html)，定位 Datasets、Experimental setup、Tables 1–4、Reference 44。出版社原图：[Fig. 4分层划分](https://cdn.amegroups.cn/journals/amepc/files/journals/4/articles/135642/public/135642-PB8-2503-R1.jpg)、[Fig. 5 ROC](https://cdn.amegroups.cn/journals/amepc/files/journals/4/articles/135642/public/135642-PB9-1658-R1.jpg)、[Fig. 7 PUMCH混淆矩阵](https://cdn.amegroups.cn/journals/amepc/files/journals/4/articles/135642/public/135642-PB11-6475-R1.jpg)、[Fig. 8 PANDA混淆矩阵](https://cdn.amegroups.cn/journals/amepc/files/journals/4/articles/135642/public/135642-PB12-9565-R1.jpg)。重复行六格逐项为 96.03±0.61、83.50±5.28、88.74±1.41、86.03±3.02、80.56±5.21、95.73±1.56；在图 4 分层分母下，逐格枚举图 7B 与 G 的两位小数相容整数解，GG1 真阳性 **1** 和 **9** 在各自面板均为唯一解。本文两库主模型表 3、4 的六类别平均分别为 **90.5117%、94.1883%**；总体表 2 列 **94.41%、91.69%**，若采用的是同五折、同类别的等权宏平均，需要说明差异。
- **[2]** 谢等，同刊 2025;15(10):9871–9894，DOI [10.21037/qims-2025-439](https://qims.amegroups.org/article/view/142959/html)，定位摘要、Datasets、Evaluation metrics、Tables 1–4、Conclusion。原图：[Fig. 4 ROC](https://cdn.amegroups.cn/journals/amepc/files/journals/4/articles/142959/public/142959-PB9-4459-R1.jpg)、[Fig. 6混淆矩阵](https://cdn.amegroups.cn/journals/amepc/files/journals/4/articles/142959/public/142959-PB11-5900-R1.jpg)。正文 47.16% 所指该模型分级，另在 PANDA 表 4 列 80.17±2.13%。两篇 PUMCH 均印 102 人、3,775 片，亦逐级同为 **2,303 / 302 / 675 / 173 / 53 / 269**；伦理条目分别为 K23C3165 与 I-23PJ1689，两项研究的逐例重合须由原始样本键确认。
- **[3]** Bulten 等原始 PANDA 论文 DOI [10.1038/s41591-021-01620-2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8799467/)，Table 1 两来源等级分布、Study design；[原挑战发布页](https://panda.grand-challenge.org/data/)、[规则及 Gleason→ISUP 映射](https://www.kaggle.com/competitions/prostate-cancer-grade-assessment)。取公开 `train.csv` 的本次[固定镜像](https://github.com/AtlasAnalyticsLab/GatedSRP/blob/b743b43f864789780cb498ac2fd3eea1b7ddbb33/data/labels/panda/train.csv)；两个来源六级共 12 格均核对至官方 Table 1。官方评分字段合计 **2892/2666/1343/1242/1249/1224**，按 Gleason 组合为 **2892/2666/1342/1243/1249/1224**。组合频次 1,342 与 1,243 在[竞赛 2020 年公开讨论](https://www.kaggle.com/competitions/prostate-cancer-grade-assessment/discussion/145027)已有记载；新增证据是确证两字段的单行差与谢文所用表口径精确闭合。
- **[4]** [CVPR 的人物视频 PANDA 原文](https://openaccess.thecvf.com/content_CVPR_2020/html/Wang_PANDA_A_Gigapixel-Level_Human-Centric_Video_Dataset_CVPR_2020_paper.html)；与 [3] 的病理数据库同名、对象各异。

### 图值、五折与分层概率

标签字段的单行差在全量 10,616 张切片、评分固定时，对 GG2、GG3 的一对其余 AUC 改变量至多分别为 **0.0745、0.0805 个百分点**。把变更样本参与的旧比较、新比较分离后，其余正负对共同；各 AUC 可写成共同平均与独有比较平均的凸组合。旧、新独有比较的权重中较大者就是这一改变量上界。重训模型、改用另一区间或对图例另作汇总超出此界的假设。

设五次测量的均值为 `m`、总体标准差为 `s`。取某一次的偏差 `d`，其余四次偏差之和为 `−d`，平方和至少为 `d²/4`，故 `|d|≤2s`。样本标准差给更窄界。程序对表均值、标准差及图 AUC 的最后一位加入舍入区间，并逐级输出相交结果。麦文中相离者为 PUMCH 的 GG2、GG3、GG4、GG5 与 PANDA 的 GG1、GG2、GG3；谢文中为 PUMCH 的 GG2、GG4；PANDA 的 GG2 表内标准差只印作整数 1，给末位舍入区间后仍可相容。

发表图有小样本 ROC 阶梯特征。麦文 Fig. 5A GG3 的四个较长水平段与 **9/17、12/17、14/17、16/17** 相容，与 Fig. 4A 测试 **17** 张一致。谢文 Fig. 4A GG4 蓝线与 **1/4、1/2、3/4** 相容；其 Fig. 6A GG4 行的最小整数分母也是 **4**，完整 **53** 张作为一行分母时刊载的 .50 无相容解。两图的离散步长通过直接扫原 JPEG 复算；整数倍也可呈相同步长。

麦文图 4 的测试档若像 Methods 描述一样是**每个分级内均匀地按切片分层抽取**，并对首篇 PUMCH 手术患者或 PANDA 原开发患者沿用其上限，可计算训练折已有同患者切片的测试切片期望比例下界：PUMCH **96.97%**、PANDA **79.52%**。这两个量是条件概率，不是查明的患者交叠率。令每类抽取比例的最大值为 `r`，测试总数为 `T`，患者数上限为 `P`。有 `k≥2` 张片的患者，期望其全部片进入测试的贡献至多 `k·r^k≤2r²`。若有至少两位多片患者，单片患者各至多贡献 `r`，于是总“训练未见同患者”的期望切片数至多 `(P−1)r`（两库均 `r≤1/4`）；若只一位多片患者，其切片数大于测试总数、全进测试的概率为零。同一上界依旧适用。两库分别为 `T=377,r=6/53,P=102` 与 `T=1031,r=1/10,P≤2113`。若按患者分组、约束随机化或采样非均匀，使用不同模型。

### 复跑与检索

Python 3.10+、lxml、Pillow。运行 `python3 verify-audit.py --fetch --input-dir ./inputs > rebuilt.json && cmp rebuilt.json audit-results.json`；已有原件时省略 `--fetch`。原图 SHA、图格抄录、标签聚合及数学结果在 JSON；发布包排除逐例患者与图像身份键。以两篇 DOI、标题、模型名、重复数列检索 PubPeer、Blacklight、Metascience Observatory 与原刊更正索引，截至 2026-12-19。

## 证据边界

ROC 的五折界用于“图值是实际用于该表汇总的五折之一”这一明示条件。池化全部折的分数、模型版本、分母或标签替换都可能打破这个条件；少数阶梯图只确立相容的最小网格，不识别实际单片身份。统计表的完全重复与不同混淆矩阵并存，不能由公开资料确定是转录、表项选择还是计算步骤。两篇没有提供核准的逐折患者键和逐片概率，本报告不能确认真实患者重用、标签训练字段、剔除名单或模型临床表现；10,516 也可能是另一阶段样本数。PANDA 的双字段比较限于公开开发材料，从未读取原竞赛盲测数据。检索无法穷尽既有质疑；以上不推断作者意图。
