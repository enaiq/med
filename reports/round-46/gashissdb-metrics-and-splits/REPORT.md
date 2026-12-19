# GasHisSDB 胃癌病理基准：原表指标交叉核验与跨尺寸数据谱系

## 核实的问题

1. **胡伟明等 2022 年正式发表的表 6 有两对二分类指标口径冲突。** 120×120 子集、ViT 500 轮的异常类召回与正常类特异度分别写 **93.4% 和 92.5%**；异常类特异度与正常类召回分别写 **95.3% 和 95.9%**。这两对分别对应同一二分类混淆矩阵的同一个比率；按最宽的四舍五入区间，仍分别相隔 **0.80 和 0.50 个百分点**。同表其余 14 行的两对互补数值逐一相等。相同冲突也见于原数据团队 2021 年预印本表 4 的对应行。
2. **被称作“cross-magnification”的两个实验比较的是同一 20× 采集倍率的三种裁块宽度。** Loddo 等 2024 年刊表 8、9 写以 160×160 训练，以 120×120 与 80×80 测试，并在摘要称后者为不同分辨率、未见的测试图像。GasHisSDB 建库论文方法 §2.1 和图 1 把三个子库全部归于 600 个 2,048×2,048 母图与统一的 **20×** 采集，后分别裁成三个像素边长、旋转和打乱。
3. **论文关联代码实际按裁块标签目录分配。** 固定 Git 树只含 160×160 的 33,284 张公开图。Riadattamento.mlx 在附带 Dataset 上按标签分 80%/20%，以 YTrain 拟合；Combination.mlx 在本地 80 子库按相同比例拆分，以 imdsTest 产生测试预测和 YTest 混淆矩阵。

## 原件与定位

- **中国团队原基准。** [Hu 等，Computers in Biology and Medicine，原刊](https://doi.org/10.1016/j.compbiomed.2021.105207)、[作者预印本](https://arxiv.org/pdf/2106.02473) 第 3–4 页 §2.1、图 1 及第 7 页表 4；[建库作者 Gitee 仓库](https://gitee.com/neuhwm/GasHisSDB) README 给出三种原档目录、训练／验证／测试 4:4:2 的说明及母档入口。[Figshare v1](https://doi.org/10.6084/m9.figshare.15066147.v1) 公开 RAR5 文件 ID 28969725，发布元数据为 4,379,656,835 字节、MD5 4b1f2fb48532bbe3998833a9e591a8a9。
- **二分类指标正式版本。** [Hu 等，Frontiers in Medicine，10.3389/fmed.2022.1072109](https://doi.org/10.3389/fmed.2022.1072109) [期刊 PDF](https://www.frontiersin.org/journals/medicine/articles/10.3389/fmed.2022.1072109/pdf) 第 11 页、表 6：120×120 下 ViT 500 训练轮、最佳轮 496、耗时 20,410 秒的同一常规二分类模型，综合准确率 94.59%。完整表 15 行可重跑。
- **下游跨尺寸结果。** [Loddo、Usai 和 Di Ruberto，J. Imaging 2024](https://doi.org/10.3390/jimaging10080195)，摘要、跨尺寸结果段及表 8/9 给出缩小裁块宽度的两次实验；[论文 Data Availability 所指 Git 仓库固定提交](https://github.com/MurkoZawa/HistopathologyClassification/tree/cf4df65ef322ac8d74f25d53324b5c80b4e55042) 用于对照实际公开材料。
- **国内传播。** [《中华病理学杂志》胃黏膜活检人工智能综述](https://doi.org/10.3760/cma.j.cn112151-20250528-00368)引用 GasHisSDB 基准原刊；原基准为中国的医院与科研院校团队建设，胡等的模型比较发表在国际期刊。此处将国内原刊的基准引述与下游算法实验分别定位。

## 表 6：逐行原值与分母约束

以异常类为阳性时，异常召回等于 TP/(TP+FN)，把正常类当阳性所得正常特异度也是同一比例；正常召回与异常特异度同为 TN/(TN+FP)。只要对相同预测清单计算，并采用相同样本／折权重，两式在均值下也逐项保持。1 位小数的闭区间取印数 ±0.05 个百分点，保留边界。代码直接用正式 PDF 提取 15 行。

| 表 6 的 120×120、ViT 500 行 | 刊印值 | 对应互补列刊印值 | 显示差 | 舍入区间最小差 |
|---|---:|---:|---:|---:|
| 异常召回 ↔ 正常特异度 | 93.4% | 92.5% | 0.9 pp | 0.8 pp |
| 异常特异度 ↔ 正常召回 | 95.3% | 95.9% | 0.6 pp | 0.5 pp |

作为更严格的辅助检验，把 TP、FN、FP、TN 的比例作 4 个非负变量，总和为 1；所有印刷指标逐项转成线性区间。15 行中 12 行可由一个合并二分类矩阵同时解释。另两行仅在把所有精确率、召回率、特异度、F1 和总体准确率都当作同一合并矩阵时出现闭合问题：80×80 的 Inception-V3 100 轮和 ViT 500 轮。这两行的互补指标相等，和主结论分开。[逐行结果](metrics-results.json)包含各个值以及解除约束检查。

## 裁块及实际公开分区

母视野与裁块分开计数；作者发布版本中三种裁块的原档数量分别为 33,284（160）、65,261（120）、146,651（80），总计 245,196。病理团队从选定的癌区、正常组织裁剪，随后旋转及打乱文件名。图 1 同一母图的三个裁剪分支提供了谱系。

[固定 Git 树的机读核验](release-splits.json)逐项确认归档 160×160 含正常 20,160、异常 13,124，文件内容的 Git blob 指纹在此副本中各自唯一。两个 MATLAB Live Script 的分配单位都是由 Normal、Abnormal 文件夹得到的裁块标签。

## 复核与先例

    curl -fL 'https://www.frontiersin.org/journals/medicine/articles/10.3389/fmed.2022.1072109/pdf' -o table6.pdf
    OPENBLAS_NUM_THREADS=1 python3 verify-metrics.py table6.pdf | cmp - metrics-results.json

核对脚本输出指标约束及 Git 树的聚合数量与源文件校验指纹，病理原图保留在发布地址。原始下载链接、出版版和校验口径参见来源清单。
    curl -fL 'https://api.github.com/repos/MurkoZawa/HistopathologyClassification/git/trees/cf4df65ef322ac8d74f25d53324b5c80b4e55042?recursive=1' -o git-tree.json
    curl -fL 'https://raw.githubusercontent.com/MurkoZawa/HistopathologyClassification/cf4df65ef322ac8d74f25d53324b5c80b4e55042/Riadattamento.mlx' -o fit.mlx
    curl -fL 'https://raw.githubusercontent.com/MurkoZawa/HistopathologyClassification/cf4df65ef322ac8d74f25d53324b5c80b4e55042/Combination.mlx' -o test.mlx
    python3 verify-release-splits.py git-tree.json fit.mlx test.mlx | cmp - release-splits.json
    python3 verify-prior.py
    sha256sum -c SHA256SUMS

原作者已经公开了同一母源与固定采集倍率。本次复核把它们作为先例和比对条件，新增对象是特定正式表 6 的两对互补字段约束、两次下游跨尺寸比较的真实数据谱系，以及论文关联代码的明示分割实现。检索使用文章题名、DOI 与 leakage、duplicate、correction、PubPeer 等组合，及 [Blacklight、Metascience、Crossref 请求记录](prior-results.json)。

[补核：公开档案跨尺寸裁块的精确像素重合](pixel-addendum/ADDENDUM.md)。

## 解释边界

表 6 第一处冲突按同一预测清单、同一平均权重成立；逐类更换计分人群、权重或算法定义需要原始预测与实现说明才能核实。合并矩阵辅助检验的两个额外行在分折分别计算非线性 F1 时可以出现不同口径。跨尺寸可作为同一母源内的分割／显示尺度稳定性实验；相同光学倍率并非独立放大倍率设计。确切训练、测试名单与患者键需由作者发布的可复查档案支持；公开文件之间的像素匹配不能自动赋予论文中未知的分折关系。本报告不推断作者动机。
