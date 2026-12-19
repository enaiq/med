# BraTS 补充：M-Net 的边界距离和公开测试脚本

2026-12-19｜R68-补充｜国内团队的国际会议旁证

## 核实事项

1. **论文表4称 Hausdorff95，公开测试代码将二维掩膜逐行当作点向量计算全最大值。** 首都师范大学团队 [Lu 等，ICCV 2025](https://openaccess.thecvf.com/content/ICCV2025/html/Lu_M-Net_MRI_Brain_Tumor_Sequential_Segmentation_Network_via_Mesh-Cast_ICCV_2025_paper.html) 的[正式 PDF](https://openaccess.thecvf.com/content/ICCV2025/papers/Lu_M-Net_MRI_Brain_Tumor_Sequential_Segmentation_Network_via_Mesh-Cast_ICCV_2025_paper.pdf#page=7) §4.2式(23)写两方向的最远最近点，表4称第95百分位。该文[作者公开的测试脚本](https://github.com/CNU-MedAI-Lab/M-Net/blob/cf77f1f39198c3f32645de4f90a3eb6e46d97044/M-Net_code/run/test_on_sequence.py#L108-L140) 对 WT、TC、ET 都把掩膜矩阵直接传入 `hausdorff_distance`。同一前景条带相隔30像素的合成对照，作者指定依赖的行向量结果为 **0**，空间点集 HD 与 HD95 均为 **30像素**。
2. **公开参数表缺少测试循环所访问的 `kernel`。** [同版测试代码参数入口](https://github.com/CNU-MedAI-Lab/M-Net/blob/cf77f1f39198c3f32645de4f90a3eb6e46d97044/M-Net_code/run/test_on_sequence.py#L87-L106) 创建的默认命名空间包含六个字段；[逐切片循环](https://github.com/CNU-MedAI-Lab/M-Net/blob/cf77f1f39198c3f32645de4f90a3eb6e46d97044/M-Net_code/run/test_on_sequence.py#L248-L275) 读第七个，在到达该句时触发 `AttributeError: 'Namespace' object has no attribute 'kernel'`。如额外注入非零 `kernel`，公开分支对 TC **参考掩膜**做腐蚀。
3. **论文将2023的增强标签一并写为4，指定2023输入的有序预处理以3读入。** [正文 §4.1、表1](https://openaccess.thecvf.com/content/ICCV2025/papers/Lu_M-Net_MRI_Brain_Tumor_Sequential_Segmentation_Network_via_Mesh-Cast_ICCV_2025_paper.pdf#page=6) 写 BraTS 2019 与2023的 ET 都是4；[组织者公开说明](https://www.synapse.org/Synapse:syn51156910/discussion/threadId=10714) 给后者为3，[作者2023预处理](https://github.com/CNU-MedAI-Lab/M-Net/blob/cf77f1f39198c3f32645de4f90a3eb6e46d97044/M-Net_code/data_processing/cut_MICCAI_for_ordered.py#L158-L173) 也用3。表1三个分区的全切片数换算为 **750/250/251** 个体积；公开脚本每个体积切10个不叠15层块，对应 **7,500/2,500/2,510** 个序列，表1则列 **11,250/3,750/3,763** 个序列。

## 距离和聚合的复验口径

[作者固定版本的环境文件](https://github.com/CNU-MedAI-Lab/M-Net/blob/cf77f1f39198c3f32645de4f90a3eb6e46d97044/environment.txt#L26) 固定 `hausdorff=0.2.6`。[PyPI实现](https://pypi.org/project/hausdorff/0.2.6/) 把输入的每一**行**视为高维点；二维二值掩膜如果直接作为输入，那么几何纵坐标就退出计算。这里的数据流从 `target[j,...]`、`output[j,...]` 取二维掩膜，经 `CalculateWTTCET` 进入依赖；代码逐张切片计算并对列表取均值。运行附脚本时，它只读取固定版本 PyPI 源码中的确切距离核心，取掉 JIT 装饰器后以合成数组重跑，又用独立的最近点穷举复验。由于两掩膜拥有同样的行向量集合，行距离为0；把相同掩膜改用前景物理坐标，结果为30。空间距离以像素为单位，假定单位像素间距。

两种度量单位另有聚合差异：[公开 Dice 代码](https://github.com/CNU-MedAI-Lab/M-Net/blob/cf77f1f39198c3f32645de4f90a3eb6e46d97044/M-Net_code/utils/metrics.py#L113-L126) 为空真值和空预测的切片给1。一张有前景而预测完全错位的切片，加100张真值与预测全空切片，按原码公式逐切片平均得 **99.0099%**；合并体素 Dice 为 **0**。这个合成对照说明单位和空掩膜口径如何改变数字，区别于实际 BraTS 模型成绩。表1的病例换算用每体积155片、切片列为原始完整切片的口径；750+250按开发分组可与文称8:2开发/测试相容。

## 复跑

Python 3、Poppler。脚本无需模型、GPU、病人影像或第三方 Python 库。

    set -o pipefail
    python3 verify-code.py --download --input-dir ./source-cache | cmp - audit-results.json

已有上述公开固定文件时省略 `--download`。结果记录原论文、作者代码和 PyPI 原包 SHA-256。

## 原创范围与边界

2026-12-19 以原题、仓库名、arXiv:2507.20582及 `Hausdorff`、`kernel`、PubPeer、Blacklight、Metascience Observatory、更正等关键词查公开索引，未找到对上述具名代码路径差异或同一合成对照的先前公开记录。BraTS2023标签换号由组织者已披露，非本次发现。此处为境内团队国际会议的辅助对照，独立于 R68 三家国内期刊的主报告。

公开仓库版本晚于或不同于正式实验流程均有可能；作者表4逐例预测、原运行配置和序列归档未公开。代码路径、合成例和论文表头确证的是公开复现输入与文字/算法口径差异，不能据此认定表4数值由此公开快照生成；也不将2023原标签换号等同于跨版测试泄漏。
