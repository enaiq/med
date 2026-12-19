# HyperSTAR：公开实现与发表方法、乳腺癌生存图方向的复核

## 首要发现

1. **两份作者正式链接的软件包用坐标建立超边，并以普通图注意力网络训练。** GitHub 和录用后上传的 BioCode 1.0 中，`HgatNet.py` 字节完全一致：编码器两层均是普通 `GATConv`，解码器两层均为线性层。两版先由空间坐标作 kNN 超边、用固定权重投影为二元邻接，再处理基因表达。论文则将表达指导的超边拆分、学习超边与节点两级注意力、编码和解码各三层列为核心方法。[正式方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC13317993/) · [GitHub 冻结训练代码](https://github.com/Ringoio/HyperSTAR/blob/f3d357512b102352ec224f740667c44c0ae8f9a2/train_HyperSTAR.py#L18-L49) · [BioCode 1.0](https://ngdc.cncb.ac.cn/biocode/tool/BT007916)
2. **乳腺癌正文与图 4E 给出相反的组别方向。** 正文写十基因签名表达低的一组总生存较短；图中低组是蓝线、高组是红线，约第 50、100、150、195 个月的图示生存值均是红线更低。期刊 JPEG 和正式 PDF 内嵌的原图独立读出相同方向，图示 log-rank P 为 0.028。[正文第 9 页](https://pmc.ncbi.nlm.nih.gov/articles/PMC13317993/pdf/#page=9) · [期刊图 4E](https://pmc-oa-opendata.s3.amazonaws.com/PMC13317993.1/qzaf128f4.jpg)
3. **BioCode 对主基准内的切片 151676 用人工标签打分 20 组超参数。** 同一切片评估 5 个近邻数与 4 个高变基因数的组合；程序先以表达重建误差训练，再计算对人工标签的调整 Rand 指数（ARI），输出 5×4 的评分矩阵。这张切片也出现在论文补图 S16。[BioCode 发布](https://ngdc.cncb.ac.cn/biocode/tool/BT007916) · [官方补件](https://pmc-oa-opendata.s3.amazonaws.com/PMC13317993.1/qzaf128_supplementary_data.zip)

## 实现与可核对的最小反例

复核对象为 Liao 等在 *Genomics, Proteomics & Bioinformatics* 发表的 [DOI 10.1093/gpbjnl/qzaf128](https://doi.org/10.1093/gpbjnl/qzaf128)。GitHub 固定在 `f3d357512b102352ec224f740667c44c0ae8f9a2`，BioCode 固定在 2025-12-10 的 1.0 版（BT007916，release 835）。

| 核验点 | 发表方法 | 两处固定发布源 |
| --- | --- | --- |
| 超边构造 | 坐标 kNN 之后，按表达预聚类移除离群点或拆分超边 | 坐标 kNN 后直接计算 H·Dₑ⁻¹·Hᵀ；此后读取表达作为节点特征 |
| 注意力 | 超边聚合与节点聚合两级注意力 | 使用投影图的边索引；两层 `GATConv` 均以默认 `edge_dim=None` 构造 |
| 解码 | 三层超图注意力 | 两个全连接层，中间为 ReLU |
| 基准入口 | 产生可供下游使用的低维嵌入 | GitHub 训练函数只输出训练日志，聚类助手另读已存在的嵌入；BioCode 示例在第 171 行写入嵌入，再聚类 |

PyG 2.6.1 的 [GATConv 实现](https://github.com/pyg-team/pytorch_geometric/blob/2.6.1/torch_geometric/nn/conv/gat_conv.py#L393-L405) 只有在建立了边投影 `lin_edge` 时才将 `edge_attr` 加入注意力。两处冻结的 HyperSTAR 源均只传入输入和输出维数构建该层，使用这个默认路径时，投影图的权重虽被传给层，实际图注意力输入由邻接支撑和节点表达决定。

**三节点对照。** 单超边 ABC 和三条双点超边 AB、AC、BC，投影后的对角-/非对角权重分别为 (1/3,1/3) 与 (1,1/2)；两者却给出完全相同的 9 个有向非零索引（含对角线）。给定同一节点特征和同一参数，默认 GATConv 的有效输入因此相同。另以只含 AB、BC 的第三结构作对照，非零索引降为 7，支撑仍能区分。这里精确证明的是**发布结构的可区分性**，而非旧论文训练的 ARI 效果。

## 生存图与评价口径

使用 Fig. 4E 中高组红、低组蓝的图例，固定主曲线颜色阈值和四个 x 窗口；将两种图源都换算到 682×999 像素坐标。纵坐标向下，于是红线 y 更大表示图示生存较低：

| 约随访（月） | JPEG：红线减蓝线（像素） | PDF 内嵌图：红线减蓝线（像素） |
| ---: | ---: | ---: |
| 50 | 6.0 | 6.8 |
| 100 | 13.5 | 13.4 |
| 150 | 12.5 | 15.1 |
| 195 | 19.0 | 19.0 |

两图为同一正式出版物的不同图源，用于复查图示方向而非两次患者验证。[2024 预印本](https://www.biorxiv.org/content/10.1101/2024.05.15.594168v1.full.pdf#page=10) 的文字亦写低表达对应较短总生存，因此这一表述早于期刊排版版本。

BioCode 的 `main_HGAT.py` 第 101 行将真值存入注释，第 143 行以表达重建损失训练，第 172 行固定七类，第 175 行才读取真值计算 ARI。发表方法已披露对标签类数已知的样本使用 mclust；发表数据也明确为 3 人的 12 张 DLPFC 切片。核查保留“已知类数”“同切片参照评分”“用真值训练”三种命题的区别。

## 复算

[冻结来源、公开下载与 SHA-256](sources.json) · [核查输出](results.json) · [既有问题检索](prior-checks.json)。依赖 Python 3.11+、NumPy、Pillow 及 Poppler 的 `pdfimages`。

```sh
OPENBLAS_NUM_THREADS=1 python verify.py | cmp - results.json
# 已保存冻结原件时：
OPENBLAS_NUM_THREADS=1 python verify.py --source-dir /path/to/frozen-sources | cmp - results.json
```

## 补件

[图 S22 图像对象核对](image-addendum-zh.md)定位两个不同算法在同一分辨率共用一幅原图。

## 证据边界

两个发布包足以确认公开实现与发表方法的差异，但无法确认历史运行所用的内部代码或发布代码对图中 ARI 的影响。BioCode 示例输出 151676 的完整参数评分表，未显示自动依据最大 ARI 选择参数；该网格是否、怎样用于主图，尚需作者提供最终配置与留出规则，不能仅因标签列被载入就认定其进入梯度。图 4E 图例或正文均可能是错误来源，像素复核只定位矛盾；0.028 的 log-rank P 本身不提供关联方向，也未重估原 TCGA 模型、危险比、阈值或个体结局。本报告不推断动机。
