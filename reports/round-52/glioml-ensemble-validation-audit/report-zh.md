# GlioML 胶质瘤模型：集成得分并列与外部评估分母

1. **补图 S5 的两个集成模型与其唯一基础模型逐位并列。** 正文把集成相对各单模型的优势写成覆盖全部 481 种化合物；S5 中 momelotinib 两个验证分数同为 −1.1449，BRD-K27986637 同为 −0.6634。两个集成框分别只有一条基础模型入边。相同验证口径下，481 项严格超越的上限为 479 项。
2. **原版和 Glioma+ 的同一外部细胞系图使用不同的可见点集合。** 图 3c 四列各有 9 个可见标记，最低观测约 −14.1；补图 S7d 有 7 个可见标记，最低约 −8.1。原版四列 $R^2$ 约 .867／.832／.863／.883；各去掉最低观测后为 .690／.605／.679／.735。S7d 七个标记的读图值为 .679。
3. **图 3b 的九项内部评分和图 3c 的九项外部观测交集为七项。** 内部评分图独有 selumetinib、trametinib；外部观测图独有 JW-55、TGX-221。图 3a 的单模型获胜统计分母为 481，Glioma+ 的补图 S7b 为 466。

Tang 等，*Cell Discovery*（[期刊合作主办方](https://www.nature.com/celldisc/partner)），2024 年 4 月 9 日。DOI `10.1038/s41421-024-00650-7`。[原刊](https://www.nature.com/articles/s41421-024-00650-7) ｜ [PMC 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11003988/) ｜ [原始补件 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11003988.1/41421_2024_650_MOESM1_ESM.pdf)。

## 一、集成的两条严格并列

原文 Results 的 *Multi-algorithm workflow identified optimal algorithms for diverse compounds* 段把加权集成列为 481 项的全面优胜者，并指向 S6。补件 PDF 第 5 页 S5 是模型框级别的直接检验；每个框都标各自的 `Val score`。若更大的验证分数更优（S6 图注），相减结果如下。

| S5 化合物 | 集成 | 所画入边中最佳基础分数 | 入边数 | 改善量 |
|---|---:|---:|---:|---:|
| RSL | −6.2489 | −6.6279 | 7 | .3790 |
| dasatinib | −4.5637 | −4.5839 | 4 | .0202 |
| lovastatin | −2.0365 | −2.0600 | 3 | .0235 |
| TMZ | −0.4755 | −0.4769 | 4 | .0014 |
| momelotinib | −1.1449 | −1.1449 | 1 | 0 |
| BRD-K27986637 | −0.6634 | −0.6634 | 1 | 0 |

两条唯一基础模型分别是 `NeuralNetTorch_BAG_L1` 和 `LightGBMLarge_BAG_L1`。表前四行为同页非零正对照；其集成分数的绝对值也与图 3b 原版方块读值在 .031 以内对应。

论文方法写明 AutoGluon 0.5.1、3 次重复的 5 折与均方误差。固定到官方提交 [f16edd37e0](https://github.com/autogluon/autogluon/commit/f16edd37e0223666536adaa60f6e3fb141ac4d91)：
- [GreedyWeightedEnsembleModel 51–89 行](https://github.com/autogluon/autogluon/blob/f16edd37e0223666536adaa60f6e3fb141ac4d91/core/src/autogluon/core/models/greedy_ensemble/greedy_weighted_ensemble_model.py#L51-L89) 训练权重后去掉权重为零的模型；[EnsembleSelection 195–205 行](https://github.com/autogluon/autogluon/blob/f16edd37e0223666536adaa60f6e3fb141ac4d91/core/src/autogluon/core/models/greedy_ensemble/ensemble_selection.py#L195-L205) 以选择次数得到归一化非负权重。若只剩一个模型，它的权重为 1；对同组目标和权重计算同一损失，集成与它的结果恒等。
- [训练器 405–414、502–528 行](https://github.com/autogluon/autogluon/blob/f16edd37e0223666536adaa60f6e3fb141ac4d91/core/src/autogluon/core/trainer/abstract_trainer.py#L405-L414) 把训练折外预测和相应标签交给加权器；[栈模型 110–118 行](https://github.com/autogluon/autogluon/blob/f16edd37e0223666536adaa60f6e3fb141ac4d91/core/src/autogluon/core/models/ensemble/stacker_ensemble_model.py#L110-L118) 的拟合分支读入折外预测。[训练器 1135–1145 行](https://github.com/autogluon/autogluon/blob/f16edd37e0223666536adaa60f6e3fb141ac4d91/core/src/autogluon/core/trainer/abstract_trainer.py#L1135-L1145) 在没有另给评分集的路径将折外预测所对应的 `y` 用于记录分数。因此，基础模型对每条记录的预测可以是折外，**用于选择集成权重的标签仍与内部评分所用标签相同**。这与另设外层评估是两个层级。
- 复算脚本中的合成对照：单贡献模型的预测与得分逐项相等；两贡献模型在用于选权重的行上各自 MSE=1、合成 MSE=0，权重固定后转到一组不同的预测误差，实际 MSE 分别为 1、9、4。该构造用于核查“内部优胜”与“新数据优胜”的逻辑区别。

## 二、外部图的统计单位和对齐

图 3c 和 S7d 的原文小节是 *GlioML predicted drug response on an independent patient-derived dataset*。两图分析同一公开描述的细胞系。图 3c 的点代表不同化合物在该细胞系的配对值，原文说明挑选的测试化合物覆盖预测 AUC 范围。图上回归把预测 AUC 与观测 log₂ IC₅₀ 以直线重新拟合；数值为同组点的带截距拟合 $R^2=r^2$，与新供者预测误差的统计单位不同。

| 图 3c | 刊载 R² | 图读全样本 | 图读去掉最低值 |
|---|---:|---:|---:|
| Original | .87 | .8666 | .6896 |
| RF20 | .83 | .8323 | .6051 |
| RF10 | .86 | .8626 | .6794 |
| RF3 | .88 | .8831 | .7346 |

[主文 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11003988.1/PMC11003988.1.pdf) 第 7 页嵌入图为 1975×1848 像素，图 3c 坐标以此计；原版四个图读和印刷值的两位舍入逐项吻合。补件 PDF 第 7 页 S7d 内嵌 501×412 像素图。对灰色圆心区域做连通域计数，得到 7 个区域，其中一个因相邻标记遮盖，面积约为其余标记的一半。七个灰区质心给出 R²=.67867，两位舍入符合 .68。坐标标尺通过同页的三条纵轴刻度固定。图 3c 最低的观测标记位于 S7d 轴范围内；图 3c 中只省去这一标记，原版读数已经从 .867 变为 .690。七个可见点仅按共同纵轴做排序匹配，最近方案的最大距离为 0.117 个 log₂ 单位，对应原版图去掉最低值和一个高值后 R²=.662；次近方案的最大距离为 0.508，对应原版约 .649。两者是绘图可见点的条件对齐，比较的方向与全九点原版 .867 对 .679 的表面差距不同。复算另给像素误差范围。

原文在利用这条外部细胞系对照考察 Glioma+ 后，写明后续采用原始 GlioML。此顺序使该曲线具有模型选择用途。S7a 的内部中位评分比较以及 S7d 的外部曲线比较，分别需要报告各自的化合物配对名单和计分分母；S7b 的 466 项为该增强模式单模型获胜统计的印刷分母。

## 三、复算及查重

Python 3.11 或更新版本，使用 NumPy、SciPy、PyMuPDF、Pillow：

```bash
python -m pip install numpy scipy pymupdf pillow
OPENBLAS_NUM_THREADS=1 python verify.py > replay.json
```

亦可用 `--cache PATH --offline` 指向已获取的原件。[sources.json](sources.json) 固定每个文件 URL、SHA-256 及软件版本；[results.json](results.json) 给出聚合读数，脚本内有图版定位和正负对照。[prior-checks.json](prior-checks.json) 记录截至 UTC 2026-12-19 的公开导出清单、GitHub 检索、更正索引及 PubPeer 入口状态。

## 解释边界

S5 的等值指印刷验证分数，与公式能确定的同口径等值一致；其它 479 项的实际逐项表现仍需原始预测和验证标签。官方软件的折外路径是按论文所报版本和条件复核，单独指定外部选择集或外层评估可以改变数据流；实际作者运行的逐折分配、权重及预测表未从本论文公开附件取得。S7d 的七个是可见标记分母，重叠或未绘制的记录需原始表核实。仅靠图的纵轴相似度不能确认化合物键；去点是在同一原版图开展的影响诊断，不替代配对重评。原刊描述独立生成的细胞系数据；这里区分病例层泛化、同线多化合物拟合和选择后的性能。核查范围限公开统计表现及公开软件，不涉及复验实验过程或推断动机。
