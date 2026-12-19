# TransCell：交叉验证中的测试标签与跨折权重

## 首要发现

1. **突变基准用全样本标签选择特征，再划分五折。** 作者冻结代码先用完整突变标签拟合 Logistic LASSO 特征筛选器，随后从已选特征矩阵切出测试折。这条路径对应表 S8 的 AUC **0.996（20 项）与 0.990（扩展）**；公布 CSV 重算为 0.9964296 与 0.9899545。扩展结果含 2,000 项 F1 和 1,993 项有限 AUC。[20 项训练及评测脚本](https://github.com/Bin-Chen-Lab/transcell/blob/2237672b1b0c6096a1c7d60d652bc3f8f05079f7/code/mutation/other_model/mu_seperate_prediction_kfold.py#L121-L148) · [扩展脚本](https://github.com/Bin-Chen-Lab/transcell/blob/2237672b1b0c6096a1c7d60d652bc3f8f05079f7/code/mutation/scale_up_logisticLASSO/mu_seperate_prediction_kfold_scaleup.py#L210-L226) · [表 S8](https://pmc-oa-opendata.s3.amazonaws.com/PMC11378636.1/qzad008_supplementary_data.zip)
2. **TransCell 的六类发表基准脚本共享各自跨折的可训练编码器。** 每个脚本在五折循环前加载一次编码器；循环内新建预测头，对原编码器层继续训练。后续测试折因此可评估带有此前训练折标签信息的编码器。[代谢物脚本的训练段](https://github.com/Bin-Chen-Lab/transcell/blob/2237672b1b0c6096a1c7d60d652bc3f8f05079f7/code/metabolite/transcell_PCA_default/meta_kfold_average_ks5000_parallel.py#L129-L180) · [同脚本的折循环](https://github.com/Bin-Chen-Lab/transcell/blob/2237672b1b0c6096a1c7d60d652bc3f8f05079f7/code/metabolite/transcell_PCA_default/meta_kfold_average_ks5000_parallel.py#L297-L315)
3. **在预先固定的无信号合成对照中，仅移动特征筛选到折内，AUC 从 1.000 降至 0.5144。** 只交换第一折两条测试标签，保留类别总数、训练标签及特征矩阵，选中特征从 149 个变为 145 个，选集对称差为 98 个。[复算输出](results.json)

## 表 S8 与源码的数值指纹

Yeh 等，*Genomics, Proteomics & Bioinformatics*，DOI [10.1093/gpbjnl/qzad008](https://doi.org/10.1093/gpbjnl/qzad008)。[论文方法第 4 页](https://pmc.ncbi.nlm.nih.gov/articles/PMC11378636/pdf/#page=4) 将五折交叉验证用于模型比较。按作者发布的代码顺序，`LOGISTIC_LASSO_FEATURE` 从完整 `mu_y` 取目标标签，用全部表达数据拟合标准化和 L1 逻辑模型，再把筛选后的矩阵交给外层 `KFold`。Logistic Elastic Net 和随机森林的已发表突变基线脚本也先调用有监督筛选，再循环切测试折。

| Logistic LASSO | 有限 AUC 项 | 平均 AUC | 平均 F1 |
| --- | ---: | ---: | ---: |
| 20 项 | 20 | 0.9964296000 | 0.9778508000 |
| 扩展 | 1,993 | 0.9899545048 | 0.9705862560 |

扩展 AUC 按 1,993 项重算的基因层 t 区间为 [0.98959185, 0.99031716]，按 2,000 项 F1 的区间为 [0.97031578, 0.97085673]，四舍五入吻合表 S8。作者脚本的 F1 用各类别样本数加权。主文网站部分另以宏平均 F1 描述发布门槛；上述归档能定位的是评估脚本及输出口径。[作者 20 项 CSV](https://github.com/Bin-Chen-Lab/transcell/blob/2237672b1b0c6096a1c7d60d652bc3f8f05079f7/output/mutation/avg_logisticLasso_mu_kfold.csv) · [扩展 CSV](https://github.com/Bin-Chen-Lab/transcell/blob/2237672b1b0c6096a1c7d60d652bc3f8f05079f7/output/mutation/avg_logisticLasso_mu_kfold_scaleup.csv)

## 跨折状态审计

六类基准脚本涵盖代谢物、基因效应、药敏、蛋白、拷贝数与突变，另核到三个扩展脚本。程序在循环外从同一 checkpoint 加载编码器，用 `Model(loaded_model.input, ...)` 连接新输出层，对相同的编码器对象设置 `trainable=True` 并拟合。由已有张量组成模型时，共用层与权重是 [Keras 的公开行为](https://www.tensorflow.org/api_docs/python/tf/keras/Model)。用基因效应的[独立直接推断脚本](https://github.com/Bin-Chen-Lab/transcell/blob/2237672b1b0c6096a1c7d60d652bc3f8f05079f7/code/Further_application/gene_effect_score/gene_effect_new_input_direct_prediction.py#L193-L205) 作路径对照：该脚本在每次预测前另行载入该折模型 checkpoint。此对照区分了外部推断中显式载入权重与发表基准中的在循环前加载一次。

用公布的表达矩阵规模 1,210 作为演算示例，按源码顺序取五个 242 行的测试折；每折从其余 968 行中取末尾 10% 作 Keras 内部验证。[Keras 关于验证尾部的说明](https://www.tensorflow.org/guide/keras/training_with_built_in_methods)。逐折已有梯度拟合历史的测评行数为 **0、242、242、242、145**，合计 871/1,210。此计数只考虑监督梯度样本；若计入用于校验和早停的标签，五折分别为 0、242、242、242、242。源码 `KFold(n_splits=5)` 默认为按输入次序切分。

## 合成对照与外部表对照

合成矩阵为 240 行、4,000 个独立随机特征，48 个正标签以固定种子独立打乱。使用与公开脚本相同类型和参数的 L1 逻辑筛选与逻辑评估器。全样本监督筛选时五折 AUC 均为 1.000；只让监督筛选器看训练折标签、保持全局表达标准化时为 0.514436；把标准化也移到训练折后为 0.514392。两种对照区分测试标签进入监督筛选与单独共享无标签变换。

[外部蛋白表 S12](https://pmc-oa-opendata.s3.amazonaws.com/PMC11378636.1/qzad008_supplementary_data.zip) 的 36 项平均 Spearman 相关为 0.360116，用正态近似重算 95% 区间为 [0.281333,0.438898]，27 项原始 P<0.05，复现论文的 0.360、[0.281,0.439] 与 75%。同表有 28 项 R² 为负，其中 19 项同时满足未校正的 Spearman P<0.05。排序相关和绝对误差衡量各自的预测性质。

## 复算

[源文件与 SHA-256](sources.json) · [检索记录](prior-checks.json) · [结果](results.json)。依赖与固定版本见 [requirements.txt](requirements.txt)。

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONWARNINGS=ignore python verify.py | cmp - results.json
# 以冻结原件复算：
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONWARNINGS=ignore python verify.py --source-dir /path/to/frozen-sources | cmp - results.json
```

## 补件

[前瞻细胞系零输入基准](prospective-addendum-zh.md)用 19Q3 旧数据的固定逐基因均值比较条件性重建的 36 项候选。

## 证据边界

公开脚本和汇总输出形成可追查的代码路径与数值指纹。未取得历史执行日志及每个测量项完整的原训练矩阵，无法确认某次历史运行曾用额外初始化或折内筛选，也不能将合成 AUC 降幅外推至真实数据。上例 1,210 是主文表达数据规模，特定测量项经缺失过滤后的实际分母另计；即使最初表达矩阵无监督预训练见到全部细胞，也与这里识别的监督标签跨界属于两类问题。源码和汇总结果未验证网站实际门槛或服务端指标，外部转录组/蛋白质数据的细胞系身份重合也需逐样本映射。本报告复核评估独立性与统计口径，不推断作者动机。
