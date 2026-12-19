# CanID 发行版核对：血液模型两层参考的样本数

## 查证结果

**官方 2026 年 1 月发布代码的默认 HM 流程把 1,310 列的批次校正参考矩阵与基于 1,313 份样本拟合的 CanID 特征标准化器接在同一流程。** 2025 年 8 月归档的 HM 矩阵与掩码表各有 1,313，刊文补表 S10 同为 1,313。2026 年 1 月归档的矩阵与掩码表均为 1,310，掩码类型 HMGG、HMR、HMU 各少一行。作为对照，当前 ST 掩码表和标准化器均为 456。

| 核对对象 | HM 2025-08 归档 | HM 2026-01 归档 | ST 2026-01 对照 |
|---|---:|---:|---:|
| 匿名批次校正参考表达矩阵列数 | 1,313 | 1,310 | — |
| 对应掩码表行数 | 1,313 | 1,310 | 456 |
| 当前标准化器记录的拟合样本数 | — | 1,313 | 456 |

固定 [2025 年 8 月源代码](https://github.com/chenlab-sj/CanID/tree/d33f3e44973d8b857077524d9d200783574ac0a2)及 [2026 年 1 月版本提交](https://github.com/chenlab-sj/CanID/commit/6a468a5833fa74632e8b30b1ad6340f294255465)。[新版默认预测代码](https://github.com/chenlab-sj/CanID/blob/6a468a5833fa74632e8b30b1ad6340f294255465/nextflow/make_prediction.nf#L24-L34)所选路径是相关矩阵、掩码表、SVA 模型与上述标准化器。对两个矩阵分别获取其公开压缩文件首 32 KiB，读取 tar 成员名与表头列数；程序只输出列数、输入哈希与阶段参数。标准化器使用 Python 的 pickle 指令解析器静态定位 `n_samples_seen_`，读取定长整数，不导入或执行存档对象。该字段的含义见 [scikit-learn 1.1 文档](https://scikit-learn.org/1.1/modules/generated/sklearn.preprocessing.StandardScaler.html)。

**发布的自建模型流程先以带完整训练标签的矩阵拟合 fSVA，再进入三折堆叠。** [表型准备](https://github.com/chenlab-sj/CanID/blob/6a468a5833fa74632e8b30b1ad6340f294255465/scripts/step2_batch_correction/prep_fSVA.py#L36-L56)把类别赋给 `cancer`，[R 流程](https://github.com/chenlab-sj/CanID/blob/6a468a5833fa74632e8b30b1ad6340f294255465/scripts/step2_batch_correction/compute_train_sva.R#L25-L31)将其用于监督设计，[Nextflow 自建流程](https://github.com/chenlab-sj/CanID/blob/6a468a5833fa74632e8b30b1ad6340f294255465/nextflow/train_model.nf#L219-L241)随后从该矩阵计算 PCA，[堆叠代码](https://github.com/chenlab-sj/CanID/blob/6a468a5833fa74632e8b30b1ad6340f294255465/scripts/step4_ensemble_training/train_all_stacking_cv3.py#L42-L49)采用 `cv=3`。若需测量整个流程的折外泛化，可把标签参与的预处理、PCA、标准化置于每个训练折中，并按病例分折。

运行 `python3 verify_release.py`；[release-checks.json](release-checks.json)列出两个版本的固定哈希和逐项验证。建议为刊文的评测随附完整版本号及参考资产清单，并用同一份测试标本对照两版本发出的分数。

## 核对边界

配套矩阵与标准化器的人数不同，是发行版资产的来源差异；冻结转换可以用于不同人数的数据，单凭人数差异无法确定变更原因、预测变化或论文原评测是否使用新版。内部预处理顺序来自公开的自建模型流程，不据此判断未公开的全部重采样作业如何实现，也不将其等同于外部测试标签进入训练。
