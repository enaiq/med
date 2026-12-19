# 正式出处及复验输入

|来源|定位|
|---|---|
|[Yu 等，Nature Communications，10.1038/s41467-021-26643-8](https://www.nature.com/articles/s41467-021-26643-8)|表 3、图 5、Methodology of lung and lymph node、Statistical analysis、Data availability；出版社 Source Data 附件工作表 `Figure 5`，缓存短名 `csu-source.xlsx`。|
|[Yu 等 Figshare，10.6084/m9.figshare.15072546.v1](https://doi.org/10.6084/m9.figshare.15072546.v1)|发行版的 `lung.zip`；其中 `lung/0.2/` 的 `test-sub0.tfr` 和 `extra-sub0.tfr`。仅提取这两项的归档键并聚合，离线脚本读取本地文件。注册归档公布的完整档案 MD5：`99f5fc02fb27d65d892f1c4f1d4eba22`。|
|[CSU-BME 官方实现固定提交](https://github.com/CSU-BME/pathology_SSL/tree/aa8cf0d43a4743a41ce30c63bd5365e0ad8fada6)|`lung-3class/split_datasets.py`、`sub_createtfrecord.py`、`train-MT.py`、`train_base.py`、`models.py`、`utils_v2.py`、`evaluate-MT.py`。|
|[TensorFlow 固定 v2.3.1 源码](https://github.com/tensorflow/tensorflow/blob/v2.3.1/tensorflow/python/keras/metrics.py)|`MeanMetricWrapper` 与 `Reduce.update_state`；分别留意批比例输出和逐样本分类准确率的形状。|
|[Borkowski 等原始说明，arXiv:1912.12142](https://arxiv.org/abs/1912.12142)|五类原始视野和增强方式；[数据发布入口](https://github.com/tampapath/lung_colon_image_set)。|
|[Batchkala、Li、Rittscher，10.1007/978-3-031-73748-0_2](https://doi.org/10.1007/978-3-031-73748-0_2)|既刊人工核验分组；[固定项目版本](https://github.com/GeorgeBatch/LC25000-clean/tree/912f342fe2a781e847f395d79982dad4d3d425ae)中 Kaggle 子目录的分组表，缓存短名 `groups.csv`。|
|[于金泽等，《清华大学学报（自然科学版）》10.16511/j.cnki.qhdxxb.2026.21.005](https://jst.tsinghuajournals.com/CN/10.16511/j.cnki.qhdxxb.2026.21.005)|页 982 §3.1、页 983 表 1/2、页 987 表 6（以出版原版和 [SciOpen 官方镜像](https://www.sciopen.com/article/10.16511/j.cnki.qhdxxb.2026.21.005)校对）。`values.json` 冻结所核印值。|

|输入|原件散列或 ZIP 成员校验|
|---|---|
|csu-source.xlsx|SHA-256 `87abc59772f00acc6d41ea4df068aa804c26f2b00f1fdbdf9ace6a18a77fc735`|
|groups.csv|SHA-256 `2ff9e992f759f265dfc9aa2363de0dfcc8e6559884d8bb02a4c925214fdf7e23`|
|于等中文出版 PDF|SHA-256 `b34739a346553a4fe5fa2d913175e8f58042d374d2de627a39ccaa8d83b045cd`|
|Yu 等出版社 PDF|SHA-256 `ee9c7db794f569b97a35a37159eac6c53251eda0b41c47c3ac8125c9edaecb23`|
|复制 0 测试成员|CRC32 `f91e8244`，解压 185,935,857 字节|
|复制 0 无标签训练成员|CRC32 `4af1dd3a`，解压 558,274,447 字节|

CRC 与解压长度来自档案中央目录并在逐项解压时校验；本次采用发行方按字节接口读所需两项，未复制整个大档案。仓内材料不包含图块、逐条标识、标签映射或任何影像直链。
