# 康等 3,118 幅 MRI：随机效应公式、富集空分布与皮层图导出

## 核实事项

1. **正式方法把两处异质性计算刊为平方根，作者组公开实现均为平方。** 正式 XML 和出版社正文把 Q 写作对 `d−d̄` 开平方，把 C 的修正项写作对固定权重开平方。各站效应有差别时，至少一个 `d−d̄` 为负；按刊式计算在该站产生非实数。公开代码分别平方，并把站间方差下限设为零。两站合成例的代码得到 Q=**11.0769**、C=**15.3846**、τ²=**.655**。[正刊方法](https://link.springer.com/article/10.1007/s12264-024-01218-x)｜[作者组公开实现](https://github.com/YongLiuLab/XiaopengKang_Meta/blob/1d1fa0554331efa62ce6f3d32c5c621c5e2c8bfe/meta_analysis/model.py#L362-L375)。
2. **补表 S3 用 499 个可见置换列复得全部 29 个刊载 P；使用的分母为 500。** 编号跳过 **ES_492**，其中 **258** 列在全部29个条目均填字符串 `Na`。五个条目所有可见置换格均为 `Na`，其 P_SA 印为 **0**。正文强调的三条通路只有 **90、103、3** 个数值格；严格超阈分别为 **2、17、1**，除以500得到刊载 **.004、.034、.002**。[正式补表 S3](https://static-content.springer.com/esm/art%3A10.1007%2Fs12264-024-01218-x/MediaObjects/12264_2024_1218_MOESM3_ESM.xlsx)｜[方法与结果](https://link.springer.com/article/10.1007/s12264-024-01218-x)。
3. **公开 CT 表面导出分支的左、右标量数组同源，阈值按 ROI 编号取值。** 该分支为左右各读一份曲面，但两次都读同一份左半球标注，以同一数据及阈值填色；人工给两侧不同标注，原函数仍产生数值完全相同的两套数组。人工输入10个效应时，所谓 `topn=.30` 查找 ROI **3**，分支保留 **10** 个；同样的零基秩位置取第4个排序效应、按原代码包含边界的规则时保留 **4** 个。公开主 notebook 和作图 notebook 的相关调用均显式关闭这一表面导出分支。[左右与阈值源码](https://github.com/YongLiuLab/XiaopengKang_Meta/blob/1d1fa0554331efa62ce6f3d32c5c621c5e2c8bfe/meta_roi.py#L183-L237)｜[主 notebook](https://github.com/YongLiuLab/XiaopengKang_Meta/blob/1d1fa0554331efa62ce6f3d32c5c621c5e2c8bfe/Meta_analysis.ipynb)。
4. **同版主 notebook 的两条 CT 计算传入另一套参数名。** 从零计第5单元对 CT 使用 `csv_dir`、`out_dir`，公开函数的形参是 `csv_dir_prefix`、`out_dir_prefix`。在相同版本的原函数复演，分别触发 Python 的关键字参数错误；较后的计数单元使用不同的调用式。[公开 CT 签名与实现](https://github.com/YongLiuLab/XiaopengKang_Meta/blob/1d1fa0554331efa62ce6f3d32c5c621c5e2c8bfe/meta_roi.py#L191-L209)。

## 原件与独立复算

**来源。** Kang 等，*Neuroscience Bulletin* 2024；40：1274–1286，[DOI 10.1007/s12264-024-01218-x](https://link.springer.com/article/10.1007/s12264-024-01218-x)，由[中国神经科学学会/中科院主办体系](https://www.neurosci.cn/journalinformation/)出版。论文 Data Availability 指向作者组主页，匹配的 [XiaopengKang_Meta](https://github.com/YongLiuLab/XiaopengKang_Meta) README 使用同一主题的早期题名，主 notebook 的三个诊断对照、三数据集、246 个体积 ROI/210 个皮层 ROI 与论文对应。冻定公开提交 `1d1fa0554331efa62ce6f3d32c5c621c5e2c8bfe`。证据清单含 [PMC原刊 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC11365916.1/PMC11365916.1.xml)、补表与源码的精确字节摘要。

**公式对照。** 在 PMC 正式 XML 中对应 `IEq16`、`IEq18`，两个 MathML 均有根号节点。站间效应用任一正权平均；若至少两站效应不同，其最小值严格低于该平均。合成对照 `d=(-.8,.4)`、`v=(.04,.09)` 的第一个根号内为 **−.36923**。反过来令两站相同，公开代码的 Q 和 τ² 都为零；按印刷的 C 及未作截断的 `(Q−df)/C` 会出现 **−.02787**。另一个实际源输入差异是，ROI CSV 先用 NumPy 默认的总体 SD，然后以 `n−1` 的样本权重合并该 SD。对于两组各5个观测值的人工对照，按同数据计算的效应绝对值相对先用样本 SD 的 Cohen d 恰乘 **1.1180**；这是条件敏感性。

**置换表。** S3 的 `summary` 工作表共29条 GO、499个带编号的 ES 列；共 **1,192/14,471** 个数值格。只有全 `Na` 向量形成重复列，其余241列按29条 GO 的精确值且保留缺失模式逐列互异。下面把书面分母、可读数值分母和在全部未知格均可跨阈这一极端假设下的取值范围分开：

| 补表行 / GO | 可见数值格 | 超过主 ES | 刊载 P_SA | 只限可读格时的比例 | 500次全数值假设下、未知格所允许范围 |
|---|---:|---:|---:|---:|---:|
| 2 / GO:0035249 | 90 | 2 | .004 | .0222 | .004–.824 |
| 3 / GO:0007215 | 103 | 17 | .034 | .1650 | .034–.828 |
| 4 / GO:0033555 | 3 | 1 | .002 | .3333 | .002–.996 |

全 `Na` 的物理行是 **11、17、21、24、27**。有些富集输出仅保留达到过滤规则的条目；将缺失解释为未返回还是未计算，会改变这个分母所指的经验事件。上表可读比例只是对照口径。

**源码对照。** 表面分支的合成输入有12个顶点和10个 ROI；仅执行归档中已审核的三个函数，以内存对象替代图形读写。两次传入分支预期的同左标注，标量数组逐元素相同；把右侧标注输入换为不同的合成标签，右侧数组随之改变。把合成 ROI 号全移至31–40，原取阈则触发 `KeyError(3)`。主 notebook 第5单元与独立作图 notebook 第3单元的 CT 调用均明确 `save_gii=False`，属于范围控制。

**人群对照。** 表1按 NC/MCI/AD 汇总为 MCAD **335/300/399**、ADNI **600/695/277**、EDSD **214/140/158**，合计 **3,118**。论文用 ADNI1/2/3 三期作为三套子数据，[ADNI公开访视说明](https://adni.loni.usc.edu/quick-start-guide-asset/schedules.html)与[ADNI3方案](https://adni.loni.usc.edu/wp-content/themes/freshnews-dev-v2/documents/clinical/ADNI3_Protocol.pdf#page=18)定义了跨阶段续纳；是否已按供者去重取决于实际选样与访视口径。

**重算。** [来源与聚合输入](sources.json)｜[脚本](verify.py)｜[结果](results.json)｜[查重](prior-checks.md)。`python3 verify.py | cmp - results.json` 离线重算；`python3 verify.py --online | cmp - results.json` 校验字节、复读 XLSX 与 MathML、运行原函数的合成对照，需 NumPy 和 openpyxl。亦可将正式原件放到同一目录，以 `--raw-dir DIR` 重读。

## 解释边界

刊载根式与公开函数明确不同，不能把印刷式的数值失败归给原始运行。左右导出结果证明的是指定归档分支；本次未将其认定为正式图2采用的渲染流程。补表缺列与 `Na` 可来自筛选、未返回或发布提取，不能据此认定实际置换次数、测试种子或基因富集处理的完整语义。当前聚合人数与 ADNI 总协议不能判断同一供者在此论文中被计算几次。无任何受限患者数据参与复算；报告未据此判断研究意图。
