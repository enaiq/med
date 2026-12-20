# Hmodel 胰腺导管癌分型：测试选择、阈值与跨折节点

## 核实事项

1. **作者归档程序用测试折 AUC 选择两阶段候选，再以五折最高测试 AUC 选择全局模块。** `random3.py` 先用各折训练样本搜候选，随后把同折的两项 TEST AUC 用于阶段取舍；最后保留五折中得分最高的一项，并输出这次选择所用的原 TEST AUC、灵敏度、特异度和阈值。[原程序分折选择](https://github.com/AI4Path-Lab/Hmodel/blob/bd1ce4de9bf0fd6cf687251e1f2c0a466c2a6dd2/random3.py#L521-L654)。
2. **该全局赢家的节点名单被复制到五个形态图分折，边权才按折单独重估。** `foldN_best_genes.txt` 来自同一份全局列表；两份组织图像程序以对应名字读入。固定合成训练输入及候选，只翻转第二折的测试标签，原程序将全局赢家由第2折第二阶段（AUC **1.000**）切到第1折第一阶段（**.750**），五个节点文件随之一起改变，边权入口仍各用原八个训练位置。[节点导出](https://github.com/AI4Path-Lab/Hmodel/blob/bd1ce4de9bf0fd6cf687251e1f2c0a466c2a6dd2/random3.py#L665-L695)｜[形态读入](https://github.com/AI4Path-Lab/Hmodel/blob/bd1ce4de9bf0fd6cf687251e1f2c0a466c2a6dd2/morph_gene_aligned_full3.py#L133-L148)。
3. **转录组脚本的 TEST 分类阈值以该折真实标签重新择优。** 给定当前输入，程序最大化 Youden 指数。合成例训练阈值 **.6** 固定用于测试时，平衡准确率 **.50**；改用测试实标签择得 **1.2**，变为 **1.00**。两种情况下测试排序 AUC 同为 **1.00**。另一条形态流程明确使用固定 **.5**，以单独 VAL 选择模型训练周期，构成区分两个环节的对照。[转录组阈值](https://github.com/AI4Path-Lab/Hmodel/blob/bd1ce4de9bf0fd6cf687251e1f2c0a466c2a6dd2/random3.py#L145-L235)｜[形态阈值](https://github.com/AI4Path-Lab/Hmodel/blob/bd1ce4de9bf0fd6cf687251e1f2c0a466c2a6dd2/morph_gene_aligned_full3.py#L90-L117)｜[训练周期](https://github.com/AI4Path-Lab/Hmodel/blob/bd1ce4de9bf0fd6cf687251e1f2c0a466c2a6dd2/morph_gene_aligned_full3.py#L348-L375)。
4. **正文的 46 节点图、26 节点消融与归档两份形态程序的 50 维头数分属三种尺寸。** 归档程序按节点文件长度建立方阵，再与固定 50 维预测向量直接相乘。合成的 50×50 正控通过，两份原函数的 46×46、26×26 替换均触发尺寸错误。作者归档的消融 CSV 有 **26** 个惟一数据行。[原刊](https://www.nature.com/articles/s41392-026-03051-2)｜[消融清单](https://github.com/AI4Path-Lab/Hmodel/blob/bd1ce4de9bf0fd6cf687251e1f2c0a466c2a6dd2/25ablation.csv)｜[图损失](https://github.com/AI4Path-Lab/Hmodel/blob/bd1ce4de9bf0fd6cf687251e1f2c0a466c2a6dd2/morph_gene_aligned_full3.py#L270-L282)。

## 复算及源文对应

**原刊版本。** Leyva 等，*Signal Transduction and Targeted Therapy* 2026；11:433，[DOI 10.1038/s41392-026-03051-2](https://www.nature.com/articles/s41392-026-03051-2)，作者 Data Availability 明示 [Hmodel 仓库](https://github.com/AI4Path-Lab/Hmodel)。审计冻结 `bd1ce4de9bf0fd6cf687251e1f2c0a466c2a6dd2`，这是 2026-07-07 的作者公开版本，正式论文在 2026-10-06 发表。正文给 Stage 2 的 200 特征筛查、Stage 3 的 50 特征优化；归档包装器从 200 个候选起跑，主脚本的两个搜索阶段称 stage1/stage2，第二阶段固定 50 个候选。其随机种子 **1337** 在补件与归档调用中均明示，是复跑参数。补件 Stage 3 所述“训练折内重建”与程序的边权入口吻合；测试选择节点是另一层。

**验证数据流。** 对每折 `f`，记训练拟出的候选为 A、B，公开程序令 `winner[f]=argmax(AUC_TEST[f,A], AUC_TEST[f,B])`，继而对五个获胜者再次取最大，保存同一个 TEST 值作为全局最优成绩。边权入口收到各折 TRAIN 局部数据，但五个节点文件都继承全局列表。脚本逐行锚点见 [来源清单](sources.json)。可复算例仅建 10 个合成位置、两套虚构节点、各折两项固定测试分值；第一、第二次间只改第二折的 TEST 标签。程序验证器取原文件已审核的函数和控制分支，在内存拦截输出，逐折检查真实 AST 分支、输出名和训练边输入。另保留按 VAL 选轮、正式 TEST 后评的形态版本为隔离对照。

**原文聚合正控。** 高置信配对比较的 176 个样本中，96 个 Basal-like，80 个 Classical。用所有整数四格枚举，原/扩展/短版的 TP/FN/TN/FP 分别唯一对应 **78/18/59/21**、**78/18/42/38**、**74/22/59/21**，复得三组刊载准确率、灵敏度、特异度、平衡准确率。归档形态代码以 Basal-like 为阳性，与这三组四格同口径；转录组包装器的默认阳性类别是 Classical。跨模态对读灵敏度和特异度时应携带该类方向。

按标准渐近 Cochran Q、三模型共同配对及同一个二元判定，令三列正确数为 `sᵢ`，病例中三模型的判对判错发生不一致的行数为 `m`，可得 `Q=[3Σsᵢ²−(Σsᵢ)²]/m`，其自由度为2。刊载灵敏度 P=.449 与准确率 P=.0027 对应的 `m` 分别唯一为 **20**、**40**；因按真实亚型拆行，另一组的 `m` 即 **20**，特异度 Q 的上尾 P 为 **5.30×10⁻⁷**，符合原文 P<.001。分别有147和5个汇总配对构型满足公开限制。这个正控检验刊载配对结果的内部算术，不恢复任何记录。

补件给 797 例总体及 188 例高置信，正文两类配对共 **537**（176高、361低）；按互补区间计，当前聚合与总体相差 **12 高置信、248 其余**。形态图主要结果是高置信亚组，真实病例分折和两个排除阶段仍需分别核对；论文也单独报告了低置信组表现与 DeLong 排名比较。另用两个人工反向量复得归档允许负相关权重，并使同一二节点二次型为 −4；把边权反号即 +4，是独立的计算对照。

**运行。** `python3 verify.py | cmp - results.json` 离线复算；`python3 verify.py --online | cmp - results.json` 在线验证原刊 XML、补件和锁定作者代码，再执行上述人工对照（需 NumPy、Pandas）。`--raw-dir DIR` 支持以相同文件名从本地读取发布件。参见 [结果](results.json) 和 [查重](prior-checks.md)。

## 解释边界

以上确定公开程序的选择流、阈值和可直接运行的尺寸，不据此替代作者未公开的运行记录。原刊列出的某一个固定阶段的五折平均 AUC，与公开脚本挑出的全局最高 TEST AUC 是不同字段。真实 RNA 折与形态折的病例对应、实际选模配置与预测值未公开；只有同供者信息传入同一声称留出的形态评估时，才可把上游选择传播到该折的真实表现。形态VAL选轮和固定阈值不应与转录组重新定阈混写。手工改头数、图矩阵重排或补零可以改变可运行条件；没有由负权重合成对照推断真实图边、效应幅度、病例同源或研究意图。
