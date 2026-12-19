# R74｜MA3DSeg：公开 PET 分割的发布入口、重复验证图与表内排名

## 可核事实

1. **三套论文数据的公开命令与同一提交的运行参数分支提供两种名单。** Jiang 等 [论文](https://www.nature.com/articles/s41598-025-25092-3) 的 Data Availability 链接作者仓库。该仓库在 `1aab1f1b87f2997b6d3add44fc304a3936dacc77` 的教程分别给 ECPC-IDS、HECKTOR 2022、AutoPET 传入 `feta`、`flare`、`amos`；模型参数三套都是 `MA3DSeg`。相同提交的数据入口只有 `lbt` 可设定类别数，三个训练、微调、推理主入口都只识别另外五个模型选项。README 的同名标题链接到 `arXiv:2209.15076`，该编号的原题名是 Lee 等的 3D UX-Net。[训练说明](https://github.com/Lincen811/MA3DSeg/blob/1aab1f1b87f2997b6d3add44fc304a3936dacc77/TRAINING.md#L6-L46)｜[数据入口](https://github.com/Lincen811/MA3DSeg/blob/1aab1f1b87f2997b6d3add44fc304a3936dacc77/load_datasets_transforms.py#L36-L80)｜[在先 arXiv](https://arxiv.org/abs/2209.15076)
2. **作者仓库的 LBT2024 演示，5 张推理输入全部与选模验证输入具有相同的版本对象及文件大小。** 冻结树内有 **130** 张训练图、**16** 张验证图、**5** 张推理图；这 5 张均在验证目录有配对的标签文件，公开输出各有一份对应预测。训练与验证、训练与推理的 blob 交集分别为 **0、0**。发布推理入口默认读该演示的 `imagesTs`；训练时的 `imagesVal` 与 `labelsVal` 用于比较并保存最佳 Dice 检查点。演示配置把输入写为 **CT**，名称为 **Mcl**。[固定目录](https://github.com/Lincen811/MA3DSeg/tree/1aab1f1b87f2997b6d3add44fc304a3936dacc77/LBT2024)｜[训练选模](https://github.com/Lincen811/MA3DSeg/blob/1aab1f1b87f2997b6d3add44fc304a3936dacc77/main_train.py#L216-L230)｜[聚合台账](results.json)
3. **论文表3的 AutoPET 最佳对照 Dice 为 Swin-UNETR .714，MA3DSeg 为 .723，差 .009。** 正文以 3D UX-Net `.708` 作为第二名，且 .711 的 ISA-Net 也位于它之前。正文说 AutoPET RVD 较最优值低 1.2%，表3中 MA3DSeg **.328** 比最优对照 MEFN **.316** 高 **.012**。表2 HECKTOR 的 MA3DSeg .812、MEFN .810，相差 **.002**；与 3D UX-Net .807 的差值为 **.005**。论文表1明确用切片为分区单位，验证切片三库各为 **240、515、437**。[出版社原 PDF，页7–10](https://www.nature.com/articles/s41598-025-25092-3.pdf#page=7)｜[PMC 正文表2、3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12594807/)
4. **演示训练入口把每次累积 Dice 的平均再平均。** 在 16 个等量、有效的批次中，第一个批次权重 **21.1296%**，最后一个 **0.390625%**。同一组五个 1、十一个 0 逐批输入，常规均值 **.3125**，把五个 1 放在最前或最后，仓库选模聚合口径分别输出 **.65544、.06441**。实现确将背景纳入选模 Dice。[训练验证循环](https://github.com/Lincen811/MA3DSeg/blob/1aab1f1b87f2997b6d3add44fc304a3936dacc77/main_train.py#L161-L189)｜[选模 Dice 设置](https://github.com/Lincen811/MA3DSeg/blob/1aab1f1b87f2997b6d3add44fc304a3936dacc77/main_train.py#L250-L255)｜[MONAI 累积与归约 API](https://github.com/Project-MONAI/MONAI/blob/0.9.0/monai/metrics/meandice.py)

## 复验与来源

- `python3 verify-ma3.py | cmp - results.json`；脚本获取固定版本 Git 索引与文本，静态解析参数/分支，读取二进制对象的仓库索引摘要，同时复算原表转录。这里只发布聚合，原影像、病例码、逐例匹配表、模型权重均留在上游。
- 出版 PDF（`https://www.nature.com/articles/s41598-025-25092-3.pdf`）核验时 SHA-256：`85ad31c2c9d5cf909902472936184dc36482d10f46895305c01504fa29cf7d3b`。主张的包与 3D UX-Net [在先代码](https://github.com/MASILab/3DUX-Net/tree/14ea46b7b4c4980b46aba066aaaa24b1d9c1bb0d) 有 311 个同路径同 blob 对照，其中三个旧配置 JSON 对应 AMOS、FLARE、FeTA，两个带下划线的旧示意图同份；另两个署名图名的 blob 不同。作者对使用在先实现有致谢。
- 累计的边界：若逐批 Dice 为 \(d_i\) 且批次等大、皆参与同一归约，则第 \(i\) 批权重为 \(n^{-1}\sum_{j=i}^{n}j^{-1}\)。代码示例中将每个已累积的归约值加入队列，在一个验证周期结尾求均值。合成例用于辨别聚合口径。
- 2026-12-19 UTC 按精确 DOI、题名、MA3DSeg/LBT2024 加 correction、corrigendum、retraction、PubPeer、Blacklight、Metascience Observatory 及 `enaiq/med` 检索，当前索引下未见相同的文—代码分支与表3复算记录。R55 的子宫内膜来源审计是另一论文与另一原始模态。

## 解释边界

LBT2024 是作者库里独立标识的示范目录；仓库证据没有把该目录与论文三套 PET 数据之一或正式 Table 2/3 的某次运行对应。未据此认定论文有同病例跨折，也未把 README 链接、在先代码延用或同一演示图的多用途认定为研究不端。论文的实验环境可能采用未发布实现；表1的切片数量不足以恢复病人名单。批次权重演示不是对论文报告 Dice 的重算，重复调参数据上的输出也不是独立性能评估。
