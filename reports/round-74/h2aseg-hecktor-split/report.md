# R74｜H2ASeg：HECKTOR 2022 按名排序的历史分区，与随机分区措辞

## 可核事实

1. **论文把 HECKTOR 的 524 个病例写为来自九个中心、随机按 6∶2∶2 分区；组织方表1的 524 是七中心训练部分。** 官方盲测另列 **359** 例、三个中心，MDA 同时出现在官方训练和测试，合起来才是九中心。作者 2024 年公开训练代码用三个文件列表分别按文件名排序，在 **60%、80%** 的整数下标切出训练和验证；训练批次随后才启用打乱。用独立发布的完整 524 例训练池公开五折索引重放，此方案的前 **314** 例训练中 MDA 占 **0**，接下来的 **105** 例选模验证中 MDA 占 **93**、HMR 占 **12**，按论文比例补足的最后 **105** 个位置全部来自 MDA。[论文 §3.1、表1](https://papers.miccai.org/miccai-2024/paper/0500_paper.pdf#page=6)｜[组织方表1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10171217/#T1)｜[2024 历史代码](https://github.com/JinPLu/H2ASeg/blob/8e6caea17ef1824211fcec033bf17b0a951eb55f/train.py#L43-L78)｜[切片处](https://github.com/JinPLu/H2ASeg/blob/8e6caea17ef1824211fcec033bf17b0a951eb55f/train.py#L127-L154)
2. **该历史代码的中间 105 例用于设定最佳验证检查点；其中的局部预测由标注引导取块。** 验证转换先由 PET 取前景，再由 `seg` 以 1∶1 正负采样两块；验证时把所有前景标签映射为同一类，按 Dice 保存最佳权重。论文表1给 HECKTOR Dice **59.69±6.14%**、HD95 **131.92±21.78**，并称四次实验取平均。[历史验证转换](https://github.com/JinPLu/H2ASeg/blob/8e6caea17ef1824211fcec033bf17b0a951eb55f/train.py#L109-L124)｜[选模](https://github.com/JinPLu/H2ASeg/blob/8e6caea17ef1824211fcec033bf17b0a951eb55f/train.py#L260-L288)
3. **AutoPET 的 1,014 次检查属于 900 位个体，其中 81 人有多个检查；30 人在不同检查有不同的源分类。** 原 TCIA 公开索引以检查计有 **513** 阴性、**188** 黑色素瘤、**168** 肺癌、**145** 淋巴瘤。若用 608/203/203 个检查做均匀随机划分且省略患者约束，训练—测试预计共享 **25.066** 人；论文明确写 AutoPET 先确保同一人各检查在训练与测试间分开。[TCIA 数据和公开 CSV](https://wiki.cancerimagingarchive.net/pages/viewpage.action?pageId=93258287)｜[聚合复算](results.json)

## 复验与正、反对照

- [H2ASeg 正式 DOI](https://doi.org/10.1007/978-3-031-72111-3_30)，Lu 等，哈尔滨工业大学（深圳）团队。MICCAI 提供的公开论文 PDF（审核快照 SHA-256 `1368b51d86813fe84863143f70b14b92903f0003661016bc2482860ce3e9f2b2`）。论文官方页将该 GitHub仓库列为开源入口。历史提交 <code>8e6caea17ef1824211fcec033bf17b0a951eb55f</code> 是发表前的公开版本。
- [独立 MIC-DKFZ 公共模型档](https://huggingface.co/MIC-DKFZ/nnUNet_hecktor2022/tree/dfa82e1d889d95d90f484abd30793895a53c7f15) 仅取目录文件名，五个验证折分别 **105、105、105、105、104**，合并恰好 **524** 个互异键，逐中心覆盖数与官方出版表相同。我们未下载任何图像、掩膜或模型权重。等概率抽取 105 例、全部来自 198 例 MDA 的简单超几何对照为 **3.67×10⁻⁵⁵**；它只校准固定字典序划分与本题的均匀抽样有何差别。
- 2026 年 [新版](https://github.com/JinPLu/H2ASeg/blob/8d9ad6b8c1471fabda4242f0ef79c9263dc7496e/utils/data.py#L347-L423) 支持带分组的明确清单、检查组跨折，并提供带种子的洗牌模式。新版的安全校验和历史默认固定排序各自成立。
- [脚本](verify-h2a.py) 执行 `python3 verify-h2a.py | cmp - results.json`，从固定版本公开路径及 TCIA 的 CC BY 4.0 CSV 冷读。病例键和中心的拼接只在内存，输出为聚合。对重复检查的反对照，用患者有 \(m\) 次检查时训练与测试至少各取一次的超几何容斥式，按官方检查次数分布相加。2026-12-19 UTC 按精确 DOI、题名、H2ASeg、HECKTOR 和 split/勘误/PubPeer/Blacklight/Metascience Observatory 及 `enaiq/med` 检索，当前索引下未见同一中心重放统计；较新的仓库说明已经公开历史排序与可选改进。

## 解释边界

最后 105 是历史排序加上发表的 6∶2∶2 规则所给的条件性尾段，历史 `train.py` 只直接消费前两段。公开 GitHub 快照、第三方索引和论文点估计不能证明原作者四次运行实际用的病例名单；也不证明在实际测试调用了标签引导验证裁剪。AutoPET 的 25.066 是无约束随机反事实，不能反推论文实际有跨折重叠。截取或排序后的患者、机构与成像方案必须和论文原运行日志核对，才可归因性能差异。
