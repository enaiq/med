# FOCUS 补充核查：TCGA 肺病理训练与测试的供者交集

## 核实事项

1. **同一 TCGA 供者的不同切片落在同一轮的训练与测试列。** 作者 4/8/16-shot 各十轮中，分别有 **4、6、9 轮** 出现该交集，对应 **3、8、12 名**不重复供者、**6、10、22 次**进入测试的切片。30 个分区均为切片级互斥。全部 **992** 张不同切片，以完整文件名和 [NCI GDC 原始切片文件记录](https://portal.gdc.cancer.gov/) 逐一连接至独立的 `case.submitter_id`；归档字段与切片条码的供者段逐条一致。
2. **按固定预测移除同轮训练供者的测试片，16-shot 从 1,050 次测试出现保留 1,028 次。** 平均普通准确率变动上限 **2.095 个百分点**、均衡准确率上限 **2.053 个百分点**。同期训练或验证同供者的测试出现为 50 次，合并口径与只看训练分别计数。
3. **同一论文另一个 CAMELYON 实验的 16-shot 中，训练和测试共有每轮 3–10 个人工 pN 分组键。** 在公开名单中涉及 10/10 轮、69/900 次测试出现。挑战组织方 [CAMELYON17《Evaluation》](https://camelyon17.grand-challenge.org/Evaluation/) 把五片的 `patient_XXX` 定义为人工组；这里以它作为归档键语义对照，和 TCGA 的真实供者连接分开。

## 计算与来源

[CVPR 出版版](https://openaccess.thecvf.com/content/CVPR2025/html/Guo_FOCUS_Knowledge-enhanced_Adaptive_Visual_Compression_for_Few-shot_Whole_Slide_Image_CVPR_2025_paper.html)，DOI [10.1109/CVPR52734.2025.01453](https://doi.org/10.1109/CVPR52734.2025.01453)，§4.1 页面 15595–15596 陈述切片数据集、十轮抽样及指标；表 1 报告肺癌二分类 FOCUS 16-shot 的 Balanced ACC 为 .898、AUC 为 .972。[作者固定 README](https://github.com/dddavid4real/FOCUS/blob/66c4015d5ba09657f4c8183bc06947faecd5b01f/README.md#L33-L35) 指向正式实验所给切片分区，[肺运行脚本](https://github.com/dddavid4real/FOCUS/blob/66c4015d5ba09657f4c8183bc06947faecd5b01f/LUAD_LUSC.sh#L13-L31) 与 [CAMELYON 运行脚本](https://github.com/dddavid4real/FOCUS/blob/66c4015d5ba09657f4c8183bc06947faecd5b01f/camelyon.sh#L13-L31) 对应两个目录。肺按 [GDC 条码官方文档](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/) 三段前缀核对，并以 NCI `files` API 的 `file_name → cases.submitter_id / project_id` 实际复核。接入手段仅为去扩展名并统一大小写后的完整文件名等值。GDC 当次查询为 3,220 条；每一公开分区键唯一对应一个源供者及 LUAD/LUSC 标签。CAMELYON 按 [挑战原始格式](https://camelyon17.grand-challenge.org/Data/) 识别 `patient_XXX_node_Y`，对另 378 张通用 `slide_…` 键保留为无人工组归属。

| 肺癌设定 | 每轮训练/验证/测试切片 | 训练—测试跨供者轮数 | 不同交集供者（跨轮取并） | 测试片出现碰到同轮训练 | 测试片出现碰到同轮训练或验证 |
|---|---:|---:|---:|---:|---:|
| 4-shot | 8/105/105 | 4/10 | 3 | 6/1050 | 38/1050 |
| 8-shot | 16/105/105 | 6/10 | 8 | 10/1050 | 40/1050 |
| 16-shot | 32/105/105 | 9/10 | 12 | 22/1050 | 50/1050 |

肺癌三档的验证、测试名单在相同轮号逐张相同；每轮测试 54 张 LUAD、51 张 LUSC，十轮测试并集 671 张。16-shot 内逐轮移除数（按 0–9 号）为 **4、1、1、3、5、0、2、1、4、1**。对任何固定预测、测试池原分母 (n)、删除 (m) 张，整池准确率是保留组和被删组准确率的加权平均，变化界为 (m/n)。均衡准确率把每轮两类各自的 (m/n) 等权平均；以上值再跨十轮等权平均。两个界限是确定性敏感度，不是已观测的分数变化。

## 复验

`python3 verify-participants.py > rebuilt.json && cmp rebuilt.json cross-arms-results.json`（仅依赖 Python 3.9+ 标准库；可用 `--cache` 离线指定已下载来源）。原始公开代码 ZIP 为固定提交，脚本从中读取 60 份分区；结果记录每份 SHA256。GDC 动态快照 SHA256 为 `29766fe0a2f3b8114a5f9b0e7036f3af72b833b213cf7d3fedc3524ce0777c72`，通过源 API 查询式与全球唯一病例/切片关系读取，仓库仅保留计数和哈希。2026‑12‑19 UTC 按正式 DOI、完整论文题名、`FOCUS CAMELYON TCGA participant split`、Blacklight、PubPeer 和 Metascience Observatory 检索；在已检索公开材料中未检出这 60 个具体分区的供者记录。

## 证据边界

原论文的任务及指标单位为切片，未声明所有案例均为患者独立测试。公开分区证实患者层交集，属于按切片取样的可验证后果，不是重复使用同一切片；结果也不表明作者训练会议表列时是否另有筛片或病例合并。固定预测删减界限不涵盖按供者重分后重新训练的变化，也不估计真实效应方向。CAMELYON 官方明确提示同一人工分组的五片不能推定来自同一个真实病人；通用切片键的真人关系亦未知。本文是国际 CVPR 会议论文，作者单位包括中国相关机构；本补充不认定科研不端或主观动机。
