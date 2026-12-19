# 附录：PROGPATH 的 SR-CRC 时间字段和五年风险集

## 可复核发现

1. **PROGPATH 的 423 条 SR-CRC 与 SurGen 原档案逐病例和切片文件名全部对上。** 原档案共 427 条，匹配病例均有明确 0/1 五年状态。原档癌因死亡标记中的 **93** 个癌因死亡与验证示例 status=1 相符；同一验证表还包含 **66** 个其他死亡记录及 **264** 个原档案 Alive 记录，后二者均作该终点的删失。
2. **264 个 Alive 全在第 1,825 天删失；159 个有数值死亡日的记录保留其原日数，其中 9 个超过第 1,825 天。** 原档日数统一除以 30 后与示例时长全部吻合。第 1,825 天后风险集的 9 条均为原档提供了死亡日期的记录，其后含 1 个目标事件。按这个随访向量独立复算的全队列 KM 值在第 1,825 天为 **76.60773%**，最后观测时为 **61.28618%**。
3. **应用统一 1,825 天截尾后，示例有 92 个目标事件和 32,261 个可比对；原口径是 93 个事件和 32,265 对。** 1,826 或 1,827 天得到同样分母。公开 C-index **0.7765380443204711** 在原口径的整数／半整数评分格点上，统一截尾口径下则落在相邻格点之间。

## 来源和映射

- 原论文 [Yuan 等，PROGPATH](https://www.nature.com/articles/s41392-025-02374-w)，Methods 的 Data sources 将 University of St Andrews CRC 的生存终点描述为 DSS。
- 可公开复算的 [SurGen 原始 SR386 标签表](https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/285/S-BIAD1285/Files/SR386_labels_v02.csv)（EMBL-EBI [S-BIAD1285](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD1285)）；[SurGen 原刊](https://doi.org/10.1093/gigascience/giaf086)及[原作者的数据说明](https://github.com/CraigMyles/SurGen-Dataset)将此队列作为有五年随访标签的子集开放。
- PROGPATH 稳定公开版本 [b975762](https://github.com/Valeyards/ProgPath/tree/b975762e8c06dfca9f651d272fca0bc98e5d3a22)，取 [csvs/sr_crc.csv](https://github.com/Valeyards/ProgPath/blob/b975762e8c06dfca9f651d272fca0bc98e5d3a22/csvs/sr_crc.csv) 的汇总复算，与同版本 [README 行 129](https://github.com/Valeyards/ProgPath/blob/b975762e8c06dfca9f651d272fca0bc98e5d3a22/README.md#L129)的全精度 C 核对。

用原档 case_id 与示例 patient_id 作整数连接，再核原切片文件和示例特征文件去扩展名后的名字。在 423 个交集上，年龄、性别映射、折叠亚分期后的整数分期也均吻合。源档的 crc_primary_cause_of_death 为 1 时归入癌因事件；其他原档死亡在记录日删失，Alive 在 1,825 天删失。未入示例的 4 条源记录只保留数量。

统一五年规则只把超过预定终止日的记录截到当日并对相应事件行政删失。普通 Harrell C-index 分子由一致顺序对数加半数并列构成；给定可比对总数，报告的全精度 C 决定它能否处于该有理格点。备注：截尾会变更格点，单凭格点差无法推算模型 C 实际变化。其对固定分期参照的影响很小：0.68162095→0.68159697。脚本另用合成的事件—删失同时点对照验证计数规则。

## 复算

[文件版本和公开地址](surgen-sources.json)锁定两份 CSV SHA-256；[结果](surgen-results.json)只含聚合数。Python 3 可直接运行：

    python verify_surgen.py > rerun.json
    cmp surgen-results.json rerun.json

可选 --source-dir 用冻结本地原件，命名见 sources 文件。

## 范围

本文识别的是一个公开外验示例的实际事件和时间编码。PROGPATH 文未把 SR 终点明示为固定五年分析，SurGen 原档的五年描述与可用的更长期死亡日数是两项不同事实。尾部 KM 是对同一标签向量的全队列复算，非原刊按预测组绘制的曲线；随访日齐全的原始生存资料才可验证第 1,825 天后的风险集代表性。本文不评价其余 16 个外验、不公开逐人连接，也不推断作者动机。
