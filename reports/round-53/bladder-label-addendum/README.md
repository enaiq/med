# R53 补证：GSM340542 的小鼠文本来源

## 已查实的问题

**人膀胱芯片 GSM340542 的当前标题、来源描述、6项样本特征与6项处理描述，与真正的小鼠 RNA-seq 样本 GSM3405421 逐字段完全相同。** 两个编号相差末尾一位 `1`。两个 GEO 单样本原档同时保留各自的物种、实验平台、提交日期和所属系列。人记录在线显示的末次更新日与小鼠记录提交日同为 **2018-09-27**。

| 来源 | [GSM340542，人膀胱芯片](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM340542) | [GSM3405421，小鼠 RNA-seq](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3405421) |
|---|---|---|
| 正式物种字段 | Homo sapiens | Mus musculus |
| 平台 | GPL6102，人表达阵列 | GPL21493，测序平台 |
| 提交年份 | 2008 | 2018 |
| 所属系列 | GSE13507、GSE37815及其超系列 GSE37817 | GSE120595 |
| 正式标题/来源字段 | 小鼠样本1标题和MPP描述 | 同一标题及MPP描述 |
| 样本特征/处理描述 | 6+6条 | 6+6条，逐条相同 |

NCBI 单样本 SOFT 文件的两个 accession、物种、平台和上述四类相同字段由[程序结果](label-conflict-results.json)汇总。补证只发布相同字段计数和公开档案定位。人源原始阵列与先前包括该列的正常黏膜原档独立核查见主报告。

```sh
python3 verify-label-conflict.py --download --cache geo > rerun-label-conflict.json
cmp label-conflict-results.json rerun-label-conflict.json
```

## 边界

字段逐字相同及两 accession 的前缀关系给出了可定位的错配形态；内部写入动作、修订路径和人员归属需要 GEO 的版本记录才能确定。人芯片的原始强度与正式平台信息仍是其材料来源证据。
