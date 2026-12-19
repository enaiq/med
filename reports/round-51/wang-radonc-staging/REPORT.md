# R51补证｜口咽癌 III 期字段换用 AJCC8 的条件上界

## 已核事实

**若把公开原表的临床 T、N 沿用至 AJCC8 HPV 阳性口咽癌分期，允许未知 T/N、所有 M、任意随访和同一供者在两档各出现一次，两个 Toronto 源中最多 308 条可属于 III 期。** RADCURE 的 **223** 包括 220 条 T4 或 N3、3 条 T/N 未识别；旧 OPC 的 **85** 均为 T4 或 N3。论文表1的 Toronto 两列记录 III 期 **413**。实际临床 AJCC8 III 需要 T4 或 N3，且 M0；本上界保留所有 M 值。[NCI PDQ 表4](https://www.cancer.gov/types/head-and-neck/hp/adult/oropharyngeal-treatment-pdq)｜[原文表1和开放接入](../wang-radonc-02889/SOURCES.md)｜[公开聚合值](stage-results.json)

## 复算与解释边界

从[主包](../wang-radonc-02889/SOURCES.md)准备开放件，执行 `python3 verify-stage-cap.py input | cmp - stage-results.json`。AJCC7 原表以 T4a/T4b 形式保存的记录在此合并为 T4。这不是患者级 AJCC8 重新分期：如果研究者有原表之外的临床评估、重新读取 T/N，或采用其他分期字段，应明确给出定义与计数。本文只核一项常见的重编码解释能否在来源字段下闭合。
