# 成人原发喉软骨肉瘤：SEER 整岁字段与刊载中位数

## 核实事项

1. **143 名成年患者的年龄中位数刊为 61.7 岁。** Dubal 等在摘要、结果正文和表 II 均以“中位数”标记 61.7；表 II 另列均值 61.4 岁、范围 32–88 岁。同期 NCI 手册将诊断年龄定义为已满岁数；用这一整岁字段计算普通样本中位数，奇数样本只能落在整数点，偶数样本落在整数或半整数点。61.7 的一位小数舍入区间与这些格点分离。[正式作者摘要](https://pubmed.ncbi.nlm.nih.gov/24474667/)；[刊载表 II](https://bookcafe.yuntsg.com/ueditor/jsp/upload/file/20220804/1659574979771068856.pdf#page=2)；[NCI 2010 手册](https://seer.cancer.gov/archive/manuals/2010/SPCSM_2010_maindoc.pdf#page=39)。
2. **分箱总数与中位顺位闭合。** 表 II 从低到高六个非空年龄箱的人数为 5、13、35、46、32、12，合计 143；60 岁以下为 53 人、69 岁及以下为 99 人。全组的第 72 顺位在 60–69 岁箱。[刊载表 II](https://bookcafe.yuntsg.com/ueditor/jsp/upload/file/20220804/1659574979771068856.pdf#page=2)。

## 出处与复算

- **登记库原刊。** Dubal 等，*The Laryngoscope*，2014，DOI `10.1002/lary.24618`。方法列 SEER 18、1973–2010 年及 SEER*Stat 8.1.2；摘要和正式刊版结果标中位 61.7，印刷第 1878 页表 II 逐项列明均值、中位数和年龄组。男 109、女 34 人合计 143，作为同表总量正控。[刊版](https://bookcafe.yuntsg.com/ueditor/jsp/upload/file/20220804/1659574979771068856.pdf#page=2)。
- **同期字段。** [2010 年 SEER 编码手册第 32 印页](https://seer.cancer.gov/archive/manuals/2010/SPCSM_2010_maindoc.pdf#page=39)记按已满岁数录入；[Nov 2011 SEER*Stat 变量字典](https://seer.cancer.gov/data-software/documentation/seerstat/nov2011/seerstat-variable-dictionary-nov2011.pdf#page=16)的 Age at Diagnosis 记为三位的单岁字段。将一位小数 61.7 允许任一半末位端点，保守区间仍为 [61.65, 61.75]，相邻半整数为 61.5 和 62.0。全样本的奇数中位顺位进一步限于 60–69 箱中的整数。
- **国内独立位置对照。** 《中国耳鼻咽喉头颈外科》2018 年刊北京同仁医院杨征等《喉部软骨肉瘤临床分析》，摘要为 1989 年 1 月至 2015 年 12 月的 5 名喉软骨肉瘤研究对象，并以成人病种作结论。该篇仅用于给出国内对同一原发部位的独立发表位置。[期刊正式摘要](https://www.entbjb.com/CN/Y2018/V25/I8/432)。

运行 `python3 verify.py` 可对照 [results.json](results.json)。数据口径及公开查重见 [sources.json](sources.json) 与 [prior-checks.json](prior-checks.json)。

## 证据边界

格点关系只适用于用该整岁变量直接取普通样本中位数，包括完整样本或整数年龄子样本。加权方法、年龄分箱插值、连续年龄链接或其他未经说明的统计定义可以有不同结果；本核查不反推实际中位数。国内五人系列与 SEER 系列分别登记，仅作病种与部位对照。公开检索范围外仍可能有先例。本报告不判断动机、患者结局或临床决策。
