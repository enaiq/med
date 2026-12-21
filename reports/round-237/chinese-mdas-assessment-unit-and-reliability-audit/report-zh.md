# 中文 MDAS：谵妄评估的分母单位、阈值记录与信度栏

## 首要观察

1. **上海中文 MDAS 验证实际纳入 82 人，原刊在阈值 7.5 段把 CAM 阳性 47、阴性 199 称作患者。** 表3四格合计 **246=82×3**，阳性 **47=17+17+13**，等于三个时点的刊载阳性数之和；至少一次 CAM 阳性的人数另报为 **21/82**。[Shi、Wu 等，Characteristics of participants、阈值结果和表3](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2014.00297/full)
2. **同一阈值 7.5，原刊 ROC 纯文字图注印敏感性／特异性 .905/.984，表3印 .957/.980。** 表3四格复算 **45/47=.95745、195/199=.97990**；若以至少一次阳性的 21 人及其余 61 人作两个分母，图注两率分别与 **19/21=.90476、60/61=.98361** 相容。[Shi、Wu 等，阈值结果、纯文字说明和表3](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2014.00297/full)
3. **上海同刊正文把删一项后的 α 范围写为 .899–.913，表2原列范围为 .890–.913。** 三格 **.892、.892、.890** 均低于正文下界；全量表 α 另报 **.910**。[Shi、Wu 等，Reliability and validity 和表2](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2014.00297/full)

## 82 人与 246 格的对位

原刊纳入年龄至少 65 岁的髋部术后成人，将第 1、2、4 日的 CAM 结果用于阈值分析。三个时点阳性数为 17、17、13，按每时点 82 为分母，阴性数对应 65、65、69。两列之和恰为表3的 **47 与 199**；正文及表注用“patients”称这些数。[Shi、Wu 等，Methods；Results 和表3](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2014.00297/full)

同表四格为真阳 45、假阴 2、假阳 4、真阴 195。它们同时把敏感性、特异性、阳性预测值、阴性预测值、准确率和普通一致性 κ 复算到刊值：**.957、.980、.918、.990、97.6%、.922**。另以同一 47/199 分母去读文字图注，三位印数 .905 和 .984 的计数区间分别是 **42.5115–42.5585** 和 **195.7165–195.9155**，各夹在相邻整数之间。以 21/61 作为条件分母时得到上述两个唯一候选。这是不同分析单位的公开数值对位。[Shi、Wu 等，阈值结果、表3及ROC说明文字](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2014.00297/full)

## 国内实引和量表名称

《中国医药导报》尹杨等 2025 年研究纳入 **284 位 ≥60 岁**的新疆老年颈椎术后成人。其 §1.2.5–1.2.6 把 CAM 用于诊断、MDAS 总分用于严重程度描述。刊载 MDAS 总分中位数及四分位数为 **5（4，8）**，并另报 **62/284（21.8%）** 的谵妄计数。这是两个报告字段。[尹等，§1.1、§1.2.5–1.2.6及§2.1–2.2](https://www.zgyydb.ac.cn/zgyydb/article/html/202525010)

尹等 §1.2.6 把英文全称写作 **memory delirium assessment scale**，直接引［18］的吴宇洁、石中永、王美娟等《记忆谵妄评定量表中文版测评老年术后患者的效度和信度》，《中国心理卫生杂志》2014;28(12):937–941。2016 年正式共识［16］给这条书目 DOI **10.3969/j.issn.1000-6729.2014.12.011**，英文题名展开为 **Memorial Delirium Assessment Scale**。上海英文发表也用 **Memorial**，其 DOI 为 **10.3389/fnagi.2014.00297**。因此可分别定位正式英文名称与尹等实际引的中文刊篇。[尹等，§1.2.6及［18］](https://www.zgyydb.ac.cn/zgyydb/article/html/202525010)；[《中华老年医学杂志》2016 共识，［16］](https://cmab.yiigle.com/uploads/guide_html/%E8%80%81%E5%B9%B4%E6%82%A3%E8%80%85%E6%9C%AF%E5%90%8E%E8%B0%B5%E5%A6%84%E9%98%B2%E6%B2%BB%E4%B8%AD%E5%9B%BD%E4%B8%93%E5%AE%B6%E5%85%B1%E8%AF%86.html)；[上海英文原刊](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2014.00297/full)

## 复核与证据边界

运行 `node verify.js | diff - results.json`。见[聚合输入](inputs.json)、[正式出处及定位](sources.json)和[查重记录](prior-checks.json)。

21/61 的候选以同一个体层参照、等权且完整的二分类和就近舍入为条件；它不识别原作者实际所用的合并、均值或拟合口径。82×3 的对应描述计数单位，不把各时点评估当作互相独立，也不恢复任何个人记录。两篇 2014 年文献按各自的正式书目分开，未用作者姓名重合认定来源队列相同。本文核刊载数值和文字，不推断动机、研究过程或临床阈值用途；查重受公开索引覆盖限制。
