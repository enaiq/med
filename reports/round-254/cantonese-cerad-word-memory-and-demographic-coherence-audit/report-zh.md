# 香港粤语 CERAD 词表记忆：显著性星号与常模汇总

## 已核对的刊载差异

1. **词表记忆（J4）的教育回归标为 P<.0001，表列 B=4.81、SE=1.28。** 表3教育列同时印标准化系数 **.44** 并带三星；表脚为三星给出 **P<.0001**。在同一普通线性模型的系数检验下，给全部印值两位小数的舍入宽度，并放宽至187个自由度，双侧 **P>0.0002135**、单侧 **P>0.0001067**。[原刊印页1579，表3和表脚][p5]
2. **表1年龄、受教育年数的总列，与男女分列按人数合并的结果各有两个分离区间。** 表头为男性 **84名**、女性 **103名**。年龄两列 **76.18、77.22** 加权得 **76.752834**，总列印 **76.95**；受教育年数 **5.39、3.42** 加权得 **4.304920**，总列印 **4.03**。计入两位小数舍入后，相应两套区间仍相隔约 **0.187166、0.264920** 年。[原刊印页1577，表1][p3]

## 依据与正对照

Liu 等2011年 *International Psychogeriatrics* 将粤语版 CERAD-NAB 用于香港社区 **187名60–94岁健康成人**，属于初步参考常模；本报告只核词表记忆 J4 的公开回归汇总，以及同人群的人数和均值。期刊正式摘要及香港理工大学的公开馆藏确认论文与版本。[期刊正式入口][pub]；[香港理工大学馆藏][uni]

- **表3的比较条件。** 该表将 B 定义为回归系数，SE(B) 定义为它的标准误。按纸面值，教育项 `|B/SE|` 为 **3.757813**；给两值末位留足舍入宽度后，上界为 **3.776471**。若模型含表列三项和截距并用足187人，实际残差自由度为183。以此自由度对两项一星结果作同表正对照：J4年龄双侧 **P=0.036346**、性别双侧 **P=0.025513**，均与表脚一星的 **P<.05** 相容。[原刊印页1576，统计方法][p2]；[印页1579，表3][p5]
- **人数对照。** 男女两栏相加为187；按年龄档计数相加为187，按受教育档计数相加也为187。加权核查以这个共同总数及各组等权均值为口径。[原刊印页1577，表1][p3]

`node verify.js | diff - results.json` 可离线复算；附[刊载汇总](inputs.json)、[出处定位](sources.json)及[去重记录](prior-checks.json)。

[pub]: https://www.cambridge.org/core/journals/international-psychogeriatrics/article/abs/effects-of-age-education-and-gender-in-the-consortium-to-establish-a-registry-for-the-alzheimers-disease-ceradneuropsychological-assessment-battery-for-cantonesespeaking-chinese-elders/42DFEC0E3274C3CCF063123457E83914
[uni]: https://research.polyu.edu.hk/en/publications/effects-of-age-education-and-gender-in-the-consortium-to-establis/
[p2]: https://ira.lib.polyu.edu.hk/bitstream/10397/7036/1/Liu_CERAD_Cantonese-Speaking_Elders.pdf#page=2
[p3]: https://ira.lib.polyu.edu.hk/bitstream/10397/7036/1/Liu_CERAD_Cantonese-Speaking_Elders.pdf#page=3
[p5]: https://ira.lib.polyu.edu.hk/bitstream/10397/7036/1/Liu_CERAD_Cantonese-Speaking_Elders.pdf#page=5

## 边界

回归复算适用于系数、标准误与星号均指向同一次普通线性模型中同一系数检验；逐步模型另一阶段的进入检验或其他统计量需要独立出处。均值合并适用于男女分列覆盖同一总体、无分列缺失或额外抽样权重。核查只报告可复算的刊载字段；有限检索未见已披露的同字段差异，不能保证首发，也不据此认定原始记录、意图或临床表现。
