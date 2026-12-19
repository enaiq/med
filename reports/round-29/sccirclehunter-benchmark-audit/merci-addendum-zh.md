# scCirclehunter 附录：MERCI 的零超越、排序并列及显著性阈值

## 核实结果

1. **公开 MERCI 函数默认每个阈值做 1,000 次置换。** scCirclehunter 将 RCM>1 标为经验 P<0.0001；在冻结的实现中，RCM>1 等价于观测交集大于全部置换交集，原始比例为 0/1,000 时，有限置换的加一 P 为 **1/1,001≈0.000999**。原 MERCI 论文描述的是 10,000 次，而采用 10,000 次时加一值为 **1/10,001≈0.00009999**。[目标论文方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC12686523/pdf/#page=15) · [原 MERCI 论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10568073/) · [冻结函数](https://github.com/shyhihihi/MERCI/blob/79e105aaf13159bee325c3ceceb6ee679e430341/MERCI/R/CellNumber_test.r#L13-L39)
2. **公开实现的前列交集可随并列细胞的输入次序改变。** 在 101 条合成记录、每个评分的 6 条高分记录彼此分离的对照中，20% 截点实际取 21 条；保持两表同一行序时交集为 **15**，只反转第二表行序时为 **0**，评分及键的配对保持原值。程序的随机秩零分布在这两个交集处分别给出精确上尾 **6.5191×10⁻⁹** 与 **1**。[受体预测代码](https://github.com/shyhihihi/MERCI/blob/79e105aaf13159bee325c3ceceb6ee679e430341/MERCI/R/MERCI_ReceiverPre.r#L13-L39) · [随机秩代码](https://github.com/shyhihihi/MERCI/blob/79e105aaf13159bee325c3ceceb6ee679e430341/MERCI/R/Random_perfs_test.r#L11-L36) · [R 排序文档](https://stat.ethz.ch/R-manual/R-patched/library/base/html/sort.html)

## 最小复算

令每组名单长度为 k、共有 N 条记录、两名单交集为 X。冻结版本分别对 1…N 生成两个无放回排列，截取各自前 k 项，k 按 R 默认分位数再向上取整。因此置换基准为两个独立的均匀 k 子集；给定第一份名单，P(X=x)=C(k,x)C(N−k,k−x)/C(N,k)。用整数二项式系数求上尾，无需种子。N=8、k=2 的手工对照给出 P(X≥1)=13/28、P(X≥2)=1/28。

实测端对带键数值执行稳定降序排序，再按固定 k 截断；截断穿过并列组时保留各表原顺序。合成对照令第一评分的最先六条、第二评分的最后六条为高分，其余各自在同一低分并列组。交换一张表的行序保持行名、数值及高分集合；改变的是并列截断。作为极端对照，两个全并列、同序输入的交集为 21，独立唯一秩基准对该交集给出 3.8792×10⁻²²。

[源文件版本与散列](merci-sources.json) · [复算输出](merci-results.json)。Python 3.10+ 运行 `python verify_merci.py | cmp - merci-results.json`；本地原件方式为 `python verify_merci.py --source-dir /path/to/frozen-sources | cmp - merci-results.json`。

## 证据边界

scCirclehunter 的方法段未列出此函数调用的 B；默认 1,000 与原 MERCI 论文的 10,000 都不等同于其历史运行次数。原代码把零超越直接记作经验比例 0，所以此处区分经验比例、加一置换 P 值和无限次置换的真实尾概率。前述数值针对单一截点；目标论文在十个截点内选最大 RCM，0.0001 不能据此解释为整个选择过程的已校正 P。并列复算是合成压力测试；没有该病例的两份输入秩表，无法估计图 7a、图 S11a 中实际并列多少、方向或效应规模。
