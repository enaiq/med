# SRPS 附录：公开折外概率的进位与 C-index 复算

## 核实结果

1. **公开概率字段在概率 1.00 时发生进位。** Jiang→Gao 归档的 50 份折文件、2,600 条按模型及随机种子重复计的折外记录中，参照 DNN 的 **448/1,300** 条、SRPS 的 **60/1,300** 条出现该边界。将同一记录的亚型标签与三个边界代码对照，可恢复三类概率的百分制整数。[冻结输出源码](https://github.com/PHOENIXcenter/SRPS/blob/804e7a0cb01b77af7744cd9b7351066a4deed252/scripts_py/evaluating.py#L58-L72) · [作者数据入口](https://drive.google.com/file/d/1pe9SorTIExJqCO0XQOpgp3ZUkgmAkG97/view?usp=sharing)
2. **Gao OS 的两种解码产生不同的模型比较。** 修复边界后，档案量化值的五种子平均 C-index 为 DNN **0.66844**、SRPS **0.66845**；沿发布比较函数的首位夹取规则再按普通三位拆分，分别为 **0.61844** 与 **0.66220**。排序分数采用论文给出的 S-I 概率减 S-III 概率。[刊文方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC13005944/pdf/#page=6) · [边界夹取](https://github.com/PHOENIXcenter/SRPS/blob/804e7a0cb01b77af7744cd9b7351066a4deed252/scripts_py/evaluating.py#L118-L124)

## 校核方法

发布者把三项截断到百分制整数后，以 100 为底拼装到同一 CSV 字段。百分制数 100 超出一位的取值 0–99，因此边界编码 1,000,000、10,000、100 分别对应 S-I、S-II、S-III 的极端情况。后两项若按普通位值读，会被误拆成 (1,0,0)、(0,1,0)；首项若先夹取到 999,999，则拆成 (99,99,99)。三类概率量化值的和应接近 100。用该性质标记边界异常，再以归档标签及代码交叉核验，508 条逐条对应。

| 模型 | 队列 | 按种子重复计的记录 | 进位记录 | 按 S-I／S-II／S-III 分布 |
| --- | --- | ---: | ---: | ---: |
| DNN | Jiang | 505 | 174 | 50／29／95 |
| DNN | Gao | 795 | 274 | 90／64／120 |
| SRPS | Jiang | 505 | 34 | 3／0／31 |
| SRPS | Gao | 795 | 26 | 4／0／22 |

对每个种子拼接五个留出折；对生存可比较的病例对，按得分次序计为一致、相反或并列（并列计半分）。Gao 的 OS 每种子有 7,040 对可比较记录。代码另核两个样本的同向、反向及并列对照，得分分别为 1、0、0.5。[聚合输出](prob-results.json) · [固定输入和校验](prob-sources.json)。

```sh
OPENBLAS_NUM_THREADS=1 python verify_prob.py | cmp - prob-results.json
OPENBLAS_NUM_THREADS=1 python verify_prob.py --source-dir /path/to/frozen-sources | cmp - prob-results.json
```

## 证据边界

分析核实的是作者公开 CSV 的概率编码、对应的量化值以及重算敏感性。未四舍五入的原始概率不能用该字段完整恢复。发布的比较函数虽然夹取首位边界，但其返回结果中没有 C-index 计算；“夹取加普通拆分”在这里是对误读归档的敏感性对照，并非据此认定原论文曾用该算法或其历史图表错误。2,600 为汇总记录数，非不同患者数。补件只输出汇总。
