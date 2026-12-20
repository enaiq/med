# 第 119 轮补证：TRUCE04 在国内 ADC 共识中的响应分母

## 已核问题

**《临床泌尿外科杂志》2025 年 ADC 共识第 584 页将 19 例与 16 例完全缓解（CR，66.7%）、8 例疾病稳定（SD，33.3%）并列。** 两类共 24 例，且两个公开百分比分别只匹配分母 24；若以刊印的 19 为分母，则为 **84.2% 和 42.1%**，计数超过该总数 5 例。共识引文 [38] 指向 2024 年欧洲泌尿外科学会（EAU）A0738。[国内共识，§4、印刷页 584 及文献 [38]](https://lcmw.whuhzzs.com/article/doi/10.13201/j.issn.1001-1420.2025.07.001) · [EAU A0738，European Urology 85 Suppl 1:S1711](https://www.sciencedirect.com/science/article/pii/S0302283824013095)

## 来源对照

| 记录 | 人群与结果 | 版本定位 |
| --- | --- | --- |
| ASCO 2023 e16616 | 回顾研究 **19** 例，14 CR、1 PR（部分缓解）、4 SD；CR 14/19 = **73.7%**，ORR 15/19 = **78.9%**。 | 共识第 584 页前一句对应文献 [37]，该句数值闭合。[原摘要 Methods/Results](https://ascopubs.org/doi/10.1200/JCO.2023.41.16_suppl.e16616) |
| EAU 2024 A0738 | 刊方题录标明作者 Hu H. 等、S1711、DOI `10.1016/S0302-2838(24)01309-5`。2024-04-25 的中文会议专报在方法印 **19**、在结果印 **24** 例均已评估，列 16 CR、8 SD。 | [正式题录](https://www.sciencedirect.com/science/article/pii/S0302283824013095)；[同期中文专报，第 03 节](https://www.ioncol.com/article/NewsInfo.aspx?id=9619)，仅作该报道印值的来源。 |
| AUA 2024 MP16-09 | 方法写 **24** 纳入，结果写 **24** 完成疗效及安全评估（8 单药、16 联合）。16 CR（**66.7%**，95% CI 44.7%–84.4%）、8 SD（**33.3%**，15.6%–55.3%）。其方法定义 CR 为各项评估皆阴性、SD 至少一项阳性并满足其余条件，两类互斥。 | [正式摘要 Methods/Results](https://www.auajournals.org/doi/10.1097/01.JU.0001008640.01272.9d.09)，登记号 [NCT05495724](https://clinicaltrials.gov/study/NCT05495724)。 |
| JAMA Oncology 2026 终刊 | 单臂联合治疗；2025-12-31 截止，首次评估约治疗后 3 个月。28 已治、26 可评估；高危疾病 CR 19/26 = **73.1%**，全部已治保守分析 19/28 = **67.9%**。19 名高危疾病缓解者中，首次评估 17 人无残留病变，2 人仅残留低级别 Ta。 | [原文 Study Design、Procedures、Final Efficacy Results 及表 2](https://jamanetwork.com/journals/jamaoncology/fullarticle/2854915) |

## 离线复算

以下程序只用公开聚合值。以公布到小数点后一位的百分比为中心，取最宽的舍入边界，枚举整数分母；另用二项尾和反解 Clopper–Pearson 双侧 95% 区间。

```python
from fractions import Fraction
from math import ceil, comb, floor

def denominators(k, tenths_percent):
    lo = Fraction(2 * tenths_percent - 1, 2000)
    hi = Fraction(2 * tenths_percent + 1, 2000)
    return list(range(ceil(k / hi), floor(k / lo) + 1))

def invert_tail(k, n, target):
    lo, hi = 0., 1.
    for _ in range(70):
        p = (lo + hi) / 2
        tail = sum(comb(n, j) * p**j * (1-p)**(n-j)
                   for j in range(k, n + 1))
        if tail < target:
            lo = p
        else:
            hi = p
    return (lo + hi) / 2

for k, printed in [(16, 667), (8, 333)]:
    assert denominators(k, printed) == [24]
    ci = (invert_tail(k, 24, .025), invert_tail(k+1, 24, .975))
    print(f'{k}/19 = {k/19:.1%}; {k}/24 = {k/24:.1%}; '
          f'95% CI {ci[0]:.1%}–{ci[1]:.1%}')
assert 16 + 8 - 19 == 5
```

输出：`16/19 = 84.2%; 16/24 = 66.7%; 95% CI 44.7%–84.4%`；`8/19 = 42.1%; 8/24 = 33.3%; 95% CI 15.6%–55.3%`。

## 证据范围

本补证与本轮 EV-302 主案分立。第 584 页同段后文针对 BCG 灌注不耐受或治疗失败、且 HER2 高表达的高危 NMIBC 另列 **56%** 专家赞成票。共识在此处指向的 EAU 原摘要，本次核实范围为正式题录。AUA 摘要的固定疗效评估日和数据截止日期待原始日期字段确认；给药间隔属于另一个字段。早期混合治疗摘要与 2026 年联合单臂终刊按各自的集合、评估时点与终点定义读取。2024 年中文传播已出现 19/24 并列，本次新增核验限定于 2025 年正式共识的印值及其分母复算。已有仓库 R65（膀胱二次电切指南）和 R78（UROMOL 模型）属不同文献与结局；精确 DOI、试验号与勘误的公开索引检索截至 2026-12-20。有关转写过程、源数据和研究意图的判断超出本补证的公开证据范围。
