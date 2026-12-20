# CPX-351 三期试验：中文转引补证（安全集与事件单位）

1. **7+3 安全集死亡 128/151（84.8%）；中文第 248 页印 84.4%（128/156）。** 算术为 128÷151=84.7682%，128÷156=82.0513%。156 是随机人数；五人在给药前撤回同意，故原刊安全集为 151。CPX‑351 的 106/153=69.2810%，吻合两刊的 69.3%。[中文第 248 页 §3.1](https://lcxy.whuhzzs.com/data/article/lcxy/preview/pdf/lcxyxzz-38-3-247.pdf#page=2)；[JCO 主试验第 2686 页：人群](https://pmc-oa-opendata.s3.amazonaws.com/PMC6127025.1/PMC6127025.1.pdf#page=3)、[第 2687 页：安全性](https://pmc-oa-opendata.s3.amazonaws.com/PMC6127025.1/PMC6127025.1.pdf#page=4)
2. **原刊 75.68 与 87.22 的单位为事件／患者年；中文同一段印 75.68% 与 87.22%。** 原刊采用治疗期及治疗结束后 30 天之内报告的事件，以人时归一；同一人可有多次事件。此前三个 3–5 级指标分别报告出现相应事件的患者百分比；两刊吻合的对照是发热伴中性粒细胞减少 68.0%／70.9%、肺炎 19.6%／14.6%、缺氧 13.1%／15.2%。[中文第 248 页 §3.1](https://lcxy.whuhzzs.com/data/article/lcxy/preview/pdf/lcxyxzz-38-3-247.pdf#page=2)；[JCO 主试验第 2687 页 Safety](https://pmc-oa-opendata.s3.amazonaws.com/PMC6127025.1/PMC6127025.1.pdf#page=4)

| 人群及数字 | CPX‑351 | 7+3 | 出处 |
|---|---:|---:|---|
| 原刊疗效人群：分析时死亡／随机 | 104/153 | 132/156 | JCO 第 2686 页 Efficacy |
| 原刊安全性段落：死亡／接受试验治疗 | 106/153（69.3%） | 128/151（84.8%） | JCO 第 2686 页 Patient Population、第 2687 页 Safety |
| 中文安全性段落：刊载死亡率和分数 | 69.3%（106/153） | 84.4%（128/156） | 中文第 248 页 §3.1 |
| 原刊安全性段落：中位不良事件率 | 75.68 事件／患者年 | 87.22 事件／患者年 | JCO 第 2687 页 Safety |
| 中文安全性段落：刊载中位不良反应发生率 | 75.68% | 87.22% | 中文第 248 页 §3.1 |

登记结果的 `outcomeMeasuresModule` 中 OS 分母也是 153、156；其 `adverseEventsModule` 的在险分母为 153、151。登记不良事件模块的死亡条目有自身口径，表中 106 和 128 取自 JCO Safety。患者年是真实体量单位；若统一改写成每 100 患者年，则分别是 7,568 和 8,722 个事件，仍是事件频度。[NCT01696084 公开登记 JSON](https://clinicaltrials.gov/api/v2/studies/NCT01696084)；[JCO 原刊正文](https://ascopubs.org/doi/10.1200/JCO.2017.77.6112)

## 复核

- 中国原件：[PDF](https://lcxy.whuhzzs.com/data/article/lcxy/preview/pdf/lcxyxzz-38-3-247.pdf)（第 2 页右栏，印刷第 248 页；SHA-256 `1a64414498682ade6d0a41fd8cc4c461a8f0686725bbe85c3a3ab9b25e40db90`）。
- JCO 原件：[PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC6127025.1/PMC6127025.1.pdf)（第 3–4 页，印刷第 2686–2687 页；SHA-256 `49b6e4391f619746da31cc58c80b706a1d382659acbcade7463285c3be02fe23`）。
- 登记快照：NCT01696084 JSON（SHA-256 `e1f3ea2fcb9e4130f9bb00a7f84d85d3a4b096e3397483f9eb1cd2fb565ab45d`）。

```python
from decimal import Decimal as D
pct = lambda deaths, n: (D(deaths) * 100 / D(n)).quantize(D('0.0001'))
for n, N in [(106, 153), (128, 151), (128, 156)]:
    print(f'{n}/{N}: {pct(n, N)}%')
# 69.2810%, 84.7682%, 82.0513%
assert [D('75.68')*100, D('87.22')*100] == [D('7568'), D('8722')]
```

## 证据边界

补证限于原刊和登记的公开聚合值、已刊单位与中文转引的对应。疗效和安全性段落的死亡计数与分母分别保留；每患者年事件中位数无法转换成至少一次事件的患者比例。该补证不涉及患者记录、因果治疗结论或作者动机。
