# 成人滤泡性淋巴瘤组织学转化：转化后生存区间与原刊标签

## 已核问题

1. **同一段的18名后续组织学转化者，三年转化后生存率印为 55%（95% CI：40%–70%）。** 在同一18人、普通等权右删失 Kaplan–Meier、无迟入且用原比例尺度 Greenwood 正态区间的条件下，按刊载点值求得标准误下界 **0.117260**。所列区间全宽对应 **0.076532**；纵使给三个百分数各留出最近整数显示空间，标准误所需下界仍为 **0.117136**，刊载宽度对应的上界为 **0.079083**。[Gao 等，Statistical analysis 及 Incidence and outcomes of patients with HT](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2022.863021/full)
2. **五年组织学转化统计在摘要和结果沿用 4.7%（95% CI：3.5%–5.9%），各自标为累计危险量和累积发生率。** 摘要 Results 写 cumulative hazard；结果以 CI-HT 呈报，对应图注文字把它展开为 cumulative incidence，并指明首次事件。[同刊摘要、结果与图注文字](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2022.863021/full)
3. **同一基线描述的年龄上界和中位数一致，下界分别印为18和24岁。** Results 介绍926人时列中位54岁、范围18–90岁；其所指表1的年龄总列印54岁、24–90岁。[同刊 Results 开头及表1年龄行](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2022.863021/full)

## 队列及端点

[天津医科大学肿瘤医院原刊](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2022.863021/full) DOI **10.3389/fonc.2022.863021**，入组窗为2002年3月至2020年8月；原刊初筛1,006人，排除80人，分析926人。18人指随访中后来达到组织学转化定义者，包括 **DLBCL 13人**和另一高等级B细胞病理类别 **5人**，其中记录7人死亡。SFT 的时钟从确认转化起，至全因死亡或末次随访。18人三年 SFT、初诊同时有两种组织成分、以及全组五年累积转化的角色分别列示。[同刊 Methods、基线和转化小节](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2022.863021/full)

## 为什么标准误存在下界

设起始人数 n=18，某死亡时点之前的在险数为 r、死亡数为 d，Kaplan–Meier 时点前后估计分别为 S前 和 S后。等权、无迟入时，基线成立 r≤nS前；以 r−d=r×S后/S前 更新，时点之间的右删失继续维持下一个时点的同一不等式。因此：

- 每一时点的 Greenwood 项 d/[r(r−d)] ≥ (1/S后−1/S前)/n。
- 累加后乘以当期 S²，得到 Var(S)≥S(1−S)/n。
- 在通常对称原尺度区间计算中，区间全宽等于 2×1.959964×SE。以显示精度允许 S 在 0.545–0.555、全宽至多0.31，仍得到彼此分离的两个界限。

[组级输入](aggregate-inputs.json)、[复核脚本](verify-audit.py)、[机器结果](audit-results.json)、[来源定位](source-links.json)、[查重记录](prior-search.json)及[文件校验](SHA256SUMS)同目录。

## 边界

Greenwood 核查是同一18人的普通、等权、无迟入、右删失 KM 和同一个原尺度正态区间的条件算式。原刊注明生存分析用 KM，未据此确定该区间的实际构造；变换区间、另估方法或另一分析池须各自识别。两种五年统计术语的数字相同，只确立刊载对应，不指定估计器。两处年龄范围都在成人年龄范围内，不指定真实最小值。该单中心论文与既有多中心报告的刊载字段分开，患者交集未知。本文未使用病例、图片、干预技术或生物机制，公开索引检索有范围，刊面差异不证明作者意图。
