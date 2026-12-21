# 成人泪腺腺样囊性癌：首年复发、分期百分数与独立登记部位码

## 核实事项

1. **上海九院原刊连续两句写初诊后首年复发 8/24（33.3%）和 1 年 Kaplan–Meier 复发 27.9%。** 以全 24 人、同一初诊时钟、同一首次局部复发终点及普通等权 Kaplan–Meier 复算，27.9% 的刊载精度至多相容 6 次事件；8 次事件的累积复发下界为 33.33%。[原刊 Results，L132–133](https://link.springer.com/article/10.1186/s12886-019-1110-5)
2. **同文较低 T 分期的 11/20 刊为 55.5%。** 11/20＝55.0%；较高 T 分期 4 人均复发，两层 11＋4 与全组 15 名局部复发者的人数闭合。同文 Results 把基底样（实性）为主列为 2 例，Discussion 称本研究基底样组织亚型为 0 例。[原刊 L115、L132、L140、L155](https://link.springer.com/article/10.1186/s12886-019-1110-5)
3. **独立登记论文把 C69.6 写作泪腺筛选码；NCI 的 C696 对应眼眶 NOS。** NCI 泪腺与泪囊共用 C695，分期架构用单独字段区分两部位。[He 等原刊 §2.1](https://onlinelibrary.wiley.com/doi/full/10.1002/cam4.6831)；[NCI Eye Other](https://staging.seer.cancer.gov/eod_public/schema/3.3/eye_other/)；[NCI Summary Stage 2018](https://staging.seer.cancer.gov/eod_public/input/1.0/lacrimal_sac/ss2018/?breadcrumbs=%28~schema_list~%29%2C%28~view_schema~%2C~lacrimal_sac~%29)

## 原刊位置与复算

**上海九院成人组。** 原刊 DOI `10.1186/s12886-019-1110-5`，2008 年 5 月至 2017 年 9 月的 24 人泪腺腺样囊性癌系列，年龄 32–83 岁、中位 54 岁。L106 说明局部复发率用 Kaplan–Meier，L132 刊“初次诊断后第一年”人数，相邻 L133 刊 1 年复发估计。在同一套普通等权、无迟入的 24 人起始风险集中，第 `i` 次事件发生前的风险人数至多为 `24−i＋1`，故 `d` 次事件的剩余生存乘积至多为 `(24−d)/24`。27.9% 的舍入区间为 [27.85%, 27.95%)，与 7/24＝29.17% 及 8/24＝33.33% 的两个下界分开。程序另外枚举允许删失和同刻失效的风险人数序列，3 至 6 次各有相容组合，作为上界的可达性核对。[原刊 Methods / Results，L106、L110、L132–133](https://link.springer.com/article/10.1186/s12886-019-1110-5)

**同文分期和分类。** 原刊 L140 以是否达到 T3a 分组，20 人组列 11 次局部复发、4 人组列 4 次；固定分子 11，按一位小数显示为 55.5% 的整数分母集合为空。L115 的组织类型条目和 L155 的讨论分别保留各自基底样刊载语句。[原刊 Results / Discussion](https://link.springer.com/article/10.1186/s12886-019-1110-5)

**He 等登记分析，单列出版编码。** 原刊 DOI `10.1002/cam4.6831` §2.1（L295）写 1975–2019 年 SEER 17、13 和 9，并将唯一列出的部位筛选码 C69.6 标成泪腺。NCI [Eye Other](https://staging.seer.cancer.gov/eod_public/schema/3.3/eye_other/) 的部位表将 C696 标为 Orbit, NOS；[2018 版 Summary Stage](https://staging.seer.cancer.gov/eod_public/input/1.0/lacrimal_sac/ss2018/?breadcrumbs=%28~schema_list~%29%2C%28~view_schema~%2C~lacrimal_sac~%29) 则让泪腺和泪囊同列 C695。[历史 TNM 架构](https://staging.seer.cancer.gov/tnm/schema/2.1/lacrimal_sac/?breadcrumbs=%28~schema_list~%29)也明文区分共用 C695 的腺、囊两址，所列区分项为 Site-Specific Factor 25。这里核的是刊载筛选文字和官方分类；把 C695 作为唯一条件仍涵盖更多部位。

运行 `python3 verify.py` 对照 [results.json](results.json)。[正式出处及位置](sources.json) · [固定版与公开查重](prior-checks.json)

## 证据边界

首年复算以两段采用同一初诊起点、同一首次局部复发终点和完整 24 人起始风险集为条件；不同入组时钟、终点或权重可能改变比较。枚举是数学可行性，不恢复任何患者随访记录。病理分类刊字的差异需要原始分类规则说明。He 文仅核已公开取得的筛选段；未确认实际执行的 SEER 选择变量、代码和部位组成，亦不把这一结果用作成人泪腺癌率。公开查重有界，证据不用于认定临床效应、造假或作者意图。
