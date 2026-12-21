# TAGS：总生存量尺、两类反应率与安全集分母

## 已复核的问题

1. **境内资讯把以月计的中位总生存写作“OS率”。** 《健康界》2020 年《盘点｜2019胃癌研究进展》TAGS 段把 **5.7／3.6 个月**称为 OS 率。Shitara 等原刊及北大肿瘤医院同母快讯均写**中位总生存**，两个月值逐项一致。[境内资讯原段](https://www.cn-healthcare.com/article/20200107/content-528397.html)；[TAGS 原作者正式摘要](https://pubmed.ncbi.nlm.nih.gov/30355453/)；[北肿正式发布](https://www.bjcancer.org/Html/News/Articles/9052.html)。
2. **日本胃癌学会正式速报把两项全因安全率配给了随机分母，并改用了治疗相关标签。** 速报第 1 页把 3 级及以上事件写作治疗相关 **80%（267／337）** 和 **58%（97／170）**。原作者摘要标为**任何原因**，EMA 表 24 的实际安全分母为 **335／168**。按速报自列 337／170，通常取整为 **79%／57%**；按安全分母为 **80%／58%**。[学会正式印页](https://www.jgca.jp/wp-content/uploads/2023/08/news201909tags.pdf#page=1)；[作者正式摘要](https://pubmed.ncbi.nlm.nih.gov/30355453/)；[EMA 正式审评表 24](https://www.ema.europa.eu/en/documents/variation-report/lonsurf-h-c-003897-ii-0012-epar-assessment-report-variation_en.pdf)。
3. **反应率在正式审评中分列，沿用同一 435 人评价集。** EMA 表 18 的客观缓解率（ORR）为 **13／290 对 3／145，P=.2833**；疾病控制率（DCR）为 **128／290 对 21／145，P<.0001**。《健康界》把两个名称并列为“有效率和疾病控制率”。独立双侧 Fisher 复算为 **.283292988** 与 **2.792328922×10⁻¹⁰**。[EMA 表 18](https://www.ema.europa.eu/en/documents/variation-report/lonsurf-h-c-003897-ii-0012-epar-assessment-report-variation_en.pdf#page=83)；[国内资讯原段](https://www.cn-healthcare.com/article/20200107/content-528397.html)；[复算输出](results.json)。

## 三个分析分母

| 报告角色 | 两臂人数 | 合计 |
|---|---:|---:|
| 随机／意向性分析 | 337／170 | 507 |
| 安全分析 | 335／168 | 503 |
| 肿瘤反应评价 | 290／145 | 435 |

TAGS 为成人、试验号 **NCT02500043**，欧盟编号 **2015-002683-16**。肿瘤反应评价集中，原表 CR 为 1／0、PR 为 12／3、SD 为 115／18；ORR 取前两项，DCR 另加 SD。上述安全率保留任何原因与治疗相关两种标签的差别。[欧盟原始登记统计表](https://www.clinicaltrialsregister.eu/ctr-search/rest/download/result/attachment/2015-002683-16/2/51562)；[EMA 评审表 18、24](https://www.ema.europa.eu/en/documents/variation-report/lonsurf-h-c-003897-ii-0012-epar-assessment-report-variation_en.pdf)；[原作者摘要](https://pubmed.ncbi.nlm.nih.gov/30355453/)。

固定审阅树 9795 项，实读 28 份最邻近报告；R130（REGARD／RAINBOW）、R183（DESTINY‑Gastric04）和 R216（ATTRACTION‑4）保留各自母试验。TAGS 原刊已有正式勘误编号及索引，另行记录。[固定查重](prior.json)；[正式勘误索引](https://pubmed.ncbi.nlm.nih.gov/30507432/)。

[定位](sources.md) · [公开汇总值](source-values.json) · [离线脚本](verify.mjs) · [结果](results.json)

## 证据边界

境内两载体为专业资讯与医院快讯；《健康界》原段的“有效率”未给定义或分母，此处不将其强判为研究的 ORR。只有监管审评逐项定义的 ORR/DCR 进入复算。已有勘误只按索引识别；直接全文受限的原件和等价路径停止。所列差异属于出版标签、舍入及分母，不能据此判定形成过程、作者意图或诊疗结论。
