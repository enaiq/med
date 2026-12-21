# TAX 327 与中国多中心试验：随机分母、总生存风险比和缓解表

1. 南方医科大学团队发表于 *Frontiers in Pharmacology* 的综述表 1，将 TAX 327 对照人数栏两次印为 “D30: 334”，另列试验臂 335、总人数 1,006。照三个印列数相加为 **1,003**。该表实际引用的首报表 1 将三臂随机人数列为 **335、334、337**，合计 **1,006**；337 对应对照组。[综述正式表 1](https://www.frontiersin.org/journals/pharmacology/articles/10.3389/fphar.2022.843110/full)；[TAX 327 原刊表 1](https://www.nejm.org/doi/pdf/10.1056/nejmoa040720)。
2. 同一综述表 1 保留试验 A 对照比较的中位总生存 18.9 对 16.5 月，风险比印 **0.74**。其引用的 2004 年首报给出同一比较 **0.76（95% CI 0.62–0.94）、P=.009**；另一试验臂对同一对照的风险比为 **0.91（0.75–1.11）、P=.36**。[综述表 1](https://www.frontiersin.org/journals/pharmacology/articles/10.3389/fphar.2022.843110/full)；[首报 Results](https://www.nejm.org/doi/abs/10.1056/NEJMoa040720)。
3. 中国 15 中心独立随机试验 NCT00436839 的表 3，肿瘤疗效两列以 **29、31** 为评估分母；四项已列分类的计数分别合计 **20、17**，与分母相差 **9、14**。缓解格本身按完全缓解加部分缓解闭合为 **7/29、5/31**。[中国试验原刊表 3](https://journals.plos.org/plosone/article/file?id=10.1371%2Fjournal.pone.0117002&type=printable)；[国内正式中文说明书对应汇总](https://www.sanofi.cn/assets/dot-cn/pages/docs/products/prescription-products/taxotere-cn-20250425.pdf#page=40)。

4. 中国同一试验 Methods 的功能评分（KPS）入组门槛为 **≥70**。基线表 1 列出的试验臂范围为 **70–100**，对照臂为 **60–100**。[中国原刊纳入条款](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0117002)；[正式可打印表 1](https://journals.plos.org/plosone/article/file?id=10.1371%2Fjournal.pone.0117002&type=printable)。

## 复算

| 中国试验表 3 | 两臂计数 | 双侧 Fisher P（计算值） | 原表 |
|---|---:|---:|---:|
| 肿瘤缓解 | 7/29、5/31 | .526909 | .5269 |
| 疼痛缓解 | 22/36、9/39 | .001067 | .0011 |
| PSA 缓解 | 33/94、19/98 | .015523 | .0155 |
| 生活质量反应 | 16/81、12/76 | .539267 | .5393 |

四行的比例与原表均在所印精度上重现。表中分母各属本项评估层；国内正式说明书也列出肿瘤缓解的两分母 29、31，缓解率 24.14%、16.13%。中国原刊的随机两臂是 113、115 人，公开年龄范围为 44.3–82.3、49.6–81.1 岁；TAX 327 三臂正式年龄下限为 42、36、43 岁。两项试验分别记录。[中国原刊 Methods/Results、表 1 与表 3](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0117002)；[TAX 327 表 1](https://www.nejm.org/doi/pdf/10.1056/nejmoa040720)。

运行 `node verify.mjs --check` 可逐项核对分母、统计角色与四行汇总检验。

## 范围与限制

本案记录表列人数、效应字段及已显示分类的差异，不据此判断原因或意图。表 3 的 9 和 14 是印列差额，不推断其实际分类，也不把它当成排除患者的证据。KPS 入组判定与表 1 基线量测可能发生在不同时间；这里仅比较所印字段。综述载体为国际期刊，中国试验和中国正式说明书各有独立角色。首个综述后来定点遇验证码，原件与等价停止，采用门前实际取得的出版社字段。图像、个体、实施与剂量均未取用。查重覆盖见[记录](prior.json)。
