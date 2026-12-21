# 中文 ADQ：原刊年龄、行为量表及中介效应的刊值

## 首要观察

1. **台北万华调查的摘要写 313 人年龄 ≤20 岁，方法写纳入年龄 ≥20 岁。** 同文结果对 313 人报告平均年龄 53.24 岁、SD 17.20 岁，并称 66.1% 为 64 岁及以下；按同一 313 人和一位百分数舍入，该比例对应 207 人，另 106 人超过 64 岁；表 1 直接列出 106 人 ≥65 岁，年龄范围 20–90 岁。[原刊摘要、Participants and Procedure、Demographic Characteristics](https://www.dovepress.com/the-mediating-role-of-attitudes-towards-dementia-on-the-relationship-b-peer-reviewed-fulltext-article-JMDH)
2. **ADQ 的间接效应点值 −0.03 在同段刊列区间 [−0.06, −0.04] 的上端之外。** 同段的两条路径系数 0.15 和 −0.21 相乘得 −0.0315，按两位显示为 −0.03。[原刊 Results—Mediating Effect of Attitudes Towards Dementia](https://www.dovepress.com/the-mediating-role-of-attitudes-towards-dementia-on-the-relationship-b-peer-reviewed-fulltext-article-JMDH)
3. **行为量表总分在原刊正文为 13.12（SD 1.28），表 2 为 13.59（SD 3.20）。** 根据表 1、3 的三个年龄组复算，合并均值为 13.58716，样本 SD 为 3.20100，与表 2 的显示值一致。[原刊 Results](https://www.tandfonline.com/doi/full/10.2147/JMDH.S443189)；[刊印 PDF，表 1–3，第 5–7 页](https://www.dovepress.com/article/download/89287#page=5)
4. **预印本报告两题总分 4.12（SD 1.28）；期刊方法的量表专节列六题，方法概述仍写两题。** 两版表 2 的共同题目分别保留 284／19／10 和 220／51／42 六个分档计数；期刊正文的 SD 与预印本两题 SD 同为 1.28。[预印本 v1](https://www.researchsquare.com/article/rs-2236380/v1)；[预印本表 2](https://assets-eu.researchsquare.com/files/rs-2236380/v1/78d5ee27-736c-4734-a148-cc892af2042a.pdf?c=1679386474#page=9)；[期刊 Methods 和表 2](https://www.dovepress.com/article/download/89287#page=6)

## 版系与复算

该文 Methods 将中文版 **Approaches to Dementia Questionnaire**（ADQ）定义为 19 项，分两个分域 8+11 项，总分 19–95；参考文献 [15] 实指 Leung 等香港机构照护人员研究，刊于 *Asian Journal of Gerontology and Geriatrics* 2013 年第 8 卷第 1 期，21–29 页。台北样本是从社区和门诊等渠道招募的成人居民，与香港照护人员队列分列。[香港大学存档题录](https://hub.hku.hk/handle/10722/189378)；[台北原刊 Methods 和参考 [15]](https://www.dovepress.com/the-mediating-role-of-attitudes-towards-dementia-on-the-relationship-b-peer-reviewed-fulltext-article-JMDH)

- 66.1% 的一位舍入窗为 [66.05%, 66.15%)，乘以 313 得 [206.7365, 207.0495)，唯一整数为 207；补集为 106。
- **同年龄集的条件界。** 以显示精度的均值下界 53.235 和 SD 上界 17.205 代入单侧方差界，年龄 ≤20 的占比至多为 17.205²÷[17.205²+(53.235−20)²]，乘以 313 得 66.15256。因而同一批 313 人中年龄超过 20 岁的下界是 247 人。计算取总体方差的保守上界；若刊值是常规样本 SD，经验总体方差更低。
- 同目录运行 `node verify.js`，可复得 `results.json`。具体来源与有界查重分别见 `sources.json`、`prior-checks.json`。
- **行为总分复算。** 年龄 20–40、41–64、≥65 三组分别为 87、120、106 人，总分均值／样本 SD 分别为 12.54／2.84、13.01／2.98、15.10／3.19。均值按人数加权；总平方和等于各组组内平方和与组间平方和之和。按两位小数显示精度扩张，合并均值在 [13.58216, 13.59216]，样本 SD 的保守下界为 3.00084（各组 SD 各减 0.005，舍去组间平方和）。表 2 观察范围 6–24；期刊六题量表理论范围 6–30，预印本两题表 2 观察范围 2–8。运行 `node verify-outcome.js` 可重算。
- **先例核查。** 2026-12-21 对照同目录既有报告及第 208 轮索引，并以期刊 DOI 和 `13.59 / 15.10` 或 `13.12` 组合检索勘误和公开评议。命中原文及镜像，聚合复算为本次补核。

## 证据范围

人数界以正文百分数或均值和标准差指向同一批等权观测为条件。间接效应只记录公开正文的点值、区间和路径系数：不同尺度、百分位或偏差校正等自助区间构造可以改变点与区间的相对位置，未据此确定作者计算过程或改写区间。香港题录用于确认引文身份。行为总分界以三个年龄组覆盖同批 313 人、使用同一评分口径及常规样本 SD 为条件。两版的分档计数、招募时段和 429→328→313 流程用于核对版系；相同的 SD 只定位刊载字段，不能确定其形成过程。预印本字段来自先前取得的公开表 2 摘录。复核限公开汇总和所列检索范围。
