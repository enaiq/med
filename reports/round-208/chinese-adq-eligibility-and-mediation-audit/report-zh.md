# 中文 ADQ：原刊年龄方向及中介效应的刊值

## 首要观察

1. **台北万华调查的摘要写 313 人年龄 ≤20 岁，方法写纳入年龄 ≥20 岁。** 同文结果对 313 人报告平均年龄 53.24 岁、SD 17.20 岁，并称 66.1% 为 64 岁及以下；按同一 313 人和一位百分数舍入，该比例对应 207 人，另 106 人超过 64 岁。[原刊摘要、Participants and Procedure、Demographic Characteristics](https://www.dovepress.com/the-mediating-role-of-attitudes-towards-dementia-on-the-relationship-b-peer-reviewed-fulltext-article-JMDH)
2. **ADQ 的间接效应点值 −0.03 在同段刊列区间 [−0.06, −0.04] 的上端之外。** 同段的两条路径系数 0.15 和 −0.21 相乘得 −0.0315，按两位显示为 −0.03。[原刊 Results—Mediating Effect of Attitudes Towards Dementia](https://www.dovepress.com/the-mediating-role-of-attitudes-towards-dementia-on-the-relationship-b-peer-reviewed-fulltext-article-JMDH)

## 版系与复算

该文 Methods 将中文版 **Approaches to Dementia Questionnaire**（ADQ）定义为 19 项，分两个分域 8+11 项，总分 19–95；参考文献 [15] 实指 Leung 等香港机构照护人员研究，刊于 *Asian Journal of Gerontology and Geriatrics* 2013 年第 8 卷第 1 期，21–29 页。台北样本是从社区和门诊等渠道招募的成人居民，与香港照护人员队列分列。[香港大学存档题录](https://hub.hku.hk/handle/10722/189378)；[台北原刊 Methods 和参考 [15]](https://www.dovepress.com/the-mediating-role-of-attitudes-towards-dementia-on-the-relationship-b-peer-reviewed-fulltext-article-JMDH)

- 66.1% 的一位舍入窗为 [66.05%, 66.15%)，乘以 313 得 [206.7365, 207.0495)，唯一整数为 207；补集为 106。
- **同年龄集的条件界。** 以显示精度的均值下界 53.235 和 SD 上界 17.205 代入单侧方差界，年龄 ≤20 的占比至多为 17.205²÷[17.205²+(53.235−20)²]，乘以 313 得 66.15256。因而同一批 313 人中年龄超过 20 岁的下界是 247 人。计算取总体方差的保守上界；若刊值是常规样本 SD，经验总体方差更低。
- 同目录运行 `node verify.js`，可复得 `results.json`。具体来源与有界查重分别见 `sources.json`、`prior-checks.json`。

## 证据范围

人数界以正文百分数或均值和标准差指向同一批等权观测为条件。间接效应只记录公开正文的点值、区间和路径系数：不同尺度、百分位或偏差校正等自助区间构造可以改变点与区间的相对位置，未据此确定作者计算过程或改写区间。香港题录用于确认引文身份。复核不涉及图表附件、个体资料或研究者意图；先例搜索限所列仓库与公开索引。
