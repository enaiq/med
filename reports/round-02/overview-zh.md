# 第二轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 原始出处与仓库复核 |
|---|---|---|
| 结肠腺癌 11 基因复发模型 | 摘要把 GSE17536 的 145 份列为外部验证；GEO 将该系列列于开发所用的 GSE17538，两个库文件中 177 个共有测定的 54,675 个探针值逐一相同。按纳入零随访的分期约束，训练与该验证组的交集至少 47/93；按吻合表 1 汇总的正随访重建，至少 51/93。图 2C 标为训练集，事件色 28 段，表 1 训练组列 23 次复发；187 列取样给出 42 个事件色中心。表 3 的分析在正文归于 93 人、23 次复发的训练组；同一组调整后 HR 和区间在图 6B 与 187 人、42 次复发并列，图列 AIC 355.02，常规三系数训练模型上界为 214.50。 | [论文](https://academic.oup.com/gastro/article/9/5/451/6357316) · [GEO 母系列](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17538) · [分案](colorectal-geo/report-zh.md) · [复算](colorectal-geo/results.json) · [图 2C 输出](colorectal-geo/figure2c-results.json) · [图 6B 核对](colorectal-geo/figure6b-results.json) |
| 肝癌 CUPI 国际验证及下游引用 | 香港局部消融 33 人的肿瘤径范围列 1.0–5.0 cm、SD 列 4.1 cm；按范围重算样本 SD 上界 2.0310 cm。原表英国组 HCV 92/567（16.2%），下游文献写 92%。下游共 169 份完整分期记录、61 个死亡，常规共同样本 Cox 部分似然的 −log L 上界为 312.924；表 5 中六项高于此值。 | [国际验证原表](https://pmc.ncbi.nlm.nih.gov/articles/PMC4198751/) · [下游论文](https://doi.org/10.1371/journal.pone.0194922) · [分案](cupi/report-zh.md) · [复算](cupi/results.json) |
| 肝癌 MHCC97 建系论文 | 克隆 25 的皮下观察每组列 5 只，范围 20–25 天、均值 21.3 天：56 组符合范围的整日数组中，均值舍入为 21.3 的有 0 组；容许小数日、按所报范围与均值约束重算，样本 SD 上界为 2.177 天，结果列 2.5 天。MHCC97-H 的 S 期比例摘要列 0.28，正文列 0.28%。 | [原刊](https://doi.org/10.3748/wjg.v7.i5.630) · [分案](mhcc97/report-zh.md) · [复算](mhcc97/latency-results.json) · [图像筛查](mhcc97/match-results.json) |
| ICTAN 肺癌试验登记与设计 | 2020 年计划新增 BMFS；定义列脑转移和死亡，算式列脑转移日或末次随访日。公开登记的三项次要结局是总生存、不良事件、生活质量。方案针对 318 人与 198 个 DFS 事件列两种目标 HR：0.60 与 0.76。 | [论文](https://doi.org/10.1038/s41392-025-02358-w) · [登记](https://clinicaltrials.gov/study/NCT01996098) · [分案](ictan/report-zh.md) · [字段复核](ictan/evidence.json) |

## 核查记录

核查日期：2026-12-18（UTC）。结肠癌分案附[三套 GEO 文件与探针哈希](colorectal-geo/results.json)、[样本重建脚本](colorectal-geo/verify_geo_overlap.py)、[图版计数脚本](colorectal-geo/verify_figure2c.py)和[既有记录检索](colorectal-geo/prior-checks.json)；肝癌分案附[核验脚本](cupi/verify.py)和[既有记录检索](cupi/prior-search.json)。公开原件由出版方与 GEO 链接提供。

## 证据边界与说明

既有综述已指出 GEO 母、子系列的包含关系；本轮独立核对的是该论文对应的队列与重叠下界。下界依赖所列公开数据与纳入假定，实际训练名单未公开。两处图版可核对人群标注；实际拟合数据及 AIC 的具体设置仍需原始模型对象确认。另行报告的 TCGA 结果分列，不能从 GEO 重叠推导其偏差。CUPI 下游似然上界适用于同一共同完整样本与普通单位权重 Cox；实际拟合分母和随访时长仍需确认。结果支持核对记录、分组和统计口径，不用于推断作者动机、临床适用性或全球优先性。

MHCC97 潜伏期上界以五个有效观测、范围为精确端点及所列离散量为样本 SD 为条件；四个观测可产生所报四舍五入结果。图像组按预设阈值筛查 95 对整图；校准用的期刊已更正案例单独记录。

ICTAN 复核限于期刊随附版本和登记 API 的最新版本。BMFS 最终代码及死亡编码需原始分析对象确认。
