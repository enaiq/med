# IMagyn050：国内综述的缓解率标签与试验期别

1. 《国际妇产科学杂志》刘德高等（2022）印页 604 将 93% 对 89%、92% 对 90% 均列为“完全缓解率”。其实际引文、IMagyn050 的 JCO 原刊，将这四项列为**客观缓解率（ORR）**，分母是两个人群内各自可评价缓解者。原刊四个分数分别为 233/251、212/239、156/169、142/158。[国内原刊印页](https://www.gjfckx.ac.cn/CN/article/downloadArticleFile.do?attachType=PDF&id=2335#page=4)；[随机试验 Results](https://ascopubs.org/doi/10.1200/JCO.21.00306)。
2. 同篇国内综述正文写“Ⅲ期”，正式网页参考文献[28]的英文题名印作“Phase 2 Trial”。该条所列的同一 DOI `10.1200/JCO.21.00306` 与卷页 39(17):1842–1855，对应的原刊题名为“Phase III Trial”。[国内网页参考文献 28](https://www.gjfckx.ac.cn/article/2022/1674-1870/1674-1870-49-6-601.shtml)；[JCO 原刊题名](https://ascopubs.org/doi/10.1200/JCO.21.00306)。

## 四个分数与四组区间

试验纳入年龄 ≥18 岁的成人。总体随机 1,301 人（651/650），其中 784 人为 PD-L1 阳性。下表的两个合计分别为 ITT 内可评价缓解的 490 人及 PD-L1 阳性内可评价缓解的 327 人。试验公开统计计划中，客观缓解包括完全缓解（CR）或部分缓解（PR）。[JCO Methods 和 Results](https://ascopubs.org/doi/10.1200/JCO.21.00306)；[登记所附统计计划 §2.1](https://cdn.clinicaltrials.gov/large-docs/00/NCT03038100/SAP_001.pdf#page=9)。

| 人群 | 试验臂：分数 → 刊载 ORR | 对照臂：分数 → 刊载 ORR |
|---|---:|---:|
| ITT 内可评价 | 233/251 → 93%（95% CI 89–96） | 212/239 → 89%（84–92） |
| PD-L1 阳性内可评价 | 156/169 → 92%（87–96） | 142/158 → 90%（84–94） |

用双侧 95% 精确二项区间（Clopper–Pearson）复算，四个点值、八个区间端点皆可按原刊整数精度重现。[离线结果](results.json)。国内《协和医学杂志》指南表 8 用同一原刊作[79]，同四比例和区间均放在 ORR 列。[协和正式印表](https://xhyxzz.pumch.cn/cn/article/pdf/preview/10.12290/xhyxzz.2021-0683.pdf#page=14)。

## 同段阳性对照

刘等印页 604 的 ITT 两年 OS 81% 对 79%、PD-L1 阳性 82% 对 83%，与原刊早期截点一致。两个人群的 PFS 中位数也与原刊一致：19.5 对 18.4 月、20.8 对 18.5 月。原刊对两路 PFS 采用双侧预设阈值 .002；阳性人群的名义 P=.038，协和表保留更多位数 .0376，两者对应同一阈值判断。[国内印页](https://www.gjfckx.ac.cn/CN/article/downloadArticleFile.do?attachType=PDF&id=2335#page=4)；[原刊 Statistical Analysis、Results](https://ascopubs.org/doi/10.1200/JCO.21.00306)；[协和表 8](https://xhyxzz.pumch.cn/cn/article/pdf/preview/10.12290/xhyxzz.2021-0683.pdf#page=14)。

在该目录运行 `node verify.mjs --check`，可复算录入的汇总分数、整数刊值和区间。

## 范围与限制

发现限于一篇国内综述对同一随机试验的两个明确刊载字段，不据此判断原因或意图。ORR 的分数及区间不能移作 CR 单项估计。两年 OS 属早期数据截点。试验协议内的实施细节、个体数据与图像均在范围外；受限或未返回目标正文的同内容及等价路径停止。固定版本、已知正确转述及索引覆盖见[查重记录](prior.json)。
