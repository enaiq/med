# 骨肉瘤 AHA1 预后表与英国就医距离表的三值重合

1. **同一组三位小数对应两项不同结局。** Zheng 等（*Signal Transduction and Targeted Therapy*, 2021）补表 S3 将广州 109 例骨肉瘤患者总体生存的 Cox 模型 AHA1 行刊成 **1.533（95% CI 1.303–1.805）**。Cook 等（*BMC Public Health*, 2009）表 2 将英格兰西北 3,983 名接受 HIV 照护者的就医绕行逻辑回归中城市最低贫困组的校正比值比刊成 **1.533（95% CI 1.303–1.805）**。参考组是城市最高贫困组。点估计与两个区间端点逐位相等。
2. **按正文的高低表达二分，所刊区间的精度高于标准 Cox 模型的上限。** 同一骨肉瘤研究补表 S1 计 52 例死亡，AHA1 高/低组为 49/3 例，IDH1 为 43/9 例。按二分变量、常规模型方差和 95% Wald 区间，标准误的可达下界分别为 **0.59476 / 0.36656**，S3 刊载区间反算为 **0.08314 / 0.08742**。
3. **S3 是主文“独立预后指标”论断所引的表。** 主文按免疫组化乘积评分 0–4 分与 >4 分比较高低表达，并将多变量结论指向 S3；S3 的变量栏仅列 AHA1、IDH1 和 Enneking stage。

## 原件定位

目标期刊由[四川大学主办、华西医院承办](https://www.wchscu.cn/comprehensive/38310.html)。

| 文件 | 定位 | 证据 |
|---|---|---|
| Zheng 等，2021-01-20，[期刊正文](https://www.nature.com/articles/s41392-020-00387-1)；[原刊 PDF](https://www.nature.com/articles/s41392-020-00387-1.pdf) | Results 最后一节；PDF 第 9 页 Patients and specimens，第 10 页 Immunohistochemical staining；图 1e / 图 6b | 中山大学附属第一医院手术队列；IHC 高低组阈值及结局；S3 为调整分析。 |
| [Zheng 出版社补件](https://static-content.springer.com/esm/art%3A10.1038%2Fs41392-020-00387-1/MediaObjects/41392_2020_387_MOESM1_ESM.docx)；[NLM 档案补件](https://pmc-oa-opendata.s3.amazonaws.com/PMC7815748.1/41392_2020_387_MOESM1_ESM.docx) | S1 的 Death 行；S2；S3 各列 | 两处 DOCX SHA-256 均为 `24c9e7582febc1cf9b29fbff4001bd74648b610ba346b7a24bf9ee82a4024ff0`；S3 表脚标 Cox 比例风险回归，三行 P 栏均刊为 0.000。 |
| Cook 等，2009-03-06，[期刊正文](https://link.springer.com/article/10.1186/1471-2458-9-78)；[出版社表 2](https://link.springer.com/article/10.1186/1471-2458-9-78/tables/2)；[NLM 原刊 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC2662835.1/PMC2662835.1.pdf#page=8) | PDF 第 8 页，表 2，城市最低贫困行与校正 OR 列；Results 就医绕行小节 | 2005–2006 年西北英格兰队列；1,980/3,983 人到较远机构。该组 1,192 人，城市最高贫困参考组 1,294 人。 |

## 交叉比对与精度

- 以 S3 三个点估计及相邻区间端点作检索。截止 2020 年底的 [Europe PMC AHA1 邻接数值检索](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=TABLE%3A%28%221.303+1.805%22+AND+%221.533%22%29+AND+FIRST_PDATE%3A%5B1800-01-01+TO+2020-12-31%5D&format=json&pageSize=20) 返回 Cook 一篇。允许三个数出现在任意位置的 AHA1 检索返回 12 篇（限表格 11 篇）。AHA1 与 IDH1 的宽松检索合计 18 篇；逐行读取这 18 篇的 4,714 个 JATS 表格行，三个目标三元组在同一行的命中总数为 1，即 Cook 的目标行。Cook 的 JATS 表中有 11 个三位小数的完整比值和上下界三元组，与 S3 三行共配对 33 次，精确重合 1 次。Cook 相邻“非城市最低贫困”行 `1.846 (1.302–2.617)` 为区分对照。两篇原论文的人群、暴露、结局和建模方法分别由各自正文定义；Zheng 的 32 项正文参考文献中 Cook DOI 命中数为 0。
- [Cox 的部分似然](https://doi.org/10.1111/j.2517-6161.1972.tb00899.x)中，0/1 变量每个死亡风险集给出一个加权比例 (p_j)。在有限极值，得分方程给出 `sum(p_j)=d_high`；信息对角项为 `sum(p_j(1−p_j)) ≤ d_high*d_low/D`，其中 `D=d_high+d_low`。协变量调整后的有效信息至多等于该对角项。边界在逐次死亡、Breslow 或 Efron 并列处理的常规、无权重、模型方差计算下适用。
- 对数 Wald 标准误为 `[ln(CI_hi)−ln(CI_lo)]/(2×1.959964)`。将刊载上下界向外放宽到三位小数的舍入极限，AHA1、IDH1 反算标准误的上界仍分别是 0.08331、0.08756。即使将 109 例全当死亡，二分变量最宽松的标准误下界为 0.19157。有 52 例死亡的模型中，如果 Enneking [三个主级别](https://pubmed.ncbi.nlm.nih.gov/7449206/)按 1/2/3 等距编码，S3 的 22.682（19.699–26.117）也给出小于理论下界的标准误：0.07194 对 0.13868。
- 在同一 DOCX 中，用 S1 的高低表达×死亡列联表重算，AHA1 Pearson P=0.020697、IDH1 P=0.013863，分别复现刊值 0.021、0.014；S2 的连续性修正 χ² P=0.009069，复现 0.009。它们支持原补表读取与结局计数。

## 复核材料

运行 `python3 verify.py --assets .audit-source`。脚本从 NLM 的有版本档案下载原 PDF、DOCX 和 JATS，核对已登记的 SHA-256，逐单元格读取，复算表格对照和精度界；有 Poppler 时同时核对 PDF 原生文本页。较早候选表格行用 `python3 verify_older_rows.py --cache .audit-older` 复核。预期主核查输出见 [results.json](results.json)。[prior-checks.json](prior-checks.json) 留档截至 2026-12-19 UTC 的 DOI 查询、公开更正和调查清单对照，以及本轮骨肉瘤图版筛查范围。跟随 [Casey Handmer 公开审计](https://science.caseyhandmer.com/alzheimers/) 的流程，以数值指纹产生线索，再核定材料身份和实际模型，最后用单独脚本回读原件。

## 解释边界

这里确认的是三值重合和条件化的精度冲突，并不据此认定数据搬用、方向、意图或其他实验失效。点估计与两个 CI 端点相关，不能按三次独立抽签给出偶合概率。S3 未披露指标编码、风险集、加权或方差算法；实际采用 IHC 原始按分评分、不同分期编码或非标准区间时，应依据真实模型重新计算，且按分系数与高低组系数是不同估计对象。单变量死亡表、图 1e/6b 的未调整生存曲线和“独立预后”调整结论也分别回答不同问题。最直接的核验材料是模型调用、变量单位、事件及删失汇总和原始模型输出。已查公开目录未见此前对这一数值重合的报告，范围限于留档数据源。
