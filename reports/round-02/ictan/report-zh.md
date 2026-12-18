# ICTAN 肺癌试验：脑转移终点与样本量文件对照

## 核实的问题

1. **脑转移无事件生存（BMFS）的终点版本与算式。** [统计分析计划 v3.0（2020-09-01）§7.1.2 和变更附录](https://pmc-oa-opendata.s3.amazonaws.com/PMC12391381.1/41392_2025_2358_MOESM3_ESM.docx)记录相对 2013 年 v1.0 新增 BMFS。文字定义取脑转移与死亡的较早时间；同段的时间公式列脑转移日或末次随访日两个日期选项。2024 年 9 月 5 日更新的 [ClinicalTrials.gov 登记](https://clinicaltrials.gov/study/NCT01996098#outcome-measures)列三项次要终点：总生存、发生不良事件的受试者人数和肺癌功能评估问卷。[发表论文](https://doi.org/10.1038/s41392-025-02358-w)按复合终点报告 BMFS，两给药组与观察组比较的 HR 为 0.53 和 0.54（名义 P＝0.012、0.016）。[字段复核](evidence.json)
2. **修订方案给同一目标样本量两种假设。** [试验方案 v3.0](https://pmc-oa-opendata.s3.amazonaws.com/PMC12391381.1/41392_2025_2358_MOESM2_ESM.docx)正文及变更附录“统计假设及样本量”段对 318 人、198 个事件使用目标 HR **0.60**；同附录“3.1 试验设计”修订段对同一人数和事件数写 **0.76**，两段均列 85% 功效和双侧 0.05。[统计分析计划 §4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12391381.1/41392_2025_2358_MOESM3_ESM.docx)及[论文统计方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC12391381/)均列 0.60。[字段复核](evidence.json)

## 公开时间线与复核

- 2013-10-15：期刊所附计划的变更附录记录 v1.0，拟纳入 477 人，以 363 个 DFS 事件作最终分析，目标 HR 0.70。登记 [NCT01996098](https://clinicaltrials.gov/api/v2/studies/NCT01996098)在 2013 年 11 月首次公开。
- 2014 年 7 月至 2021 年 12 月：[论文结果](https://pmc.ncbi.nlm.nih.gov/articles/PMC12391381/)所报筛选窗口；251 人随机分组。论文说明入组缓慢及相关研究结果发表后提前终止。
- 2020-09-01：公开附件 v3.0 署明的修订日期，位于上述筛选窗口内。DFS 继续作为主要终点；新增 BMFS 为次要终点，计划改为 318 人、198 个 DFS 事件。
- 2024-09-05：[登记 API](https://clinicaltrials.gov/api/v2/studies/NCT01996098)所列最近公开日期，登记列 251 人，主要终点仍是 DFS。
- 使用 Python 3 标准库运行 `python verify.py`，以期刊存档的两个 DOCX 和登记 API 核对关键字段；离线可将方案、计划及登记分别保存为 `2.docx`、`3.docx` 和 `registry.json`，执行 `python verify.py 本地目录`。版本校验与输出见 [evidence.json](evidence.json)。本仓库保存字段摘要与核验程序；附件由原刊提供。

以 DOI、试验号和 BMFS 算式主题词检索公开文献；[Blacklight 随机数索引](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)按 DOI、NCT 号和试验简称为 0 项，[Crossref 原论文元数据](https://api.crossref.org/works/10.1038/s41392-025-02358-w)的关系和更正字段无记录。这些来源各有覆盖范围。

## 证据边界与说明

登记比较限于公开 API 当前版本；历史接口在本次访问返回 403。2013 年计划内容来自期刊公开的 v3.0 变更附录，而非独立取得的 v1.0 原件。登记未列 BMFS 不等于该终点未经过适当的方案修订；公开源未确认修订时哪些人员已看过分组结果。死亡日期也可能在数据中等于末次随访日期并正确标记为事件；算式的写法不能代替对实际事件编码和分析数据的核对。0.76 与 0.60 的冲突位于设计记录，不是对观察 HR 的独立再估计。以上核对不推断作者动机，也不改变论文的主要终点身份。核查日期 2026-12-18（UTC）。
