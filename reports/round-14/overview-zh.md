# 第十四轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与证据 |
|---|---|---|
| TINDL 跨药物推断 | 图 3 的 14 种药物为独立观察单位时，刊载相关系数对应的双侧 P 约 .56；正文写 .0393。原作者网络存在各自预测完全相同而内部 Ward 距离不同的参数化。 | [原刊](https://doi.org/10.1016/j.gpb.2023.01.006) · [报告](tindl-inference/report-zh.md) · [复算](tindl-inference/drug-stats.json) |
| 口腔鳞癌 FGF8 生存曲线 | 同一页原图 P=.0282，正文 P=.00282。图上风险集重算 P=.0281607，36 种近邻顺序均与图刊量级吻合。 | [原刊](https://doi.org/10.1038/s41368-021-00111-x) · [报告](oscc-fgf8-logrank/report-zh.md) · [复算](oscc-fgf8-logrank/results.json) |
| MIND-China／SYS-AD 痴呆风险工具 | 专利算例所称丧偶与截图的已婚输入对应不同概率。论文应用图的四个分差符合补表 Cox 系数，主表系数对其中一组示例给出相反排序；另核实原版分母与医院传播的指标口径。 | [原刊](https://doi.org/10.1002/alz.14617) · [报告](mind-china-risk-model/report-zh.md) · [复算](mind-china-risk-model/results.json) |
| 中国 LDCT 筛查指南 | 2025 版把 5 mm 首轮诊断延迟 1.5% 与 6 mm 三轮假阳性减少 36.8% 合为一个阈值对；国家方案起始年龄和 2023 版所引 MILD 死亡终点另有口径差异。 | [2025 原刊](https://doi.org/10.3779/j.issn.1009-3419.2025.102.43) · [报告](ldct-screening-provenance/report-zh.md) · [复算](ldct-screening-provenance/results.json) |
| SWEET 与 CLASS-01 胃癌术式 | 原始入组与后续排除复得 SWEET 214/216，后续部分表格和图的臂标签不同。CLASS-01 三图起点与正文的臂顺序相反；60 月窗口的损失时长应以月计。 | [SWEET](https://doi.org/10.1007/s00464-024-10952-2) · [CLASS-01](https://doi.org/10.1001/jamasurg.2021.5104) · [报告](gastric-surgery-trial-chain/report-zh.md) · [证据](gastric-surgery-trial-chain/evidence.json) |
| 前列腺癌 GEO 验证 | 原刊 319 个验证名额超出公开矩阵 293 列，且总生存图签对应的是公开生化复发口径。另一国刊图面和官方组织样本构成有差异；同一母子队列按 406 行与按 203 人复算的 P 值不同。 | [国内原刊](https://doi.org/10.12122/j.issn.1673-4254.2025.08.09) · [报告](prostate-geo-provenance/README.md) · [复算](prostate-geo-provenance/results.json) |

## 证据边界

各报告列出可复算的公开记录与所采用的条件；公开差异本身不判定研究者意图。
