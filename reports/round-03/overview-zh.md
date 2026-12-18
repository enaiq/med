# 第三轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 原始出处与仓库复核 |
|---|---|---|
| EXELOX 胃癌 III 期试验 | “事件数、全组人数”作为 Fisher 表的两列，逐格重建表 2 的 40/40 个刊载 P 值；以实际患者的“有事件、无事件”两列计算，19/40 与刊载显示相符。贫血、食欲减退、呕吐跨越名义 P=0.05；另有缓解率分母差异。 | [原刊表 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC9017757.1/PMC9017757.1.pdf#page=9) · [分案](exelox/report-zh.md) · [逐格复算](exelox/comparisons.csv) · [下游病例重分析](exelox/fars-downstream/report-zh.md) |
| HNF4A 胃癌研究图 3C/D | 六对全景与局部照片的相同组织特征实际缩放 1.264–1.319 倍；按两图各自红线像素长度及 200/50 μm 标签，要求 3.750–4.267 倍。两种染色、三组均出现此差异。 | [原刊图](https://pmc-oa-opendata.s3.amazonaws.com/PMC8185874.1/PMC8185874.1.pdf#page=9) · [分案](hnf4a-figure-scale/report-zh.md) · [配准明细](hnf4a-figure-scale/scale-results.json) |
| 肿瘤体积与相对体重的源表 | Wang 等补图 S30 的源文件把两种指标列为两块各 72 格的数据，数值逐格相同。S30c 的纵轴为 0.9–1.1，源表所列体重基线值为 179.13–215.55；各列除以自身基线后，PBS 和低剂量组第 14 日均值为 5.640 和 2.485。 | [作者工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC12992620.1/41392_2026_2607_MOESM2_ESM.xlsx) · [分案](nanozyme-s30/report-zh.md) · [逐格数据](nanozyme-s30/paired-values.csv) |
| 中国阿尔茨海默病年度报告 | 2025 年两表列同一标准化患病率的区间上限为每 10 万人 1,043.2 与 10,430.2，死亡点估计相差 30 人；2024 和 2025 年均刊出相同的 DALY 粗率与总量区间组合，其点估计和区间下限反推分母为 14.24 亿和 28.97 亿。 | [2024 中文版](https://www.qk.sjtu.edu.cn/jdcp/CN/abstract/abstract48583.shtml) · [2025 版](https://doi.org/10.1136/gpsych-2024-102020) · [分案](china-alzheimer-reports/report-zh.md) · [复算](china-alzheimer-reports/results.json) |
| ICWIP 肺癌试验 | 讨论称药物组 58/66 人完成三年用药；结果列同组实际用药时长中位数 32.9 月、下四分位数 20.6 月；按 36 月实足计算最多 33 人。两张同全分析集的图 3 分面列不同年龄分组人数，正文与图 3a 对四个亚组的获益方向标示相反。 | [原刊 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13522608.1/PMC13522608.1.pdf) · [分案](icwip/report-zh.md) · [复核字段](icwip/evidence.json) |
| 淀粉样蛋白 PET 引文到医保申请材料 | 中国 2021、2024 年报用同一篇综述分别报告临床诊断与后续进展；综述所列具体纵向研究从基线 MCI 起步。2025 年企业申请材料引用 95% 和临床前表述，原年报另列特异度低于 60%；申请同时列明预测进展的使用限制。 | [原综述](https://doi.org/10.1002/hbm.24782) · [申请公示](https://www.nhsa.gov.cn/attach/Ypsn2025/YPSW202500407/YPSW202500407.pdf#page=7) · [分案](china-alzheimer-reports/pet-citations/report-zh.md) · [字段](china-alzheimer-reports/pet-citations/fields.json) |
| FSC-Net 图 6 与摘要准确率 | ISIC2019 图 6 为 3,997/4,530（88.23%），HAM10000 为 1,833/2,000（91.65%）；摘要分别列 93.41%、95.84%。ISIC2019 的 BCC 行为 132 张，官方标签数的五分之一下取整为 664 张，其余七行吻合该规则。 | [原始图 6](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/581a/13519823/14b65651e466/swyxgcxzz-43-4-836-6.webp) · [分案](fsc-net/report-zh.md) · [计数](fsc-net/results.json) |
| 尿甲酸早筛引证链 | 2024 中文年报将 AUC 0.797、敏感度 66.7%、特异度 78.9% 引向肠道微生物组研究；2025 年报指向尿甲酸研究，其 ROC 比较认知正常组和已诊断 AD 组。共识所引的同一研究按临床五组比较 PET 状态，组内达到 P<0.05 的为 0/5。 | [2024 中文报告](https://www.qk.sjtu.edu.cn/jdcp/CN/abstract/abstract48583.shtml) · [原 ROC](https://pmc.ncbi.nlm.nih.gov/articles/PMC9747776/#F4) · [分案](urinary-formic/report-zh.md) · [引文复核](urinary-formic/china-2024.json) |
| MCUR1 开放场数据重叠 | 补图 S8e 第 4 周的 16 条四指标记录逐一对应 S7d 两组的子集；另三个观察周的跨图匹配数为 0。此项为两种分析的重叠记录核对。 | [作者工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC13820792.1/41392_2026_2985_MOESM3_ESM.xlsx) · [分案](mcur1-oft/report-zh.md) · [逐格对应](mcur1-oft/matches.csv) |

核查日期：2026-12-18（UTC）。各分案附原始版本地址、核验程序及公开既有记录的查找范围。

## 证据边界与说明

S30 的证据针对公开源表与图版的对应；原始称重记录仍需核对。年度报告的区间换算以同一疾病口径、人群、统计期和可比较的区间定义为条件。ICWIP 的时长约束以同组和文中用药时长定义为前提。各分案区分已核实的报告差异、可行解释与需要原始记录核实的问题。

EXELOX 的 40 个 P 值是按显示精度重建，原分析输入仍需代码或日志确认。HNF4A 的配准核对的是显示倍率与标尺的一致性；标尺的实际校准值需原始显微图。FSC-Net 的图表差异可能与测试划分及汇总口径相关。PET 与尿甲酸分案核对的是引证所支持的人群和结局；MCUR1 原表的共享记录也可能来自有意复用。
