# 同一组 72 个数被列为肿瘤体积和相对体重：Wang 等，补图 S30

## 核实的问题

1. **源表给两种测量填了同一组数。** [作者工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC12992620.1/41392_2026_2607_MOESM2_ESM.xlsx)的 `Supplementary Figure 30b-h` 页将 `D4:O9` 标为肿瘤体积（mm³），将 `D14:O19` 标为相对体重（W/W₀）。两处各列出四组、每组三列、六个观察日；**72/72 格的原始数值字符逐格相同**。[72 对单元格及原值](paired-values.csv)
2. **两幅刊图展示不同指标和量级。** [原版补图 S30b/c](https://pmc-oa-opendata.s3.amazonaws.com/PMC12992620.1/41392_2026_2607_MOESM1_ESM.docx)中，S30b 展示肿瘤体积，S30c 的相对体重轴为 0.9–1.1，四组从 1.0 起步。工作簿标为体重的 12 个基线值却为 **179.13–215.55**。即使各列先除以其第 0 天值再按组取均值，PBS 和低剂量组在第 14 天仍分别得到 **5.640、2.485**。[逐日复算与原件指纹](results.json)

## 对论文哪条论证有影响

[正文结果](https://pmc.ncbi.nlm.nih.gov/articles/PMC12992620/)引用补图 S30b、c 比较静脉给药的肿瘤生长及体重变化，用中剂量和高剂量组的体重表现解释剂量选择。工作簿两块数据在第 14 天均产生如下肿瘤体积量级的均值；其组别次序和量级与补图 S30b 相符。独立再现 S30c 的体重均值、误差线和组间比较，需要相应的称重记录或相对体重序列。

| 量及出处 | PBS | 低剂量 | 中剂量 | 高剂量 |
|---|---:|---:|---:|---:|
| 第 0 天，两个数据块的各组均值 | 198.876 | 202.458 | 206.583 | 194.914 |
| 第 14 天，两个数据块的各组均值 | 1,122.780 | 499.245 | 238.860 | 205.044 |
| 每列第 14 天值除以该列第 0 天值，再按组取均值 | 5.640 | 2.485 | 1.164 | 1.058 |

数据见[原始数值转录](paired-values.csv)和[组均值](results.json)。相对体重是同一只动物当日体重与基线体重的比值；最后一行是对“工作簿保存绝对值，作图时才归一化”这一解释的直接检验。

## 对照与复现

- **原刊与归属。** Wang 等，*Signal Transduction and Targeted Therapy* 11, 96（2026），[DOI](https://doi.org/10.1038/s41392-026-02607-6)，[PubMed](https://pubmed.ncbi.nlm.nih.gov/41839838/)；[主办方为四川大学华西医院](https://www.nature.com/sigtrans/partner)。[期刊归档 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12992620.1/PMC12992620.1.xml)的 Data availability 段列出 S30b–h。S30 图注明确 b、c 均为每组 3 只动物。
- **独立读取。** 初筛在三个有开放数值工作簿的肿瘤或神经研究中寻找跨表格或跨区域完全相同的连续有序数值，候选需由原图解释。此处以 `openpyxl` 发现匹配，再以[独立的标准库脚本](verify_s30.py)直接解析工作簿内部 XML，逐格核对数值文本及十进制值。对六个观察日、四组和每组三列进行了完整覆盖。
- **正对照。** [正文图 5b](https://pmc.ncbi.nlm.nih.gov/articles/PMC12992620/#Fig5)与[补图 S29](https://pmc-oa-opendata.s3.amazonaws.com/PMC12992620.1/41392_2026_2607_MOESM1_ESM.docx)分别展示同一肿瘤生长实验的汇总和逐只曲线；两个对应工作表的 `D3:AV10` 有 **360/360** 个相等值。这是同一测量的两种展示。**错位对照：**在 S30 中保持列位置，将第二块的观察日循环错开一格，得到 **0/72** 格相等。[对照结果](results.json)
- **运行方式。** `python verify_s30.py --out check` 会下载两个固定版本的作者附件，验证 SHA-256，并输出 CSV 与 JSON。也可加 `--source-dir 路径` 使用已下载原件；加 `--figure-out S30.jpeg` 可提取作者补件中 S30 图注前的原版图像，目视比较 b、c 轴及轨迹。
- **既有记录。** 按 DOI、PMID、PMCID、题名关键词核查了 [Blacklight 的论文表](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)、Metascience Observatory 的[数值复制](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan)及[随机数](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng)两张导出表和 [Handmer 原调查](https://science.caseyhandmer.com/alzheimers/)；对应记录数均为 0。原 DOI 的 Crossref 更新关系和 PubMed 关联更正记录均为空。来源、检索范围、版本指纹和限制见[排重清单](prior-checks.json)。

## 证据边界

本报告确认两套指标在公开源数据文件中指向相同数列。附件编排时复制了上方表格，是与证据相容的一种解释。原版 S30c 有四条体重轨迹；实际称重结果、成图数据和附件编排经过仍需原记录核实。该发现不证明数值由随机数生成、实验造假、作者有主观故意或整个疗效与安全性结论失效。公开排查也不能证明全球首报。
