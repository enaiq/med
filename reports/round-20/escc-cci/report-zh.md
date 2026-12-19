# 食管鳞癌 CCI：分期推断、发现组人数与验证队列复核

## 核实事实

1. **按细胞或按患者计，分期比较的 P 值跨越常用阈值。** [潘等图 2b](https://www.nature.com/articles/s41392-022-00946-8/figures/2) 的 I 期为 **16 人、13,041 个细胞**，II–III 期为 **44 人、31,506 个细胞**。用相同公开得分先汇总每名患者，再做双侧秩和检验，**P=.1110**；把每个细胞分别计作一个观测值，**P=1.20×10⁻¹³⁵**。图 1h、2b 图注均写“Wilcoxon signed-rank”；作者对应的公开代码调用的是独立样本秩和。
2. **发现组主图写 5 人，出版补图列 6 个患者组。** [图 1a](https://www.nature.com/articles/s41392-022-00946-8/figures/1) 将 **7 份肿瘤、1 份癌旁组织**归于 5 人；[原刊补图 S2b/c/e](https://static-content.springer.com/esm/art%3A10.1038%2Fs41392-022-00946-8/MediaObjects/41392_2022_946_MOESM2_ESM.docx) 的单细胞面板列 **6 个患者编号**，[GSE188900](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188900) 的 8 份组织也对应这 6 个编号。
3. **外部队列 44,730 个上皮细胞含 183 个癌旁来源细胞。** 论文第 3 页把 **44,730** 称为恶性细胞数；[张等原始 GSE160269](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160269) 的上皮矩阵含 **44,547 个肿瘤组织来源细胞和 183 个癌旁来源细胞**。肿瘤组织来源列数与图 2b 两组相加完全一致。
4. **补图两个芯片验证面板共享 51 名患者。** 潘等补图 S4e 将 **GSE23400_1**、**GSE23400_2** 画为两个比较面板。依 [GSE23400 原始条目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23400) 逐标题配对：两平台分别覆盖 **53、51 名患者**，交集 **51 名、102 份组织**，并集 **53 名**。这是同一队列的两平台测量。

## 证据链

[潘等原著](https://www.nature.com/articles/s41392-022-00946-8)发表于 2022 年《Signal Transduction and Targeted Therapy》7:122，[四川大学华西医院主办](https://www.nature.com/sigtrans/partner)。

### 图注与实现

| 原刊定位 | 图注比较对象 | 图注检验 | 作者公开实现 |
|---|---|---|---|
| 第 2 页，图 1h | 正常组 4,860 个细胞，ESCC 组 6,801 个细胞 | 配对型 Wilcoxon 符号秩 | 独立样本秩和 |
| 第 4 页，图 2b | I 期 13,041 个细胞；II–III 期 31,506 个细胞；患者分期各自归组 | 配对型 Wilcoxon 符号秩 | 独立样本秩和 |
| 第 4 页，图 2h，配对来源正对照 | GSE53624，119 名患者各有正常及肿瘤两份组织 | 写配对型 Wilcoxon 符号秩 | 此行仅核对来源可构成 119 对 |

[作者公开代码，固定版本，第 56–97 行](https://github.com/pangxueyu233/CCI-in-ESCC/blob/e14f6ea5ac758545d0f5bef1961e4e3620076f65/Confused_score_in_Omics.md#L56-L97) 在前两图的绘图块使用 `stat_compare_means(method="wilcox.test")`，沿用 [ggpubr 0.4.0 的 `paired=FALSE` 默认值](https://github.com/kassambara/ggpubr/blob/v0.4.0/R/stat_compare_means.R#L100-L143)。[R stats 的检验定义](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/wilcox.test.html) 将独立样本秩和与匹配后的符号秩分开。图 1h 的作者仓导出中位数 **21.18788、43.18917** 与原文第 3 页 **21.2、43.2** 的舍入吻合，是该公开绘图块的来源正对照；本文复核的是图注及推断单位。

### 外部阶段比较

- 母研究 [张等，*Nature Communications* 12:5291](https://www.nature.com/articles/s41467-021-25539-x) 的 [Supplementary Data 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-021-25539-x/MediaObjects/41467_2021_25539_MOESM4_ESM.xlsx) 内，`S1a_scCohort` 的 A 列为样本代码、D 列为病理分期。上皮矩阵列头中，I 期 **16 人、13,041 个肿瘤来源细胞**，II 期 **18 人、14,241 个**，III 期 **26 人、17,265 个**；另有 4 份同队列配对癌旁组织提供 183 个上皮细胞。GEO 独立细胞注释表的全部 Epithelial 条目与矩阵列头一致。T/N 对应取材部位，和每个细胞的恶性判定分开。
- 公开 CCI 签名的 **327 个“谱系、基因”条目**与潘等补表 2 相同，其中 **314** 个在张等矩阵有对应行。对各细胞做总计数归一至 10,000 后取 `log1p`，按三组取均值，沿用作者代码的余弦、零值规则和 **10/标准差** 计分。独立复算的肿瘤组织来源细胞中位为 **35.3506**，按一位小数即正文外部组的 **35.4**。
- 由同一批分数先按细胞合并，或先在患者内取中位。后一口径让每名患者参与一次。20–60 的复算范围来自作者绘图代码，是另列的敏感性检验。

| 复算单位与范围 | I 期中位 | II–III 期中位 | 双侧秩和 P |
|---|---:|---:|---:|
| 细胞，完整有限范围 | 33.29 | 36.66 | 1.20×10⁻¹³⁵ |
| 患者内先取中位，完整有限范围 | 32.96 | 35.88 | .11098 |
| 细胞，CCI 20–60 | 32.46 | 33.54 | 2.07×10⁻²⁸ |
| 患者内先取中位，CCI 20–60 | 32.46 | 33.82 | .32334 |

细胞级 P 取渐近秩和，患者比较用精确秩和。完整范围的患者级秩统计量对应随机抽一名晚期及一名早期患者时，晚期患者分数较高的经验比例 **63.64%**。改变观察单位后，中位分数方向一致，精度判读改变。

### 五人、六组与两个芯片

- [图 1](https://www.nature.com/articles/s41392-022-00946-8/figures/1) 来源为 PDF 第 2 页 xref 25。补图档内 `word/media/image2.tiff`（补图 S2），b 画六色患者分组，c 标示六行，e 把第六名患者的两个癌样本和癌旁样本分开显示。同一研究[作者图 1 代码的患者向量](https://github.com/pangxueyu233/CCI-in-ESCC/blob/e14f6ea5ac758545d0f5bef1961e4e3620076f65/scESCC_Ours.md#L76-L87)也有六组。`word/media/image1.tiff`（补图 S1b）所示 **5 行 H&E 代表性病理图**是不同分母；它省去补图 S2 的一组，图示用途是病理展示。
- 潘等原刊第 10 页列 GSE23400_1/2 为 **53 对、51 对**；补图 S4e（`word/media/image4.tiff`）分别绘图。原始 GPL96 与 GPL97 的组织题名给出同一患者的癌旁及肿瘤配对。原研究说明 GPL97 相比 GPL96 少了两对。对同一病例跨平台可检验技术一致性；跨平台的复现与新增独立患者属于两种证据。
- 只按本论文明列样本量的 **5 个芯片分析**计：分母分别为 **17、53、51、17、119** 个配对计数，共 **257** 人次；即使其余研究悉数互相独立，去掉确证跨平台重复后，最多 **206 个不同患者**。这个上界对应方法小节这 5 项。

## 复现与结论边界

在本报告目录运行：

```sh
python -m pip install numpy scipy PyMuPDF pillow openpyxl
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify.py --cache ./source-cache --output reproduced.json
```

附 `--offline` 可用同名原件缓存，附 `--panels ./audit-panels` 可在本地抽取图版。下载原件总量约 168 MB。官方源链接与各文件 SHA-256 分别在 `sources.json`、`results.json`；仓库只保存汇总。取证流程以 [Handmer 的原始项目](https://science.caseyhandmer.com/alzheimers/) 为参考，从原刊到源样本逐名归类，再对公开代码和对照复算。

截至 2026-12-19 UTC，`prior-checks.json` 中的 PubPeer、PubMed、Retraction Watch、Blacklight 和 Metascience Observatory 公开覆盖中对此问题的先行命中数为 0。GSE23400 原始登记已说明同一队列跨芯片，本案的新核查点是它在潘等验证图和分母中的沿用、以及外部队列的患者级复算；Crossref 如遇访问限制，技术状态在 JSON 中单列。

发表图注与作者后来公开的绘图块存在差异，最终制图环境和原分析输出尚待精确核对。供者复算限于该阶段对比的差异证据强度；两组等效需另行检验。原文九队列的 534 人仍保留原文口径，本次可排重范围是五项芯片分析。发现组编号有待原始组织—患者映射厘清。研究动机和其他预后或实验结论均在本核查范围之外。
