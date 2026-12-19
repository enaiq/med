# 肢端黑色素瘤图谱：39个组织标签的供者上限与12条来源署名

1. **Zhao 等摘要称“39 AM patients”；原刊补表 S2 的39个肢端型（AM）标本含两对同人取样，按列名所对应的已知关系，最多37位供者。** 两对分别来自同人治疗前后、同人足趾原发灶与淋巴结转移。18条非肢端皮肤型（CM）记录另含一对原发灶和淋巴结标本，最多17位供者。 [摘要](https://pubmed.ncbi.nlm.nih.gov/40979667/)；[补表 S2，第14–15页](https://www.researchgate.net/publication/395376596_A_comparative_transcriptomic_analysis_at_single-cell_resolution_reveals_acral_melanoma_features_distinct_from_cutaneous_melanoma/fulltext/68c010606f87c42f3b91285a/A-comparative-transcriptomic-analysis-at-single-cell-resolution-reveals-acral-melanoma-features-distinct-from-cutaneous-melanoma.pdf#page=14)
2. **同一补件对 EGA 登录号的署名冲突。** S1 把 EGAD00001009291 的2个AM与10个CM标本归 Poźniak 等（文献27）；S2 的同登录号12行全部归 Li 等（文献28）。这12条占比较组CM的10/18、AM的2/39。[EGA 原登记](https://ega-archive.org/studies/EGAS00001006488)与[Poźniak 等论文资源表](https://www.cell.com/article/S0092867423013223/pdf#page=23)对应文献27；[Li 等论文](https://pubmed.ncbi.nlm.nih.gov/35247927/)对应 GSE189889。
3. **另一份使用相同 GEO 来源的图谱把17条外部单细胞记录称为17位患者。** Li 等 2025 附表按 `scRNA-seq = YES` 筛出17条外部标本，表内供者字段有13个代码。按两条上游真实配对链还原，这17条最多对应14位供者；表 S1 第38与41行把上游两名不同供者并作同一码。 [Li 等 2025 正式论文](https://doi.org/10.1158/1078-0432.CCR-24-3164)；[正式表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12163602.1/ccr-24-3164_table_s1_suppts1.xlsx)

## 一、国内原刊的标本账

Zhao 等，*Chinese Journal of Cancer Research* 37(4):558–574（2025），[10.21147/j.issn.1000-9604.2025.04.09](https://doi.org/10.21147/j.issn.1000-9604.2025.04.09)。该刊由[中国抗癌协会主办](https://www.cjcrcn.org/about.html)。核查以补表 S1–S2 原始排版第14–15页为底本，两处公开载体提供的15页 PDF 逐字节一致，SHA-256 为 `a52664ea0dab6cfd71f3a0009b03fa79c10bfbfb016664df37b0ec1d2712dae2`。 [正式正文及附录入口](https://pmc.ncbi.nlm.nih.gov/articles/PMC12444355/)

| 原刊补表 S2 的来源 | AM标本 | CM标本 | 公开来源对供者数的约束 |
|---|---:|---:|---|
| HRA006779，本地 | 21 | 4 | 按每标本各一名供者计上限 |
| [GSE215120](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215120)，Zhang 等 | 7 | 4 | AM 一对治疗前后；CM 一对原发和淋巴结，同批最多6 AM、3 CM供者 |
| [GSE189889](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189889)，Li 等 | 9 | 0 | 原文明确9件来自8人；同一供者配有足趾原发与淋巴结转移标本 |
| [EGAD00001009291](https://ega-archive.org/studies/EGAS00001006488)，仅肿瘤细胞 | 2 | 10 | 按每标本各一名供者计上限 |
| 合计 | 39 | 18 | **AM ≤37；CM ≤17** |

S2 的 GEO 行逐一对上两份官方登记的全部条目。上限仅扣除三组已被原研究证实的同人关系，其他来源均按每件各一人处理。两类图谱也应分开：正文全细胞分析写37 AM、7 CM；S2 标为“All cell types”的输入有37 AM、8 CM，EGA 另列2 AM、10 CM供肿瘤细胞分析。对应的肿瘤细胞清单是39 AM、18 CM。 [正文 Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC12444355/#:~:text=Integrative%20single-cell%20transcriptomic%20atlas)；[Zhang 等原刊](https://www.nature.com/articles/s41467-022-34877-3)；[Li 等九标本原研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC9106889/)

来源署名与标本细胞范围分属不同字段。EGA 的12条记录均保留正确的 accession 和“Melanoma cells only”描述；发生冲突的是 S2 的 `Reference` 列。正式归档把该项目列入 Poźniak 等的原始研究，原提交包含23名患者的46份标本；此总量与 Zhao 选中的12条样本是两个口径。 [Zhao 补表第14–15页](https://www.researchgate.net/publication/395376596_A_comparative_transcriptomic_analysis_at_single-cell_resolution_reveals_acral_melanoma_features_distinct_from_cutaneous_melanoma/fulltext/68c010606f87c42f3b91285a/A-comparative-transcriptomic-analysis-at-single-cell-resolution-reveals-acral-melanoma-features-distinct-from-cutaneous-melanoma.pdf#page=14)；[EGA 原研究](https://ega-archive.org/studies/EGAS00001006488)

## 二、同一来源链的独立交叉检查

Li 等 2025 [10.1158/1078-0432.CCR-24-3164](https://doi.org/10.1158/1078-0432.CCR-24-3164) 是外文刊上的对照论文。其 Methods 对本地25名之外的记录写17位患者；工作簿 `Sheet1` 第37–53行正好是用于单细胞分析的17件外部标本。逐样本对回 GEO 获得 Zhang 8件／6人、Li 9件／8人，跨来源最多14人。附表的 `patients` 列额外合并了一处：第38、41行是 Zhang 原文发现组中的两名不同病人，却使用一个代码；补充临床表把两份材料分列。实际供者数与现在表中代码数因此分别记为最多14及13。 [AACR 原文 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12163602/#:~:text=remaining%2017%20patients)；[AACR表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12163602.1/ccr-24-3164_table_s1_suppts1.xlsx)；[Zhang 附件临床表](https://pmc-oa-opendata.s3.amazonaws.com/PMC9700682.1/41467_2022_34877_MOESM1_ESM.pdf)

不同发表共享数据也有明示的实例：Zhao 的生存分析应和单细胞图谱区别；论文明确说68名足底病例来自本组既有队列。同组早先论文也披露该68病例队列和 HRA006779 登录号。 [Zhao 原文预后方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC12444355/)；[Tian 等较早原著](https://www.thno.org/v15p3900.htm)

## 三、同源图版的视野统计与供者复算

Zhang 等 Fig.3F 及 Fig.5C–E 已在各自图注写明25个 AM 视野、15个 CM 视野，工作簿每件组织有5个视野。在同一原始文件中依次将视野直接排序、每件组织取均值、每位供者的全部视野取均值。每层均作双侧秩和；有并列的 Fig.3F 视野采用有连续性校正的正态近似，另三项视野采用精确方法。 [正式图3](https://www.nature.com/articles/s41467-022-34877-3/figures/3)；[正式图5](https://www.nature.com/articles/s41467-022-34877-3/figures/5)；[作者逐视野工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC9700682.1/41467_2022_34877_MOESM4_ESM.xlsx)

| 原刊图 | 视野25／15的复算 P | 组织5／3的精确 P | 供者4／2的精确 P |
|---|---:|---:|---:|
| 3F，Treg比例 | 2.33730×10⁻⁶ | .035714 | .133333 |
| 5C，PD1阳性比例 | 2.20408×10⁻⁷ | .035714 | .133333 |
| 5D，TIM3阳性比例 | .000129288 | .071429 | .133333 |
| 5E，GZMB阳性比例 | 5.96639×10⁻¹⁰ | .035714 | .133333 |

视野层四个 P 均复现。供者层的四项排序保持原方向；6名供者中挑2名作一组只有15种等概率分配，双侧最小值为2/15。Fig.3F 正文的 .137 与 .056 可用“每件组织的视野中位数，再取组平均”复现（.137272 与 .055812）；视野数据直接合并的组中位数为 .135294 与 .053191。这里将这些口径分别保留。

## 四、复现

```bash
python -m pip install pymupdf openpyxl scipy
python verify.py --cache source --output recheck.json
cmp results.json recheck.json
```

[原件清单](sources.json)给出下载、字节数及 SHA-256；[results.json](results.json)保留表格汇总与精确检验值。程序读取公共登记、正式附表和上游作者工作簿，仅写出汇总；2026-12-19 UTC 的检索登记与相应阳性对照见 [prior-checks.json](prior-checks.json)。

## 解释边界

供者上限以补表所列标本和已经证实的配对为准；同人多病灶、异时标本仍是合法的单细胞观测。全细胞输入清单与结果总数的一件CM差异可能对应质量过滤或纳入范围。引文栏的冲突不证明原登录号或存档材料在分析时选错；按供者复算不同于否定方向性或其他实验证据。上述证据不归因于主观行为，既有记录的检索范围见日志。
