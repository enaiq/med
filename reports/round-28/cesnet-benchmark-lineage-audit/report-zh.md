# CESnet：随机参照、结直肠癌基准与药物试验标签复核

1. **图 S25 的直方图包含 1,000 次计数，最高单柱 246；图注和方法段写 100 次。** 红线右侧有 21 次，图示单侧经验 P 为 **.021**（加一 **.02198**）；对应公开档案原始 P 为 **.0003261893**、校正 P 为 **.0037870703**。公开代码使用正态尾概率。图中吡格列酮盐酸盐 TC 记为 **8.16×10⁻⁵**，与发布结果 **8.1575195×10⁻⁵** 相符；正文所引同一图的 TC 值为 **1.39×10⁻³**。
2. **图 4E 的 102 个有效药物实际由 HT29 和 HeLa 两个细胞系支持。** 所列 15 个系中，其余 13 个在分析使用的 GEO 签名表各有 0 条。HeLa 是 ATCC CCL‑2 宫颈癌细胞，LINCS 原目录将其标为大肠。公开数据复得 Spearman ρ=.302952；固定同一批 102 个药物，仅用 HT29 后 75 个表达逆转分数发生变化，ρ=.318955。
3. **图 5B 的 17 个癌种使用同一组 169 个泛癌试验阳性药名作为参照。** 17 个发表代码附件的 F1 值均可逐项复算。表 S6 的 732 个药名–癌种组合中，261 对命中这个泛癌标签，对应 37 个独特药名。该计分的验证单位是药物有无任一癌症试验记录。
4. **表 S12 的 7,015 个药名对应 6,965 个 PubChem ID；表 S6 的 145 个候选药名对应 144 个 ID。** 同一 PubChem ID 的两个甘精胰岛素拼写，在肾透明细胞癌 `KIRC` 和前列腺癌 `PRAD` 中各占两行；按分子–癌种去重，732 个组合成为 730 个。沙丁胺醇两种写法的 17 个校正 P 逐项相同。

## 1. 图 S25 的频数、观察值与检验

原文：Lee 等，*Genomics, Proteomics & Bioinformatics*，[10.1093/gpbjnl/qzaf070](https://doi.org/10.1093/gpbjnl/qzaf070)。定位：*Selection of repurposing candidates*，结果节 *In silico drug repurposing of approved drugs*，[官方补充包](https://pmc-oa-opendata.s3.amazonaws.com/PMC13221244.1/qzaf070_supplementary_data.zip)中的 Figure S25、补充图说明、表 S6 和 S12。固定[作者 GitHub 提交 330380a8](https://github.com/SBIlab/CESnet-repurposing/tree/330380a8fa9dd11cde04578e54d756d0837d9090)。

用 S25 原 PDF 的 y 轴刻度换算 50 个连续等宽灰柱，频数都落在整数的 0.00081 内，合计 1,000，最高 246。独立从 PDF 的 x 轴刻度与红线坐标得 TC≈8.1575×10⁻⁵，且红线所在柱为零。其右四个非零柱为 5、2、4、10，总数 21。以图示分布为参照，用上尾计数得到 21/1,000；采用加一得到 22/1,001。这个同药同癌种的 TC 与作者发布结果精配，统计尾值仍有上述差异。

对于 100 次抽样，常规经验 P 的最小正值是 .01，采用加一则为 1/101≈.009901。标准 BH 调整满足 `qᵢ ≥ pᵢ`，同时 `pᵢ = 0` 时 `qᵢ = 0`：对按 P 排序的第 (i) 项，后续每个 (mp_j/j) 都至少为 (p_i)，而 (p_i=0) 则自己的候选项为 0。因此两种常规经验计数均产生相应的最小正 q。已公开的 732 个阈值内组合与 S6 完全一致，其中 **546 个正 q<.01、545 个正 q<1/101**。[公开代码第 47–53 行](https://github.com/SBIlab/CESnet-repurposing/blob/330380a8fa9dd11cde04578e54d756d0837d9090/code/3_drug_candidate_analysis/calculate_TC_score_significance.py#L47-L53)由随机参照的均值、标准差算 z，再取 `stats.norm.sf(zscore)`；这个连续尾部方法可给出更小的值。脚本第 27 行的 `perm_num=1000` 是声明，所遍历的是载入的匹配组。

## 2. 图 4E 的组织谱系及同分母复算

[原图 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13221244.1/qzaf070f4.jpg)；[GSE70138 原始提交](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138)及[作者归并脚本](https://github.com/SBIlab/CESnet-repurposing/blob/330380a8fa9dd11cde04578e54d756d0837d9090/code/3_drug_candidate_analysis/creed_zhang_score_correlation.py#L29-L45)。这次读回的 GEO Phase II 两个解压文本与 GitHub 副本字节一致。官方 Phase I [GSE92742](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742) 也将同一 ATCC CCL‑2 的 HeLa 标成大肠；[Cellosaurus CVCL_0030](https://www.cellosaurus.org/CVCL_0030)及[原保藏方 ATCC](https://www.atcc.org/products/ccl-2)均标宫颈。

用公布的 118,050 个 L5 签名，依作者脚本取每药物每细胞系最大的逆转值，再取跨系中位数。PubChem 一对一合并后，图 4E 的有效 102 个药物里，HT29 有 102 个，HeLa 有 75 个，27 个只有 HT29。(ρ=.302952, P=.00196791)，与图标 .303、.00198 相近。HeLa 移除后，仍是同一 102 个药物；(ρ=.318955, P=.00108555)，最大药物排名改动 53 位。图中标注的 TAK‑733 逆转分数由 .12253 变为 .10160。图 4B 的药敏数据来自单独的 PRISM 分析，不是图 4E 的 L1000 记录。

## 3. 泛癌标签、同分子别名与试验口径

[作者脚本](https://github.com/SBIlab/CESnet-repurposing/blob/330380a8fa9dd11cde04578e54d756d0837d9090/code/3_drug_candidate_analysis/calculate_repurposing_performance.py)仅由表 S12 的 `Cancer(s)` 字段构造每个癌种的参照列。正类 169、其余 1,044 个名称；转置后的 17 个参照向量只有 1 个唯一值。将这 17 个参照列作循环置换，全部 F1 保持原值。例如 LUAD 39 个候选中 14 个命中泛癌标签，F1=28/(39+169)=.134615。按[原图 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC13221244.1/qzaf070f5.jpg)举例的登记核查，三个被引试验的主要终点分别围绕安全性或肿瘤缺氧：[Eflornithine 联合试验](https://clinicaltrials.gov/study/NCT05500508)覆盖多类实体瘤并列 NSCLC，[Atovaquone 试验一](https://clinicaltrials.gov/study/NCT04648033)及[试验二](https://clinicaltrials.gov/study/NCT02628080)登记 NSCLC。是否登记试验、癌种匹配及是否验证疗效是三种不同的证据。

原方法段以 PubChem ID 选择来控制同义词重复。按公开 ID 审计后，S12 的 97 个名称行处于重复 ID 组；待重定位的 1,213 个名称为 1,210 个 ID。S6 的重复候选为 PubChem **118984454**（甘精胰岛素），两个写法各见于 KIRC、PRAD。PubChem **2083**（沙丁胺醇的两种表内写法）为完整方向对照：公开 TC、原始 P、校正 P 均 17/17 相同。表 S12 中 Eflornithine 归在皮肤科／整形，同时 FDA 已于 2023 年 12 月批准其一个产品用于高风险神经母细胞瘤；Rapamycin 对应 Sirolimus，FDA 于 2021 年批准了一个特定白蛋白结合制剂用于恶性 PEComa。这两项用来核对“已获批非癌药物”的药名和监管时间口径，适应证与具体制剂由[各自 FDA 记录](https://www.fda.gov/drugs/cancer-approvals/fda-approves-eflornithine-adult-and-pediatric-patients-high-risk-neuroblastoma)、[FDA FYARRO 记录](https://www.accessdata.fda.gov/scripts/opdlisting/oopd/detailedIndex.cfm?cfgridkey=616217)区分。

## 补件

[图 S25 单项敏感性](s25-tail-addendum-zh.md)：同一校正家族下，把该项输入改为图示经验 P 后，校正值保守下界为 .067973。

## 复算

[verify.py](verify.py)、[results.json](results.json)、[sources.json](sources.json)固定了坐标、计数、统计和公开来源 SHA-256。用 Python 3、NumPy、pandas、SciPy、openpyxl、PyMuPDF，执行 `python verify.py`；如来源有新版本，可下载清单所列快照后使用 `--source-dir`。输出为公共细胞系、已发表图表和聚合比较。

## 既有披露与解释范围

[查重记录](prior-checks.json)区分 LINCS 已公开的源标签与本次定位的图 4E 分母效应、S25 矢量尾计数、药物参照粒度和分子级去重。S25 的 .021 是读出图示参照的条件性上尾值；实际匹配组、绘图草稿、确切历史运行、种子与多重校正族均需作者原始资料。图 4E 的去 HeLa 分析保留该网络的正相关；它未重做图 4F 的四网络比较，也未推翻独立 PRISM 分析。泛癌试验标记可用于验证试验存在；它本身不验证某一癌种的新适应证疗效。本报告不判断作者意图。
