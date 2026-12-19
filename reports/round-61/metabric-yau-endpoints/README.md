# 三阴性乳腺癌模型的两项外部验证：Yau 终点与 METABRIC 时间轴

## 核查发现

1. **图 2D 标作总生存，原档远处转移无事件生存（DMFS）逐点复得图中风险人数。** 胡修东等在《现代检验医学杂志》列“Yau-2010-TNBC 166 例”，外部验证图 2D 纵轴为 `Overall Survival (%)`。官方 UCSC Xena 的 166 条 `pam50subtype = Basal`，按 `DMFS.time`（年）计时，复得图下两组合计的全部六个数 **166／130／116／98／68／39**。该组 26 条 ER 阳性、10 条 ERBB2 阳性，其中 3 条两者均阳性；133 条两项均阴性。[原文第 7、9 页](https://lib.zjsru.edu.cn/25-7.3-1.pdf#page=4)；[Xena 临床原表](https://ucscpublic.xenahubs.net/download/YauClinical_public/YauClinical_public_clinicalMatrix.gz)；[Yau 等原论文](https://doi.org/10.1186/bcr2753)。
2. **METABRIC 图 2E 的 299 条可在旧版表达档中复得；其横轴风险人数对应每源月约 12 轴单位。** 方法列 297 条，图例和起点风险表均为 **187+112=299**。cBioPortal 2018 年发布的 1,904 张表达阵列，连接同版临床表并选三项受体标签均阴性、OS 完整，得到 **299**。同一组的原始 `OS_MONTHS ×12` 复得图下全部六点 **299／188／127／74／26／1**；按 365.25/12 天每月得到 **299／248／203／176／147／128**。固定这 299 条，满足图六点的线性倍率为 **[11.978668，12.017560)** 轴单位／月，而图轴写 `Time in days`。[原文图 2E](https://lib.zjsru.edu.cn/25-7.3-1.pdf#page=4)；[cBioPortal 2018 官方档](https://github.com/cBioPortal/datahub/tree/5a1688049fd636be23d49e5f3ac080fd56fca4e2/public/brca_metabric)。
3. **胡文所指 Xena Yau 表提供 6 个模型基因中的 5 项。** 审计逐行检查 Xena 公共表达文件的名称和 [NCBI/MedlinePlus 所列 FREM1 别名](https://medlineplus.gov/genetics/gene/frem1/)，命中 HAPLN1、ITGB4、FBLN5、ADAM9、SDC1 五项；FREM1 字段命中为 0。五项发布权重、原表达值和固定 79／87 项分层的对照复算，DMFS HR **1.202 [0.715, 2.022]**、log-rank **P=.4882**。图 2D 列 **HR 2.03 [1.19, 3.47]，P=.008**。[原文评分公式及图2](https://lib.zjsru.edu.cn/25-7.3-1.pdf#page=3)；[Xena 表达原档](https://ucscpublic.xenahubs.net/download/YauClinical_public/YauGeneExp_genomicMatrix.gz)。

## 原刊地点与复算口径

胡修东、臧洪婧、陈睿鹏。《生物信息学分析构建三阴性乳腺癌基于基底膜相关基因的风险评分模型》。《现代检验医学杂志》2025;40(3):6–12，DOI [10.3969/j.issn.1671-7414.2025.03.002](https://doi.org/10.3969/j.issn.1671-7414.2025.03.002)。来自期刊提供的[全文](https://lib.zjsru.edu.cn/info/1707/58546.htm)的定位：§1.1 为数据源和 156／166／297 例；§2.2 为固定 6 项系数；§2.3 为风险阈值 2.047 与验证结果；纸页 9 的图 2D、2E 为两项外验。

### Yau：终点与入组是两项区别

出版图 2D 高、低两层的初始人数为 79 和 87；风险人数按各时间的观察时间大于或等于该时点计数，以两组总人数核对时无需推断分组。Xena 临床表为 683 个键，682 条有完整 `DMFS` 与 `DMFS.time`，列以 `DMFS.unit=years` 定义单位，`e_dmfs` 与 `t_dmfs` 是重复登记列。该表既有 PAM50 表达分型，也分别记录 `er` 与 `erbstat`（ERBB2）。对照及风险表如下：

| 第 9 页图 2D；横轴标示天数 | 0 | 730 | 1460 | 2190 | 2920 | 3650 |
|---|---:|---:|---:|---:|---:|---:|
| 原图高风险组 | 79 | 57 | 47 | 41 | 24 | 8 |
| 原图低风险组 | 87 | 73 | 69 | 57 | 44 | 31 |
| 原图两组合计 | 166 | 130 | 116 | 98 | 68 | 39 |
| Xena PAM50 Basal：DMFS | 166 | 130 | 116 | 98 | 68 | 39 |
| Xena ER、ERBB2 双阴性：DMFS | 177 | 142 | 127 | 109 | 73 | 43 |
| Xena PAM50 Basal 且双阴性：DMFS | 133 | 102 | 92 | 79 | 53 | 30 |
| Xena 另一个分型字段 `Recomputed_Subtype` 的 Basal：DMFS | 178 | 143 | 124 | 106 | 75 | 47 |

其中 `pam50subtype=Basal` 的 166 条有 57 个 DMFS 事件。用 365、365.25 或 366 天／年，六个合计数完全一致。ER 与 ERBB2 交叉数为双阴 133，仅 ER 阳 23，仅 ERBB2 阳 7，双阳 3。Yau 2010 原文将 DMFS 作为端点，其原始队列部分的 HRneg/Tneg 定义与 Xena 整合版本不同；[Xena 本版表达说明](https://ucscpublic.xenahubs.net/download/YauClinical_public/YauGeneExp_genomicMatrix.json)描述了 GSE2034、GSE5327、GSE7390、NKI295 四来源及 DWD 批校正。

五项敏感性复算使用 166 条及公开矩阵原表达值，按文中五个相应系数求和。分数排序取最高 79 条可固定图的分组规模，复得高风险一列 **79／62／54／44／27／12**；各组中位数切分的 HR 1.166 [0.693, 1.962]，log-rank P=.5640。原结果数字与分层曲线差异，与上面逐时点的全体分母匹配分开记录。

### METABRIC：历史档、分母与时间倍率

按表达矩阵表头的公开样本键连接同一发布版本的样本表和患者表；三阴性定义为样本表 `ER_STATUS`、`PR_STATUS`、`HER2_STATUS` 均 `Negative`，OS 原始时间单位为月。2018 档含 1,904 个表达键，2024 档含 1,980 个，前者全部见于后者。两档临床原始清单均为 2,509 个患者键；表达可用与三受体状态齐全后分别是 299 和 320 条，[2024 官方发布快照](https://github.com/cBioPortal/datahub/tree/45dcc57fb4007480207102cf48645c08c0c378ec/public/brca_metabric)可对照。

| 第 9 页图 2E；横轴标示天数 | 0 | 730 | 1460 | 2190 | 2920 | 3650 |
|---|---:|---:|---:|---:|---:|---:|
| 原图高风险组 | 187 | 115 | 78 | 49 | 16 | 0 |
| 原图低风险组 | 112 | 73 | 49 | 25 | 10 | 1 |
| 原图两组合计 | 299 | 188 | 127 | 74 | 26 | 1 |
| 2018 完整 299 条：OS 月 ×12 | 299 | 188 | 127 | 74 | 26 | 1 |
| 2018 完整 299 条：OS 月转天（365.25/12） | 299 | 248 | 203 | 176 | 147 | 128 |
| 2024 的 320 条 OS，任取 299 条、正确换天的风险人数下界 | 299 | 247 | 197 | 168 | 138 | 117 |
| 2024 的 320 条 RFS，任取 299 条、正确换天的风险人数下界 | 299 | 216 | 179 | 157 | 131 | 109 |

下界由源档在风险人数减去最大可移除量（320−299=21）得到。2018 的 299 名固定后，对于任一正时点 `d`，若图在风险人数为 `k`，把源时间按降序记成 `v[k]`，倍率 `a` 满足 `d/v[k] ≤ a < d/v[k+1]`。五个时点的区间交集给上述狭界。若使用与各点一致的倍率 12，图的“3650 天”对到 **304.17 源月，约 25.35 年**；两年标示点 730 对到 **60.83 源月，约 5.07 年**。2018 三受体口径的 299 条共有 161 个 OS 死亡事件。

### 在先材料与新颖性

- [Yau 等 2010 原论文](https://doi.org/10.1186/bcr2753)与 [UCSC Xena 数据说明](https://ucscpublic.xenahubs.net/download/YauClinical_public/YauClinical_public_clinicalMatrix.json)为端点和档案背景。[2022 CXCL14 文章图 1C](https://www.mdpi.com/1422-0067/23/16/9314)亦明确用 Yau 的 DMFS，属于在先正对照。
- [Curtis 等 2012](https://doi.org/10.1038/nature10983)及 [Pereira 等 2016](https://doi.org/10.1038/ncomms11479)是 METABRIC 母档发表。两次 cBioPortal 快照是同一亲代队列的数据发布，作为这里的版本控制。
- 2026-12-19 以胡文题名、DOI、作者、Yau、METABRIC、图 2、终点、299、勘误及更正词检查期刊原文、PubPeer、[Blacklight](https://blacklight.science/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)的可检索记录。可复核增量为这篇论文两张验证图的点对点分母、标注、基线病例构成和时间倍率，附印本 297／299 对照。

## 复查

[复算脚本](verify-audit.py)｜[风险表、源文件链接与 SHA-256](audit-results.json)。输入仅用公开平台处理表，不分发个案键；旧档与 2024 档的表达文件仅读第一行，不需下载整矩阵。首次下载使用系统 `curl`；期刊 PDF 原件第 4 页可用 `pdftoppm -f 4 -l 4 -r 200 -png`独立核对。

```sh
OPENBLAS_NUM_THREADS=1 python3 verify-audit.py --cache ./source-cache --fetch > rerun.json
cmp audit-results.json rerun.json
```

## 限定

风险表总人数与来源六点一致，并不识别各高低分组实际名单；现有证据也不排除作者使用另外的数据衍生、分型或独立死亡资料。Xena 的 ER/ERBB2 标签并非实验室重新测定，且本表没有单列 PR 或总生存；PAM50 basal 与免疫组化三阴性不是同义标签。五项权重是公开矩阵输入的敏感性检查，不能替代包含第六项的原始分析。固定队列、时间零点和常数换算是倍率区间的条件；绘图代码里的端点命名、绘图单位标签和入组数字的其他解释需由原始分析工件区分。共同线性换算本身不改变风险时序下的 HR 或 log-rank P，却改变图上时间的读法。以上证据不作作者意图或正式科研失信的判定。
