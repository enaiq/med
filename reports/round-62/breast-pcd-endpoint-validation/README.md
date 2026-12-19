# 乳腺癌预后模型：远处转移终点、模型开发角色和外验登记号

## 核查发现

1. **Jiang 等的 GSE58644 列线图标作总生存，远处转移无事件生存（DMFS）逐点复得原图。** 《Journal of Biomedical Research》图 6F 的 GSE58644 面板写 `Overall survival`，两个分层共 115 人；官方 GSE58644 的 DMFS 正时长、分期已知的 115 条记录在同五个时点产生 **115／89／61／43／8**。图 5B 采用同一档，公开 DMFS 正时长的 312 条记录产生 **312／206／135／67／15**，亦逐点相同。[Jiang 排版初稿，图5、6及方法](https://www.jbr-pub.org.cn/en/article/pdf/preview/10.7555/JBR.40.20260038.pdf#page=13)；[官方字段字典](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58644/suppl/GSE58644_readme.txt.gz)。
2. **同一研究另一个总生存验证入口，图 5H 的 248 人风险表对应公开无病生存（DFS）。** GSE21653 的公开 DFS 时间与事件配对有 252 条，其中 4 条为零月；保留正时长并换算为日，在 0、2,000、4,000、6,000 日复得图的 **248／97／16／1**。研究的总体方法注明各档主要终点为总生存。[第2页 Data acquisition、图5H](https://www.jbr-pub.org.cn/en/article/pdf/preview/10.7555/JBR.40.20260038.pdf#page=12)；[GSE21653 官方表](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21653)。
3. **METABRIC 同时列作建模来源与外部验证。** Jiang 等的方法把 METABRIC 用于 26 基因模型的留一交叉验证（LOOCV），图 4D 纳入同一队列参与 14 个算法的 C-index 排序；图 5E 把 METABRIC（1,978）放在外部验证图组。图 4D 的 Ridge 最高平均 C-index 为 .6659。[第3页开发方法、第9页图4D、第11页图5的标题及图注](https://www.jbr-pub.org.cn/en/article/pdf/preview/10.7555/JBR.40.20260038.pdf#page=4)。
4. **GSE20711 的 1 年 AUC .97 来自一例早期死亡。** 图 5G 的 88 例风险表与源 OS 六个时点全部一致；首年 **1 个死亡、0 个提前删失、87 个对照**。在这个时点，一名病例承担全部病例与对照的秩比较。图印 1 年 AUC .97［.93, 1］。[原图5G](https://www.jbr-pub.org.cn/en/article/pdf/preview/10.7555/JBR.40.20260038.pdf#page=12)；[GSE20711 官方表](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE20711)。
5. **GSE88770 图 5D 的 13／104 分层可从公开芯片风险排序重建。** 固定已发表的同名探针权重，取风险最高的 13 人，复得图的两组完整风险表及 **HR 4.203233［1.883217, 9.381380］、P=.000141570**；相同分数的本队列中位切分为 58／59，且只有 1 人恰等于中位。[图5D及纸页9分层表述](https://www.jbr-pub.org.cn/en/article/pdf/preview/10.7555/JBR.40.20260038.pdf#page=12)；[GSE88770 原档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE88770)。
6. **Yang 等将参与筛基因的同一批 107 张阵列用于所称的外部验证。** 2021 年《Aging》图 1 将 GSE58812（107 例）用于预后基因发现；方法及结果把 GSE103091 中有生存资料的 107 例用于外部验证。母档有 238 张阵列，具公开 OS／MFS 的 **107 个样本键与 GSE58812 全集对应**；两档相同键的 OS、MFS 字段一致。[Yang 原文图1、Materials and Methods／Validation](https://www.aging-us.com/article/203360)；[GSE103091](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103091)；[GSE58812](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58812)。

## 论文与源平台

Jixuan Jiang、Yiwen Wang、Yuju Huang、Weiwen Yan、Shuwei Li、Ruoxi Wang，*The single-cell atlas of programmed cell death signature: A machine learning-based prognostic framework in breast cancer*，中国出版的 *Journal of Biomedical Research*，DOI [10.7555/JBR.40.20260038](https://doi.org/10.7555/JBR.40.20260038)，[PubMed](https://pubmed.ncbi.nlm.nih.gov/42402483/)。数字取自有期刊版头且标 `Unproofed` 的 22 页公开 PDF：纸页 2–3 为端点和模型开发，纸页 8–9 为评分和图 4D，纸页 11–12 为图 5、6；PDF 因封面页顺延一页。

资料获取把 GSE88770、GSE42568、GSE58644 与 TCGA 列为 bulk RNA-seq 训练资料，并把训练及验证数据统一描述为 TPM 格式、用 `log2(TPM+1)` 变换。七个具名 GEO bulk 档的官方实验类型全部是微阵列：[GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570) 为 GSE42568、GSE88770、GSE103091、GSE20711、GSE21653；[GPL6244](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244) 为 GSE58644；[GPL6947](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6947) 为 GSE24450。这三类原始平台读数是探针阵列强度，GSE58644 源记录的公开数值为 RMA 归一的 log₂ 强度。以上属于文中测量方法与公布来源的对照。

## 图 5 和图 6：端点交叉对照

风险人数计算为某时点观察时间仍达到该时点的人数。各组相加后，与风险阈值及事件/删失的分组归属脱钩，所以可直接从公共列复核。由年或月换日，默认一年 365.25 日及十二个月。

| 面板 | 图示时点（日） | 原图两层合计 | 独立核对佐证 |
|---|---|---|---|
| 5B，GSE58644 | 0/1000/2000/3000/4000 | 312/206/135/67/15 | DMFS 登记 314 条；公开正时长 312 条、69 个远处转移事件，合计逐点相同 |
| 6F 中，GSE58644 | 0/1000/2000/3000/4000 | 115/89/61/43/8 | 正时长且分期存在 115 条、30 个远处转移事件，合计逐点相同 |
| 5C，GSE42568 | 0/1000/2000/3000 | 104/81/58/3 | OS 104/81/58/3；竞争 RFS 为 104/66/50/3 |
| 5D，GSE88770 | 0/2000/4000/6000 | 117/99/34/1 | OS 时间与 DSS 共用同一随访时间，均相同；DRFS 为 117/92/31/1 |
| 5F，GSE103091 | 0/1000/2000/3000/4000/5000 | 107/88/57/27/12/1 | OS 逐点相同；竞争 MFS 为 107/80/56/27/12/1 |
| 5G，GSE20711 | 0/1000/2000/3000/4000/5000 | 88/80/63/24/9/2 | OS 逐点相同；竞争 RFS 为 88/63/48/21/6/2 |
| 5H，GSE21653 | 0/2000/4000/6000 | 248/97/16/1 | DFS 正时长 248 条、79 个 DFS 事件，合计逐点相同 |
| 5I，GSE24450 | 0/1000/2000/3000/4000 | 183/173/97/34/0 | 10 年生命状态随访按 30.5 日/月逐点相同；按 365.25/12 月日换算为 183/173/97/33/0；竞争 BDDM 为 183/145/0/0/0 |

图 6F 的 GSE58644 高分组 19／5／3／2／0、低分组 96／84／58／41／8，均为原图目读。GSE58644 官方字段字典将 `time` 定义为 DMFS 月数、`event=1` 定义为远处转移。GSE21653 中公开的时间与事件列表是 `dfs time (months)` 与 `dfs evt`；原队列研究明确采用 DFS。[Tofigh 等 GSE58644 来源《Cell Reports》](https://doi.org/10.1016/j.celrep.2014.08.073)；[Sabatier 等 GSE21653 原档描述](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21653)。

### 单个首年事件与分组阈值

GSE20711 的一年时点没有早期删失，直接秩比较的基本分辨率是 1/87（无分数并列时）。用公开芯片同名探针平均得到的 25 个权重输入作灵敏度核验，GSE20711 在三个事先指定的口径下为 85/87（源矩阵）、84/87（`log2(max(x,0)+1)`）、84/87（档内逐基因标准化）。原版 .97 位于这类单病例估计尺度。一个普通的 88 例逐人有放回重采样，抽不到这个唯一首年事件的概率为 `(87/88)^88≈36.6%`；这是样本信息量的参照，和图公布区间的计算方法分开。

原文在第 9 页用中位 PCD 分数描述 TCGA 和三 GEO 的分层。图 5A–D 高／低组分别 261／815、103／209、44／60、13／104。如果把高风险定义为“严格高于各档自己的样本中位数”，至少分别有 278、54、9、46 人恰等于各档中位数才可得到所印低组大小。公共表达复算保持公式权重、使用同名可用探针；图 5D 的公式复算中位分组为 58／59，仅 1 人等于中位。按得分最高 13 名作源档灵敏度比较，log-rank P=.00014157、Harrell C=.63269，对应图印 P=.00014、C=.63。两组的全部 8 个风险人数格也逐一相同：高组 **13／9／3／0**，低组 **104／90／31／1**。Cox HR **4.203233［1.883217, 9.381380］** 复现图印 **4.203［1.883, 9.381］**。公开 GPL570 的注释命中 25 项；TMBIM1 的精确符号和 Gene ID 64114 均为零项。这是以图组大小为条件的高位排序复算。

### 模型选择阶段与 Yang 队列复用

图 4D 从左到右列出 METABRIC、GSE24450、GSE103091、GSE21653、GSE20711，亦是图 5E–I 展示的五个资料入口。本次复核将 METABRIC 的 LOOCV 结果视为同源开发评估，将另外四档视为参与模型选择的数据；算法选择与定型后的性能评估用途分开。以图的三位 C-index 格值四档复算，剔除 METABRIC 后 Ridge 平均 .68675；再剔除采用 DFS 的 GSE21653 为 .68867，Ridge 在此两种口径仍排首。该对照与方法是否应合并不同临床终点分开。

Yang Xia 等，*A combined hypoxia and immune gene signature for predicting survival and risk stratification in triple-negative breast cancer*，DOI [10.18632/aging.203360](https://doi.org/10.18632/aging.203360)。图 1 把 GSE58812、TCGA 和 METABRIC 放在确定候选预后基因的框中，后续 GSE103091 的 107 人被称为外部样本。GSE103091 明列两个子档：GSE58812（107）与 GSE83937（131），交集 0，合成 238；母档与首个子档的 107 个共有表达键各自对应同一 54,675 个探针数值，所有 107 个表达向量逐值相同；循环错位同一批公开键作阴性对照时，全向量相同为 0/107。在源档限定完整生存变量，图 5F 这个 JBR 对照的 107 人也正落于相同子档。Yang 文章处于候选特征确定阶段的重复证据；将它和 LASSO 最终参数拟合、列线图是否重新拟合区分。

## 在先材料与独立性排误

- GEO 已公开 GSE103091 的两个子系列。[既有研究](https://www.mdpi.com/1422-0067/27/20/9070)也明确使用 107 例 MFS，资料描述本身属于在先。本次新增是与具体两文角色、图组风险人数及原式评分的逐项对应。
- Jiang 文三个 GEO 开发入口和四个具 GEO 登记号的外验入口作交叉键比较，12 个组合的逐登记号交集均为 0；这将具名 GEO 间实际原档重合与 METABRIC 的论文明示开发角色、Yang 的同记录重复分开。
- 2026-12-19 使用论文 DOI、题名、图5／6、终点、GSE58644／GSE21653、GSE103091／GSE58812及更正、撤稿词，检查期刊、PubMed、PubPeer、[Blacklight](https://blacklight.science/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)可索引入口。核查包的增量为所列各图的量化重建、单事件分母和跨角色样本对应。

## 复查

[复算脚本](verify-audit.py)｜[仅含聚合信息、来源和 SHA-256 的结果](audit-results.json)。Python 3 + NumPy（下载源件时另需 curl）；公开矩阵约 350 MB。公共期刊版 PDF 开放下载镜像和版本摘要在结果中。PDF 可独立用 `pdftoppm -f 12 -l 13 -r 180 -png jiang-jbr.pdf` 查图。

```sh
OPENBLAS_NUM_THREADS=1 python3 verify-audit.py --cache ./source-cache --fetch > rerun.json
cmp audit-results.json rerun.json
```

## 限定

各时点的风险人数精确匹配，是已公布来源和规则与图相符的证据；它不恢复所有事件认定、病例分组和未公开脚本。GSE24450 的聚合时间不能在同时间栏的全因或特异死亡编码间作出识别，GSE88770 的风险集亦同理；区别要结合数据字典和模型输出。使用 Ridge 权重的芯片计算是公开探针的操作性对照，未宣称重现作者的 TPM／ComBat 输入或重新拟合训练模型。图 5 的风险结果段并未再注明切分参数，此处中位数必要条件只适用于使用该档自己的规则，其他阈值可能解释所印分组。METABRIC 留一验证可产生同源交叉预测；此处区分同源交叉验证、型号选择和真正未接触的独立测评，而不推断每个折的实际名单。杨文的原档重用发生在候选基因定义与所称的外部验证之间，不足以从公开证据推断最终拟合的每一个病例。时间与平台口径、版本及文字差异不构成作者意图或正式科研失信认定。
