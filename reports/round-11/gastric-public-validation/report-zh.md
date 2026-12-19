# 第十一轮｜胃癌 ACRG 与 Yonsei 队列的独立验证计数

## 可复核发现

1. [Li 等，Scientific Reports，2026](https://www.nature.com/articles/s41598-026-47456-z)在方法中称有三套独立验证集，分别列 GSE66229 300 例、GSE84426 76 例、GSE62254 300 例。前后两套含**完全相同的 300 个 GEO 肿瘤编号**；两份原矩阵的 **54,675 × 300＝16,402,500** 个肿瘤表达格逐格相同。父系列另有 100 个癌旁标本。按病例计数，所列 **676 个验证名额对应至多 376 位患者**。
2. 作者补图 S3 用同一批 300 人绘制了两套性能。公开六基因系数和 GEO 探针可复现两套图：分别在 300 肿瘤与 400 标本上按均值取每基因最高探针，**只有 APOA1 探针从 217073_x_at 换为 204450_x_at**。在向量 PDF 解出的 300 个排序点上，两套分数的最大误差分别为 **0.00002257、0.00002705**；每套的死亡状态和时间顺序均吻合 300/300。两套均有 180 低风险、120 高风险，其中 [6 个公开 GSM](results.json)改变分组。
3. 用 [ACRG 原始 OS 数据](https://static-content.springer.com/esm/art%3A10.1038%2Fnm.3850/MediaObjects/41591_2015_BFnm3850_MOESM31_ESM.xls)重算两套补图：GSE62254 的 1/3/5 年 AUC 为 **.638507／.630181／.646436**，GSE66229 为 **.640215／.631516／.646338**，分别复得图示 **.639／.630／.646** 和 **.640／.632／.646**。两套 log-rank P 分别为 **1.4610×10⁻⁶、9.5050×10⁻⁷**，均符合原图 P<.0001。第三套 GSE84426 的 76 人来自 Yonsei；图中 1/3/5 年 AUC 为 .686／.657／.697。
4. [Cao 等，Human Genomics，2026](https://link.springer.com/article/10.1186/s40246-026-00979-y)以 GSE84437 与 GSE84433 为两套独立验证，并在图 3A 以训练、验证 C-index 选择 stepCox＋随机生存森林。[Cen 等，2023](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2023.1074900/full)较早写明 GSE84437 是 GSE84426 与 GSE84433 的父系列，同时把 GSE84437 与 GSE84433 列为独立测试。GSE84433 的 **357/357 个 GEO 样本、OS 字段和 17,388,756 个表达格**均以同一记录出现在父系列。另 76 个旧版子系列样本的 3,701,808 个表达格及 OS 字段亦逐格相同。
5. 华中科技大学主办的[《华中科技大学学报（医学版）》](https://tjqk.magtech.com.cn/hzkj_yxb/CN/volumn/volumn_59.shtml)中，[郝天宇等，2026 原刊 PDF](http://tjqk.magtech.com.cn/hzkj_yxb/CN/article/downloadArticleFile.do?attachType=PDF&id=1056)第 158 页将 **AUC 0.990** 所用的 PRJEB25780 称为测试集；紧接的第 159 页图 3A 和讨论将同一批 **12 例应答、33 例未应答**的胃癌病例明确列作训练集。原文独立 ROC 队列为黑色素瘤三套、非小细胞肺癌一套、尿路上皮癌一套。第 158 页 §2.4 及图 4 对 GSE62254 的 300 例作 TIDE、免疫浸润、免疫检查点表达和 MSI 分析。ACRG [原研究公开临床表](https://static-content.springer.com/esm/art%3A10.1038%2Fnm.3850/MediaObjects/41591_2015_BFnm3850_MOESM34_ESM.xls)登记的是手术、辅助放化疗、复发及生存；用于独立核对原队列的 [300 人 OS 源表](https://static-content.springer.com/esm/art%3A10.1038%2Fnm.3850/MediaObjects/41591_2015_BFnm3850_MOESM31_ESM.xls)记录 152 例死亡、148 例删失。

## 原证与复算

- ACRG：从 [GSE66229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66229)、[GSE62254](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62254) 和 [GSE66222](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66222) 下载 GEO 发布的处理后表达矩阵，按 GSM 和探针号对齐。父系列的 400 条为 300 肿瘤与 100 癌旁样本的精确并集；癌旁 5,467,500 个表达格亦全部相同。病例号与原研究发布的 “ACRG” OS 工作表相连。
- [Sci Rep 作者补充 ZIP](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC13237151.1/41598_2026_47456_MOESM1_ESM.zip)中，Figure S3 单独给了每个系列的评分、风险图、KM 和 ROC PDF；同一 ZIP 的 “Supplementary material.docx” 给六个系数。程序从 PDF 的点形路径中心读出向量坐标，以轴刻度校准，不依赖截图像素或 OCR。将 ACRG 的原报 OS 月数按每月 30 日换算并取整，全部时间与图示换算后的差值小于 0.001 年；两版在 0、1000、2000、3000 天所列在险人数均为低风险 180／126／85／5，高风险 120／57／35／2。
- 两版固定原系数，独立复算各自第 180 位阈值 **0.9172028015329443** 和 **0.9153339710527710**，分别对应正文 .9172028 和 .915334。按未舍入的阈值，两版各 120 人在高风险组；严格使用第一版印刷值会让边界病例跨一位。例：[GSM1523985（T209）](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1523985)由第 175 位移到第 182 位。按源生存数据与固定评分，原两版直接 C 为 .606242 和 .605851。两版在 3 年点的 AUC 差来自同一批患者的同病程记录重新排序。
- Yonsei：目前父系列 [GSE84437](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84437)列 483 个 GSM；程序逐格验证 [GSE84426](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84426) 的 76 人和 [GSE84433](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84433) 的 357 人，二者合并正是 433 位公开有 OS 的病例。其余 50 个 GSM 属第三子系列 [GSE147163](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147163)，公开父矩阵中 50 人可用 OS 为 0。旧版父子各列 433、357 对应 790 个分析名额及 433 位不同患者。在两组想保留互不重叠病例时，应分别采用 76 人和 357 人两个子集，而非母系列及其中一个子集。

[原论文、原矩阵、补表、文件哈希](sources.json) · [公开检索与已披露谱系](prior-checks.json) · [逐项数字](results.json) · [GSM 对照](sample-crosswalk.csv)

```sh
python -m pip install pymupdf numpy xlrd
python verify.py --with-yonsei --crosswalk sample-crosswalk.csv > results.json
```

建议补表按独立患者重新计数，文中统一冻结探针映射并分开标注每个队列用到的决策；免疫疗效验证另以实际治疗和客观应答登记对应模型结果。

## 解释与证据边界

GEO 和早期论文早已披露父子关系；本轮新增的是特定下游补图的原始逐格验证、APOA1 探针切换、300 人评分与六项 AUC 反算及外部验证计数。两种探针筛选产生了不同的指标，但同一批病例不能算两套统计独立验证。这里的评分复现给出一种与全部点和指标相符的实现，不能替代原作者脚本或验证其主观意图。Yonsei 结论限定于验证病例重合与模型选择中重复计入信息；未重新训练各候选模型。页 159 的图注支持把 0.990 解释为训练集表现；正文“测试集”与图注相冲突。病例数来自原文的队列定义，公开正文未给图 3A 独立评分清册。郝文讨论也指出胃癌真实应答仍需验证；跨癌种实际应答和 ACRG 的预测代理是不同证据。
