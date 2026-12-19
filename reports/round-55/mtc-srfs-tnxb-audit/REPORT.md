# 髓样甲状腺癌多组学图谱：TNXB 生存检验与分型表复算

1. **图 6d 的 TNXB 曲线可从公开记录重建，P 值相差约 16.6 倍。** 原刊图 6d 及正文给出 `P = .0036`；表 S1＋S10 的 102 份丰度按原文中位数分组，从其中 93 份有记录时长的数据重算 Kaplan–Meier 曲线，16 个图像抽查点的生存估计最大绝对差为 0.00761。对同一批时长、事件和组别做普通双样本 log-rank，`P = .00021655`。固定记录给出的整数月份，枚举各月内事件、删失的并列与先后次序，得到覆盖范围 `.00020029–.00024149`。
2. **图 6d 的全队列标题对应 102 份分组、93 份带时间记录，以及 16 个可计时事件。** 表 S1 的 25 个 SR/SPD 标签中，9 个事件的时长格空白；77 个其余记录均有时长。TNXB 高、低组各 51 人，事件标签分别是 18 和 7，缺时长分别是 3 和 6，完整分析分别有 48 人／15 个事件、45 人／1 个事件。
3. **表 S7 两个 Mesenchymal 单元格逐字复用 Metabolic 栏，表 S1 对应计数为 21／12。** “Extrathyroidal invasion” 的 No／Yes 两行，S7 的 Mesenchymal 原值为 `25 (75.8)`／`8 (24.2)`，等于 Metabolic 原值；S1 按同名分型汇总给出 `21/33 (63.6%)`／`12/33 (36.4%)`。S7 印出的三个分型合计 80／22，印出的 Total 是 76／26；S1 三分型汇总亦为 76／26。

## 出处和复算

Xiao Shi 等，*Integrated proteogenomic characterization of medullary thyroid carcinoma*，[Cell Discovery 8:120, 2022](https://www.nature.com/articles/s41421-022-00479-y)，DOI `10.1038/s41421-022-00479-y`。研究纳入五家中国医院的 102 例原发髓样癌。核查 [表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9640541.1/41421_2022_479_MOESM2_ESM.xlsx) 的 `SR/SPD`、`Duration from initial surgery to first structural recurrence`、`Proteomic subtype`、`Extrathyroidal invasion`，以及 [表 S10](https://pmc-oa-opendata.s3.amazonaws.com/PMC9640541.1/41421_2022_479_MOESM11_ESM.xlsx) 的两条丰度行。S7 对应 [原表](https://pmc-oa-opendata.s3.amazonaws.com/PMC9640541.1/41421_2022_479_MOESM8_ESM.xlsx) 第 24、25 行，D/F/H/J 栏。S1 和 S10 的 102 个记录键一一对应；只输出汇总。

按照论文的全体队列中位数切分，高低组各 51 例且切点没有同值。按 [论文方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC9640541/) 的 SRFS，以初次手术为起点，把 S1 的 SR/SPD 标签用作事件，从公开时长计算首次事件或删失；可解析的数字文本与数值格按同一规则计入。抽查从 [PMC 版 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC9640541.1/PMC9640541.1.pdf) 第 11 页的原嵌入图像取色，在 11.5、23.5、35.5、47.5、59.5、71.5、95.5、119.5 月取两组曲线的像素中位位置，再按轴线性归一化。相邻 TNC 两组的同法最大差 0.00936。TNXB 的 log-rank 得分与方差为 `U = 7.3753915`、`V = 3.9758359`，按 1 自由度 χ² 取上尾。月内次序敏感性在每个月逐一枚举高/低组事件及删失的有序并列块，对各月 U 和 V 极值分别求和，用保守组合得到上文界限。

同附件同法阳性对照：[图 2d](https://pmc-oa-opendata.s3.amazonaws.com/PMC9640541.1/41421_2022_479_Fig2_HTML.jpg) RET M918T 与其他 RET `.01001379 → .010`，[图 3k](https://pmc-oa-opendata.s3.amazonaws.com/PMC9640541.1/41421_2022_479_Fig3_HTML.jpg) Mesenchymal 与 Basal `.00503291 → .005`，[图 6d](https://pmc-oa-opendata.s3.amazonaws.com/PMC9640541.1/41421_2022_479_Fig6_HTML.jpg) TNC `.00112015 → .0011`；表 S1 另复现图 3j 的两种临床特征的四个比较 P。切换同一批 TNXB 记录的检验权重，Gehan–Breslow 给 `.00026614`，Tarone–Ware 给 `.00020420`，一个偏重后期的 Fleming–Harrington 权重给 `.00401707`，显示备选检验定义可能影响数值。

## 缺失时间情景

给相比较的两组分别分配共同缺失事件时间，使用 2、6、12、24、48、72、96、133 月的 8×8 网格，保留每个事件和所属组；每项 64 情景：

| 图 / 比较 | P 范围 | P > .05 |
|---|---:|---:|
| 2d / RET M918T 与其他 RET | .000131–.12777 | 7/64 |
| 3k / Mesenchymal 与 Basal | .00169–.16521 | 7/64 |
| 6d / TNC 高低 | .0000141–.01186 | 0/64 |
| 6d / TNXB 高低 | .00000468–.04893 | 0/64 |

## 复核入口

`python -m pip install numpy scipy openpyxl Pillow pymupdf`；随后运行 `python verify.py > replay.json`。公开原件下载后按 [sources.json](sources.json) 的 SHA-256 核验；若从已核验的本地原件重放，使用 `python verify.py --cache PATH --offline`。聚合输出见 [results.json](results.json)，查重范围见 [prior-checks.md](prior-checks.md)。

## 界限

以上比较锁定公开附件、图像和普通双样本 log-rank。公开时长字段的名称写“首次结构复发”，病例状态另合并 SR/SPD，故无法由空白格判定谁属于持续病灶，或反推发表分析是否另有时间、删失规则、权重或分层。8×8 网格只是组内共同时间假设下的敏感性，无法覆盖逐人不同日期。TNXB 两个 P 均小于名义 .05；统计差异本身不改变该阈值判断，也不证明异常来源或意图。S7 核对只涉及两格及其行合计，并不评价病理分型有效性。
