# R42｜胸膜间皮瘤：外部验证少一项探针、结局分母与模型样本来源

## 已核事实

1. **五基因模型声明以 GSE2549 做外部验证，公开芯片只提供四项。** [Zhang 等，《Annals of Translational Medicine》，图 1I–L](https://pmc-oa-opendata.s3.amazonaws.com/PMC8908124.1/PMC8908124.1.pdf#page=5)的正文、表 2、图 1I 横轴均指向 [GSE2549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2549)；四幅图的图注写 [GSE51024](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51024)。公式第五项 TNFSF13B 在前者的 GPL96 官方注释及表达矩阵对应探针数为 **0**；后者的 GPL570 有两条对应探针，均实存于矩阵。图 1I 的高低风险人数为 **20/19**，表 2 外部队列为 **39**。
2. **同刊图 1D 的 DFI 曲线起点有 82 人，所引用的 TCGA-CDR 在全 87 名 MESO 病例中只有 15 条可用 DFI。** 可用状态中 7 事件、8 删失，另 72 条缺少 DFI；图 1C（PFS）和 1D（DFI）的 **14 个风险人数完全相同**，各自打印 P=3.866×10⁻⁷ 和 P=1.3×10⁻⁴。
3. **另篇原刊的训练流程把 397 写成三阴性乳腺癌；同文方法称 397 名胸膜间皮瘤。** [Liu 等，图 1 和 §2.1](https://pmc-oa-opendata.s3.amazonaws.com/PMC10079989.1/PMC10079989.1.pdf#page=3)列出的八个来源在归档合计 **436 份间皮瘤组织/列**；公开总数 397 与算术上去掉 GSE42977 的 39 列相等。图 2E 的 59 人起点及其后五个合并风险点与 [E-MTAB-6877](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6877)筛去一条零时长记录后的时长汇总逐点吻合。
4. **[Li 等原刊表 1](https://link.springer.com/article/10.1186/s12931-025-03219-4/tables/1)把 GSE29370 的 22 份培养材料划为 21 例间皮瘤与 1 例正常。** [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE29370)的材料为恶性培养 19（14 原代、5 恶性细胞系）、反应性间皮增生原代培养 2、正常胸膜转化细胞系 1。表 1 还把 GSE42977 和 GSE29370 的两个平台编号对调。

## 1. 外部五基因模型的公式、样本和芯片

期刊 [DOI 10.21037/atm-22-527](https://atm.amegroups.org/article/view/90275/html)的 Results 给出 BIRC5、SORT1、CAT、INHBA、TNFSF13B 五项与权重 0.0889、0.0523、−0.0358、0.0446、−0.0222。将官方探针注释表按基因符号匹配，TNFSF13B 再对照 Entrez 10673；对匹配的探针逐个查找发布矩阵的行：

| 材料 | 平台 | BIRC5 | SORT1 | CAT | INHBA | TNFSF13B |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| GSE2549，按正文/表 2/图 1I 的验证库 | [GPL96](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL96) | 3 | 2 | 3 | 2 | 0 |
| GSE51024，按图 1I–L 图注，也是正文差异分析用库 | [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570) | 4 | 3 | 3 | 3 | 2 |

GPL570 的探针 223501_at、223502_s_at 也见于 [GPL97](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL97)官方注释，三套平台分开核对。图 1I 原 PDF 印 GSE2549、P=0.0459、时间零 20/19；表 2 外部存活/死亡为 8/31。独立上游复算对照为 [Zhou 等 2019 的补表 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC6384238.1/Table_2.XLS)：其中随访可连接至 GSE2549 的 39 个肿瘤表达列，记录 31 个事件和 8 个删失。它定位的是样本来源；不同分析的风险划分分开。

GSE2549 共有 40 份手术肿瘤、5 份正常胸膜、4 份正常肺、4 份恶性细胞系和 1 份非肿瘤性转化间皮细胞系；[Gordon 等原著](https://pmc.ncbi.nlm.nih.gov/articles/PMC1363736/)分开列出这些类别。GSE51024 为 55 份手术肿瘤与 41 份同来源配对肺实质对照。AUC 0.853/0.881/0.914 对应图 1E 的 TCGA 评价；图 1I–L 对应外部评估。

## 2. 同一图中的可用结局数

[原刊 Figure 1，第 5 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC8908124.1/PMC8908124.1.pdf#page=5)的矢量风险表起始人数分别为：OS 42+42、RFS 32+40、PFS 40+42、DFI 40+42。图 C、D 的全部风险表为同一组整数：高风险 40/11/1/0/0/0/0，低风险 42/30/15/6/4/2/1。

Results 在比较 RFS、PFS、DFI 时引用 [Liu 等 2018 的 TCGA-CDR](https://gdc.cancer.gov/about-data/publications/PanCan-Clinical-2018)（参考文献 26）。在其 NCI 原工作簿与 Xena 版对接 87 名 MESO 后，按四种端点逐格核对：

| CDR 端点 | 事件 | 删失 | 缺值 | 可用 |
| --- | ---: | ---: | ---: | ---: |
| OS | 74 | 13 | 0 | 87 |
| DSS | 43 | 23 | 21 | 66 |
| DFI | 7 | 8 | 72 | 15 |
| PFI | 61 | 26 | 0 | 87 |

图 1D 的 82 人比这份归档全队列可用 DFI 多 67 人；相同风险表和不同 P 值均保留原始标签。

## 3. 397 训练样本与图 2E 随访原字段

[Liu 等 2023](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2023.1104560/full)的图 1 流程框明列 GEO/ArrayExpress 397、TCGA-MESO 验证；图注写“397 TNBCs”，正文标题、方法和图 2D 为胸膜间皮瘤。作病种正对照的 [Xu 等 2022 三阴性乳腺癌原著](https://pmc.ncbi.nlm.nih.gov/articles/PMC9013947/)用同体例图注描述其自身 330 名 TNBC；两幅流程图数据来源标签各自单列。本案从八个公开来源分出间皮瘤肿瘤列、正常对照和其他组织：

| 训练来源 | 间皮瘤肿瘤列 |
| --- | ---: |
| GSE42977 / GSE2549 / GSE12345 / GSE51024 | 39 / 40 / 9 / 55 |
| GSE163720 / GSE163721 / GSE29354 / E-MTAB-6877 | 131 / 46 / 53 / 63 |
| 逐库相加，总和 | 436 |

同病种另篇 [Yang 等，补表 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9552848.1/Table_1.docx)透明列逐库筛选后的 52+40+47+131+63=333；此处作为能够重建入选数的对照。[De Rienzo 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC7867122/)原文把两组探索分析的 39 个 Sentrix 和 44 个 CodeLink，及匹配验证样本分开；公共登记另对应实际上传的 39、46 和 131 组织列。CAMS 正文 Methods 称 63 名有 OS。官方 E-MTAB 的 63 份肿瘤组织共有 60 条配对时长与状态（51 死亡、9 删失）。去掉一条时长 0，按 0/12/24/36/48/60 的阈值合计在险人次 **59/36/19/12/9/7**；[图 2E](https://pmc-oa-opendata.s3.amazonaws.com/PMC10079989.1/fimmu-14-1104560-g002.jpg)两组逐列相加也为此序列。保留 0 时记录时只有时间零合计变成 60。

同一 SDRF 的年龄分类 46/17、分期 2/7/25/17、石棉暴露 44/13/3 均逐格等于刊表 1。性别男 111、女 83 的比例为 57.2%，与 E-MTAB 肿瘤的 47 男/16 女加 GSE163720 的 64 男/67 女吻合，分母为 194 个有性别的记录。

## 4. 培养材料和组织材料分开

[Li 等，DOI 10.1186/s12931-025-03219-4](https://link.springer.com/article/10.1186/s12931-025-03219-4)表 1 把 GSE29370 写为 21/1，两组共 22 列。官方矩阵共有 19 个恶性培养物以及 3 个对照培养物（反应性 2、非恶性转化 1），单位为培养物。该表还列 GSE2549 为 45/9；若取满 54 列，源文件的恶性材料上限 44（40 手术+4 恶性细胞系），另有 9 正常组织与 1 非肿瘤转化系。GSE42977 源平台为 GPL6790，刊 GPL570；GSE29370 源平台为 GPL570，刊 GPL6790。GSE42977 的 9 个胸部正常对照为 7 胸膜、2 肺，另有 1 个正常结肠，外加多种非间皮瘤肿瘤和试验控制。

## 复算与排重

[核查范围](registered-scope.md)、[原件 URL 和 SHA-256](sources.json)、[汇总复算结果](results.json)、[公开排重](prior-checks.json)。需 Python 3 与 Poppler 的 pdftotext：

    python -m pip install lxml Pillow openpyxl xlrd
    python verify.py --cache ./cache --out rerun.json
    cmp results.json rerun.json

[补核：从图 1K–L 重建 GSE2549 的图 1I 检验](figure-linkage/report-zh.md)。

## 解释边界

- GSE2549 与 GSE51024 的标注冲突、公开芯片缺项是可查事实。第五项的替代探针、外部测量、缺失补值或另一实际输入需原作者澄清；公开数据不支持把图 1I–L 直接当作五项按原公式的复现。DFI 的 82 与 15 按同一所引 CDR 的端点定义比较；不同自定义随访、缺值处理或图签需独立说明。
- 436 是公开列数总和，不是 436 名去重后的供者。去掉 39 的算术是数据谱系候选，不证明分析剔除哪一整库或是否有重复病例。图 2E 核同的是汇总风险人数，不能唯一恢复亚型标签或个体时点；“TNBC”文字冲突不证明使用过乳腺癌数据。
- 45/9 与 21/1 的来源冲突指向材料分组和平台字段，公开表本身不足以断定作者实际训练的标签向量。所有统计均为公开聚合核查，结论不推断作者意图。
- 公开排重截至 2026-12-19 UTC，覆盖载明的 DOI、档案与公开查询。Blacklight、Metascience Observatory 和可见评论各有范围，未命中不足以证明全球首次。
