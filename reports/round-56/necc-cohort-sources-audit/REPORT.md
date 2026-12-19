# 宫颈神经内分泌癌图谱：生存效应复用、风险表与外部比较

1. **补图 2d 的单变量图注复用 2e 的多变量效应。** [补图 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13635247.1/41392_2026_2822_MOESM1_ESM.docx) 的 d、e 两条图注逐项相同：`HR 5.17（95% CI 3.15–8.49），P < .001`。2d 图内和 [表 S3 第 15 行](https://pmc-oa-opendata.s3.amazonaws.com/PMC13635247.1/41392_2026_2822_MOESM5_ESM.xlsx) 给单变量 `4.858（2.991–7.890）`；2e 图内和表 S4 第 15 行给多变量 `5.166（3.146–8.485）`。图 2c 反向比较的 `0.21（0.13–0.33）` 与 S3 三项取倒数并舍入逐项相合。
2. **图 1a 的绿色线条低于同组风险表约束。** 绿色 NECC TP/TC 在 0、12、24、36、48 月在险数依次为 14、10、9、9、8，括号删失累计为零。按同一人群普通 Kaplan–Meier 公式，24–36 月之间的存活率恒为 `9/14 = .6429`，36–48 月之间至少 `8/14 = .5714`。原 PDF 绿色线条在 25、30、35、47 月的读数依次约为 `.6165、.6013、.5886、.5354`。蓝色 NECC EP 阳性对照在险数 0 与 12 月同为 17、删失为零，3、6、9 月的原图线条均处于 1.00 附近。
3. **图 1g 的两个组织型比较均与数据来源完全重合。** 左图 CESC 为 Agilent 芯片 GSE138080，NECC 为本文发现集 RNA-seq；右图 CESC 为 Affymetrix 芯片 GSE63514，NECC 为 HRA002655 RNA-seq。[图 1g](https://pmc-oa-opendata.s3.amazonaws.com/PMC13635247.1/41392_2026_2822_Fig1_HTML.webp) 各面板的“截距／组织型／来源”矩阵秩为 2 列有效、3 列输入；合并四个来源，组织型列等于两个 NECC 来源列之和。
4. **1,059 人的非 NECC 队列有两种印刷入组窗；匹配后分期 SMD 为 .229。** 正文方法写 2008–2020 年；补图 2a 同名同样本量队列印 2012 年 1 月至 2020 年 10 月。表 S2 匹配后的 FIGO III–IV 期为 NECC `16/112 = 14.29%`、非 NECC `16/207 = 7.73%`。由四档完整分期计数复得 SMD `.22919`；术后化疗复得 `.10761`。表 S2 八项中两项 SMD 超过 .10。

## 来源与复算

Binhua Dong 等，*Multi-omics profiling reveals homologous recombination repair hyperactivation as a therapeutic vulnerability in neuroendocrine cervical carcinoma*，[Signal Transduction and Targeted Therapy 11:424, 2026](https://www.nature.com/articles/s41392-026-02822-1)，DOI `10.1038/s41392-026-02822-1`。[期刊主办信息](https://www.nature.com/sigtrans/about)；[PMC 正式原件](https://pmc.ncbi.nlm.nih.gov/articles/PMC13635247/)。

- **Cox 图注定位。** 补图 2d/2e 分别是单变量/多变量森林图，S3/S4 同名工作表第 15 行为 NECC；参考组是非 NECC。反向区间用 `1/上限` 和 `1/下限`，5.17 对应多变量的 5.166；取已公布三位小数按十进制逢五进位，区间端点 3.146 和 8.485 给 3.15 和 8.49。
- **风险集和线条。** 期刊方法给年度风险人数，括号为该时间间隔的删失人数。绿色同一臂在 24、36 月均有 9 人；零删失使普通 KM 乘积从 14 人起点望远镜消去为 `S(t)=在险人数/14`。两端并列的具体口径对开区间 24–36 月齐平结论无影响；开区间 36–48 月，48 月仍有 8 人在险，给出下界。使用 [原 PDF 第 3 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13635247.1/PMC13635247.1.pdf#page=3) xref 83、1975×1871 嵌入图，根据 0/60 月及 0/1 生存坐标校准；读取窄列范围内绿色或蓝色轨迹的色芯中位像素。即使为色芯和纵轴各放宽 3 像素，所取绿线点仍低于风险表约束。
- **来源可辨性。** [GSE138080](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138080) 的 35 份包含 10 份浸润鳞癌、10 份正常、15 份 CIN2/3；[GSE63514](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63514) 的 128 份包含 28 份癌、24 份正常和 76 份不同级别 CIN。计数是数据库母集规模；本图显示组别来源，未用母集替代作图分组。两组 CESC/NECC 的来源在图中分别标示；[GSA 条目](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA002655) 仅作公开来源定位。用每源含两种组织标签的交叉合成对照，矩阵秩恢复为 3。
- **分母与平衡。** 表 S1 147/1,049（NECC/非 NECC）；表 S2 匹配前与补图 2a 的合格样本 145/1,039；匹配后 112/207。S1 至 S2 的分期差额加总为 2/10，兼容逐阶段再筛。用各组四档比例的多项式协方差平均后求 Mahalanobis 距离回算 SMD。按有序分期秩和计算 `P=.513269`，符合表印 `.513`；它和标准化差分别回答分布检验与平衡程度。
- **公开方案版本。** [方案](https://pmc-oa-opendata.s3.amazonaws.com/PMC13635247.1/41392_2026_2822_MOESM3_ESM.pdf) 和 [统计计划](https://pmc-oa-opendata.s3.amazonaws.com/PMC13635247.1/41392_2026_2822_MOESM4_ESM.pdf) 均标 V1.0、2023-10-12。公开方案第 7、19 页列 R 4.4.2，[CRAN 官方归档](https://cran.r-project.org/src/base/R-4/) 的正式发布日期为 2024-10-31；统计计划第 11 页列 R 4.4.4，官方 4.4 稳定版发布序列止于 4.4.3。两 PDF 的创建日期字段分别在 2026-05-20 和 2026-05-19。统计计划第 3 页的入组段写诊断窗 2024-02-01 至 2026-03-31、对象为 NECC 亚型；期刊正文写 NECC 2008-01 至 2024-05，另有非 NECC 对照队列。

运行 `python -m pip install numpy scipy openpyxl Pillow pymupdf` 后，`python verify.py > replay.json`。脚本默认从 [sources.json](sources.json) 指定的官方链接读取固定字节；也可加 `--cache PATH --offline`。图中文字和风险表由原件转录，复算只输出 [聚合结果](results.json)。[查重记录](prior-checks.md) 随附。

## 界限

图与风险表约束以同一批受试者、共同时间零点、常规未加权 KM 和所刊删失口径为条件。图线可能来自对阶梯估计值的绘图插线、另一个估计量或另一分析集；这组图证无法判定实际死亡数、图内检验调用或原始模型。队列日期与分母差异需要版本或筛选流程解释；2026 年生成的公开 PDF 可是较早文件的汇编、翻译或导出，日期字段不等于原始方案制定时间。图 1g 给跨来源组差异，无法把组织型与平台或队列差异拆开；同批配对的肿瘤/NAT 分析另有设计。图注误配和这些核对均不支持推断动机，也不提供临床用药结论。
