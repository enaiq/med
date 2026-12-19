# 原发中枢神经系统淋巴瘤：组织行、患者数和分型筛选的原件复核

## 已核事实

1. **河北团队单细胞整合论文的“31 位患者”对应 31 份材料行，其中两行来自同一位供者。** [Cai 等 iScience 正文](https://www.sciencedirect.com/science/article/pii/S2589004226009387)摘要列 31 位患者和 171,322 个细胞，Results 列 14 份原发中枢神经系统淋巴瘤（PCNSL）样本、17 份系统性 DLBCL 样本。14 份 PCNSL 来自本地 5 份与参考文献 44 的 9 份。[中国主办 Cell Discovery 原图谱](https://www.nature.com/articles/s41421-023-00559-7)正文及[补表 S1B](https://pmc-oa-opendata.s3.amazonaws.com/PMC10261103.1/41421_2023_559_MOESM2_ESM.xlsx)说明这 9 份对应 8 位患者，其中一位有两份材料。下游[表 S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC13097095.1/mmc2.xlsx)保留这两行，合计 6,446 个细胞。**公开材料支持的患者数上限为 30。** 表 S6 的 31×20 个计数合计 **171,165**，与摘要相差 **157**；其中 B 细胞 **105,255**，与正文的 70,934 恶性 B 细胞加 34,321 正常 B 细胞完全一致。
2. **复旦团队分型论文的 7 个入选规则中，4 个规则的最小组为 6 或 7 人。** [Li 等正式原刊](https://www.nature.com/articles/s41408-025-01421-7)方法写发现集亚组样本量 **大于 8**。正式[表 S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12783669.1/41408_2025_1421_MOESM3_ESM.xlsx)登记 288 路候选及 7 路入选；7 路最小组人数为 **6、6、7、7、9、9、12**。该文在 82 人集上比较 7 路再定最终规则；另设 36 人验证集，正文所列总体生存三组比较 **P=0.0004**。
3. **同一复旦原刊对 Figure 5A 三组名称给出两套计数。** [正式 PDF 第 13 页](https://www.nature.com/articles/s41408-025-01421-7.pdf#page=13)中，BMI、E3、UC 韦恩区域加总依次为 **618、893、901**，三组交集为 **518**；Results 对应依次写 **6,102、41,548、73,440 个突变基因**，交集同为 **518**。补图 S15A 另展示变异类别及逐样本变异计数。
4. **上海市第一人民医院《临床与病理杂志》26 例原刊的 Hans 分型正文与表 3 给出不同亚型分配。** [沈等正式 PDF](https://cdn.amegroups.cn/journals/lcbl-main/files/journals/29/articles/48951/public/48951-PB1-1485-R2.pdf#page=5) §2.3, 17 例完整分型为 GCB **6**、非 GCB **11**；[表 3](https://cdn.amegroups.cn/journals/lcbl-main/files/journals/29/articles/48951/public/48951-PB1-1485-R2.pdf#page=6)逐行汇总为 GCB **7**、非 GCB **10**，完整分型总数仍为 **17**。同一表的随访分组 **6 生存、11 死亡、9 缺失**与正文相符。

## 复算和阳性对照

**患者、材料和样本级检验。** 用 Liu 等 S1B 中有 scRNA 标注的九行与 Cai 表 S6 的公开材料命名匹配；上游正文直接说明一次病例内重复，九行的八个供者键形成独立的标注对照。Cai 文献 45 为[原始系统性 DLBCL 图谱](https://doi.org/10.1016/j.celrep.2022.110713)。以每行 B0–B4 的计数之和为分母，按两组比较五个样本比例，双侧精确 Mann–Whitney 在三位有效数字上复现[正式统计补表 S10](https://pmc-oa-opendata.s3.amazonaws.com/PMC13097095.1/mmc6.xlsx) Figure 2C 的五个未校正 P：**0.0000824、0.356、0.00461、0.0643、0.769**；以该五个报告值计算 BH 也与校正列对应。把已确认同供者的两份材料先按计数合并，B0、B2 的名义 P 分别为 **0.0000200、0.00124**，方向同原报告。仅取本地五份或外部八位患者，B0、B2 的方向相同；后一比较的 B2 五项 BH 为 0.0563。

**分型规则选择。** 按表 S2 的 `Grp-Candis - ori (288x3)` 同一规则的三个两两 log-rank P 汇总；`selected` 与 `valid` 有相同七路候选。回顾性采用“三个 P 都小于 0.05、每组至少 5 人”或“每组至少 6 人”，均恰好复原已列七路；在同样的三个 P 条件下，把最小人数换为书面的“每组至少 9 人”，得到三路。82 人集择优的原刊候选 P=0.0202，若七次作为一族，简单 Bonferroni 敏感性为 0.1414。另由[表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12783669.1/41408_2025_1421_MOESM2_ESM.xlsx)汇总，58 人发现集均为新鲜组织及有配对血，82 人集均为 FFPE 且表中无配对血。

**韦恩原图。** Figure 5A 位于出版 PDF 物理第 13 页、图像对象 xref 393（1791×2500 像素），BMI 左上、E3 右上、UC 下方。三个独有区分别 **24、70、80**，双组独占区 BMI∩E3 **39**、BMI∩UC **37**、E3∩UC **266**，三组交区 **518**，七区域合计 **1,034**。补图 S15A [补充 PDF 第 25–26 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC12783669.1/41408_2025_1421_MOESM1_ESM.pdf#page=25)展示的是另一种按变异及逐样本的计数单位；这是一条待作者澄清的可能解释。

**组织图像有限筛查。** 原刊上海八图和[天津三十例正式原刊](https://pmc.ncbi.nlm.nih.gov/articles/PMC7342624/)的四个病理窗构成 12 个面板、66 个候选对，其中 32 对跨文章。原刊 66 对的过阈数为 **0**；四条已知同源的裁切、镜像、缩放、JPEG 法校准全部过阈，内点 **160–221**，残差相关 **0.923–0.969**。上下文见原刊图注。

## 查证材料和复跑

`sources.json` 记录原始图版、正文、补表的 URL、字节数、SHA-256 和页码；`verify.py` 仅输出汇总。依赖 Python、NumPy、SciPy、openpyxl、Pillow、lxml、PyMuPDF、opencv-python-headless 及 Poppler `pdftotext`。原件共 26,525,117 字节：

```bash
OPENBLAS_NUM_THREADS=1 python verify.py --cache ./cache --output /tmp/pcnsl-audit.json
cmp results.json /tmp/pcnsl-audit.json
```

公开排重记录覆盖 Crossref、PubPeer、Retraction Watch、Blacklight、Metascience Observatory 及 med 仓库精确词，在 2026-12-19 16:48 UTC 快照中，主证据 DOI 条目的既有科研诚信记录数为 0；对照阳性条目返回公开记录。详情见 `prior-checks.json`。

## 边界与待作者核对

对蔡等，31 行是材料计数，30 为依已证实重复推得的患者上限；本地和系统性队列真实供者总数仍须作者去标识映射确认。表 S6 与摘要差 157 的原因可能是补表统计层级或过滤版本。Figure 2C 的单位敏感性未改变上述两个 B 亚型方向；按计数合并只是一个复算定义。复旦的配对 log-rank、院内 82 人择优校准及 36 人独立证据分别解读；选择代码和可能使用的全局筛选检验未取得。Figure 5A 的三组 618/893/901 是图面区域数，原始变异汇总与去重规则仍须核验。沈等的一个病例分类对应以原始染色评分为准，表格、正文或排版均可能解释差异。范围为公开学术记录；检索结果会受索引覆盖所限。本报告核实计数、材料和图表对应，不能单独确定原因或主观意图。
