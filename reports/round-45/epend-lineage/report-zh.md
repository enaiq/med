# 室管膜瘤核查：脊髓分析图使用脑组织，双库复用 54 张芯片

1. **脊髓研究图 2 的 136 列与两套脑组织芯片对应。** Fu 等方法 §2.1 写的是 14 名脊髓室管膜瘤患者的 RNA 测序。原刊图 2A 横轴 59 列为 46 份 GEO 标作脑室管膜瘤的芯片与 13 份正常脑；图 2B 横轴 77 列为后颅窝 A 型 29、B 型 26、幕上 9、正常脑 13。两套平台均为 Affymetrix GPL570 芯片。方法另列的 GSE54934 对应前庭神经鞘瘤 31、脑膜瘤 22 和对照 12。见 [Fu 原刊方法](https://www.frontiersin.org/journals/neurology/articles/10.3389/fneur.2024.1454061/pdf#page=2)、[原刊图 2](https://www.frontiersin.org/journals/neurology/articles/10.3389/fneur.2024.1454061/pdf#page=5)、[GSE50161](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50161)、[GSE66354](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66354)、[GSE54934](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54934)。
2. **图 2A/B 共享 54 张原始芯片，其中 41 张肿瘤、13 张正常脑。** 两套不同登录号从各自 GEO 记录下载 CEL，54 对解压后逐字节相同；41 张肿瘤在 B 侧为后颅窝 A 型 17、B 型 15、幕上 9。图 2E 的 5,151 个差异基因是含共同输入的两套分析交集；原刊从这批候选开展脊髓室管膜瘤的分子分析，并在摘要报告 CELF4。见 [Fu 原刊结果与图 2](https://www.frontiersin.org/journals/neurology/articles/10.3389/fneur.2024.1454061/pdf#page=4)、[复算结果](results.json)。
3. **《分子影像学杂志》同一 14 人后颅窝 A 型队列的坏死/囊变比例有两个刊载值。** 徐守军等原刊中文摘要为 13 例（92.9%），英文摘要同一字段为 13 例（2.9%）；13 ÷ 14 = 92.857%。原刊 PDF 第 2 页结果也为 92.9%。见 [原刊双语摘要](https://www.j-smu.com/fzyxx/CN/10.12122/j.issn.1674-4500.2026.11.04)、[正式 PDF](https://www.j-smu.com/fzyxx/CN/article/downloadArticleFile.do?attachType=PDF&id=2203#page=1)。
4. **儿童室管膜瘤图 4B 的 P 值按 36 人分析与按细胞分析有不同解释。** Wu 等正文写 36 名外部患者，图注报告渐近 Fisher–Pitman 置换检验 P < 2.2 × 10⁻¹⁶。以 36 个独立患者、每人一个汇总观察、两组等权完全置换，最宽松的精确概率下界为 1/C(36,18) = 1.10 × 10⁻¹⁰；标准单变量双侧渐近参照的下界为 3.30 × 10⁻⁹。同一论文图 5 图注分别给出 36 个标本（D）与 36 名患者（E）。本地补表与 GEO 同示首发组 2 份来自女性、复发组 2 份来自男性。见 [Wu 原刊图 4](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.903246/pdf#page=6)、[图 5](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.903246/pdf#page=7)、[补表 1](https://doi.org/10.3389/fimmu.2022.903246.s010)、[GSE189939](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189939)。

## 图中登录号与源档

从 Fu 正式 PDF 第 5 页提取唯一内嵌 JPEG（3,804 × 2,696 像素）。图 2A/B 每个纵排横轴标签旋转后 OCR，分别得到 59、77 个完整且唯一的登录号。两个彩色组条独立按每列中心 RGB 红、蓝相对强度归类，136 列与登记的正常/肿瘤组一致。见 [原始定位与哈希](sources.json)、[复算脚本](verify.py)、[结果](results.json)。

| 图版 | 正常脑 | 后颅窝 A | 后颅窝 B | 幕上 | 源库标脑室管膜瘤，未细分 | 总列 |
|---|---:|---:|---:|---:|---:|---:|
| 2A / GSE50161 | 13 | — | — | — | 46 | 59 |
| 2B / GSE66354 | 13 | 29 | 26 | 9 | — | 77 |

用两套已处理矩阵的 17,742 个共同有限值探针，对图中 59 × 77 = 4,543 个跨图配对逐一比较 Pearson 表达谱相关。以 r ≥ .995 且双向互为最近邻，发现 54 对。随后从两套样本正式附属链接分别拿到 108 个原始 CEL；54 对解压后的整文件 SHA-256 全相等，循环错配的 54 对为 0。13 对正常脑的重分析关系也由 GSE66354 官方样本描述指回 GSE50161。

[同平台阳性对照 GSE64415](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE64415) 的 209 列包含 122 后颅窝、68 幕上和 19 个明确记作脊髓的组织列，其中 SP_EPN 11、SP_MPE 8。[Pajtler 原刊](https://doi.org/10.1016/j.ccell.2015.04.002)列明该登录号。[Yang 2019 原刊](https://doi.org/10.3892/ol.2019.10941)已报告 Fu 所引两套数据各为 46、64 个室管膜瘤列并各有 13 个脑对照列；本轮新增 Fu 特定图的逐列归属与原 CEL 重叠链。Fu 生存部分另列 SEER 入组 1,696 人与脊髓原发部位码 C72.0，是另一数据来源。

## 复发分析中的人、组织和细胞

[Gojo 原著](https://doi.org/10.1016/j.ccell.2020.06.004)记载 20 份新鲜手术标本来自 18 人，并说明同一患者的两次复发手术各有标本。[Gillen 原著](https://doi.org/10.1016/j.celrep.2020.108023)记录 26 份手术标本，其中 23 来自初诊，3 份初次复发均属 RELA 亚型。Wu 图 3 验证正文写 33 人，图 4/5 再写 36；要区分不同筛选后的分析行、手术标本与独立受试者。

36 个等权观察两组全排列以 18:18 可分最多 9,075,135,300 种，精确检验尾至少包含观测排法。标准两组 Fisher–Pitman 检验中，设 x 为中心化组指标、Y 为按列中心化的患者数值或组成矩阵；置换协方差为 ||x||²YᵀY/(n−1)，标准二次量为 (n−1)||P_Y x||²/||x||²（P_Y 是向 Y 列空间的正交投影），上限 n−1 = 35。单变量 Z² 以自由度 1 卡方给双侧渐近尾；常规多变量正整数自由度的卡方尾概率也至少为自由度 1 的尾概率。见 [Fisher–Pitman 统计量与置换框架](https://www.jstatsoft.org/article/view/v028i08)。

## 国内刊物对照与复现

[《临床与病理杂志》王彩红等](https://cjournal.hep.com.cn/2095-6959/CN/1242866695942779263) 21 例后颅窝病例为 PFA 16、PFB 5；[《中华放射学杂志》张旭妃等](https://cs.medjournals.cn/cn/toc/63977) 29 例为 PFA 18、PFB 11。两项是明确报告组织部位和分型人数的同主题对照。徐等英文差异由期刊正式 PDF 和期刊网页两处独立读取；中文正文第 2 页也报告 92.9%，与 14 例分母对应。

复算需要 Python 3.11+、NumPy、Pillow、lxml、openpyxl、Poppler、Tesseract 5.5 和 curl。在本目录运行：

    OPENBLAS_NUM_THREADS=1 python verify.py --cache /path/to/cache --out /path/to/replica.json

已有官方源缓存可加 --offline。原始压缩 CEL 和基础文件共需约 0.7 GB。公开输出仅含汇总，见 [范围](registered-scope.md)、[原件与版本](sources.json)、[先行报告检索](prior-checks.json)。核查方式参照 [Casey Handmer 的可定位原件工作流](https://science.caseyhandmer.com/alzheimers/)。

## 解释边界

Fu 的发现针对已公布原图的组织和技术标签；不能据此推断编辑流程、作者意图、CELF4 的真实生物作用或 SEER 生存结果。GEO 重分析的重复上架本身不等于不当行为。Wu 的界限仅适用于患者为独立单位及上述标准等权置换；若软件以细胞为输入，渐近 P 值可以更小，但它直接度量的是所输入的细胞级比较，不能读作 36 人独立比较的精度。原文外部合并子集的手术映射未公开到可确定 Wu 是否使用了同一人的两份标本。徐等双语摘要差异不能说明原始图像或病例被改动。公开索引及指定清单的排重不涵盖未索引披露。
