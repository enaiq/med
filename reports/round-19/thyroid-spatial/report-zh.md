# 甲状腺癌单细胞入口与空间距离复核：GSE60542、图 4

## 核实事实

1. **单细胞入口登记为组织芯片。** [Su 等，2026，§2.1，第 3 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13438513.1/PMC13438513.1.pdf#page=3) 将癌旁、原发、转移的单细胞图谱来源写为 **GSE60542**。该 [NCBI GEO 原始条目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60542) 登记为 **GPL570 Affymetrix 表达芯片、92 条组织样本记录**。同篇 §3.6 又把该档案用于 [图 6b 的组织水平差异表达](https://link.springer.com/article/10.1007/s12672-026-05061-6/figures/6)。
2. **图 4 的 8 幅切片可定位；原始像素标尺与距离柱存在条件冲突。** [图 4a](https://link.springer.com/article/10.1007/s12672-026-05061-6/figures/4) 上排对应 GSE250521 的 **LPTC-1–4**，下排对应 **N-1–4**。N-2 的组织内最远点对为 **3,763.00 个原始像素**，连整片阵列也为 **4,182.52**；图 4i 的 4 个癌旁柱约 **5,525–6,650**。若图 4i 来自同一组切片且纵轴采用官方原始全分辨率像素，N-2 的最大点距与全部 4 个癌旁柱相差至少约 **1,342 个单位**。从公开数据复算时，每张切片独立换算为 µm 后，肿瘤与癌旁的中位距离次序翻转。
3. **同篇论文给 APOE 与 NCF1 两套角色。** §2.6 和图 3h/i 对应结果段将 APOE 作为发送端配体、NCF1 作为接收端的下游靶基因；引言与讨论写为 APOE 是受体、NCF1 是配体。[原刊全文，第 3、5、12、17 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13438513.1/PMC13438513.1.pdf)

## 摘录定位与数据来源

- **下游论文**：Su 等，*Discover Oncology* 17:1114，DOI [10.1007/s12672-026-05061-6](https://link.springer.com/article/10.1007/s12672-026-05061-6)。作者机构在安徽。出版者 [图 4 独立 PNG](https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs12672-026-05061-6/MediaObjects/12672_2026_5061_Fig4_HTML.png) 与 NLM PDF 内嵌 JPEG 同为 1417×1846 像素；从 PDF 第 13 页 xref 152 取图做轮廓配准，从出版者 PNG 读柱。源文件与内嵌图分别做 SHA-256，见[复算结果](results.json)。
- **空间组织来源**：Liao 等，*Cell Reports Medicine* 6:102043，DOI [10.1016/j.xcrm.2025.102043](https://www.sciencedirect.com/science/article/pii/S2666379125001168)；上海团队，作者的 [GSE250521](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250521) 有 25 个 GSM，标题分为 **16 张 Visium 切片、9 个单细胞样本**。9 个单细胞标题的组别是 N、PTC、LPTC，各 3 个；GSE60542 则是 Tarabichi 等的组织芯片数据，[源研究](https://pubmed.ncbi.nlm.nih.gov/25965298/)包括原发甲状腺癌及淋巴结转移的组织级表达。
- **不同分析角色**：Su 原刊 §2.6 将 CellChat 的细胞组层面通讯分析与 NicheNet 配体—下游靶基因优先级区分，§3.3 图 3g 与 3h/i 分列这两层；[NicheNet 原始方法](https://www.nature.com/articles/s41592-019-0667-5) 将发送细胞的配体与接收细胞的下游表达连接。该方法输出的下游靶基因是表达预测量；蛋白受体身份属于另一种声明。
- **共享组织正对照**：Liao 原刊 [表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12047530.1/mmc2.xlsx) 的 `Table S1!A3:B19` 共 17 个病理区域、13 个供者代码。表下注释把 PTC-5 和 ATC-4 标为同一份组织的不同区域，两行供者代码相同。GEO 的 16 张切片与论文的 17 个区域分别计数。
- **国内主办原刊示意对照**：Li 等，*Signal Transduction and Targeted Therapy*，DOI [10.1038/s41392-020-00231-6](https://www.nature.com/articles/s41392-020-00231-6)。8 幅内嵌主体图的 36 个同图/跨图比较中，最强局部重复为 [原 PDF 第 8 页](https://www.nature.com/articles/s41392-020-00231-6.pdf#page=8) 图 7b 示意图中的两枚纳米颗粒，属于同一绘制符号。两块原图像素窗及内嵌图哈希列于 `results.json`，与原始组织图判读分开。

## 图 4 复算

1. 对图 4a 原图的 8 个矩形框取有色印刷掩膜，与 16 张 GEO 切片的 `in_tissue=1` 点位生成的掩膜逐幅配准；检验八种旋转/翻转。以下每个首选均为同一 90° 方向。相邻列是不同切片中次高分；归档完整像素框与分数。
   
   | 图 4a 行 | 自左至右 GEO 组内编号 | 最高软 Dice | 次高软 Dice |
   |---|---|---|---|
   | 肿瘤 T | GSM7980868–71，LPTC-1、2、3、4 | .967 / .974 / .853 / .989 | .614 / .939 / .823 / .974 |
   | 癌旁 P | GSM7980860–63，N-1、2、3、4 | .976 / .982 / .982 / .988 | .921 / .916 / .971 / .906 |
   
   图 4i 的 PNG 原点在左上；四个癌旁柱中心 x≈922、956、987、1020，色块顶 y≈1550、1563、1528、1573，零线 y≈1794。以印刷刻度的约 80 px/2,000 数值读得 **6,100、5,775、6,650、5,525**（近似量）。N-2 上界直接由全部阵列点凸包计算；组织限定或最近距离平均只会保持在同一上界内。
2. 原文 §2.7、§3.4 对每张切片作前 20% 表达排序。官方公开计数中，肿瘤 4 张切片 NCF1 检出点为 **98 / 422 / 127 / 327**，前 20% 的固定名额为 **304 / 835 / 927 / 948**；癌旁依次为 **63 / 203 / 127 / 128**，相应名额 **681 / 768 / 910 / 606**。按固定名额截取时，每片均出现零计数并列、需要纳入 **206–800 个零计数点**；按严格大于第 80 百分位取点时则恰为检出点。脚本保留两种口径。
3. 公开复算使用切片内阳性点的 CP10k 排名，截取每基因各自的前 20% 阳性子集；以切片为单位，分别算全部 APOE × NCF1 点对平均与双向最近点平均。换算使用 [10x Visium V1/V2 标称相邻点中心距 100 µm](https://www.10xgenomics.com/support/software/space-ranger/latest/getting-started/space-ranger-glossary)。在每张切片的完整阵列，分别计算三种方向的相邻点像素距离中位数，再用三者中位数作该片标尺。按这个标尺，`spot_diameter_fullres` 对应的显示直径为 64.84–69.79 µm，与 [Space Ranger 显示字段说明](https://www.10xgenomics.com/support/software/space-ranger/3.0/analysis/outputs/spatial-outputs)一致。

   | 复算统计量 | T 4 张中位 | 癌旁 4 张中位 | 双侧精确 Mann–Whitney P |
   |---|---:|---:|---:|
   | 全点对，官方原始 px | 1,579.0 | 5,855.9 | .4857 |
   | 全点对，统一 µm | 3,303.7 | 3,055.1 | .3429 |
   | 双向最近点，统一 µm | 185.0 | 177.1 | 1.0000 |

## 复现与边界

在[原件清单](sources.json)、[复算脚本](verify.py)、[结果](results.json)同目录运行：

```sh
python -m pip install numpy scipy opencv-python-headless PyMuPDF openpyxl threadpoolctl
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify.py --cache ./source-cache --output reproduced.json
```

**2026-12-19 标尺更正。** 本报告初版以 55 µm 的物理捕获点直径直接换算显示直径；新版改用上述 100 µm 中心距，更新了复算程序和 µm 数值。原始像素以及标尺统一后两组全点对中位数的次序变化保持相同。

脚本取得原刊、补件和 GEO 已公开的表达矩阵与几何文件；本次原件约 262 MB。已有同名原件时可加 `--offline`。仅发表切片级距离、GEO 公共索引和哈希。以契合组合、坐标和闭合计数推进核查；[Handmer 的原始项目](https://science.caseyhandmer.com/alzheimers/)是工作流参考。

截至 2026-12-19 UTC，[先例检索](prior-checks.json)记录三篇目标论文 DOI 的 PubPeer、Crossref、PubMed、Retraction Watch、Blacklight 与 Metascience Observatory 可见覆盖；目标 DOI 在本次公开结果中无同一发现命中，PubPeer 与 Retraction Watch 的已知记录及三个扫描表的已知条目均作命中对照。此前仓库用 GSE60542 核查过另一 DOI 的 CCL21 研究，本案核查的是 Su 论文把同号标为单细胞的独立声明。

空间距离结论受三项未公开细节约束：图 4i 的切片清单、纵轴单位/缩放方法、零并列或去卷积/插补规则。图 4a 的切片定位建立在组织点阵的形状上；正文并未逐柱给出 4i 的 GSM。采用另一组切片或改变标尺可改变上界。公开重算的 P 值不代表两组等效，也不构成对作者算法的精确复制。单细胞结果可能另有实际来源，现有公开入口足以核实数据类型冲突，不能由此判断生成过程或研究动机。蛋白结合的说法及其方向需与 NicheNet 表达预测分开评价。
