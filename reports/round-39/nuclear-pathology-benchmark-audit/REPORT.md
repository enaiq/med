# 泛癌细胞核分割基础资料：MoNuSeg 源器官与同图标注

## 核查结果

1. **MoNuSeg 挑战原刊表 II 的训练“肝”6张，公开历史版 30 张训练图像中的对应原片全部来自 GDC 肺原发肿瘤：肺腺癌 3 张、肺鳞癌 3 张。** 图像关联到六条同名诊断玻片记录，样本型均为 01（原发实体瘤）。按 GDC 原发部位，原刊描述的 4/14 张新器官测试图像，在匹配原刊规模的 30 张版为 2/14，在当前官方 37 张版为 0/14。二版测试均为相同的 14 张、14 名独立供者。[MoNuSeg 原刊表 II、§III](https://pmc.ncbi.nlm.nih.gov/articles/PMC10439521/) · [挑战数据](https://monuseg.grand-challenge.org/Data/) · [GDC 编码](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes) · [源版本复算](lineage-results.json)
2. **《光学精密工程》FFVM‑UKAN 的同一 14 张公开测试源图，对应两套前景相差 332,467 像素的标注。** 按期刊 §3.1 的四角窗口，挑战 XML 直接栅格化前景为 **21.6102%**，固定 EmbedSeg 标签为 **19.7933%**。若表 1 每行来自统一汇总像素混淆矩阵，主模型五项印值把测试前景约束在 **19.7662%–19.8007%**；各自用于复算的 4 行中，EmbedSeg 前景 4 行可行，挑战 XML 直接栅格化前景 0 行可行。[原刊 §3.1、§3.3、表 1](https://doi.org/10.37188/OPE.20253309.1456) · [前景及指标复算](ope-results.json)

## 源记录与国内下游

- 逐张以 1000×1000 解码 RGB 判断版本。挑战网站当前训练 37 张 TIFF + XML、测试 14 张 TIFF + XML；[固定 EmbedSeg v0.1.0](https://github.com/juglab/EmbedSeg/releases/tag/v0.1.0) 的 30 张训练图、14 张测试图逐张逐像素匹配。两份同集名文件有相同测试和不同训练分母。训练档多出的七张为肾4、肝1、脑1、宫颈1；37和14共51张图、51位供者、51种RGB。固定 [RationAI 镜像](https://huggingface.co/datasets/RationAI/MoNuSeg/tree/4812ea499ff8f6fad2df7af0c9aa459773e22459) 全部 51 张 RGB 与原档一致，其中六张 Liver 标签恰是原刊30张范围内相同肺项目的六张。脚本以挑战样本名重建 GDC `cases` 和 `files` 请求，再依细胞图像文件名与 GDC SVS 文件名的完整 TCGA 玻片前缀关联；NCI [条码](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/)和 [01 样本型](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes)释义分别复核。
- 李修齐等《光学精密工程》§3.1 印 30 训练源图、14 测试源图、480/224 个小块，采用四个 512×512 角落再各分四块 256×256。[原版 PDF](https://ope.lightpublishing.cn/rc-pub/front/front-article/download/105341884/lowqualitypdf/Hierarchical%20feature%20refinement%20with%20frequency-enhanced%20learning%20method%20for%20nuclei%20segmentation%20in%20spatial%20omics.pdf) 14 个源图在两标签文件完全同像，单张图两个方向角窗口各重叠 24 像素；审计每个窗口保留同等重复关系。14 张全幅有 293,244 像素仅属 XML 前景、39,223 像素仅属 EmbedSeg 前景；两份标注的实例计数均为 6,697（以脚本的可成像多边形/非零实例定义），而挑战原刊表 II 为 7,223。用 §3.3 公式把IoU、Dice、准确率、特异度、敏感度的四位小数印值的逐项舍入区间变换成 TP/TN/FP/FN 的线性约束，然后取可行域的前景上下界。表 2 另有三个基线的印值组合与同一全局池不相容；表 3 的五行在此算法可行，作论文内对照。
- Xiang 等在 AME 主办的 [QIMS TiLCA-Net 原刊 §Open-source public datasets](https://qims.amegroups.org/article/view/160322/html) 用 37 张训练、14 张测试评估跨器官泛化，报告 1,813/686 个 patch（49/源图）。当前同规模官方档完全可复算的 GDC 来源覆盖为 0/14 张训练未见原发器官、14/14 独立供者。病例新颖度和原发器官新颖度是不同的分母；原刊按源图先分组并明确区分了后续私有临床试验。

## MoNuSAC 已公开问题的独立复验

MoNuSAC 原刊 [§III-A/B](https://pure.rug.nl/ws/files/203794746/MoNuSAC2020_A_Multi_Organ_Nuclei_Segmentation_and_Classification_Challenge.pdf) 按训练 46 人、测试另取 25 人写作；[Lou 等，2026-11-14，附录 S1](https://arxiv.org/html/2611.19325v1) 已明确公开两名 TCGA 供者跨分组。此点只作阳性对照。直接读取挑战 ZIP，训练 209/46（标注区域/人）、测试 101/25，合并 69 人；两位也是相同的两张诊断玻片编号；各自的训练/测试区域数为 4/5、5/4，两侧共同源片的 TIFF RGB 精确哈希交集为 0（SVS、XML、TIFF 文件字节摘要各为 0）。测试有 TIFF 的子集为 85 区域/22 人，去同源人后 78/20；全标注档去两人后 92/23。MoNuSeg 当前 37 张训练与 MoNuSAC 测试亦有两张相同源诊断玻片，对应后者测试 9 区域；它们与 MoNuSAC 内部两张玻片系分开的集合。两基准共享 TCGA 及跨库风险已见 [MedOtter 资料卡](https://huggingface.co/datasets/MedOtter/MoNuSAC2020)；原挑战既有 [AJI/PQ 复算异议](https://doi.org/10.1109/TMI.2022.3156023) 是另一问题。参见[原档复算](monusac-results.json)、[正式训练档](https://drive.google.com/file/d/1lxMZaAPSpEHLSxGA9KKMt_r-4S8dwLhq/view)、[正式测试档](https://drive.google.com/file/d/1G54vsOdxWY1hG7dzmkeK3r0xz9s-heyQ/view)。

## 复查与先例

```sh
# 系统需有 Poppler 的 pdftotext
python -m pip install numpy scipy pillow pyarrow
python verify-lineage.py --source-dir input --fetch-missing > lineage-local.json
python verify-monusac.py --source-dir input --fetch-missing > monusac-local.json
# 从本文官方期刊链接下载 PDF 并保存为 input/ope.pdf
python verify-ope.py --source-dir input > ope-local.json
python verify-prior.py > prior-local.json
```

[公开索引查询记录](prior-results.json) 包括 Blacklight 随机种子、Metascience Observatory 四个下载索引和 Crossref 关系。2026-12-19 按 DOI、标题、MoNuSeg 肺/肝映射、MoNuSAC 分折以及 PubPeer、corrigendum、erratum、retraction 检索，既有 MoNuSAC 披露及评估代码争议单列。MedOtter 的 MoNuSeg [资料卡](https://huggingface.co/datasets/MedOtter/MoNuSeg) 印 Liver 类并描述测试包括肺和脑；六张标签与 GDC 项目逐张联结、两个训练版本的 GDC 新器官分母、以及国内期刊的同图标签复算均为本次单独检查的对象。

## 解释边界

GDC 原发部位、诊断玻片来源和具体癌细胞组织形态需要分开；本次从档案确认来源项目及原发标本条码，未展开由病理专家对每一小块的阅片。公开版本比对不代表每个队伍或每篇下游确实采用了相同的逐样本归档；QIMS 按公开版本匹配规模作源档复算，训练原名单和按器官的模型输出尚待索取。前景线性约束适用于统一权重的单一像素池；逐图均值、逐批均值、坐标约定、插值、空掩膜策略和自用标注预处理可以改变复算，版本一致性不等于技术选型识别。全图 RGB 不同及 ROI 原字节不同不能排除局部重叠，亦不能估计作者分数受到的影响。先例检查覆盖所列索引与当日当次结果，不能穷尽未索引或未公开质疑。证据仅界定来源与复算条件，不能推断任何人的主观意图。
