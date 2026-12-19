# 原件与排重记录

- [CVF 正式出版页](https://openaccess.thecvf.com/content/CVPR2025/html/Guo_FOCUS_Knowledge-enhanced_Adaptive_Visual_Compression_for_Few-shot_Whole_Slide_Image_CVPR_2025_paper.html)；[DOI](https://doi.org/10.1109/CVPR52734.2025.01453)，Crossref 书目页 15590–15600。PDF 物理第 6 页载表 1 与 6:2:2；物理第 7 页载十折、统计口径与表 2；[官方补充](https://openaccess.thecvf.com/content/CVPR2025/supplemental/Guo_FOCUS_Knowledge-enhanced_Adaptive_CVPR_2025_supplemental.pdf)用于排查另行载列的定义。
- [作者 README（固定提交）](https://github.com/dddavid4real/FOCUS/blob/66c4015d5ba09657f4c8183bc06947faecd5b01f/README.md#L33-L35)；[UBC-OCEAN 执行脚本](https://github.com/dddavid4real/FOCUS/blob/66c4015d5ba09657f4c8183bc06947faecd5b01f/UBC-OCEAN.sh#L13-L31)；[发布分区目录](https://github.com/dddavid4real/FOCUS/tree/66c4015d5ba09657f4c8183bc06947faecd5b01f/splits)，分别为 4/8/16shots 的 10 个 CSV。每个原件的固定 URL 和 SHA256 见 JSON 的 `sources`。

## 指标和切片键

- 作者公开路径：[按名单构造三列](https://github.com/dddavid4real/FOCUS/blob/66c4015d5ba09657f4c8183bc06947faecd5b01f/datasets/dataset_generic.py#L183-L193)、[逐片错误定义](https://github.com/dddavid4real/FOCUS/blob/66c4015d5ba09657f4c8183bc06947faecd5b01f/utils/utils.py#L144-L147)、[累积按片错误并作除法](https://github.com/dddavid4real/FOCUS/blob/66c4015d5ba09657f4c8183bc06947faecd5b01f/utils/core_utils.py#L347-L373)、[每类正确率与总错误率各自返回](https://github.com/dddavid4real/FOCUS/blob/66c4015d5ba09657f4c8183bc06947faecd5b01f/utils/core_utils.py#L205-L223)、[调用及最终 CSV 生成](https://github.com/dddavid4real/FOCUS/blob/66c4015d5ba09657f4c8183bc06947faecd5b01f/main.py#L189-L217)。
- [竞赛官方数据字典](https://www.kaggle.com/competitions/UBC-OCEAN/data)；[竞赛组织者资源报告](https://www.medrxiv.org/content/10.1101/2024.04.19.24306099v1.full)。
- [mSTAR 原文](https://www.nature.com/articles/s41467-025-66220-x) 与[作者标签/分区文件](https://github.com/Innse/mSTAR/blob/6cb5016a9a5e3bb2c6a9ac3cc6813d35b6c8b0b9/downstream_task/diagnosis_preidction/dataset_csv/UBC-OCEAN.csv)；[GPFM 原文](https://www.nature.com/articles/s41551-025-01488-4)、[标签](https://github.com/birkhoffkiki/GPFM/blob/4f8be2b1f163f99ba35931f35abe60dc836f17da/dataset_csv/UBC-OCEAN.csv)与[发布分区](https://github.com/birkhoffkiki/GPFM/blob/4f8be2b1f163f99ba35931f35abe60dc836f17da/splits712/UBC-OCEAN_100/splits_0.csv)。
- [SMMILe 原文](https://www.nature.com/articles/s43018-025-01060-8)及[作者 513 片文件](https://github.com/ZeyuGaoAi/SMMILe/blob/4c4c79e364e77c16207f211775ef04dda40ff20a/single/dataset_csv/ovarian_subtyping_npy.csv)。公开报告仅存汇总、稳定来源网址及内容摘要；没有分发图像或切片—病例映射。

## 既有公开记录检索

2026‑12‑19 UTC 核对正式出版页、官方仓库（含补充分区和公开权重目录）、GitHub med 主分支公开文本索引（`UBC-OCEAN`、mSTAR DOI、MOCOPM DOI）及公开索引。检索语句包括正式文题与 `site:pubpeer.com`、`site:blacklight.science`、`site:metascienceobservatory.org`；精确 DOI 并列 `correction / erratum / retraction`；以及 `FOCUS UBC-OCEAN 52 81 split overlap balanced accuracy`。已检索范围内，表列与公开准确率实现及 29 张 CC 的逐折差分未见匹配记录；竞赛母集、常见宏准确率公式及重抽留出本身均是既有知识。检索范围不能覆盖未索引评议和非公开记录。
