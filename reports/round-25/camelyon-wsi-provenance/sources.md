# 原始出处与最小复查

| 文件或出版方 | 版本与定位 |
|---|---|
| 曾黎等《协和医学杂志》14(2):416–425，DOI 10.12290/xhyxzz.2022-0096 | [期刊页](https://xhyxzz.pumch.cn/cn/article/doi/10.12290/xhyxzz.2022-0096) · [正式原 PDF](https://xhyxzz.pumch.cn/cn/article/pdf/preview/10.12290/xhyxzz.2022-0096.pdf)，4,737,316 B，`92dc8e07c993dac2fc8b45a76ccedddaeecc9e0178e18737dc9c03380b756688`。p420 §2.2、表1–3；p422 表4–7；p424 节3.1。|
| 丁维龙等《多尺度信息交互与融合的乳腺病理图像分类》，DOI 10.11834/jig.221178 | [正式版](https://www.cjig.cn/zh/article/doi/10.11834/jig.221178/) · [原 PDF](https://www.cjig.cn/rc-pub/front/front-article/download/55162779/lowqualitypdf/Classification%20of%20breast%20pathological%20images%20based%20on%20multiscale%20information%20interaction%20and%20fusion.pdf)，4,302,401 B，`11aa38a51144faadb3bc30e7fa54805d3782c419ea088a16fe76b994cc1d3a96`。p1091 §2.1、表1。|
| 赵樱莉等《融合空间相关性特征的乳腺组织病理全切片分类》，DOI 10.11834/jig.211133 | [正式版](https://www.cjig.cn/zh/article/doi/10.11834/jig.211133/) · [原 PDF](https://www.cjig.cn/rc-pub/front/front-article/download/36216206/lowqualitypdf/%E8%9E%8D%E5%90%88%E7%A9%BA%E9%97%B4%E7%9B%B8%E5%85%B3%E6%80%A7%E7%89%B9%E5%BE%81%E7%9A%84%E4%B9%B3%E8%85%BA%E7%BB%84%E7%BB%87%E7%97%85%E7%90%86%E5%85%A8%E5%88%87%E7%89%87%E5%88%86%E7%B1%BB.pdf)，3,599,773 B，`8cc15e1634b4f1cea22b1c46042d1c2e9645e16b3110c10d192fa00fe1116423`。p1140–1141 §2.1/表1，p1142 表3/4。|
| 原挑战发布与方法 | [Radboud 官方 CC0 AWS 入口](https://registry.opendata.aws/camelyon/) · [CAMELYON16 方法与旧档](https://camelyon16.grand-challenge.org/Data/) · [CAMELYON17 数据](https://camelyon17.grand-challenge.org/Data/) · [人工组与 pN 规则](https://camelyon17.grand-challenge.org/Evaluation/) · [Bándi 原论文表 III–VI，PDF](https://geertlitjens.nl/publication/band-18/band-18.pdf)，DOI 10.1109/TMI.2018.2867350。较早 [Litjens GigaScience 原论文表3–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6007545/) 的 RST/LPON 标签汇总与 IEEE 晚版/AWS 有版本差。|
| 原挑战公开输入 | [C16 参考表](https://camelyon-dataset.s3.amazonaws.com/CAMELYON16/evaluation/reference.csv) · [C16 校验表](https://camelyon-dataset.s3.amazonaws.com/CAMELYON16/checksums.md5) · [C17 公开 stage 表](https://camelyon-dataset.s3.amazonaws.com/CAMELYON17/stages.csv) · [C17 校验表](https://camelyon-dataset.s3.amazonaws.com/CAMELYON17/checksums.md5)。原图校验取 `images/` 下 TIFF，与掩膜、XML 区分。|
| Camelyon+ | [Scientific Data DOI 10.1038/s41597-025-05586-5](https://www.nature.com/articles/s41597-025-05586-5) p2 “Dataset Overview”、p7 “Experimental Setup” · [ScienceDB DOI 10.57760/sciencedb.16442](https://doi.org/10.57760/sciencedb.16442) · [正式4类表](https://china.scidb.cn/download?fileId=ec876cb46d395a9f98b065f74ea86baa) · [正式2类表](https://china.scidb.cn/download?fileId=27a9c1a8432af08cbb2687da730cf38f) · [正式重命名表](https://china.scidb.cn/download?fileId=643c340e6467ffe84b4fb8c232e7b2a5) · [作者公开 case_id 校验](https://github.com/lingxitong/MIL_BASELINE/blob/e1c5d9fcd771f30f94437e993ecf24c0535df991/split_by_case/split_datasets_k_fold_train_val_by_case.py#L9-L28)。|
| 分区阴性对照 | [PLOS ONE DOI 10.1371/journal.pone.0362258](https://doi.org/10.1371/journal.pone.0362258) · [论文连接的公开 280 行分区 CSV](https://raw.githubusercontent.com/hamzaalmobayed/segmentation_Camelyon/e9f6d2772f1a1300ed3a4516a68c9854925b6e97/CAMELYON_PLOS_FULL_REPRO_CODE_ONLY_v2/data_manifests/study_manifest.csv)。|

在本目录运行（Python 3.9+ 和 Poppler）：

```bash
python3 verify-lineage.py
python3 verify-printed.py
python3 verify-prior.py
```

公开文件只留聚合，不转发逐片标签、原图或病例对照表。核查日期 2026-12-19 UTC。
