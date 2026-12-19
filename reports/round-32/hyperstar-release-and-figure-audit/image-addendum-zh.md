# HyperSTAR 补图 S22：Bin50 两个方法位共用同一图像

**S22B 的 Scanpy × Bin50 和 STAGATE × Bin50 两格，都绘制了原 PDF 的对象 `23 0 R`。** 第 22 页资源 `/Im5` 指向同一幅 **244 × 198 像素、RGB** 图像，页面分别以两条 `/Im5 Do` 指令在第 1、2 行布置图像。这里的对应来自成刊 PDF 对象与行列位置，整张图的内容流按两个尺度变换绘制同一图源。S22B 的 12 个结果位共有 11 个图像对象；66 对结果位中，共用对象的一对就是这两格。

## 原件与对应

Liao 等，*HyperSTAR: Unveiling Tissue Structure and Tumor Microenvironment from Spatial Omics by Hypergraph Learning*，[GPB 成刊，DOI 10.1093/gpbjnl/qzaf128](https://academic.oup.com/gpb/article/24/1/qzaf128/8405484)。正文「HyperSTAR reveals a substructure at finer resolutions in the mouse olfactory bulb」引用 S22–S23 说明同一 Stereo-seq 小鼠嗅球切片在四种分辨率下的空间图。出版社[补充材料原始 ZIP](https://pmc-oa-opendata.s3.amazonaws.com/PMC13317993.1/qzaf128_supplementary_data.zip)中的 S22 图注将 A 定义为参照，B 定义为三种方法在四种分辨率下的结果；PDF 第 22 页给出对应列、行文字。

| S22B 位置 | PDF 资源、对象 | 页面坐标框，原点在左上，单位 pt |
|---|---|---|
| Scanpy × Bin50 | `/Im5`，`23 0 R` | `[282.84, 280.08, 399.60, 374.64]` |
| STAGATE × Bin50 | `/Im5`，`23 0 R` | `[282.84, 393.00, 397.56, 486.00]` |
| HyperSTAR × Bin50 | `/Im4`，`22 0 R` | `[282.84, 506.28, 399.60, 599.28]` |

原页内容流 1007 中，两次绘图的变换参数分别是 `116.76 0 0 94.56 282.84 235.2` 与 `114.72 0 0 93 282.84 123.84`（PDF 内容流原点在左下）。两次引用的原始 JPX 图像流 SHA-256 为 `b41b4e04a37fd9afb5c0613b19ac78ac073a894a9b912b77a98481aaac781a83`；解码 RGB 像素的 SHA-256 为 `81043d7b1a0e1b246cfdc3e793965b3bcbc0a9e15e355e5b2c5646ae075b5832`。

**同组织的对照。** 相邻的 Bin100 列按 Scanpy、STAGATE、HyperSTAR 依次使用对象 24、25、26；同为 Bin50，HyperSTAR 使用对象 22。四对象的原始流与解码像素指纹各异。两项面板含义一致的复用给出阳性对照：S22A 与 S23A 的 Allen 参考图共享对象 275；S22B 的 HyperSTAR × Bin20 与 S23B 页面标作 `Bin20-HyperSTAR` 的结果共享对象 274。这两对分别重复呈现同一参照、同一方法和分辨率，与本项跨算法复用有不同的面板含义。

## 复算

`image-sources.json` 记录 ZIP、内嵌 PDF 的完整 SHA-256 及发现后检索。脚本用列文字的横向中心、行文字的纵向中心在 PDF 中定位 12 个图位，再从页内容流的矩阵和 `Do` 指令解析每格的资源。由另一套 PDF 解码器复核时，`pdfimages -f 22 -l 23 -list "Supplementary figure S1-S29.pdf"` 显示第 22 页的两幅 244 × 198 像素图均引用对象 23，第 22、23 页均引用对象 274、275。

```sh
python -m pip install PyMuPDF==1.26.6
python verify_images.py | cmp - image-results.json
python verify_images.py --supplement-zip /path/to/qzaf128_supplementary_data.zip | cmp - image-results.json
```

## 适用边界

证据定位于成刊 S22B 的图源和两组算法标签；哪一格匹配底层聚类结果，需由原始分群表、绘图脚本或作者记录确认。同一组织切片不等于同一算法输出；即使两种算法实际给出同一结果，编辑也可复用同一图源。这里未检验分群结果或定量指标，也不据此判断动机。公开索引中未检出对这一对图位的具体既有记录；该检索不能证明所有平台均无先例。
