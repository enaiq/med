# IgM 与 IgG 图中的三处共用三维柱形几何

**成刊图3C 的 IgM 三维柱图与补图 S3E 的 IgG 三维柱图，分别在 Early-LUAD、良性肺病、健康对照三个组上复现同组柱形几何。** 用图的下半部确定仿射位置，事前保留的上半部仍各有 **86/100、60/77、19/30** 个双向匹配点落在 1.7 原图像素内。六个交换疾病组的比较用同样规则，在上半部分别给出 **0** 个匹配点落入该容差。两处图的抗体类别标签和部分柱体颜色各异。

## 原件、定位和复验

[Luo 等，GPB 成刊](https://academic.oup.com/gpb/article/22/6/qzae085/7921422)，DOI [10.1093/gpbjnl/qzae085](https://doi.org/10.1093/gpbjnl/qzae085)。[成刊 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12032526.1/PMC12032526.1.pdf)第 7 页图3C 标作 **IgM type**，每组右侧为柱图。原图为对象 464、1291 × 2664 像素。[成刊补充原始 ZIP](https://pmc-oa-opendata.s3.amazonaws.com/PMC12032526.1/qzae085_supplementary_data.zip)内的 `FigureS3.pdf` 第 1 页，S3E 标作 **IgG type**，每组下方是与对应标本并列的归一化荧光强度三维柱图。补图三组从左至右依次为 PDF 图像对象 **72、71、73**。

| 两个图版的组别 | 全高度双向特征匹配中的仿射内点 | 内点中位误差（原图 px） | 下半部拟合后，上半部误差 ≤1.7 px | 配准后彩色轮廓交并比 |
|---|---:|---:|---:|---:|
| Early-LUAD 对 Early-LUAD | 131 / 154 | 0.290 | 86 / 100 | 0.850 |
| 良性肺病 对 良性肺病 | 179 / 210 | 0.378 | 60 / 77 | 0.869 |
| 健康 对 健康 | 38 / 58 | 0.689 | 19 / 30 | 0.883 |
| 六个交换疾病组的比较 | 各 4–10 | 依各组拟合见复算 | 六对均 0 | 0.222–0.756 |

使用双向 SIFT 加最近邻距离比 0.79，按共同的 RANSAC 误差阈值 1.7 像素进行配准。每对先跑全图，再只用主图下半部配准并按相同模型检验上半部；裁剪、候选空间和六个错配对照均相同。中位误差为条件内点误差，解读时与匹配数及留出检验同时读。每组在柱尖位置、柱列边缘等图内位置均可配准；像素颜色读数与几何读数是两件事。例如健康对照，两图配准的彩色交集中至少 **1190** 像素一边偏红而另一边偏蓝，按各自红蓝通道差 22 的规则计数。

`figure-sources.json` 与 `figure-results.json` 提供两个归档、嵌入图件的 SHA-256、主图裁剪框、所有重复/错配结果和变换。检索 DOI 加 Figure 3C/S3E、IgG/IgM、PubPeer、Blacklight 的具体组合，结果以原刊为主。

```sh
python -m pip install opencv-python-headless==4.12.0.88 PyMuPDF==1.26.6 numpy Pillow
OPENBLAS_NUM_THREADS=1 python verify_3d.py | cmp - figure-results.json
OPENBLAS_NUM_THREADS=1 python verify_3d.py --source-dir /path/to/frozen-sources | cmp - figure-results.json
```

## 适用边界

本项证据限于出版图所展示的三维柱形几何，颜色与裁剪各有变化。左侧或上方另附的原始荧光小图不是这里的比对对象。两图可以来自同一批代表样本，但样本共用本身不足以鉴定光学通道或归一化信号矩阵；柱形的实际数据出处仍需图源或分析记录核实。此项不及于整篇诊断结果或作者意图。
