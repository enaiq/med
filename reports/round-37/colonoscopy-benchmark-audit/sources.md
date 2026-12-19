# 原件与执行入口

2026-12-19 UTC 取件。从公开可访问的原出版方、数据发布方和源说明镜像获取。仓库只提供聚合量、公开原表数值和复算程序。

## 出版和代码证据

| 项目 | 原件及位置 |
|---|---|
| 孟祥福等，BA-KD | [中文正式期刊](https://castjournals.cast.org.cn/joweb/zgtxtxxb/CN/1329401429707567339)、[出版 PDF](https://castjournals.cast.org.cn/joweb/zgtxtxxb/CN/PDF/1329401429707567339)，DOI 10.11834/jig.240175，表 1–4、§3.1–3.4。PDF SHA-256 `a6a5d7968a8f6199fa049d62ef00c86aba0c2fd85859c9db904eedff82379b32`。|
| 孟文配套 BA-KD 代码 | [原刊链接仓库](https://github.com/xiaoxiaotuo/BA-KD)，所见固定版本 [BA-KD.py](https://github.com/xiaoxiaotuo/BA-KD/blob/f6f9a21d718e1fd5b7384036594baa46cb30600b/BA-KD.py)，SHA-256 `79f0c4a55d0ed51c9f4d3872fee9a7615ce1b56f075aacc1bbefefef0ae6f9f6`。参数在末尾的 `ArgumentParser`，脚本以 `image_root`／`gt_root` 读取已有目录。|
| 孙建军等，跨层特征融合 | [中文正式期刊](https://castjournals.cast.org.cn/joweb/kxjsygc/CN/1333089866230903149)、[出版 PDF](https://castjournals.cast.org.cn/joweb/kxjsygc/CN/PDF/1333089866230903149)。DOI 10.12404/j.issn.1671-1815.2500862，§2.1 及表 1、4。PDF SHA-256 `e4d77d07c72e96cff28916fdebf9b1708f03fe759997ea20cb8e5f28460b76d8`。|
| Fan 等，PraNet | [MICCAI 作者版本 PDF](https://arxiv.org/pdf/2006.11392)，表 1、2 原指标和作者实验描述；SHA-256 `9892ac94c5319bbf3606582124cedc6946cce9afd4624b3d36f433569982c743`。作者[README 固定版本](https://github.com/DengPingFan/PraNet/blob/95f12bd4e32ec954b5069654abae7de9473fd1f5/README.md)第 173/176 行列数据，第 207 行列息肉预测；[MATLAB 原评估器](https://github.com/DengPingFan/PraNet/blob/95f12bd4e32ec954b5069654abae7de9473fd1f5/eval/main.m#L30) 使用 256 阈值和逐图均值平均。|
| Qin 等，MSFA-Net | [出版原刊](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0364095)，DOI 10.1371/journal.pone.0364095；Cross-validation protocol、Statistical analysis、Results: CVC-ClinicDB；[出版 S1 直接下载](https://journals.plos.org/plosone/article/file?type=supplementary&id=info:doi/10.1371/journal.pone.0364095.s001)，12,744 字节，SHA-256 `c4471e19aa4395c6ee233a9034431f98ed3812efc0cb69113a9485be49d567db`。DOCX 的 `word/document.xml` §1 为 CVC 分组，§5 为四数据集配对值。文中 d 公式 [e199](https://journals.plos.org/plosone/article/file?type=thumbnail&id=10.1371/journal.pone.0364095.e199) SHA-256 `7ee9c37a42cdf6eb4bdcfa36151071d130673776670e9e870ae9191cca59491f`。|
| CVC-ClinicDB 公开源与计量 | [竞争赛源入口](https://polyp.grand-challenge.org/CVCClinicDB/)、[Bernal 等首发关联 DOI](https://doi.org/10.1016/j.compmedimag.2015.02.007)、[发行说明中的逐帧数字版](https://github.com/dataset-ninja/cvc-612/blob/4c29c2410df314e1a767c737ba899bc0f72f1a94/ABSTRACT.md)、[第二公共复刻元数据](https://huggingface.co/datasets/CristPasache/cvc-clinicdb/blob/main/metadata.csv)。另有 [Kaggle TIFF、PNG 版](https://www.kaggle.com/datasets/balraj98/cvcclinicdb) 以原编号、原掩膜和 `metadata.csv` 作像素复验。|
| EndoScene 谱系 | [Vázquez 等正式原论文](https://doi.org/10.1155/2017/4037190) §2.1 描述 CVC-ColonDB 子集和 CVC-ClinicDB 共同组成 EndoScene；它是谱系正控，与 PraNet 实际发放的 CVC-300 60 行、ColonDB 380 行分开。|

三个复算结果的 `sources`／`native_articles_and_code` 层列出原件文件名、固定 URL、SHA-256 和适用时的字节数。对应脚本接受 `--source-dir <原件目录>`。执行全部环节需 Python、NumPy、Pillow、SciPy、Poppler 的 `pdftotext`；自动下载超过 0.95 GB，离线输入宜先按快照摘要确认。正式 CVC 原始研究仅按其许可用于研究或教育，仓库无需发布任何患者图像或掩膜。
