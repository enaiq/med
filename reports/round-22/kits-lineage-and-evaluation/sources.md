# 证据来源与运行

- 国内：[郑州大学学报（理学版）2026;58(1):65–71](https://html.rhhz.net/ZZDXXBLXB/html/20260109.htm)，DOI 10.13705/j.issn.1671-6841.2024091；§2.1 数据集；§2.2 数学定义；§2.3 [图 3 原 JPEG](https://html.rhhz.net/ZZDXXBLXB/html/PIC/zzdxxblxb-58-1-65-3.jpg)、表 2。原图 700×182、91,534 字节、SHA-256 `e9f22d97e0208ee7b028ea2454c9d1e95464ffc9378b53c9c988093e4e7730b9`；[HTML 快照取件](https://html.rhhz.net/ZZDXXBLXB/html/20260109.htm?view=1)因网站反爬缓存可能随请求变化。
- 同作者外刊：[BMC Medical Imaging 2024;24:179](https://link.springer.com/article/10.1186/s12880-024-01359-5)，DOI 10.1186/s12880-024-01359-5；[原 PDF](https://link.springer.com/content/pdf/10.1186/s12880-024-01359-5.pdf) 2,046,121 字节、SHA-256 `aea66b5d2d02e393c16ec12d399a709b1a2a77944ead1a9f4a7ddd2307c93a1f`。PDF 第 8 页实验样本与式 (11)–(13)，第 9 页式 (16) 与表 1，第 10 页表 2，第 11 页表 3。
- 境外对照：[International Journal of Intelligent Engineering and Systems 2026;19(6):202–219](https://doi.org/10.22266/ijies2026.0630.12)；[出版社 PDF](https://inass.org/wp-content/uploads/2025/12/2026063012-2.pdf) 1,103,830 字节、SHA-256 `38b230fd5ff459dfded13b4a2406bb9bec1585e2a645bf397ff8e2866036ce83`。第 3–4 页数据与排除；第 10 页伪代码；第 11 和 13 页外验措辞；第 13 页表 9；第 14 页表 12；第 15 页图 7、8（印刷页 216）。图内数字是从 PDF 第 15 页渲染直接转录，脚本重算派生量；图 7 左上组第二格面板、第 2 折，图 8 左下表，保留原件链接。
- [KiTS19 组织者与代码](https://github.com/neheller/kits19/tree/456b293435b25303bbc7995f094f83a0afdff0eb)；[KiTS21 组织者与代码](https://github.com/neheller/kits21/tree/04728e4b3026922303b0de46de32c890434e157c)；[KiTS23 组织者与代码](https://github.com/neheller/kits23/tree/c1088353084c17b8882a11db71429e7c022b7785)。[KiTS21 基准方法](https://arxiv.org/html/2307.01984#S2.SS1)、[KiTS23 挑战官方说明](https://kits-challenge.org/kits23/)。[官方影像 LFS 版本](https://huggingface.co/datasets/neheller/KiTS-Challenge-Imaging/tree/65f1f295873a326230153c7e1de0c7dba10f0b29/images)为 489 个公开对象。
- 标签复算读取公共去标识 NIfTI 文件、掩膜代码和公开文件键；不转存影像、病理患者字段和作者未公开的划分。

Python 3、NumPy、Poppler（`pdftotext`、`pdftoppm`）。从公开原件联网重跑：

```sh
python verify-kits-masks.py > masks-recheck.json
python verify-publication-records.py masks-recheck.json
curl -LsS https://inass.org/wp-content/uploads/2025/12/2026063012-2.pdf |
  pdftoppm -f 15 -l 15 -scale-to 3200 -png -singlefile - > rajarao-page-15.png
```

图 3 来源候选复算用 [LiTS／MSD 标签公档](https://huggingface.co/datasets/MedOtter/msd-liver/tree/6a5aad7ca262f2420d1bd4c2517b37b265db53eb/labelsTr) 和 [CADS 的具名 LiTS CT](https://huggingface.co/datasets/huggingface/CADS-dataset/tree/eee3c0a993636264fd04104f7e2a090c507c0c43/0004_lits/images)；处理时仅在内存读取原体积。依次运行 `python verify-figure-masks.py`、`python verify-figure-ct.py`、`python verify-figure-refine.py`（需 SciPy、Pillow）。三个程序分别复算来源候选筛选、与五个其它体积的灰度对照和交错像素留出。输出本身仅打包公开数据来源、轴索引和数值，期刊原图以页面链接保留。
