# 来源与可复检版本

核查日期：2026-12-19（UTC）。

| 原档 | 位置与版本 |
|---|---|
| [孙常晋等，陆军军医大学学报 2025;47(1):92–99](https://castjournals.cast.org.cn/joweb/ljjydxxb/CN/1322934488413646862) | DOI `10.16016/j.2097-0927.202407001`；[固定 PDF](https://www.sciopen.com/local/article_pdf/10.16016/j.2097-0927.202407001.pdf)，4,706,196 字节，SHA-256 `c17f950c103c0067f89c04537de99df41d6ffa8459c99d555f2579888fe1027e`。PDF 第 3–4 页：§1.1/1.3.1 原类与扩增；第 5 页：7∶3 划分；第 6 页：表 1/2；第 7 页：§3.2。 [期刊同版 PDF](https://castjournals.cast.org.cn/joweb/ljjydxxb/CN/PDF/1322934488413646862) 的字节摘要相同。聚合 JSON 的 HTML SHA 属取得时页面快照，动态 HTML 可变；核查定位以 PDF 固定版为准。 |
| [Lee 等基础论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC5735920/) | DOI `10.1038/sdata.2017.177`；Methods，Data Records 以及 [PDF 第 7 页](https://pmc.ncbi.nlm.nih.gov/articles/PMC5735920/pdf/#page=7)明确区分 BI-RADS 与 `pathology`。 |
| [TCIA CBIS-DDSM 正式档案](https://www.cancerimagingarchive.net/collection/cbis-ddsm/) | DOI `10.7937/K9/TCIA.2016.7O02S9CY`；用四份公开病例描述 CSV，分别为肿块／钙化 × 训练／测试。 |
| [美国放射学会乳腺钼靶报告标准](https://accreditationsupport.acr.org/support/solutions/articles/11000046162-reporting-mammography) | Overall Final Assessment，0–6 级解释。 |
| [剑桥 Apollo 作者上传 MIAS v1.21](https://www.repository.cam.ac.uk/items/b6a97f0c-3b9b-40ad-8f18-3d121eef1459) | [仓库持久柄](https://hdl.handle.net/1810/250394)；[官方 ZIP 下载服务](https://api.repository.cam.ac.uk/server/api/core/bitstreams/5960ab2b-5ea2-4db1-96ac-15b3605e7485/content)。作者真值 PDF `MIASDBv1.21/00README.pdf`，120,081 字节，SHA-256 `02d9334b20bfe0de0d1e393e99c02c52395935dc6ef913f62a2a0c1839aad595`。PDF 第 1–2 页为代码表，第 2–12 页为图像真值。用 HTTP Range 取存档目录和作者 PDF，复算只输出聚合。 |

| TCIA CSV | 字节 | SHA-256 |
|---|---:|---|
| [mass_train](https://www.cancerimagingarchive.net/wp-content/uploads/mass_case_description_train_set.csv) | 772727 | `a4bcc1c32bfd040212737e6e8c304819334abe717cfefff56431dc50ae6db723` |
| [mass_test](https://www.cancerimagingarchive.net/wp-content/uploads/mass_case_description_test_set.csv) | 217038 | `60f0b4504ec024106bbdd1555030d220163ea9da0ea4688473a4c9c3e8ab0457` |
| [calc_train](https://www.cancerimagingarchive.net/wp-content/uploads/calc_case_description_train_set.csv) | 925310 | `3c7b07e8202f66709f446b9695e96c5d17484a65fda6a24d0170a0c1b81d56e3` |
| [calc_test](https://www.cancerimagingarchive.net/wp-content/uploads/calc_case_description_test_set.csv) | 190388 | `03a2f72efb6ed29f417e07f4598950e6a1e02e6b11250ff516ebe7924ace3689` |

2017 年 TCIA Wiki 版 [mass_train](https://wiki.cancerimagingarchive.net/download/attachments/22516629/mass_case_description_train_set.csv?version=1&modificationDate=1506796355038&api=v2) 和 [mass_test](https://wiki.cancerimagingarchive.net/download/attachments/22516629/mass_case_description_test_set.csv?version=1&modificationDate=1506796343175&api=v2) 亦由官网重新下载核对，分别与上表同名对象字节一致。

复算环境：Python 3；MIAS 解析另需 Poppler `pdftotext`。两支脚本只输出聚合数量、出版表格定位与来源摘要。

```sh
python verify-cbis-ddsm.py
python verify-mias.py
```
