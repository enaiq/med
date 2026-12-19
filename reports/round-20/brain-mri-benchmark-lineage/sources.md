# 来源与复算

| 论文／资料 | 原件定位 |
|---|---|
| [《磁共振成像》2023;14(1):124–129](https://www.med-sci.cn/cgzcx/articlexml.asp?doi=10.12015%2Fissn.1674-8034.2023.01.022&html=) | DOI 10.12015/issn.1674-8034.2023.01.022。[期刊原 PDF](https://www.med-sci.cn/cgzcx/article/cjmri-202301/1674-8034-14-01-022s.pdf)，2,245,165 字节，SHA-256 `5f0dfcdfec8045811dd31a0975b3192d40c879315b098839b433cf0ef4c762b3`；§1.1、表 1、图 8、表 5–7。 |
| [《生物医学工程学杂志》2026;43(4):828–835](https://pmc.ncbi.nlm.nih.gov/articles/PMC13519812/) | DOI 10.7507/1001-5515.202510033；§1.1 四个来源、§2.1、§2.4、参考 14–17。 |
| [Scientific Reports：YOLO-LS 2026](https://www.nature.com/articles/s41598-026-48825-4) | DOI 10.1038/s41598-026-48825-4；Data acquisition 和 Data availability。后者明确列出 Ashkhagan 与 Nickparvar 的下载页；摘要及外验节用“independent”定位。 |
| [Jun Cheng 发布的 Figshare 资料](https://figshare.com/articles/dataset/brain_tumor_dataset/1512427/8) | DOI 10.6084/m9.figshare.1512427；早版 [v5](https://figshare.com/articles/dataset/brain_tumor_dataset/1512427/5) 由国内原刊参考 14 明列，v8 刊发日志说明增加采集协议与 MATLAB 转图代码。此次计算读取 YOLO-LS 直接指定的 [Ashkhagan 存档](https://www.kaggle.com/datasets/ashkhagan/figshare-brain-tumor-dataset)，其 ZIP 包含 3,064 个编号 MAT、五折 MAT 和 README；患者和折的属性读自该对象。 |
| [SARTAJ 的作者仓库](https://github.com/SartajBhuvaji/Brain-Tumor-Classification-DataSet) | 《磁共振成像》所链；本次读取分支当前对应提交 [3ea9f4e](https://github.com/SartajBhuvaji/Brain-Tumor-Classification-DataSet/tree/3ea9f4eae54c67e5bddbf6f7a73582967a5f5f79)。[SARTAJ Kaggle 版本号](https://www.kaggle.com/dsv/12745533)是《生物医学工程学杂志》参考 16；下载 v3 后其全部图像文件字节多度同作者 GitHub。 |
| [Nickparvar 脑 MRI](https://www.kaggle.com/datasets/masoudnickparvar/brain-tumor-mri-dataset) 和 [Hashemi Crystal Clean](https://www.kaggle.com/datasets/mohammadhossein77/brain-tumors-dataset) | 《生物医学工程学杂志》参考 15、17，前者亦为 YOLO-LS 外验声明所引用的公开母池。按 Kaggle 版号 v1、v2 分别冻结，不将新版自动归因给研究实际使用版。 |

## 二进制源清单

| 对象 | 字节 | SHA-256 |
|---|---:|---|
| [sartaj-github](https://codeload.github.com/SartajBhuvaji/Brain-Tumor-Classification-DataSet/zip/refs/heads/master) | 91,198,591 | `036a7526ab755cfea015e5e51ba687729eeb8fb3dddb4b80dda2e7b3d1c0654b` |
| [sartaj-v3](https://www.kaggle.com/api/v1/datasets/download/sartajbhuvaji/brain-tumor-classification-mri?datasetVersionNumber=3) | 91,002,358 | `b97a99ee09daf073bfa3e49a5a09002a582b4ee8478a26d3af3a2c67be62c79c` |
| [nickparvar-v1](https://www.kaggle.com/api/v1/datasets/download/masoudnickparvar/brain-tumor-mri-dataset?datasetVersionNumber=1) | 155,791,278 | `048b7413ce05bb52627046cfa5cde097b12e865aa80f6110959f547fd6fe4ef1` |
| [nickparvar-v2](https://www.kaggle.com/api/v1/datasets/download/masoudnickparvar/brain-tumor-mri-dataset?datasetVersionNumber=2) | 164,670,110 | `882817250048c78ef7a759cf23e540d7b581f2327b16663c9d3db12f5d2ffdb4` |
| [crystal-clean](https://www.kaggle.com/api/v1/datasets/download/mohammadhossein77/brain-tumors-dataset) | 231,999,018 | `682fde6ae562b2bf15fea1d46e08e8459a9d5b29bb6aafd97d5c969c51317c4b` |
| [ashkhagan-figshare](https://www.kaggle.com/api/v1/datasets/download/ashkhagan/figshare-brain-tumor-dataset) | 879,658,472 | `c53065cc3ea5b10135cb58d7862831b191593dca6cf195b1e0323a37c97964a7` |
| [figure8](https://www.med-sci.cn/cgzcx/article/cjmri-202301/images/1674-8034-14-01-022-F008.png) | 331,933 | `b4d0a9e1de1000e5a1b4987a0b142b90e36bbc6aec99c41f369463e17c15952b` |
| [table1](https://www.med-sci.cn/cgzcx/article/cjmri-202301/images/1674-8034-14-01-022-T001.png) | 63,431 | `f21da6d04caec42018891c034965b1bf15ff7acce56a149df86bf01182b60ccf` |
| [table5](https://www.med-sci.cn/cgzcx/article/cjmri-202301/images/1674-8034-14-01-022-T005.png) | 121,536 | `822dc658928e04272fa79ea51ca0c33b5d9efdf78a5ffb7624dda3028608f42a` |
| [table6](https://www.med-sci.cn/cgzcx/article/cjmri-202301/images/1674-8034-14-01-022-T006.png) | 192,278 | `dc644d1f5e3dc72bfb7b17483aacf9515b059133ba84fa1852dbee5f43c81cd4` |
| [table7](https://www.med-sci.cn/cgzcx/article/cjmri-202301/images/1674-8034-14-01-022-T007.png) | 82,868 | `6a01f0c15fee0e4c93cdbb7f19ad5908ff0d0b5a2083e5b4185a5539afd9559e` |
| [朱文图 7](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/dd95/13519812/b3ddfd59b497/swyxgcxzz-43-4-828-7.webp) | 71,074 | `b17163ee6cd05c1e5e396b28ef59b2f28499e6b9744e36a61500c45d86656d41` |

六个不同公开档案约 1.6 GB，两个程序分别取源，合计网络流量约 1.9 GB；程序按档案读取、输出聚合，不发布病例号、片号或原图。环境：Python 3、Pillow；切片配准另需 NumPy、SciPy 和系统 Debian/Ubuntu 的 `libhdf5_serial_hl`。建议有约 3 GB 可用内存及支持相应库的 CPU。

```sh
python verify-exact-mri.py
python verify-jbe-figure7.py
OPENBLAS_NUM_THREADS=3 python verify-figshare-linkage.py
```
