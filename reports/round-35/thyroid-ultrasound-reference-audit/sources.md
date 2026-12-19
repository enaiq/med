# 原件与取件路径

取件及核对日期：2026-12-19 UTC。原始影像和病例映射仅在本地供计算，仓库保留聚合结果和脚本。

## 论文

| 文献原件 | 定位 |
|---|---|
| [伯小皖等，中华医学超声杂志（电子版）21(3):304–309，出版 HTML](https://chaosheng.cma-cmc.com.cn/EN/abstract/article/1672-6448/33400)、[同刊中文页](https://chaosheng.cma-cmc.com.cn/CN/10.3877/cma.j.issn.1672-6448.2024.03.009) | 方法：统计分析和外部队列；结果 3、表 2、表 3。|
| [出版 PDF](https://chaosheng.cma-cmc.com.cn/CN/PDF/10.3877/cma.j.issn.1672-6448.2024.03.009) | 479,885 字节，SHA-256 `0ae8bdbb0f5edccbea68a0b0fa3c4f4dad516a9e5e3129b2f717cc9e77a3754f`。纸本 p.307（PDF 第 4 页）表 2，p.308（第 5 页）图 2，p.309（第 6 页）表 3；p.306 统计方法。|
| [期刊印刷 DOI](https://doi.org/10.3877/cma.j.issn.1672-6448.2024.03.009)、[本次 HTTPS 解析终点](https://zhwsgflbdzzz.cma-cmc.com.cn/CN/10.3877/cma.j.issn.1672-6448.2024.03.009) | 终点题名《食管鳞状细胞癌及癌前病变的诊疗研究进展》；该刊[第 11 卷第 3 期目录](https://zhwsgflbdzzz.cma-cmc.com.cn/CN/Y2024/V11/I03)也列相同 DOI。直接期刊链接用于区分两篇。|
| [Zhang 等，PLOS ONE 21(10):e0358892](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0358892)、[印刷 PDF](https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0358892&type=printable) | Data Availability；Methods: TN3K dataset/DDTI dataset，8:1:1 和 seed 42；DDTI 实验表 3/5/7；Cross-dataset evaluation 图 11。|
| [Zheng 等，Biomedical Engineering Letters 14(4)，原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11208362/) | DOI [10.1007/s13534-024-00375-2](https://doi.org/10.1007/s13534-024-00375-2)，Generalization capabilities，表 7 和 8；参考文献 26–28。|
| [Gong 等，TRFE+ 原刊](https://www.sciencedirect.com/science/article/pii/S0010482522010976)、[作者机构 PDF](https://sysu-hcp.net/userfiles/files/2023/06/21/45cea62c3712bd56.pdf#page=4)、[TG3K 加载器](https://github.com/haifangong/TRFE-Net-for-thyroid-nodule-segmentation/blob/main/dataloaders/tg3k.py) | DOI 10.1016/j.compbiomed.2022.106389。原文数据集章区分整腺与结节；加载器读取 `thyroid-image` 和 `thyroid-mask`。TN3K 为 3,493 图像、2,421 患者。|
| [Pedraza 等，DDTI 首发论文](https://doi.org/10.1117/12.2073532)、[哥伦比亚国立大学 CIMA 项目](https://cimalab.unal.edu.co/projects/detail/20/) | 哥伦比亚开放甲状腺超声数据库的原始出处；本轮实际解码的 JPG/XML 是见下表的公开镜像。|
| [MICCAI TN-SCUI 主办方 Dataset](https://tn-scui2020.grand-challenge.org/Dataset/)、[原提案](https://zenodo.org/records/3715942) | 官方资料由上海瑞金医院通过 CMUAA 提供；主办说明列 3,644 张训练图及相应患者数。资料使用按主办页面条款。|

## 用于冷复验的四个原始 ZIP

下载到任意临时目录，以第一列为文件名后加 `.zip`。运行 `python verify-lineage.py --source-dir <该目录>`，亦可让脚本直接下载。下载均来自公开项目入口；冷取后先核对摘要，版本变动时对照固定结果。

| 文件名基底 | 入口 | 字节／SHA-256 |
|---|---|---|
| `trfe_bundle` | [Gong 数据下载](https://drive.usercontent.google.com/download?id=1reHyY5eTZ5uePXMVMzFOq5j3eFOSp50F&export=download&confirm=t)，自 [TRFE 项目入口](https://github.com/haifangong/TRFE-Net-for-thyroid-nodule-segmentation) | 394984103／`0ba1770076dab01b1f8fd661a227d80982168bc433de61c80fd266427b20cf60` |
| `competition_team_demo` | [参赛团队演示附件](https://drive.google.com/file/d/1wwlsEhwfSyvQsJBRjeDLhUjqZh8eaH2R/view)，自 [WAMAWAMA 项目入口](https://github.com/WAMAWAMA/TNSCUI2020-Seg-Rank1st) | 137163353／`583d9c76a2f348856c975af6f63040220b37035e9c8e76114d5bce7c328f7a07` |
| `kaggle_processed` | [eiraoi 公开 PNG 镜像](https://www.kaggle.com/datasets/eiraoi/thyroidultrasound) | 26221548／`2cb9f49305bb633e165dc9005e4c76c1d924dbfe04582949c278ca346315f315` |
| `kaggle_cimalab_style_raw` | [原始格式 DDTI JPG/XML 公开镜像](https://www.kaggle.com/datasets/dasmehdixtr/ddti-thyroid-ultrasound-images) | 18036883／`c6bc36f4b555008073333f0aa4888ddc5f51fc90e23ee1a8a0512e770a5ea7d3` |

团队 ZIP 的 `1_or_data/readme.txt`：2,281 字节，SHA-256 `59eeff8ddae39fb9705dabdd61898cb2da698c1d3512d7e45bebc3feac884766`；`2_preprocessed_data/readme.txt`：889 字节，SHA-256 `e04dca3df013be3bdab7480d6724de2e69127f5cef47c39183715bcf7f9bbf01`。可对照团队 [MATLAB 分段预处理代码](https://github.com/WAMAWAMA/TNSCUI2020-Seg-Rank1st/blob/master/step1_preprocessing/step1_preprocessing.m#L53-L80)中读类别与依真值裁切。TRFE 外层包的固定内路径是 `Thyroid Dataset/DDTI dataset/DDTI.zip`；同内路径的 ZIP 摘要与团队 ZIP 行一致。
