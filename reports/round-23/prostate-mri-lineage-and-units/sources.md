# 证据位置、版次和复算

- [《波谱学杂志》刘可文等 2020, 37(2):152–161](https://html.rhhz.net/bpxzz/html/2019-2717.htm)，DOI 10.11938/cjmr20192717；§2.1 病例与抽图，§3.2 表 3。[取件快照](https://html.rhhz.net/bpxzz/html/2019-2717.htm?view=1)为 76,813 字节、SHA-256 `10c3127c2c0386ad5e60607ca5dc34598e13f6d620262f432625245efdcb0210`。
- [QIMS Hu 等 2022，DOI 10.21037/qims-21-1089](https://qims.amegroups.org/article/view/92623/html)，“Patients”“Datasets”“Statistical analyses”、表 1/2；[原 PDF](https://qims.amegroups.com/article/download/92623/pdf) 1,764,498 字节、SHA-256 `35350bcce42ced15c66269f28ca982338cdc32d33ffe1bc0e2b3017295fe77da`。任意百分比核算只用期刊展出的聚合列。
- [Yuying Liu 等 2025 原刊](https://link.springer.com/article/10.1007/s00261-025-04858-3)，“Training set and test set”、表 1/2、[Fig.5 原 PNG](https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs00261-025-04858-3/MediaObjects/261_2025_4858_Fig5_HTML.png)；原图 2056×672、340,007 字节，SHA-256 `15413f1951138332726dc70a91923756a05eefaca9396e1bbdca7f880fe54249`。作者 PDF 表 1/2（表 2 在 PDF 第 7 页），与 [EPMC 发布 JATS](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12331822/fullTextXML)复核。图为直接逐格核读。
- [TCIA PROSTATEx 数据 DOI 10.7937/K9TCIA.2017.MURS5CL](https://www.cancerimagingarchive.net/collection/prostatex/)，含训练、测试 manifest、旧病灶信息原始压缩档与测试标准。主技术登记 [NBIA digest](https://www.cancerimagingarchive.net/wp-content/uploads/PROSTATEx-v1-doiJNLP-nbia-digest.xlsx) 3,020,679 字节、SHA-256 `bdc19c6b93f5fbaf8d9165fb5d5bf9a601e4da942554bea8fdb47eb71690f0a0`；读取公开技术键、去标识患者键和检查键。
- [PI-CAI 源挑战](https://pi-cai.grand-challenge.org/DATA/)；固定提交 [ce4a4723d7c46d882a6cbaacb40ed6c4be86282f](https://github.com/DIAGNijmegen/picai_labels/tree/ce4a4723d7c46d882a6cbaacb40ed6c4be86282f) 的 [旧源对照表](https://github.com/DIAGNijmegen/picai_labels/blob/ce4a4723d7c46d882a6cbaacb40ed6c4be86282f/additional_resources/ProstateX-mapping.json) 和 [marksheet](https://github.com/DIAGNijmegen/picai_labels/blob/ce4a4723d7c46d882a6cbaacb40ed6c4be86282f/clinical_information/marksheet.csv)。旧检查日期键仅在计算时接合，结果输出聚合，不转存原 MRI、日期、病例列表或其他个人级字段。
- [QIMS Xu 外验正控](https://qims.amegroups.org/article/view/111603/html)，DOI 10.21037/qims-22-1068；[Discover Oncology 先行版](https://link.springer.com/article/10.1007/s12672-026-06468-x) §4–5；[Neural Computing and Applications 明示旧库重合与分离](https://link.springer.com/article/10.1007/s00521-025-11413-0)。

在联网 Python 3 环境中，从上述公开原件运行：

```sh
python verify-prostate-archives.py
python verify-cjmr-metrics.py
python verify-qims-mcnemar.py
python verify-isup-matrices.py
```

HTML/XML 是获取时快照，可照定位与来源交叉核对数字。
