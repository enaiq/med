# 原刊、档案与复跑输入

| 原件 | 定位 |
|---|---|
| 李逸凡、骆源、郭丽、梁猛，《放射学实践》36(4):464–469，2021，DOI 10.13609/j.cnki.1000-0313.2021.04.009 | [期刊页面](https://fsxsj.tjh.com.cn/ch/reader/view_abstract.aspx?file_no=20210409&flag=1) · [原版 PDF](https://fsxsj.tjh.com.cn/ch/reader/create_pdf.aspx?file_no=20210409&flag=1&journal_id=fsxsjzz&year_id=2021)，1,684,572 字节，SHA-256 `feec7c6377b05506e181077cd1bff7049ae42e36360fd7b8b246ec333894b828`。p465 材料和方法/图像分割，p466 模型评估及结果，p467 Figure 2、3b。|
| 季锋，《影像研究与医学应用》10(16):42–46，2026，DOI 10.20267/j.issn.2096-3807.2026.16.011 | [中国高校科技期刊集群原刊](https://cjournal.hep.com.cn/2096-3807/CN/10.20267/j.issn.2096-3807.2026.16.011)，Methods/Results、同页 `citation_abstract`。对解析出的摘要字符串按 UTF‑8 校验 `b6d66668dba5e98218eda5fffde10eef1c9cc76419774b0d59ea72909848f720`；网页完整字节会变化。|
| Armato、Drukker、Li 等，LUNGx 挑战原刊及发布 | [原发表 DOI 10.1117/1.JMI.3.4.044506](https://doi.org/10.1117/1.JMI.3.4.044506) · [JMI 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5166709/#t1) · [首发回顾 DOI 10.1117/1.JMI.2.2.020103](https://doi.org/10.1117/1.JMI.2.2.020103) · [TCIA 数据 DOI 10.7937/K9/TCIA.2015.UZLSU3FL](https://www.cancerimagingarchive.net/collection/spie-aapm-lung-ct-challenge/)。|
| LUNGx 官方原表 | [校准](https://www.cancerimagingarchive.net/wp-content/uploads/CalibrationSet_NoduleData.xlsx) · [测试 v1](https://www.cancerimagingarchive.net/wp-content/uploads/TestSet_NoduleData.xlsx) · [测试 v2，2016-09-23 增诊断](https://www.cancerimagingarchive.net/wp-content/uploads/TestSet_NoduleData_PublicRelease_wTruth.xlsx)。逐字节 SHA 与长度由 [archive-results.json](archive-results.json) 固定。|
| LIDC-IDRI & LUNA16 官方任务 | [TCIA LIDC-IDRI](https://www.cancerimagingarchive.net/collection/lidc-idri/) · [Grand Challenge 数据语义](https://luna16.grand-challenge.org/Data/) · [评价规则](https://luna16.grand-challenge.org/Evaluation/) · [LUNA16 原方法 DOI 10.1016/j.media.2017.06.015](https://doi.org/10.1016/j.media.2017.06.015) · [Zenodo v3 原 candidates.csv](https://zenodo.org/records/3723295)。清单标明 MD5 `2493fb3a766f71a7e1c6591d45191215`；[下载镜像](https://huggingface.co/datasets/MedOtter/LUNA16/resolve/main/candidates.csv) 实读独立求得相同值且以 SHA‑256 固定。|
| NBIA CT 元数据 | [LIDC-IDRI 官方查询](https://services.cancerimagingarchive.net/nbia-api/services/v1/getSeries?Collection=LIDC-IDRI&Modality=CT&format=json) · [LUNGx 官方查询](https://services.cancerimagingarchive.net/nbia-api/services/v1/getSeries?Collection=SPIE-AAPM%20Lung%20CT%20Challenge&Modality=CT&format=json)。脚本读 UID、公开库内病例键和有限设备汇总，输出聚合；接口原始响应摘要为本次快照。|
| Saihood 等国际对照，BMC Medical Informatics and Decision Making 24:403，2024 | [试验 2 / Datasets / Results / Table 2 / Discussion / Conclusions](https://link.springer.com/article/10.1186/s12911-024-02820-9) · [原图面板](https://link.springer.com/article/10.1186/s12911-024-02820-9/figures/4) · [原始 PNG](https://media.springernature.com/full/springer-static/image/art%3A10.1186%2Fs12911-024-02820-9/MediaObjects/12911_2024_2820_Fig4_HTML.png)，227,190 字节，SHA-256 `0668e5f4b1a3c8b037cb49862c10f3fa2c6f51c3fed2f4f82360d534547eda08`。|

## 最小命令

```bash
python3 verify-archives.py
python3 verify-publications.py
python3 verify-comparison.py
python3 verify-prior.py
```

图 2 程序使用同一原版 PDF，p467 为文件第 4 页；在 300 dpi 的局部 RGB 重建上估算两簇网格周期及蓝红顶条。图 3b、国际图 4 为从各自原件独立目视转录的格数。核查记录日期：2026-12-19 UTC。病例标识、诊疗记录和影像本体均留在来源库。
