# 来源与复核输入

| 标记 | 可核验来源 | 固定位置 |
|---|---|---|
| Q1 | [Dong 等，QIMS 2021](https://doi.org/10.21037/qims-20-600) · [AME 正文](https://qims.amegroups.org/article/view/66279/html) · [AME 正式 PDF](https://qims.amegroups.com/article/viewFile/66279/pdf) · [PubMed 34079707](https://pubmed.ncbi.nlm.nih.gov/34079707/) | 摘要与结果，刊页2354、2362表1、2363表2–3 |
| J1 | [Jiang 等，TLCR 2026](https://doi.org/10.21037/tlcr-2026-0279) · [AME 正文](https://tlcr.amegroups.org/article/view/120029/html) · [PMC 归档入口](https://pmc.ncbi.nlm.nih.gov/articles/PMC13351896/) · [PubMed 42433241](https://pubmed.ncbi.nlm.nih.gov/42433241/) | PDF 第4页图1与分层方法，第7页表1，第8页表2–3，第11页表4–5 |
| D1 | [TCIA NSCLC-Radiogenomics 官方发布入口](https://www.cancerimagingarchive.net/collection/nsclc-radiogenomics/) · [版本 DOI](https://doi.org/10.7937/K9/TCIA.2017.7hs46erv) | 版本 V4 Release Notes；采用2018-05-22临床字段发布表，按 R01/AMC 仅聚合 |
| D2 | [Bakr 等，Scientific Data 2018](https://www.nature.com/articles/sdata2018202) · [作者实验室保存的正式 PDF](https://web.stanford.edu/group/rubinlab/pubs/Bakr-2018-RadiogenomicDataset.pdf) | Methods — Study population，Tables 1／4 |
| D3／D4 | [NCBI GSE103584 项目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103584) · [原图谱研究](https://doi.org/10.1148/radiol.2017161845) | GEO Overall design 登记130；图谱研究 Methods 113 |
| Q2 | [孙希子等，《临床放射学杂志》2024;43(2):210–216](https://www.lcfsxzz.com/CN/Y2024/V43/I2/210) | 中文期刊目录题录和公开摘要 |
| J2 | [Jiang 作者公开项目，固定版本](https://github.com/jiang-0311/DMDP/tree/75dd19ac8b32afb524bdbe80bdb5a10ff9fab75c) | README 数据说明、静态目录 |

## 输入快照

| 本地文件名 | 来源 | SHA-256 |
|---|---|---|
| bakr.pdf | D2 | `341ed96fcee3951212625351eda7e4bcbb2525d9dccef2cca22c02845f05e87d` |
| dong.native.pdf | Q1，AME 期刊 PDF | `a0498755cb628d925c8e3d7baf5ee0388f46065a0bed3540e206ed4d152f2625` |
| jiang.native.pdf | J1，PMC 归档 PDF | `9fe269368805bb4ea788a10ceb994cd56b0f1432be9806859a25ef65f9530e93` |
| tcia-clinical.local.csv | D1，官方原名以 NSCLCR01Radiogenomic_DATA_LABELS_2018-05-22_1500-shifted 开头的 V4 临床表 | `0a1f7cdf02cef58450db17f116a3fb0ecfd4d737ca6843bb1939dbe421071476` |
| gse103584-series.txt | D3，系列公开元数据快照 | `9f2b681a0066e47e5e7af5b15ad14c06e00430d12f38ece5f908990b55e0ee99` |

```sh
sha256sum -c SHA256SUMS
python3 verify-audit.py | cmp - audit-results.json
python3 verify-audit.py --source-dir /path/to/local/PDFs --clinical-csv /path/to/tcia-clinical.local.csv | cmp - audit-results.json
```

基础复算使用公开的期刊表格读数及群组汇总；加 `--clinical-csv` 以本地 V4 表独立重计群组构成，加 `--source-dir` 校验期刊 PDF 版本。脚本只输出群组总数与取整约束，报告给出原版页码供再次读数。
