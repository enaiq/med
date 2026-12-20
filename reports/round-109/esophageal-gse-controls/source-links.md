# 出处与复算

| 键 | 定位 | 冻结输入 |
|---|---|---|
| C1 | [陈等，Gastroenterology & Hepatology Research，青海大学附属医院](https://doi.org/10.53388/ghr2022-03-047)，正式版第2、3页，§2.1、结果及图1；[出版原版 PDF](https://publinestorage.blob.core.windows.net/journals/GHR.2022.4%281%29.5.047.Fa-zhang%20Chen.pdf) | 正式 PDF SHA-256 `0cbd3f32368a53b725f470336db59026c36b8028fcb203fc7c8e7e555b659b62` |
| L1 | [Lange 等，AME《Annals of Esophagus》期刊在线原文](https://aoe.amegroups.org/article/view/9736/html)，摘要准确率段、在线公示日期。DOI [10.21037/aoe-2025-1-39](https://doi.org/10.21037/aoe-2025-1-39) | 期刊 HTML 载 citation_online_date 2026-11-27、citation_publication_date 2026-12-30；审计只使用现已公开的版本 |
| M1 | [毛等，Translational Cancer Research](https://tcr.amegroups.org/article/view/83918/html)，摘要、方法及结果第一节；由该期刊入口定位 Results 第一个补表工作簿，使用 TableS1 和 TableS2 的基因汇总。DOI [10.21037/tcr-23-1798](https://doi.org/10.21037/tcr-23-1798) | PMC 正式 PDF SHA-256 `9864cf00d41a15cbc388b9f8848cac63c871355c45900c751f5603c58504b19a`；聚合补表 SHA-256 `79f5cd176ebe9b5230e18796e5886ac2f2a43bbfd4d6a914f76edc0550c762c9` |
| W1 | [吕等，World Journal of Gastroenterology](https://www.wjgnet.com/1007-9327/full/v25/i2/233.htm)，Methods “Dataset retrieval” 与 Results “Bioinformatics analyses of DEGs in the trans-regulatory networks”，图4–5印页241；[PMC 版](https://pmc.ncbi.nlm.nih.gov/articles/PMC6337015/) | PMC 正式 PDF SHA-256 `9986872442cfaa1530e29e9ebef14b9fdf6d7eeaf19bdb29403cba02017a1e74` |
| K1 | [Kim 等数据原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2994829/)，摘要与样本来源。 | 75份来自64位人类患者 |
| G1 | [GSE1420 NCBI 项目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1420)，项目设计及平台 [GPL96](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL96) | 当前 Series Matrix |
| G2 | [GSE26886 NCBI 项目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26886)，Summary、Overall design；平台 [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570) | 当前 Series Matrix |
| G3 | [GSE13898 NCBI 项目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13898)，Overview 与平台 [GPL6102](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6102) | 当前 Series Matrix |
| G4 | [GSE92396 NCBI 项目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92396)，平台 [GPL6244](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244) | 当前 Series Matrix |
| G5 | [GSE2140 NCBI 项目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2140) · [GPL199 NCBI 平台](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL199)，仅用档案描述核物种 | 图注引用的字面编号 |

系列矩阵、平台注释及毛文汇总补表的 SHA-256 逐项见 [source-values.json](source-values.json)，仓库只保留各组的充分统计量和期刊中已有的聚合量。

```sh
sha256sum -c SHA256SUMS
python3 verify-audit.py | cmp - audit-results.json
python3 verify-audit.py --raw-dir /path/to/local-geo | cmp - audit-results.json
python3 verify-audit.py --raw-dir /path/to/local-geo --supplement /path/to/mao-publisher-table.xls | cmp - audit-results.json
```

原件模式用各项目落地页定位 Series Matrix 与 GPL 注释，在本地分别命名为 `GSE*_series_matrix.txt.gz`、`GPL*.annot.gz`。可选补表核对需本机 `numpy` 和 `xlrd`；不用互联网，脚本只打印汇总。如独立复核 ROC，可依据正负两组的跨组秩比较数和 DeLong 的两个 U 统计量方差；阳性方向全程为“表达较高”，包含并列各计半分。用于排误的备选对照组、供者去重及多探针阈值在 JSON 单列。
