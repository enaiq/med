# 出处与复算

| 定位 | 页、表及版本 |
|---|---|
| [Peng 等原刊](https://doi.org/10.3389/fcell.2026.1939452) · [PMC正式档](https://pmc.ncbi.nlm.nih.gov/articles/PMC13593893/) | Methods 的队列选择及机器学习流程，Results 的 C-index 与模型排序，正式 PDF 页7图3、页8图4。正式 PDF SHA-256 `5696744a0646e9c31f8054c18c4abf7cd81f9c22ef84d83dd1115e41048b947f`。 |
| [Qi Wan 等原刊](https://doi.org/10.3389/fimmu.2022.998454) · [Frontiers HTML](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.998454/full) | 正文 §2.1、§3.1、§3.3、图2F。期刊 PDF SHA-256 `cee0026f6e5466f5b4f0b99e3f57767d060d111c5fe3618605c5da21139a68f2`。 |
| [Li 等 TCR 原刊](https://doi.org/10.21037/tcr-2025-aw-2548) · [PMC正式档](https://pmc.ncbi.nlm.nih.gov/articles/PMC13190949/) | 原文模型系数和外验说明；正式 PDF 第11页图5F/H/K，第12页图注与解释。正式 PDF SHA-256 `cd978dc5bdabbf1532d77efcd6e879c893f6f14f0a9d7041b553a221bc883d4c`。 |
| [GSE53118 官方项目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53118) · [GSE54467 官方项目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54467) · [共享平台 GPL6884](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6884) | 检查 Series Matrix、原始归档与 GSE54467 项目 Summary 的版本关系专注。原队列报告分别为 [Mann 等](https://pubmed.ncbi.nlm.nih.gov/22931913/) 和 [Jayawardana 等](https://doi.org/10.1002/ijc.29047)。 |
| [GSE65904 官方项目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65904) · [GPL10558](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10558) · [Cirenajwis 等资料原刊](https://doi.org/10.18632/oncotarget.3655) | 项目包括 DSS、DMFS 两套时间和事件字段。样本独立确认以官方计量说明为基准。 |
| [GSE19234 官方项目](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19234) · [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570) · [Bogunovic 等原刊](https://pmc.ncbi.nlm.nih.gov/articles/PMC2787158/) | 项目 Summary 和原刊 Results／Study population，44个标本、38位受试者、转移／复发后生存。 |

基础重跑使用公开图格转录和由原件计算的聚合输入：

```sh
sha256sum -c SHA256SUMS
python3 verify-audit.py | cmp - audit-results.json
```

原件复算模式从四个 NCBI 项目落地页分别定位官方 Series Matrix，由核验者在本地另存 `GSE53118_series_matrix.txt.gz`、`GSE54467_series_matrix.txt.gz`、`GSE65904_series_matrix.txt.gz`、`GSE19234_series_matrix.txt.gz`；也可另存两份原始归档 `GSE53118_RAW.tar`、`GSE54467_RAW.tar`。下载资料留在本地。脚本只输出结果汇总；原件模式需 NumPy：

```sh
python3 verify-audit.py --source-dir /path/to/local-editions | cmp - audit-results.json
python3 verify-audit.py --source-dir /path/to/local-editions --check-raw-archives | cmp - audit-results.json
```

固定公式敏感性按 [未删节输入中公布的探针列表](source-values.json) 对同基因探针取平均，分别在原发布量纲和同队列内均数/标准差标准化尺度运算。两个尺度都保留已刊权重、同样高风险组人数；中位数分割另列。全部原文件 SHA-256 和正式风险表手工抄录在输入文件中。
