# 来源与复算入口

- [ICGC 25K Release 28 官方开放归档说明](https://docs.icgc-argo.org/docs/data-access/icgc-25k-data)，开放镜像域名 `object.genomeinformatics.org`、bucket `icgc25k-open`。按项目目录 `release_28/data/PACA-AU/` 下载目录和数据，文件字段头位于 `release_28/headers/`。原项目信息可对照 [Bailey 等 Nature 基础论文](https://doi.org/10.1038/nature16965) 和 [PGPA](https://pgpa.bcc.qmul.ac.uk/analytics/icgc)。
- [eLife AIDPS 正式原文](https://elifesciences.org/articles/80150)，Methods 项「Generation of a consensus prognostic signature」，图2及图1源数据，原作者 [公开代码与训练 RData](https://github.com/Zaoqu-Liu/AIDPS)（原文指引）；267 标本训练对象内容摘要见复算 JSON，关联字段用官方 sample 字典。
- [Theranostics SEMet 正式原文](https://www.thno.org/v13p3290.htm)，正式 [PDF](https://www.thno.org/v13p3290.pdf) pp3292–3293 的模型角色，图2及 [原补表 ZIP](https://www.thno.org/v13/p3290/thnov13p3290s1.zip) 的 S12。
- [2018 Zhao 等见证实际 178/71 内重叠 65](https://pmc.ncbi.nlm.nih.gov/articles/PMC5975421/)；[2023 pdacR 见证跨技术配对](https://www.nature.com/articles/s42003-023-04461-6)；[eLife 公开评审与作者回复](https://elifesciences.org/articles/80150/peer-reviews) 讨论前置特征筛选时接触测试数据库。
- 2026-12-19 UTC 用上述名称、DOI、PACA-AU、`overlap`、`267 81`、`77`、`cross-validation`、`correction`、`retraction` 组合查期刊、[PubPeer](https://pubpeer.com/search)、[Blacklight](https://blacklight.science/posts/papers-report-rng-data/) 与 [Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)，及当前公开作者回应。既有跨平台认知及已披露配置见上一条，当前检索中的新增四项列于主报告。

## 冷启动

需要 Python 3.11+、`pandas`、`pyreadr`、`openpyxl` 与 curl。这些脚本的下载缓存建立于原始开放归档；对外结果仅保留聚合量，建议将下载清单及原件留在本地审计区。文件清单可独立重跑，若开放服务限流，使用同一输入目录重新发起未完成部分。

```bash
mkdir -p input
curl -fLsS 'https://object.genomeinformatics.org/icgc25k-open?list-type=2&prefix=release_28/data/PACA-AU/&max-keys=1000&delimiter=/' -o input/PACA-dirs.xml
python3 list-icgc.py input
python3 select-open-parts.py input > input/open-downloads.conf
curl --parallel --parallel-max 16 --fail --retry 2 --max-time 24 -sS -L --config input/open-downloads.conf
curl -fLsS https://raw.githubusercontent.com/Zaoqu-Liu/AIDPS/main/PACA_AU_Array.rda -o input/aidps-PACA_AU_Array.rda
curl -fLsS https://www.thno.org/v13/p3290/thnov13p3290s1.zip -o input/semet-supp-final.zip
OPENBLAS_NUM_THREADS=1 python3 verify-paca.py input | cmp - provenance-results.json
python3 verify-rank.py input/semet-supp-final.zip | cmp - rank-results.json
sha256sum -c SHA256SUMS
```
