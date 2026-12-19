# 查重记录：FU-ESCC 附件表达重复

查核日：2026-12-19 UTC。对象为 DOI `10.1038/s41392-025-02306-8` 的补表 S3 两对病例表达列，以及补表 S2 所用的行名和病例标题对齐。查过 DOI、PMID `40670349`、`PMC12267757`、`NCT01807936`、`HRA009653`、`HRA009717`、`FU-ESCC` 及长题名前缀。公共 CSV 大小写无关逐字段搜索，复核范围如下。

| 来源 | 检索结果 |
|---|---|
| [Blacklight 的公开 RNG 清单](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 条，0 个标识匹配，SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`。 |
| [Metascience Observatory RNG 清单](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 条，0 匹配，SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`。 |
| [Metascience Observatory 附件核查清单](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 26 条，0 匹配，SHA-256 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82`。 |
| [期刊](https://www.nature.com/articles/s41392-025-02306-8)／[Crossref](https://api.crossref.org/works/10.1038%2Fs41392-025-02306-8) | DOI 记录无更新指向，关系对象为空。核查快照 SHA-256 `1e031659569f6671409cef27aa6d011485d0b257e335d7e9223a772c96162a6f`。 |
| [PubPeer DOI 搜索](https://pubpeer.com/search?q=10.1038%2Fs41392-025-02306-8)／可读公共索引 | 直接读取 HTTP 403。使用精确 DOI、标题与 supplementary／FPKM／duplicate／correction／PubPeer／Blacklight 等组合，找到原刊及 [同队列会议摘要](https://academic.oup.com/dote/article/38/Supplement_1/doaf061.265/8233347)，未见这两对的核查。 |
| med 主分支 | DOI 后缀、PMCID、PMID、试验号、两个数据号及 FU-ESCC 七项代码检索各 0；既有食管队列诊断、放疗时点等是不同题目和取材。 |

核查范围以冻结清单和当日可访问索引为准；直接站内评论与未公开线索另有覆盖边界。
