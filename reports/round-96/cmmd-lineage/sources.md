# 来源与定位

|来源|定位|本地复核文件|
|---|---|---|
|[Cai 等，Scientific Data，10.1038/s41597-023-02025-1](https://www.nature.com/articles/s41597-023-02025-1)|Methods、Data Records|说明|
|[TCIA，CMMD，10.7937/TCIA.EQDE-4B16](https://www.cancerimagingarchive.net/collection/cmmd/)|更正后 Clinical Data；Usage Notes 的两对重复说明|cmmd-clinical.xlsx；cmmd.html|
|[TCIA，TOMPEI-CMMD，10.7937/wezw-bh22](https://www.cancerimagingarchive.net/analysis-result/tompei-cmmd/)|Clinical Data 文件中 Imaging Diagnosis Details Sheet 的 classification 与 BI-RADS Category 字段|tompei-clinical.xlsx|
|[Mabrok，Future Science OA，10.1080/20565623.2026.2681575](https://doi.org/10.1080/20565623.2026.2681575)|表 1、§3.6.3、§4.8.1|说明|
|[Mabrok 正式评估仓库（固定提交）](https://github.com/Minds-R-Lab/side-vs-patient-mammography/tree/573bc2d5b1846e682e2dad9d19288df0b058798b)|README；benchmark_mammography.py 的 BIRADS_MAP 与 evaluate_fold；data/ 下 per_fold_results.csv 与 per_case_predictions.csv|mabrok-bench.py；mabrok-fold.csv；mabrok-pred.csv|
|[Zhou 等，JCDE，10.1093/jcde/qwag071](https://academic.oup.com/jcde/article/13/8/150/8752632)|§4.1、表 1–5；`published-values.json` 为表 2–5 的中心值转录，倍率 10,000|published-values.json|
|[ACR，乳腺 X 线报告分类](https://accreditationsupport.acr.org/support/solutions/articles/11000046162-reporting-mammography)|ACR Assessment Categories，0 与 1|说明|

缓存仅使用复算所需的正式发布表、评估程序与页面；库内只提供聚合输出与文章/资料入口。来源文件采用上表短名复制到 `--cache` 指定目录。以下散列标识本次快照；网站 HTML 随模板更新可产生字节差异。

|本地文件|SHA-256|
|---|---|
|cmmd.html|f98cd466dfdc4fe3b10cac37f944e233377b73fd13b0eda30b20f1cf369dcba3|
|cmmd-clinical.xlsx|7242693037bb80738a17ff4dbc8c5624508777ee2cd3aaa958ab1437c091967c|
|tompei-clinical.xlsx|2ce3b3899ab7ebe9b4458ddbcfdb8ab661658874e00ff2f808788f2060c4eb61|
|mabrok-pred.csv|216625e7c021c713d153e22f4d7d63a47fa2306041a71a9b825e9f9a18d0a57b|
|mabrok-fold.csv|875d97c23247999cd05079f5e4a2bb13a217828a28e7c5a744a53f4a79d7728b|
|mabrok-bench.py|3b2c38bb12eabbe74dcba569369859e60e61d5303103c095ff7f446a0f7fb18d|
