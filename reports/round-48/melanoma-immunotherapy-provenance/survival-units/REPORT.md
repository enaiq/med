# R48 补充｜《Cancer Communications》Riaz 生存风险表的周与月

**原补图 S6B 的 Riaz 横轴标为月；风险集的八档总人数精确对应来源的周数。** 原图两组相加，在 0、24、48、72、96、120、144、168 的风险集为 **51、40、31、25、22、12、7、0**。连接 Riaz 官方临床表与 GEO 全部 51 个治疗前样本键，用其 OSWK（即 OS 天数÷7）得到同一八个数。按 30.4375 天折算月则为 **51、19、0、0、0、0、0、0**；以 PFS 周复算为 **51、21、11、10、5、1、1、0**。原 51 个记录有 51 个 OS 数值，最长为 1144 天（约 37.59 月）。[原刊补图 S6B](https://pmc-oa-opendata.s3.amazonaws.com/PMC12328091.1/CAC2-45-747-s001.docx)；[Riaz 原作者公开临床表](https://github.com/riazn/bms038_analysis/blob/137111c38a32f8626ee6a436e14ac667bd31b1e7/data/bms038_clinical_data.csv)；[GSE91061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061)。

**同一补图 Hugo 的对照按月复得。** 图中 0、12、24、36 的风险集总人数为 **27、18、7、0**，以 GSE78220 公布可读的 27 条 OS 天数除以 30 后逐档吻合；把天换成周得 **27、26、25、22**。该回查用于区分同页两幅子图的时间单位。[Hugo 源 GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78220)。

## 冷复查

将主包所列 GEO GSE91061/GSE78220 Matrix 和王等 DOCX 补件存为 `input/GSE91061.matrix.gz`、`input/GSE78220.matrix.gz`、`input/w-supp.docx`。再下载公开原作者临床表到该目录：

```sh
curl -fL 'https://raw.githubusercontent.com/riazn/bms038_analysis/137111c38a32f8626ee6a436e14ac667bd31b1e7/data/bms038_clinical_data.csv' -o input/riaz-official-clinical.csv
python3 verify-survival-units.py input | cmp - survival-unit-results.json
sha256sum -c SHA256SUMS
```

按原图的整数刻度做 `结束时间≥刻度` 的逐档累计；哈希与抄录留在 [聚合复算](survival-unit-results.json)。没有病例行进仓。

## 边界

这是原版子图数值与时间单位的证据。聚合风险表的总人数不指明作者对哪一位如何分组，也不能确认联合 Cox/KM 内部使用的时间单位、时间原点或风险比是否受影响。Hugo 同时作为阳性对照，30.4375 天/月与 30 天/月在其 12 月档产生一人差异；Riaz 在 48 标注月的 31 人差异远大于月换算约定。
