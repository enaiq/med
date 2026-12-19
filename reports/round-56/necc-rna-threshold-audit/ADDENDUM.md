# R56 加核：肿瘤转录差异门槛与图 1f 的名额

1. **正文的 1,671 上调和 706 下调等于表 S11 标签；补图 6a 的门槛复得 885 上调和 391 下调。** [补图 6a 图注](https://pmc-oa-opendata.s3.amazonaws.com/PMC13635247.1/41392_2026_2822_MOESM1_ESM.docx) 给配对 t 检验 `P < .05` 与 `|log₂(fold change)| > 1`。将门槛直接应用于 [表 S11](https://pmc-oa-opendata.s3.amazonaws.com/PMC13635247.1/41392_2026_2822_MOESM6_ESM.xlsx) 公布的 `pvalue` 和线性 `FC`（上调 `FC > 2`；下调 `FC < .5`），共计 1,276 个，较表标签的 2,377 个少 1,101 个（786 上调、315 下调，46.3%）。正文把同一计数直接定位到补图 6a 及表 S10、S11。
2. **支撑图 1f 的 25 个同源重组条目含 5 个表 S11 的 `Stable`。** 同一工作簿表 S14 第 2 行为 `GO:0000724`；其 25 个符号逐一在 S11 找到，20 个通过上述门槛。其余 5 个为 `GINS2`、`MCM7`、`FANCB`、`AP5S1`、`RAD54B`，FC 均大于 2，公布 P 从 .056960 到 .117566。按表 S14 的背景 19,177、路径参考数 139、入选集合 1,026 与命中 25，超几何上尾 `8.4748760×10⁻⁸` 与公布值逐数复得。表 S14 末列为 `Up`。

[正式正文](https://www.nature.com/articles/s41392-026-02822-1) 和公开附件固定版本见 [sources-addon.json](sources-addon.json)。代码从公开 S11 逐行计数，再按符号查看原 S14 七条图 1f 富集途径；[JSON](results-addon.json) 逐行保存统计口径、五个公开条目的格位与超几何对照。运行 `python -m pip install openpyxl scipy` 后 `python verify-addon.py`，或加 `--cache PATH --offline`。[主报告](../necc-cohort-sources-audit/REPORT.md) 保持原样。

## 界限

复算直接使用已公布的 P 和 FC，而非以自选归一化重算并替代作者的模型；若 S14 使用独立的筛选集合或统计列，应为这些条目和集合大小标出来源。固定背景和选择容量、只把命中从 25 改为 20 是条件对照，不是修正后的富集估计，也无法替代完整的多重检验。结果指向发表定义和流向的核对，不推断原因、意图或疗效。
