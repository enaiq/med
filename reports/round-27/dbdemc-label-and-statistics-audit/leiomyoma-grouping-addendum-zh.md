# EXP00588：六对混合组与三对亚组的表达指纹

**dbDEMC 标注“单发肌瘤”的 13 个表达效应，与全部 6 对肌瘤和配对肌层的对比最接近。** 对 12 份公开芯片的 848 条完整人类探针统一作分位数归一化后，全部 6 对的 13 个效应与数据库的 Pearson (r=.999932)、平均绝对差 .033519；只取 3 对单发时为 (r=.990540)、平均绝对差 .365419；只取 3 对多发时为 (r=.989919)、平均绝对差 .371711。分组来自 GEO 的结构化组织字段，分别为 3 对单发和 3 对多发。

- 原件：[GSE159959](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159959) 公开矩阵、[GPL29277](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL29277) 探针注释、[dbDEMC Download](https://www.biosino.org/dbDEMC/download) 的 MiRExpAll（以 EXP00588 定位公布效应）。
- 匹配 12 个原名及一个原平台联合探针 `hsa-miR-550a-3-5p/hsa-miR-550a-5p`。三个候选的效应符号均 13/13 相同；识别依据为效应大小。使用 GEO 已正式发布的数值、直接求病例减对照均值差的复核也把 6 对排在前面：平均绝对差 .293622，单发 .584785，多发 .899096。
- [代码](verify_grouping.py)仅输出组别计数和总体统计。运行 `python verify_grouping.py`，或给 `--source-dir` 指定[来源清单](grouping-sources.json)中的冻结文件；参照[输出](grouping-results.json)。

### 解释范围

这是效应指纹与原分组的相容性检验。复算沿用公开矩阵单位，把分位数归一化当独立标准处理；作者原始预处理和拟合模型未公开，本结果不作为其未发表代码的逐位重放。
