# Deconer 去卷积基准：同一 PCC 表采用两种相关系数

## 查证事实

1. **表 S3 同一标题下的两组数据使用了不同统计量。** 补表 S3 将 PCC 定义为 Pearson 相关系数，补图 S7、S8 图注明确将各细胞类型的 PCC 指向这张表。逐组从原始矢量 PDF 读回 50 个点，S7 的 83 个刊表数值全部在绝对误差 0.001 内复现 Pearson；S8 的 135 个刊表数值中，126 个在同一误差内复现 Spearman 秩相关，其中 119 个只匹配 Spearman。容差放宽至 0.002，S8 的 135 个数值全部匹配 Spearman、13 个匹配 Pearson。
2. **同一组点给出的两个统计量可相差 0.09。** S3D 的 Bisque–NK（C51）为 0.923052；补图 S8 的相同 50 点给出 Spearman 0.923052049、Pearson 0.831113619。CIBERSORTx–CD16 单核细胞（D54）为 −0.06703642；复算 Spearman −0.067036423、Pearson −0.146706114。同一公开补充文件的 fine_bulk 对照呈相反方向：S3B 的 DeconRNASeq–成纤维细胞（D30）为 0.516664；补图 S7 给出 Pearson 0.516537538、Spearman 0.676344384。
3. **按表题所称 Pearson 复算时，PBMC 两类细胞的最高分方法改变。** 对中间型单核细胞和 CD8+ 初始 T 细胞，刊表最高都为 MuSiC，图形的 Pearson 最高都为 EnsDeconv。按各细胞类型可用方法成对比较，共有 27/635 个顺序反转。此比较基于图 S8 的公开点位。
4. **小鼠分表也显示 50 点秩相关的精确离散网格。** 以工作簿各数值的显示小数为容差，S3C（mouse_sc）64/75、S3D（PBMC_sc）103/135 与 50 个无并列秩的 Spearman 网格相容；S3A（coarse_bulk）0/48、S3B（fine_bulk）0/83。网格检查与 S7/S8 的矢量散点复算独立。

## 原始证据与范围

Zhang 等，*Genomics, Proteomics & Bioinformatics* 23(1), qzaf009 (2025)，DOI [10.1093/gpbjnl/qzaf009](https://doi.org/10.1093/gpbjnl/qzaf009)，[期刊全文](https://academic.oup.com/gpb/article/23/1/qzaf009/8020071)，[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12221868/)。基准以 16 种算法为总体比较范围；本报告逐点重演与补表直接相连的两个无附加噪声图组，并对补表四个分区检查秩格点。

[出版补充文件 ZIP](https://pmc-oa-opendata.s3.amazonaws.com/PMC12221868.1/qzaf009_supplementary_data.zip)包含 Table S3.xlsx、Figure S7.pdf、Figure S8.pdf 和 supplementary material captions.docx。工作表 Sheet1!A1:A2 写明表项及 PCC 的 Pearson 定义；S3B 对应第 17–31 行，S3D 对应第 46–59 行。补图说明分别把 fine_bulk 与 human_PBMC 图中的逐细胞类型 PCC 指向表 S3，并把两图定位为 NL_0。［[补图及表复算记录](comparisons.csv)；[原件哈希](results.json)］

### 区分线性关系与排序关系

| 分区；图源 | 刊表有限值 | Pearson 差 <.001 | Spearman 差 <.001 | 两者均匹配 |
|---|---:|---:|---:|---:|
| S3B fine_bulk；图 S7 | 83 | 83 | 11 | 11 |
| S3D PBMC_sc；图 S8 | 135 | 7 | 126 | 7 |

Pearson 比较原值的线性关系，Spearman 比较秩的关系。对 PBMC，若按刊表名义使用 Pearson，S3D 的中间型单核细胞最高比较为 EnsDeconv 0.915109 对 MuSiC 0.907466（刊值分别 0.916062 和 0.921056）；CD8+ 初始 T 细胞则为 EnsDeconv 0.938473 对 MuSiC 0.926216（刊值 0.907899 和 0.912029）。两者相应榜首差约 0.00764 和 0.01226，均大于用于格值归类的 0.001。

### 矢量点位与秩网格复算

1. 源补图保留了 ggplot 矢量标记。按面板位置、图例颜色和每个标记的固定笔划数读取各算法和细胞型的 50 对平面坐标。两个原图共读出 227 组、11,350 对点位，其中 218 个组对应有限刊值，9 个对应工作簿的 NA。每组纵坐标反号得到从下往上增大的相对比例，无需重新读取线性轴的量纲。逐算法比对同组横轴点的绘图次序，标准化横坐标的最大跨面板差为 S7 的 0.000318 和 S8 的 0.000251。
2. 分别计算原坐标 Pearson 与平均秩 Spearman。输出逐格保留工作簿地址、方法、细胞类型、点数、刊值、两种复算值及绝对误差，并记录多个容差的完整重算结果。绝对误差收紧至 0.0001 时，S7 有 82 个 Pearson 和 1 个 Spearman 匹配，S8 有 0 个 Pearson 和 95 个 Spearman 匹配。
3. 对独立的秩格点检查，50 对无并列秩的 Spearman 为 $1-D/20825$，其中 $D=\sum_i (r_i-s_i)^2$ 为偶整数。检查 $n=45$ 至 $55$ 的相邻分母作为参照。举例，S3C 的小鼠 FetalIntestine–HiDecon（G40）和 S3D 的人 CD8+ 初始 T–MuSiC（I48）同为 0.9120288，均对应 $D=1832$；S3C 小鼠 FetalKidney–ARIC（B39）和 S3D 人初始 B–EnsDeconv（F56）同为 0.9864586，均对应 $D=282$。相同秩差和可来自不同组合的点位。
4. [作者发布 v1.0.4](https://github.com/Honchkrow/Deconer/tree/a6ba19b5aae0a8246632c14ed47adf6ee0bb98a8)的 [regMetrics](https://github.com/Honchkrow/Deconer/blob/a6ba19b5aae0a8246632c14ed47adf6ee0bb98a8/R/regMetrics.R#L109-L118)在逐细胞类型分支中支持两种计算，直接传递 method 给 cor。发布软件为两种口径提供同一接口；图表对应的证据来自上述出版补件。

复算需 Python 3、PyMuPDF、NumPy、SciPy 和 openpyxl；[核查脚本](verify_pcc.py)默认按原链接获取补充文件并校验哈希，亦支持 --supplement 指定已下载的原件。

~~~sh
python3 verify_pcc.py --comparisons recomputed.csv > recomputed.json
~~~

## 边界

此项复算支持“同一表题下的统计量口径交替”，不能确定是组装表格误标、计算参数选择还是另有原因。原始向量未经公开对照；PDF 位置量化可让极近点出现并列，整数坐标、常数预测与源数据并列也可影响图形秩复算。S3C 的结论止于秩网格，未通过对应小鼠散点逐组确定其生成方法。上述结果不自动推及全文所有 PCC 图、综合分数 AS 或全部效能结论。按 [公开先例检索记录](prior-checks.json) 的范围，未检到此前报道这一口径差异的公开说明或更正；索引有边界。校验作者原始预测、输出命令和表 S3 的统计量标签后，可逐一判断哪些正文比较受影响。
