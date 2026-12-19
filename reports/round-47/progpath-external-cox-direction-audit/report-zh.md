# PROGPATH 泛癌预后：Cox 基线方向、外部队列人数与公开 SR 分母

## 可复核发现

1. **补表 3 的 PLCO 膀胱癌和乳腺癌 Cox 基线同时出现低于 0.25 的 C-index 和强风险组分离。** C-index 分别为 **0.230、0.183**，AUC 为 **0.194、0.140**，双侧 log-rank P 为 **2.21×10⁻¹⁰、1.06×10⁻²⁹**。四个 PLCO 队列刊值重算，Cox 平均 **0.43925**、PROGPATH 平均 **0.72725**。仅对这两个低于 0.5 的队列作事后方向互补，Cox 平均为 **0.73275**；对全部四个队列 **统一** 反向则为 **0.56075**。
2. **图 1b 图注把 17 个独立外部数据集写成 42,441 名患者；补表 1 同 17 个队列合计 4,441 人、7,374 张切片。** 摘要和结果正文亦列 4,441 人。这 17 个外部队列加上 TCGA 的 15 个数据集，共 11,111 名患者、15,373 张切片。
3. **在作者公开的 SR-CRC 423 人评估例中，仅按原分期从低到高作为风险排序，C-index 为 0.681621。** 补表 3 同队列的移植 Cox 为 **0.570**，PROGPATH 为 **0.777**；在这一项无拟合对照下，后者仍较高，点差由 **0.207** 变为 **0.09538**。

## 原件定位

Yuan 等，Signal Transduction and Targeted Therapy，2025，10:285，[论文](https://www.nature.com/articles/s41392-025-02374-w)及[出版 PDF](https://www.nature.com/articles/s41392-025-02374-w.pdf)。期刊由[四川大学华西医院主办](https://www.nature.com/sigtrans/partner)。原刊图 1b、结果第一节、方法的 Data sources / Comparison details of the baseline methods，以及 [PMC 官方补充文件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12405520.1/41392_2025_2374_MOESM1_ESM.docx)表 1–4 是本核查的主要依据。版本、源文件 SHA-256 及原作者代码定位见 [sources.json](sources.json)。

## PLCO 对照方向

| PLCO 亚组 | 人数，补表 1 | Cox C-index | Cox 时变 AUC | Cox log-rank P | PROGPATH C-index |
|---|---:|---:|---:|---:|---:|
| BLCA 膀胱 | 276 | 0.230 | 0.194 | 2.21×10⁻¹⁰ | 0.687 |
| BRCA 乳腺 | 890 | 0.183 | 0.140 | 1.06×10⁻²⁹ | 0.756 |
| CRC 结直肠 | 656 | 0.589 | 0.629 | 0.007 | 0.794 |
| LUAD 肺腺 | 176 | 0.755 | 0.843 | 2.89×10⁻⁴⁷ | 0.672 |

普通 C-index 对风险排序取反的代数结果是 1−C：可比对保留，同分仍计半分。双侧 log-rank 只比较两组曲线，把两组名称互换对该 P 值无影响。因此，极小的 log-rank P 本身只支持分组后两曲线有差异，不能核实哪一组是高风险。这两个队列的 C 与 AUC 方向同时值得核对。若只互补这两项刊 C 值，差额 **0.00550** 大于各格三位小数可导致的最大跨模型均值舍入误差 **0.001**。这是事后方向诊断，不是把它作为新模型或在决策时为每个队列选方向。四队列用一个统一反向规则时，仍明显低于 PROGPATH；YYH-STAD 又是原 Cox C=0.687 高于 PROGPATH C=0.673 的外部反例。

原文方法指出 Cox 回归系数在 TCGA 训练组估计后直接移植。公开发布的实验例只有一份 SR-CRC CSV；公开仓库未附 PLCO Cox 逐人风险、对应事件编码、分期映射或 Cox 评分实现。区分真实的风险方向反转、比较器编码或队列转运差异，需要上述材料。

## SR-CRC：精确正对照和简单分期参照

[原作者发表前 Git 版本](https://github.com/Valeyards/ProgPath/tree/b975762e8c06dfca9f651d272fca0bc98e5d3a22)，日期 2025-08-19；原文章发表 2025-09-03。公开示例一个病例一张切片，Stage 0/1、2、3、4 各 **59、151、193、20**，与补表 1 完全对应，CSV 有 **93** 个 status=1 记录。数据加载器 [SurvivalBagDataset.py:42–56](https://github.com/Valeyards/ProgPath/blob/b975762e8c06dfca9f651d272fca0bc98e5d3a22/datasets/SurvivalBagDataset.py#L42-L56)执行第一次补码，评估 [survival_general.py:80–88](https://github.com/Valeyards/ProgPath/blob/b975762e8c06dfca9f651d272fca0bc98e5d3a22/training_methods/survival_general.py#L80-L88)在求 C-index 前执行第二次补码，故指标把原 CSV 的 status=1 视为事件；多切片病例取最高预测风险。

[同版本 README 行 129](https://github.com/Valeyards/ProgPath/blob/b975762e8c06dfca9f651d272fca0bc98e5d3a22/README.md#L129)给出 C=**0.7765380443204711**，P=**2.496161383249256×10⁻¹⁰**，在补表 3 的精度上恰对应 **0.777、2.50×10⁻¹⁰**。用公开时长及事件枚举，含同一时点的事件–删失配对时有 **32,265** 个可比对；C=**25,055/32,265** 精确落在公开小数精度。这是可比对分母的约束复核，未使用预测分数。若交换事件方向、删除零时长记录或排除同时点事件–删失对，分别得到 **22,273、31,843、32,262** 对，三种负对照都不能给出 README 的全精度 C（同分计半分）。这些是程序处理口径的对照，不据此重新定义原个体结局。

预先按分期纯排序，病期越高风险越高，相同分期给并列，未在评估组拟合参数。SR 的分期基线评分（含半分）为 **21,992.5/32,265**，即 **0.681621**。该简单参照分别与移植 Cox 和 PROGPATH 形成两个有明确数值的独立对照。SR 样本来源为原刊引文 49 [SurGen](https://doi.org/10.1093/gigascience/giaf086)，与本仓既往结肠表达、内镜和其他 CPTAC 任务属于不同的基准口径。

## 复算

安装 Python 3 和 python-docx：

    python verify.py > rerun.json
    cmp results.json rerun.json

走本地原件复算时传入 --source-dir，按 [sources.json](sources.json) 的 file 字段排列。输入依次是正式原刊 XML、官方补充 DOCX、发表前版本的示例 CSV、README 和两个评估代码文本；程序读取原件，只输出汇总。[results.json](results.json) 记录三项外验分母和 Cox 方向情景、补表同模型重复(同一结果列重复出现是阳性对照)及 SR 严格分母。[prior-checks.json](prior-checks.json) 记录去重范围。

[补核：SR-CRC 时间字段与五年风险集](surgen-addendum/surgen-addendum-zh.md)。

## 范围

方向互补是对已刊数字的灵敏度分析。缺少各 PLCO 队列 Cox 的原分数、事件分型和实际分期映射，不能断定 C-index 的方向由代码错误而非真正的域偏移造成。SR 的公开代码例不代表另 16 个外验的历史运行方法；分期单变量对照不替代独立模型复现。本文只记录出处、统计约束和对照，未访问受控队列，也不判断作者动机。
