# 肾透明细胞癌七蛋白诊断：图 1b 同批拟合与评估，候选预处理使用已知组别

1. **七蛋白 AUC 1.000 所对应的公开图 1b 绘图分支，用同一全量表拟合普通二项 GLM、产生预测并评 ROC。** 右图七条模型依次加蛋白，左图七条逐项拟合，这两段各有七次同数据拟合、七次同数据预测、七次同数据 ROC。独立图像对照：右图 ANXA1 的两个红色水平阶相距至多 5 像素，而完整纵轴至少 292 像素；普通未加权阶梯因而至少需要 59 个阳性观测，超过这批 245 份样本的 20% 留出集全部约 49 份。
2. **病例或对照真值决定年龄调整分支，整张调整表随后进入留出划分。** 期刊链接的 R 源码第 53–118 行按已知的癌组与对照组分别拟合斜率；对两组均通过年龄检验的标志物，用各自斜率乘实际年龄并从测量值中扣除。调整矩阵先写出，随机森林和惩罚回归后读同一矩阵，进行 80%／20% 划分。随机森林的前 50 项还来自划分前比较两组的整体筛选。源码年龄图段注释所列 12 个名称与最终七项相交数为零。
3. **火山图的横轴来自对已在 log₂ 尺度上的均值比再取 log₂；正文及补件又给出不同的 Wilcoxon 检验名称。** 源码的横轴写法让共同的 NPX 基准平移改变蛋白能否越过图示 ±.15 阈值。源码调用是未配对秩和检验，与主图 1a 图注相合；补方法的两处文字指向配对符号秩。按图中 ESM1 红点的保守像素位置，`−log₁₀(q)≥34.6296`；普通精确双侧符号翻转检验按两组至多 111 个完整配对、及其后 BH 校正，最大值为 `33.1133`。

## 来源、两条模型路径与对照

Pramod Mallikarjuna 等，[Signal Transduction and Targeted Therapy 10:309（2025）](https://www.nature.com/articles/s41392-025-02404-7)，DOI `10.1038/s41392-025-02404-7`。[期刊主办方](https://www.nature.com/sigtrans/partner)为四川大学华西医院。来源为 [正刊图 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12464240.1/PMC12464240.1.pdf#page=2)、[补方法](https://pmc-oa-opendata.s3.amazonaws.com/PMC12464240.1/41392_2025_2404_MOESM1_ESM.docx)、[期刊链接的作者源码冻结版](https://github.com/malandstromlab/Biomarkers/blob/cd373cf648678b55c96f820baf2d81d0da730fc9/biomarkerAnalysis.R) 和 [数据存档 v1](https://api.figshare.com/v2/articles/28711088/versions/1)。

**预处理与留出是两个不同步骤。** [第 53–118 行](https://github.com/malandstromlab/Biomarkers/blob/cd373cf648678b55c96f820baf2d81d0da730fc9/biomarkerAnalysis.R#L53-L118) 给出 `x′=x−β_group·年龄`；以合成的同一测量 `x=4`、年龄 65 岁，若两斜率取 .030 与 .005，两个分支给 2.050 与 3.675。它演示同一原观测可因分支标签而变成不同输入，数值与作者实际斜率分开。另见随机森林的 [整体筛选和划分](https://github.com/malandstromlab/Biomarkers/blob/cd373cf648678b55c96f820baf2d81d0da730fc9/biomarkerAnalysis.R#L378-L439) 和 [惩罚回归验证](https://github.com/malandstromlab/Biomarkers/blob/cd373cf648678b55c96f820baf2d81d0da730fc9/biomarkerAnalysis.R#L607-L656)。后者确实把分组列从验证预测矩阵剔除，也确实产生留出预测；以上问题发生在更早的特征生成，和是否直接把分组列送进这次拟合是两回事。

**图 1b 与留出模型分开。** [第 666–694 行](https://github.com/malandstromlab/Biomarkers/blob/cd373cf648678b55c96f820baf2d81d0da730fc9/biomarkerAnalysis.R#L666-L694) 对应组合曲线，[第 754–779 行](https://github.com/malandstromlab/Biomarkers/blob/cd373cf648678b55c96f820baf2d81d0da730fc9/biomarkerAnalysis.R#L754-L779) 对应逐项曲线；两段均使用 `glm`，不同于留出分支的 `cv.glmnet`。图像检验读取原 PDF 第 2 页嵌图对象 17：纵轴刻度的实色行范围 370–371 和 78；两红色水平段范围 84–86 与 81–83。在 [普通经验 ROC](https://search.r-project.org/CRAN/refmans/pROC/html/roc.html) 中，不同水平段的敏感度至少差 `1/N₊`，给出该下界。划分代码还分别设置了 48 个随机森林验证记录槽和 49 个回归验证记录槽。

**差异分析口径。** [第 182–211 行](https://github.com/malandstromlab/Biomarkers/blob/cd373cf648678b55c96f820baf2d81d0da730fc9/biomarkerAnalysis.R#L182-L211) 先对两组作未配对秩和、再 BH 校正；火山横轴取 `log₂(病例组已取对数NPX均值／对照组已取对数NPX均值)`。合成均值由 4、3.5 同时平移至 9、8.5 时，代码口径从 .1926 变为 .0825，跨过 .15；若目标为几何均值比的对数，则两组 log₂ NPX 的均值差始终 .5。若目标为线性域算术均值比，须先反转换每个观测再取均值。纵轴的对照采用符号翻转的两端极端构型，因此在常规双侧精确口径下最小原始 P 为 `2^(1−n)`，BH 校正保留或增大 P。

**复算。** 安装 `numpy Pillow PyMuPDF` 后运行 `python verify.py > replay.json`；`--cache PATH --offline` 接受冻结原件。见 [汇总结果](results.json)、[哈希和公开资料](sources.json)、[查重记录](prior-checks.md)。复算锁定源码、文章、方法补件和图像；只发布聚合证据。

## 界限

年龄分支只应用于代码判作两组年龄关联均显著的候选。[第 139 行注释](https://github.com/malandstromlab/Biomarkers/blob/cd373cf648678b55c96f820baf2d81d0da730fc9/biomarkerAnalysis.R#L138-L140) 所列 12 项如对应实际运行，则七蛋白输入未直接受这一分支重新赋值，我们没有从公开数据字节确认实际名单。首次全量候选排序、全量 GLM 绘图与此问题分别成立。公开数据 v1 元数据列 21 件且标为 public，通常下载和整包请求本次返回 403。没有以此推断七蛋白组合在真实新病例中的性能，也没有否定代码另有训练内十折及留出预测分支。曲线人数约束限定普通等权单次经验 ROC，汇总折、加权、平滑等是不同情景。本核查只区分可定位的数据依赖与统计口径，不判断制作意图。
