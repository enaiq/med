# MDSpacer 三维空间统计：已刊尾带、标准化和代码路径

## 已核实事实

1. **补图 S9、S10 都标出 `99.99% Interval` 与 `>99.99% Interval`，正文写明 S10 每幅样本图重排标签 100 次。** 两版公开函数把 99.99% 两端放在最小两个与最大两个模拟 K 值之间。给定一个半径、观测与 100 次模拟可交换且取值无并列，观测越过这条带的概率至少是 **2/101 = 1.9802%**；同一假设下，95% 线性百分位带的带外概率介于 **6/101 与 8/101（5.94%–7.92%）**。[期刊图 1C–F、正文双变量段与补件入口](https://pmc.ncbi.nlm.nih.gov/articles/PMC11947609/) · [刊前分位和着色](https://github.com/Translational-Biophotonics-Laboratory/mdspacer/blob/5763d35de71119f06f8bf723c49fc4558de8997a/spacer3d/utils.py#L41-L75) · [绘图图例](https://github.com/Translational-Biophotonics-Laboratory/mdspacer/blob/5763d35de71119f06f8bf723c49fc4558de8997a/spacer3d/utils.py#L137-L207)
2. **公开程序有两种 95% 标准化，同一输入可给出相反的带内／带外结果。** 补充方法写逐半径经验百分位。公开汇总绘图的单变量、双变量和血小板函数调用 Student t 预测区间。合成例为 96 个 0、4 个 10，观测为 6：经验标准化为 **0.200**，t 预测标准化为 **1.426**。t 路径还把宽度小于 1 的半径直接写为 0；把同组 K 输入乘 10，经验结果保持 **4.264**，t 路径由 **0** 变为 **3.466**。[刊前 t 区间](https://github.com/Translational-Biophotonics-Laboratory/mdspacer/blob/5763d35de71119f06f8bf723c49fc4558de8997a/spacer3d/utils.py#L13-L39) · [两套归一化](https://github.com/Translational-Biophotonics-Laboratory/mdspacer/blob/5763d35de71119f06f8bf723c49fc4558de8997a/spacer3d/utils.py#L209-L296) · [汇总绘图调用](https://github.com/Translational-Biophotonics-Laboratory/mdspacer/blob/5763d35de71119f06f8bf723c49fc4558de8997a/spacer3d/utils.py#L631-L788)
3. **正文图 1E 的三维理论 K 值是 `(4/3)πr³`；公开画图函数给这条理论线增加实测 `min(K)`。** 固定三个半径 1、2、3，保持同一理论公式，观测最小值从 0 改为 7 时，程序的理论线相应整体加 7。经验路径遇到模拟带上下限相同则把观测、理论线和带边界都写为 0；100 个模拟 K=4、观测 K=12 的反例读回同一个 0。[图 1E](https://pmc.ncbi.nlm.nih.gov/articles/PMC11947609/) · [刊前绘图程序](https://github.com/Translational-Biophotonics-Laboratory/mdspacer/blob/5763d35de71119f06f8bf723c49fc4558de8997a/spacer3d/utils.py#L321-L368)
4. **两个公开版本的三维数值入口产生三类可直接复得的结果。** 三维 K=576 时代码返回 L=13.54055、H=12.54055；按与正文三维理论 K 相应的线性化，L=5.16152、H=4.16152。启用三维边界修正后内核在 `list + tuple` 处抛 `TypeError`。同一组点作为双输入、且所有异点间距大于所测半径时，代码计入 3 个自配对并返回 K=576；对应异点对计数为 0。另一个稀疏掩膜的原始尺度由外接盒 1728 决定，掩膜前景体素为 6。[维度与体积入口](https://github.com/Translational-Biophotonics-Laboratory/mdspacer/blob/5763d35de71119f06f8bf723c49fc4558de8997a/spacer3d/Ripley.py#L118-L127) · [三维计算](https://github.com/Translational-Biophotonics-Laboratory/mdspacer/blob/5763d35de71119f06f8bf723c49fc4558de8997a/spacer3d/Ripley.py#L344-L398) · [单变量模拟入口](https://github.com/Translational-Biophotonics-Laboratory/mdspacer/blob/5763d35de71119f06f8bf723c49fc4558de8997a/spacer3d/Ripley.py#L575-L614)

## 原件与统计复算

Daniel Shafiee Kermany 等，《Cancer Communications》，[DOI 10.1002/cac2.12655](https://onlinelibrary.wiley.com/doi/full/10.1002/cac2.12655)，2025-01-03 上线。原图、图注及支持文件归档于 [PMC11947609](https://pmc.ncbi.nlm.nih.gov/articles/PMC11947609/)。补图 S9（8×4）和 S10（8×5）以 Word 原件内 `word/media/image9.png` 和 `word/media/image10.png` 的顶部共用图例定位。源文件及成员哈希见 [sources.json](sources.json)。参照 [Handmer 的原件定位、人工复看与独立定量流程](https://science.caseyhandmer.com/alzheimers/)，此次分别核正文、图例、刊前及维护代码，并用合成反例复跑。

- **尾带位次。** 将 100 个参考值从小到大记为 X₁…X₁₀₀。NumPy 默认线性分位的 95% 下端处于 X₃、X₄ 之间，上端处于 X₉₇、X₉₈ 之间。观测在 101 项中排名 1–3 或 99–101 时必出带，排名 4 或 98 时也可能出带；可交换且取值无并列时每一名次概率相同。若参考值与观测独立同分布于均匀分布，可直接由两端期望值算出 6.95/101（6.8812%）。99%、99.9%、99.99% 的下端都在 X₁、X₂ 之间，上端都在 X₉₉、X₁₀₀ 之间，固定半径位次界同为 2/101–4/101。以 0…99 作确定性参照，99%、99.9%、99.99% 的带分别为 [0.495, 98.505]、[0.0495, 98.9505]、[0.00495, 98.99505]。这些颜色分开了插值位置，位次分辨率仍由参考次数决定。
- **两套区间。** `normalize_w_intervals` 用经验分位 `q2.5`、`q97.5`；`normalize` 走 `calculate_pi`，区间为 `mean ± t(0.975, N−1) × s × √(1+1/N)`。把模拟 `0, 0.002, …, 0.198`、实测 `0.5` 同时乘 10，t 区间宽度由 0.23141 变成 2.31409，跨过写零门槛；经验区间和实测一起改变量纲时，归一化比值保持不变。公开 `plot_ripley` 的显式 `norm=True` 走经验路径；公开 `plot_combined_*` 的相应路径仍走 t 预测区间。出版补图 S8、S11、S12 的标题分别描述汇总单变量和双变量；S16A 是另一个汇总对照。实际出图入口的复核边界见文末。
- **原始 K 与辅助变换。** 若使用同一三维空间单位、以 `(4/3)πr³` 为零参照，解 `K = (4/3)πL³` 得 `L = (3K/4π)^(1/3)`。[三维 K 的标准参照](https://search.r-project.org/CRAN/refmans/spatstat.explore/help/K3est.html)同样使用球体积。代码先要求坐标的数组阶数是 2，其三维 L 分支却问数组阶数是否为 3，故三维输入走二维公式。二维 `K=48` 的对照由平方根正确返回 L=3.90882。三维修正的调用传入列表而缓存键将其与元组拼接；公开 `run_ripley` 默认关闭修正，仓库中对应的公开示例也显式关闭，作为分支区分。自配对在无修正的同一批 N 点上贡献 `V/N`；体积以掩膜尺寸乘积计算。
- **置换行号与版本正对照。** 固定合成种子 104，在 50 个不同位置上按 25∶25 划分，原函数生成 100 种不同标签分配、两处半径各 100 条数值、99 个非空 `Line`。`if n_line` 省去第 0 次的编号；分位计算按半径取全部数值行。0…99 的 95% 带保留第 0 行时是 [2.475, 96.525]；先按 `Line` 丢弃该行才变为 [3.45, 96.55]。作者在 [2026-05-18 提交](https://github.com/Translational-Biophotonics-Laboratory/mdspacer/commit/394b70b35be3be090d88dee493e93659f236dc96)已注明修正双组维度断言。3 对 4 的对照在刊前版本触发 `ValueError`，维护版进入计算；主表其余复算结果在刊前、维护版逐项一致。

## 最小复验

在本目录使用 Python 3、NumPy、Pandas 和 SciPy：

```sh
python3 verify.py > replay-offline.json
python3 verify.py --online > replay-source.json
cmp results.json replay-offline.json
cmp results.json replay-source.json
```

在线模式核对正式 XML、Word 和两个版本的 Python 文件与补图成员哈希，随后只加载统计函数，以合成坐标和序列执行。工作进程调度替换为顺序调用，绘图替换为数据捕获，统计核心保持原版。`--source-dir` 可从事先保存的同名快照复跑原函数，默认模式只运行独立数值参照。复算输出为合成汇总；来源排重见 [prior-checks.json](prior-checks.json)。

## 证据边界

图例、100 次模拟以及两个公开版本的函数行为均有原件定位。位次概率是**取值无并列、可交换、固定半径**情形的精确界；实际点对计数可离散并带并列，本报告未估算原数据的拒绝率。单点百分位带亦不同于整段连续半径的全局检验，参见 [Myllymäki 等的空间全局包络原论文](https://academic.oup.com/jrsssb/article/79/2/381/7041937)。正文另有按小鼠比较的 t 检验，本报告没有把该比较等同于图例尾带。

无边界权重且观测和模拟点数匹配时，共同自配对常数、共同正倍数可以在观测 K 的经验仿射标准化中抵消；这与原始 K 数值、理论参照以及带宽钳制是不同问题。主图使用 K；L/H 的问题属附加程序输出。原文将底层数据列为依申请取得，本案只用公共发布和合成输入。已发表各面板实际执行的入口、输入点位、并列处理和完整半径校准仍需生成记录确认。没有复原研究者的随机种子、没有估计生物结论的变化，也未从代码或图例差异推断研究者动机。
