# 附录：FOXC1 图 6 的历史 TCGA 分母和表达阈值

## 可复核发现

1. **发表前 cBioPortal 档案的 594 人由 439 例结肠与 155 例直肠组成。** 原刊方法第四节及结果第四节写 594 例结肠癌；同规模的 [历史 PanCancer Atlas 病例清单](https://github.com/cBioPortal/datahub/tree/db8fb3ea05ad3200e4f1adc32c95951b9a3853fb/public/coadread_tcga_pan_can_atlas_2018/case_lists) 与临床病种逐键一致。两癌种合计具备有效状态和时长者，OS **590**、PFS **590**、DFS **223**；仅结肠对应 **436、436、181**。
2. **图 6A–C 的三项 P 为 0.00007295、0.033、0.044。** 在同期可公开核对的两种 RNA 表达参照下，用组界 |z|>2、结直肠完整表达病例，普通 log-rank P 分别为 **0.100814、0.256520、0.132370**（二倍体参照）及 **0.465816、0.112863、0.651957**（全样本对数参照）。对应 DFS 总分母都是 **222**，异常表达组分母分别是 **4** 和 **5**。
3. **在两种参照、两个队列口径和两种表达缺失规则下，共同阈值命中三项刊 P 的数量均为 0。** 按观测 |z| 改变点穷举，每支 433–579 个阈值（含固定的 2）；OS 分支全局最小值 **0.000382319**，为图 6A 刊值的 **5.24 倍**。PFS 存在若干单终点匹配，DFS 单终点匹配数为 0。

## 档案和算法

- [原刊](https://zhjzcjbdzzz.cma-cmc.com.cn/article/2020/2095-3224/6567/2095-3224-09-04-007.mag.shtml)方法第四节、结果第四节，以及[图 6 原图](https://zhjzcjbdzzz.cma-cmc.com.cn/fileup/2095-3224/FIGURE/2020-09-04/Images/images/2095-3224-09-04-007-F006.png)，依次是 OS、PFS、DFS 三项生存比较。图例将分组标为 FOXC1 正常或差异表达。
- 历史 [cBioPortal DataHub](https://github.com/cBioPortal/datahub/tree/db8fb3ea05ad3200e4f1adc32c95951b9a3853fb/public/coadread_tcga_pan_can_atlas_2018) 固定在 **2020-07-31**，先于原刊 **2020-08-25**。分别用癌种清单与临床表病种键识别 COAD、READ；按公开样本–病例键连接 FOXC1（Entrez 2296）和结局，只留时长及结局标识同时存在的分析行。594 人一人一组织样本；两份表达配置各有 592 个有限值。两个 RNA z-score 参照由该提交的元数据明示，与 [cBioPortal 使用文档](https://docs.cbioportal.org/user-guide/faq/)的默认双尾阈值 |z|>2 对照。
- 按每个观察到的事件时刻，以仍在风险的人数算组别期望事件数，并使用超几何方差。检验统计量是累计观察减期望的平方除累计方差，使用 1 自由度卡方尾概率；同一时间的事件保留在一组，仍有风险包括该时刻记录的删失人。合成对照为两组各 1 人、事件先后发生，交换组名，两次双侧 P 都为 0.317310508。
- 每个分支穷举 |z|>c、c≥0 的组划分变化点并单列 c=2。八分支分别在结肠加直肠与仅结肠中，按两个表达参照和“排除表达缺失／将表达缺失归未见异常”交叉复算；三个终点用同一个阈值，但各自有各自的可分析病例集合。以图面显示的最后一位数字取半单位区间验匹配。

## 复算

需 Python ≥3.11、NumPy、SciPy，公开网络版下载约 170 MiB；输入 SHA-256 和 URL 在 [survival-sources.json](survival-sources.json)。仅输出汇总。

    python verify_survival.py > rerun.json
    cmp survival-results.json rerun.json

已下载六份冻结原件时，可传 --source-dir 原件目录；以 sources 文件的 local_name 命名。上面的八分支、分母、事件数、阈值区间内命中数和默认 P 在 [survival-results.json](survival-results.json)。

## 范围

594 是此公开档案的入组指纹，不是论文三项终点实际运行人数的直接证据。原刊未提供可定位的下载版本、样本筛选、分组查询语句或阈值。历史运行可能用其他档案、单方向表达、拷贝数、突变、其他样本筛选或不同统计流程；两份历史 RNA-only 配置的复算不覆盖这些情形。默认及阈值扫描是历史档案上的复核，不证明预后信号不存在，不推定作者意图。小表达异常组的样本量应伴随原曲线报告。
