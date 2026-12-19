# 补充复核｜Jiang 等乳腺癌预后模型图5D：13/104 分组与择阈敏感性

## 核实结果

1. 原刊图5D印高风险组 **13** 人、低风险组 **104** 人，log-rank **P=.00014**。按公开 **GSE88770** 的117份表达谱与总生存随访，固定原刊权重和探针映射后，分数最高13人与其余104人复得四个时点的全部八格风险人数和 **P=.0001415705**。按同一117份谱的队列中位数切分为 **58/59**，**P=.2585593**。
2. 高风险组占队列 **10%–90%** 的94个候选切点中，按最大绝对 log-rank 统计量及按最大绝对线性 log-rank 秩统计量，最优切点均唯一取 **13/104**。把“扫描全部94个阈值后取最大”纳入各自的零分布，10,000次置换的 **P=.008199** 和 **.004100**。
3. 探索范围改变对应的最佳样本数和阈值搜索调整值。限两组各占至少 **15%** 时，两个目标均取 **18/99**，调整 **P=.060794/.042596**；各占至少 **20%** 时均取 **27/90**，调整 **P=.129687/.116088**。

## 原刊及复算

- Jiang 等，*The Single-Cell Atlas of Programmed Cell Death Signature: A Machine Learning-Based Prognostic Framework in Breast Cancer*，[《Journal of Biomedical Research》原刊预览](https://www.jbr-pub.org.cn/en/article/pdf/preview/10.7555/JBR.40.20260038.pdf#page=12)，DOI [10.7555/JBR.40.20260038](https://doi.org/10.7555/JBR.40.20260038)；取图5D、正文分组叙述和26项原刊 Ridge 系数。核用版本的公开文本见[原刊PDF镜像](https://www.researchgate.net/publication/408459675_The_single-cell_atlas_of_programmed_cell_death_signature_A_machine_learning-based_prognostic_framework_in_breast_cancer/fulltext/6a5528b4c2aa16586482b4f4/The-single-cell-atlas-of-programmed-cell-death-signature-A-machine-learning-based-prognostic-framework-in-breast-cancer.pdf)，SHA-256 见主报告。
- 从 [GSE88770 官方 Series Matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE88nnn/GSE88770/matrix/GSE88770_series_matrix.txt.gz) 读取逐列已处理表达值及“os_or_last_contact_years”和“death”，换算为365.25日/年；保留总生存字段完整的117列，死亡28例。用 [GPL570 官方注释](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz) 在每基因内部均值汇总其可定位探针，再用原权重乘加；25项定位到探针，余一项 TMBIM1 记为缺项。117个计算分数各异，按由高到低排列。
- 每个候选高组人数 k 的高组均取排名最前的 k 人；日数阈值依次0、2000、4000、6000。图印人数：高组 `13,9,3,0`，低组 `104,90,31,1`。审计的中位数规则为严格高于样本分数中位数归高组；中位数病例归低组。
- 两个择优目标分别为常规双侧 log-rank 的绝对 Z（同日事件使用超几何方差）和固定生存结局的线性 log-rank 秩得分标准化后绝对值。每次完整置换分数顺位，保留随访/状态配对、阈值范围与候选数，对各目标按最大值比较，有限样本置换 P=(超越或相等次数+1)/(10,000+1)。审计置换固定种子为 1260；固定次序的常规P和扫描最大值的置换P分别列出。

| 高组候选比例 | 候选高组人数 | 常规 log-rank 最佳高组人数；调整P | 线性秩目标最佳高组人数；调整P |
| --- | --- | --- | --- |
| 5%–95% | 6–111 | 8；.001400 | 9；.000300 |
| 10%–90% | 12–105 | 13；.008199 | 13；.004100 |
| 15%–85% | 18–99 | 18；.060794 | 18；.042596 |
| 20%–80% | 24–93 | 27；.129687 | 27；.116088 |

依赖：Python 3、NumPy、curl（取件时）。仓库保存聚合结果，原矩阵和注释由官方入口取回。脚本可单独运行：

```sh
OPENBLAS_NUM_THREADS=1 python3 verify-cutpoint.py --fetch --cache /tmp/gse88770-cutpoint | cmp - cutpoint-results.json
```

检索原刊 DOI、完整题名与 `GSE88770 cutpoint correction PubPeer Blacklight Metascience Observatory`，先前病例与端点证据见[第62轮主报告](../breast-pcd-endpoint-validation/README.md)。本补件新增同一验证档和原刊固定系数下的四档择阈敏感性。

## 解释边界

图5D的高组人数与这两种10%–90%搜索相容，也可由其他阈值（例如冻结的外部阈值）得到。原作者的阈值数值、候选区间、预处理及执行程序尚未核定。置换P仅对应所列规则与风险排序和生存结局可交换的零假设，亦未计入其他数据集、模型或端点的多重选择。有限置换有抽样误差；复算展示阈值敏感性，不能识别原作者实际做法或意图。
