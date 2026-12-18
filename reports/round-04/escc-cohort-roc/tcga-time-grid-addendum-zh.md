# 食管鳞癌预测图 7I：用风险集检查五年时间标签

**图 7I 的七基因 ROC 在假阳性率 0.50 两侧呈两个水平平台；同一 TCGA-ESCC 队列在补图 S3B 记载 5 年风险集 1 人、4 年风险集 2 人。** [主报告](report-zh.md)另已核查：图 7I 标作 5 年的 AUC 0.656 与补图 S3A 标作 4 年的 AUC 逐位相同。

## 原件与判据

| 补图 S3B 时点（年） | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 高风险组人数 | 44 | 31 | 6 | 0 | 0 | 0 | 0 |
| 低风险组人数 | 46 | 35 | 9 | 5 | 2 | 1 | 0 |
| 两组合计 | 90 | 66 | 15 | 5 | 2 | 1 | 0 |

- **风险集：** [期刊补充 PDF](https://cdn.amegroups.cn/static/public/JTD-2026-0900-Supplementary.pdf)第 2 页图 S3B 下方，SHA-256 `a04dfbbe8145495b7af3eb6409a4850fb4fbe2bb69138431fef0793d2c796888`。同页图 S3A 给出以 2、3、4 年标注的 TCGA ROC。
- **双平台：** [期刊图 7 原图](https://cdn.amegroups.cn/journals/pbpc/files/journals/2/articles/121070/public/121070-PB12-5169-R1.jpg)图 7I，SHA-256 `a438f92468adfb2b5cb3d939e70c0ddd6813f12a071d42f6387c633b9223377f`。原图尺寸 1864×2144。图 7I 的横轴 0 和 1 刻度中心像素约为 x=1391.5 和 1838.5。蓝线低平台 y≈1725 向右至 x=1612 附近，高平台 y≈1658 从 x=1617 附近向右，两段由橙线遮挡处相隔约 5 像素。中点 x≈1614.5，换算假阳性率 0.499。两个水平平台的高度各异。
- **统计定义：** 原文 [Methods: Construction and evaluation of prognostic models](https://jtd.amegroups.org/article/view/121070/html)说明用 `timeROC` 计算随时间的 AUC。[CRAN 官方参考手册](https://cran.r-project.org/web/packages/timeROC/refman/timeROC.html)及[发布版源码](https://github.com/cran/timeROC/blob/master/R/timeROC_3.R#L168-L193)表明，单一总生存终点在时刻 t 的动态对照是观察仍超过 t 的人；假阳性率由对照权重的累积和除以总权重。只有一个对照时，随风险阈值扫描，假阳性率从 0 跳到 1；零对照时该 ROC 是缺失值。两个等权对照可产生 0、0.5、1 的三级横坐标。
- **结论：** 若图 7I 使用补图记录的同一 TCGA 病例及论文所述经验 `timeROC` 方法，两个水平平台的中点切换与 5 年风险集冲突，并与 4 年的两个风险集成员相容。这一检验与手工比对 AUC 图例相互独立。

复核可用 `pdftoppm -f 2 -l 2 -r 140 -singlefile -png supplement.pdf s3` 获取风险集图。发布版 `timeROC_0.4.1.tar.gz` 的 [CRAN 下载原件](https://cran.r-project.org/src/contrib/timeROC_0.4.1.tar.gz) SHA-256 `f9ef854edad92993274730198a4cade7d0cabd0e3d2294264bbbabe5f1c9ff3a`，其中 `timeROC/R/timeROC_3.R` 的第 169、191、193、271–275 行分别可复核动态对照、FPR、缺失及单终点输出定义。

## 证据边界

风险集总人数是动态对照人数的上界；恰在时点发生结局或删失可使实际对照更少。无需把 4 年人数当成对照人数的直接测试输出：4 年相容并不确定真实计算时点。若图 7 另用了病例、模型估计方法或平滑，作者可提供图 7I 的病例清单、时点定义、对照人数和作图代码，解释两个出版结果的差异。上述检验不判断动机。
