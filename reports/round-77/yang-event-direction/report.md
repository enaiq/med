# 头颈鳞癌三外部队列：图6死亡方向和生存终点核查

## 核实的问题

1. **GSE65858 图6E：官方一年内36起死亡、0次删失，刊图两组一年生存率均画为1.00。** 同一刊图把风险集从135、135降为116、118。将官方总生存时间（OS）和死亡标志应用到该风险集，标准 Kaplan–Meier 一年值为 **85.93%、87.41%**。图6F的对应早期状态区呈蓝色，图例将蓝色标为 Alive。按 GEO 标志取补集可得到图中“1年前平线、约1.5年首次下降”的组合。见[原刊图6D–F](https://jf2.hep.com.cn/c318a7e1d5064e78946bea7fac782919.pdf?response-content-disposition=attachment#page=7)及[官方GEO原矩阵](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65858/matrix/GSE65858_series_matrix.txt.gz)。
2. **GSE27020 图6H–I：刊载风险集9/9对上源无病生存（DFS）时间，刊文讨论将其列入总生存（OS）验证。** 原档的事件是复发，109列中34个复发、75个删失；图6I状态图例使用 Dead / Alive。见[原刊第204页](https://jf2.hep.com.cn/c318a7e1d5064e78946bea7fac782919.pdf?response-content-disposition=attachment#page=7)及[GSE27020原矩阵](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE27nnn/GSE27020/matrix/GSE27020_series_matrix.txt.gz)。

## 刊载定位与源端点

杨紫煦、苏畅、王波元、刘冲、李明贺，《基于乳酸代谢相关基因的头颈部鳞状细胞癌分子亚型和临床特征的生物信息学分析》，《吉林大学学报（医学版）》2024，50(1)：198–207，[DOI 10.13481/j.1671-587X.20240124](https://doi.org/10.13481/j.1671-587X.20240124)，[期刊目录](https://cjournal.hep.com.cn/1671-587X/CN/2024/50/1)。摘要、§1.4、§2.3和讨论将三套 GEO 数据用于九基因模型外部验证；讨论第204页按总生存概括验证结果，图6的三个队列分别标为 A–C、D–F、G–I。

| 图 | 刊图各整年风险数合计 | 源条目换算风险数 | 源事件 |
|---|---|---|---|
| 6B / GSE41613 | 97/79/65/57/52/36/14/0/0 | 同左，9/9 | 生存状态51死/46存 |
| 6E / GSE65858 | 270/234/174/67/25/16/3 | OS 同左，7/7；PFS 270/206/136/51/19/12/3，2/7同值 | OS 死亡94、删失176 |
| 6H / GSE27020 | 109/93/71/52/28/16/3/2/0 | 同左，9/9 | DFS 复发34、删失75 |

上表先逐年转录刊图两行，再以原档时长达到相应门槛的列数核对；日期档使用365天/年；月档使用365.25/30月/年作为已显示刻度的重建口径。GSE65858 改用365.25天/年时两年格变为173，其他格保留；GSE41613/GSE27020 用12月/年得到备查序列，见 [聚合结果](audit-results.json)。原数据的文字定义见 [Wichmann等 / GSE65858](https://pubmed.ncbi.nlm.nih.gov/26095926/)、[Lohavanichbutr等 / GSE41613](https://pubmed.ncbi.nlm.nih.gov/23319825/)、[Fountzilas等 / GSE27020](https://pubmed.ncbi.nlm.nih.gov/23950933/) 和 [GSE27020归档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE27020)。

### 图6E：由风险集直接确定的一年生存率

[GSE65858公开矩阵](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65858/matrix/GSE65858_series_matrix.txt.gz)含同列的 os、os_event、pfs、pfs_event。第一起 OS 死亡第11天，首个删失第546天。一年前，两组退出风险集的19人和17人合计36人，正好等于源死亡数。KM乘积在此区间化简为在险数/期初人数，与九基因如何打分无关。两组一年图读数1.00分别高于对应源事件算术值 **14.07、12.59个百分点**。此处以原档零早期删失约束风险集推导。

将标志全部取补集后，一年前变为0事件/36删失，第545天前0事件/46删失，第546天才有第一次作为事件计入的观察，约合1.50年。这与显示图形的早期行为相符。固定 PDF 中的嵌入 JPEG（1890×1738）以限定色阈复查：图6E一年且纵轴1.00处的窗口有34个曲线色像素，源事件下预期一年纵坐标窗口为0；图6F近底部早期窗有592蓝/0金色像素，较晚对照窗有1085蓝/3957金色像素。图像比较单位为色像素。图6D一年 AUC 印为 NA，该项只作为同图的定性旁证。

对照：[GSE41613](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE41nnn/GSE41613/matrix/GSE41613_series_matrix.txt.gz)也有完整早期死亡；vital 标为已死亡的51人中有18人在一年门槛前，首个删失为52.6月。图6B两组的一年正确值为72.92%、89.80%，下降方向与该图一致。这个对照保留了同篇图版、KM算法及转录协议。

### 图6H–I：DFS与OS的标签对应

[GSE27020原始矩阵](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE27nnn/GSE27020/matrix/GSE27020_series_matrix.txt.gz)提供 dfs (months) 与 dfs status (1 = recurred)；Fountzilas等源研究以 DFS 为相关终点。图6H的两行风险集之和逐格对应这组时间，图6I则用生死标签。复发定义与全因死亡定义分开，因此这组风险集支持DFS口径，OS口径还需给出独立的死亡时长和状态来源。

## 复查

    python3 verify-audit.py | cmp - audit-results.json
    sha256sum -c SHA256SUMS

需 Python 3、Pillow 和 Poppler 的 pdfimages；从原版 PDF 第7物理页提取嵌入 JPEG，所用字节摘要随 [JSON](audit-results.json)。原矩阵和 PDF 也可放同一路径，通过 --source-dir 复跑。图中风险数字来自人工转录，复核时可直接与原版图6B、E、H逐格对读；像素坐标为原图、x/y起始0、右下界排除。

以论文DOI、中文题名、GSE号与“更正/撤稿 / correction / PubPeer / Blacklight”配对，核查期刊目录、公开检索、[PubPeer](https://pubpeer.com/)、[Blacklight](https://blacklight.science/)及[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)，另在仓库索引查 DOI 和数据号。2026-12-19 检索范围内未见针对该论文图6E/F、H/I这两项证据的在先记录；源论文已公开其端点定义，归属源作者。

## 适用范围

一年值以发表的135/135分组、标准未经权重调整的KM和同一组 GEO 全体观察为前提；刊图风险集对源时间和逐年PFS反证支持这一口径。PDF和开放矩阵没有给出作者最终逐组分析表、评分归一化及绘图对象，死亡标志反向属于可检验解释，非具体程序错误的断定；其他具有相同早期事件效应的重编码也待排除。图6D的后续 AUC、Cox 效应、九基因生物学和模型临床效度均不由本核查判定。GSE27020若有用于同图的额外 OS 源，需提供可审计的端点定义与对齐说明。报告仅校验公开端点、合计与图，不判断作者意图。
