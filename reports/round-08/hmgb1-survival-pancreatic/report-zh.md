# HMGB1 胰腺癌模型：生存终点、检验标记和组别样本量

## 查证结果

1. **图 3A 两个抗体组在末次绘出的第 12 周附近，存活率约为 100% 和 80%；图注将其中位生存均列为 12 周。** 同一图的 IgG 曲线约第 10 周从 60% 跌至 40%；图注将其组中位数列为 9 周。[原刊图 3](https://www.nature.com/articles/cr201751/figures/3)；[原刊 PDF，第 7 页](https://www.nature.com/articles/cr201751.pdf#page=7)。
2. **图 3A 的 IgG 对 H3 抗体比较标成三个星号（双侧 log-rank P < 0.001）。** 按图面每组 10 只及显示到第 12 周的阶梯，枚举所有与该图相容的整数风险数和删失配置，Mantel–Cox 双侧 P 最小为 **0.004165**。
3. **图 4A 图内三组各标 10 只，图注给出每组 5 只。** KCHT9 首个绿色下降约 10 个百分点；每组以 5 只起始的普通未加权 Kaplan–Meier，首次事件下降至少 20 个百分点。[原刊图 4](https://www.nature.com/articles/cr201751/figures/4)；[原刊 PDF，第 9 页](https://www.nature.com/articles/cr201751.pdf#page=9)。

## 正式原件与复算

论文为 Kang 等 2017 年 [Intracellular HMGB1 as a novel tumor suppressor of pancreatic cancer](https://doi.org/10.1038/cr.2017.51)，发表在[中国科学院相关机构与 Springer Nature 合作出版的《Cell Research》](https://www.nature.com/cr/aims)。图 3A 位于印刷第 922 页，图 4A 位于第 924 页。正式出版版与 [PMC 存档版 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC5518983.1/PMC5518983.1.pdf) 保留同样的图、图注与印刷页码；两版本及各自独立全幅 JPG 的哈希写入[结果](results.json)。

- **图 3A 几何复核。** [PMC 全幅图](https://pmc-oa-opendata.s3.amazonaws.com/PMC5518983.1/cr201751f3.jpg) 的三个末段颜色中心按轴换算约为 100.6%、80.2%、40.7%（H3 抗体、IL-6 抗体、IgG）；[出版商全幅](https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fcr.2017.51/MediaObjects/41422_2017_Article_BFcr201751_Fig3_HTML.jpg) 给出 99.4%、79.5%、40.4%。同一红线 50% 的交点分别落在 9.949 周和 9.943 周；100% 附近的小偏差来自整图抗锯齿像素和人工坐标轴中心取值。
- **图 3A 统计复核。** 把图上可见的 IgG 台阶读作 100→80→60→40%，H3 抗体为 100%，以每组 10 只为起点，每个可见事件时点枚举整数组内风险数、事件数与此前删失，过滤与台阶比例冲突的路径。1,140 条具有非零方差的路径中，最小双侧 P=0.00416532。使其达到最小的风险/事件序列是 IgG 组事件前风险数 10/8/6、每次 2 个事件，H3 抗体组风险数 10/10/10、零事件。附带复算列出 IL-6 抗体同周事件精确同时或先后的两种情形，主结论仅用 H3 抗体比较。
- **图 4A 几何复核。** [PMC 全幅图](https://pmc-oa-opendata.s3.amazonaws.com/PMC5518983.1/cr201751f4.jpg) 中绿色首个平台像素中心从纵坐标 99 移至 107，图轴跨度约 83 像素，换算下降 9.64 个百分点。[出版商全幅](https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fcr.2017.51/MediaObjects/41422_2017_Article_BFcr201751_Fig4_HTML.jpg) 独立换算为 10.59 个百分点。两来源均支持图值约 10 个百分点。
- **图像筛查校准。** 固定胰腺癌主图语料 11 篇、67 张、跨论文全图 2,038 对。目标论文另含 7 张主图和 13 张补充图页，做 210 次同图/跨图模板检测。图 4E–G 明示的同一材料彩色与灰度通道作为阳性，其固定纹理块高通 Pearson r=0.770–0.822；同图中异组五个阴性对照在容许 ±3 像素漂移时最高 r=0.076。[图版来源及筛查分母](screening-selection.json)与代码记录各坐标和校准结果；正式发现采用已验证的图中生存标注和曲线几何。
- 运行 `python verify.py`（NumPy、Pillow）下载并校验原件，可生成 [results.json](results.json)。[既有记录排重](prior-checks.json)。

## 解释与证据边界

原图中的绿色和黄色治疗曲线在显示期内始终高于 50%，因此图示窗口本身不支持把末次记录当作中位生存。P 值枚举以所画阶梯、每组 10 只和常规未加权双侧 Mantel–Cox 为条件；采用未展示的后续随访或另一对照构成会改变判断。图 4 图注可能沿用了其他组织学面板的 5 只用语，需风险表和动物级事件表澄清。图版证据支持核对报告口径，作者意图与未公开原始分析仍属待查范围。
