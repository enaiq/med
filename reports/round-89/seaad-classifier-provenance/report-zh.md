# 第89轮｜阿尔茨海默病公共脑组织谱：供者分母、筛选集再使用与验证口径

## 已核实问题

1. **《中国实验方剂学杂志》余郭芳等：把区域芯片数写作受试者人数。** p.162 §3.1 写 GSE5281 有 87 名 AD 患者和 74 名健康者。GEO 的 161 项是六个脑区的 GPL570 芯片，源数据论文的取样框为 34 名 AD、14 名对照。在该取样框内，161 张芯片比供者上限多 113 张。同文 p.163 §3.2 称 GLM 的 AUC 最小，随后列出的 GLM 0.876 高于 RF 0.843、SVM 0.832 和 XGB 0.811。表4 Hcy 的印刷均值、标准差和每组 30 人，按本文指定独立样本 t 检验得到 P≈0.039；正文和星注标示 P<0.01。[国内原刊](https://www.syfjxzz.com/cn/article/doi/10.13422/j.cnki.syfjx.20250812)、[出版 PDF](https://www.syfjxzz.com/rc-pub/front/front-article/download?attachType=lowqualitypdf&id=124973532&language=en&siteId=83&token=)、[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5281)、[梁等原数据论文](https://pubmed.ncbi.nlm.nih.gov/18270320/)。
2. **复旦王海燕等：两套列为独立的梭状回档案共享 89 位供者。** §2.1 将 14 个 GEO 人脑集合称为独立；表1 同时列 GSE125583 的 219 AD／70 对照和 GSE95587 的 84 AD／33 对照，图3E 并列绘出两者。源论文给出两套档案共有 89 位供者、对应梭状回不同组织块。按两套全档，406 份测量对应 317 位供者，AD 61 位、对照 28 位各出现于两个档案。图3C 实绘其他疾病类别，图3E 实绘严重程度；图注将 C、E 对调。[复旦论文 §2.1、表1、图3](https://pmc.ncbi.nlm.nih.gov/articles/PMC13199780/)、[源论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7422733/)。
3. **川北医学院王云台等：GSE5281 海马同时参与候选筛选和检验。** §2.3 用同档的 10 AD／13 对照做有标签差分，§3.3 将其用于机器学习候选筛选，§3.6 又将其称作 HSP90B1 的独立数据集。图8B 同档海马 CHMP2A、HSP90B1 AUC 为 1.000、0.915；图8F 另外的 GSE36980 海马两项为 0.757、0.586。[川北论文](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2025.1568337/full)、[印刷图8](https://pmc-oa-opendata.s3.amazonaws.com/PMC12116433.1/fnagi-17-1568337-g008.jpg)。
4. **南京医科大学张倩倩等：补图 S14 的图注和代码对应两种设计。** S14A/B 图注把两个外部队列共 144 格 AUC 称为折外结果；两支固定版脚本都在 195 人 GSE132903 发现集上拟合，再对各外部队列直接评分。真正的十折折外是在图9C的发现集内做。另在 S13，同一 SEA-AD 资源的四个分层按痴呆标签比较得到 3/4 个 BH q<0.05；作者公开的高 ADNC 病理对「Not AD/Reference」比较，四项 BH q 的最小值为 0.360。两项是不同端点。[张等原刊](https://doi.org/10.1371/journal.pone.0355062)、[S14 出版图](https://pmc-oa-opendata.s3.amazonaws.com/PMC13823078.1/pone.0355062.s014.tif)、[作者固定版本](https://github.com/qingfenglai3-netizen/AD-NVU-GEM-transcriptomics/tree/598e053caf8ffde030c5ec65d83370a4131b8757)。

## 一、境内原刊：分母、算式与验证层级

| 余等原件定位 | 可重算的输入与结果 |
|---|---|
| p.162 §3.1，GSE5281 | 87 AD 与 74 对照是脑区层芯片。原研究描述 34 AD 与 14 健康供者，跨六个脑区；按该上限，AD 与对照的区域芯片分别多出至少 53 与 60。见[源数据论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2826117/)及[区域汇总表](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0152342#pone.0152342.t001)。 |
| p.163 §3.2，模型比较 | 按文中 AUC 从小到大：XGB 0.811、SVM 0.832、RF 0.843、GLM 0.876。GLM 比第二高的 RF 高 0.033；结果段接着以 GLM 的五个候选推进验证。 |
| p.163 表4，Hcy | 对照 20.97±4.62，AD 23.71±5.38，每组 30；等方差双侧 t，df=58。显示精度的上下半单位代入给出约 0.038 至 0.040 的 P，整个区间高于 0.01。 |
| 同页表2、表4，排误复核 | 表2 年龄的 P 由印刷均值/SD 重得约 0.112，与原表相符；表4 MDA 约 0.006，符合 P<0.01。完整值见[结果](audit-results.json)。 |
| p.162 §2.4、p.163–164 §3.3.3／图1 | GSE33000 的图1是已选五基因的外部表达方向比较。p.163 另报告本地外周血 AD 与健康各 30 例。两层均与四模型 AUC 的比较分开。 |

同库报告对照：徐州医科大学[朱奕霖等《基因组学与应用生物学》原刊摘要](https://cjournal.hep.com.cn/1674-568X/CN/1207255259468333643)列另外三套作训练、GSE5281 作验证，分别报告**训练**联合模型 0.945 与**外层**单基因 CARTPT 0.793，两种结果各自有明确对象。

## 二、复旦论文：两套梭状回档案的观测口径

| 原出版口径 | AD | 对照 | 合计 |
|---|---:|---:|---:|
| GSE95587 旧档 | 84 | 33 | 117 |
| GSE125583 全档 | 219 | 70 | 289 |
| GSE125583 源论文主分析新增部分 | 158 | 42 | 200 |
| 两套全档测量之和 | 303 | 103 | 406 |
| 两套共享的供者 | 61 | 28 | 89 |
| 两套全档供者并集 | 242 | 75 | 317 |

89 位占 GSE95587 的约 76.1%、GSE125583 的约 30.8%。新证落在[王等图3E](https://pmc-oa-opendata.s3.amazonaws.com/PMC13199780.1/gr3.jpg)和 §2.1：左上两子图对同一区域的 CD44–Braak 关系并列印出。GSE125583 中 I–II 对 V–VI、III–IV 对 V–VI 两项 P 均印 0.0315，GSE95587 中同两项印 0.942、0.274。相同人群来源与分别得到的统计值是两件事。

排误：[图2B](https://pmc-oa-opendata.s3.amazonaws.com/PMC13199780.1/gr2.jpg)互斥交集列按矩阵黑点求和，重得表2颞皮层 82/360、额皮层 7/6、内嗅皮层 272/163、海马 32/21，均为上调／下调。表2将门槛印为“至少半数”，正文写“超过半数”，各区基数均为偶数（8、8、4、6）。图3另显示 GSE109887 与 GSE61196，它们位于表1所列 16 项的范围之外。[Srinivasan 源刊](https://doi.org/10.1016/j.celrep.2020.107843)自行移除 89 位重复者；[Shah 等](https://www.mdpi.com/2227-9059/14/9/2032)将 GSE95587 用于发现，并在 GSE125583 明列 158+42 作为外层，展示了档案名称相同但实际分析人口可不同。

## 三、川北论文：原筛选集与其他归档的 ROC

| 单基因 | GSE5281 海马，图8B | GSE48350 海马，图8C | GSE36980 海马，图8F |
|---|---:|---:|---:|
| CHMP2A | 1.000 | 0.725 | 0.757 |
| EGFR | 0.800 | 0.765 | 0.621 |
| HSP90B1 | 0.915 | 0.474 | 0.586 |
| MDH1 | 0.823 | 0.755 | 0.843 |
| PKN2 | 0.831 | 0.772 | 0.786 |

GSE5281 进入差分和模型候选筛选；GSE48350 进入合并的共表达和机器学习筛选；§2.1 将 GSE36980 作 ROC。§3.6还用 AlzData 择基因，而 [AlzData](https://doi.org/10.1016/j.jalz.2017.08.012) 的[公开组成](https://doi.org/10.1111/jcmm.18151)含 GSE36980。按 §2.3 的 10×13 个正反配对做三位显示精度检查，图8B 的 1.000 与 0.915 唯一对应有利配对量 130 与 119（平手按半）。CHMP2A 与 HSP90B1 在图8B和图8F的差分别为 0.243 与 0.329；MDH1 从 0.823 到 0.843，是不同方向的对照。

## 四、SEA-AD：跨区供者与两种结局

[Allen 发布说明](https://sea-ad-single-cell-profiling.s3.amazonaws.com/README.md)和 [Gabitto 源论文](https://doi.org/10.1038/s41593-024-01774-5)写明 MTG 与 A9/DLPFC来自同一 84 人研究框；[资源说明](https://brain-map.org/consortia/sea-ad/our-data)另列多数地区有 3–5 位参考者。作者固定提交导出的完整协变量聚合中，两个 DLPFC 分层各 80 人，交集 80；MTG-VLMC 84 人，包含这 80 位；MTG 内皮 79 人，与 DLPFC 的交集 76。分母和未调整图中的原始疾病比较分开。

| S13A 子组 | 痴呆／正常 n | 痴呆标签 BH q | 高 ADNC 对 Not AD/Reference BH q |
|---|---:|---:|---:|
| DLPFC 内皮 | 39／44 | 0.047269 | 0.932888 |
| DLPFC VLMC | 39／44 | 0.047269 | 0.574010 |
| MTG 内皮 | 40／44 | 0.097706 | 0.574010 |
| MTG VLMC | 42／45 | 0.047269 | 0.359665 |

病理列由四个公开 P 重新做 BH。原图 MTG-VLMC 的 87 比主体框 84 多 3，与资源附有参考者的说明相容。[S13 图](https://pmc-oa-opendata.s3.amazonaws.com/PMC13823078.1/pone.0355062.s013.tif)、[作者汇总](https://github.com/qingfenglai3-netizen/AD-NVU-GEM-transcriptomics/blob/598e053caf8ffde030c5ec65d83370a4131b8757/data/SEAAD_GEM_statistics.csv)、[完整例交集](https://github.com/qingfenglai3-netizen/AD-NVU-GEM-transcriptomics/blob/598e053caf8ffde030c5ec65d83370a4131b8757/data/SEAAD_APOE_donor_overlap.csv)。

S14A/B 每套 72 格是 12 模型×6 筛选组合。两支代码均在发现集拟合、对两外部队列直接评分；固定 18 基因 L2 在 GSE118553（45 AD／25 对照）和 GSE36980（10／19）AUC 分别为 0.818667 与 0.781579，吻合组图 0.819、0.782。图的色标同样标为 external AUC。[GSE118553 代码](https://github.com/qingfenglai3-netizen/AD-NVU-GEM-transcriptomics/blob/598e053caf8ffde030c5ec65d83370a4131b8757/analysis/12_external_validation/12h_GSE118553_models.py#L29-L47)、[GSE36980 代码](https://github.com/qingfenglai3-netizen/AD-NVU-GEM-transcriptomics/blob/598e053caf8ffde030c5ec65d83370a4131b8757/analysis/12_external_validation/12e_GSE36980_models.py#L13-L35)。

GSE125583 是正控：固定标准化下全档 AUC 0.798565，已发表的剔除 89 人后 AUC 0.802291；按该队列重标化的两项分别为 0.827462、0.836950。作者同时注明它与发现队列的患者层排除边界。

## 复核

[输入链接和摘要](source-links.json)固定公开原件和作者聚合输出；[图面转录](figure-transcription.json)仅含公开图的交集数、P 和 AUC。依赖 Python 3、SciPy、Pillow 和 Poppler。作者代码按文本核对。

```sh
python3 verify-audit.py --cache public-inputs > recomputed.json
cmp recomputed.json audit-results.json
sha256sum -c SHA256SUMS
```

[前史与去重](prior-checks.md)单列来源先前已公开的关系及此次核查的目标。

## 证据边界

- 113 是档案属于原取样框、每个入档供者至少贡献一项时按供者上限得到的下界。具体分折未知。余等 AUC 排位是原印数字的顺序；Hcy 的复算对应表4所载人数、均值和标准差，缺测、实际检验或调整模型需另给输入。
- 复旦图3E 的统计人口是否保留全档所有 89 位无法从主图证明；89 和 317 只用于表1所对应的全档。不同梭状回组织块不是同一测量。本轮未确定两个梭状回 GEO 在图2B颞皮层投票中的实际角色。
- 川北档案之间的 ROC 变化并非同一模型隔离供者后的效应；评价同时涉及平台、人口、区域取样差异。排序配对等价量不是每位供者的预测。GSE36980 的原始归档与 GSE5281 分开；其在择基因流程中的完整隔离状态留待证实。
- 张等 S14 差异是图注术语与实现，固定外评本身是正控。S13 的痴呆与高 ADNC 是不同标签，87 不证明三条特定参考身份，更不等于标签错误。SEA-AD跨区共人和梭状回两档的 89 人重合都是已公开来源事实；新证指下游具体分析角色、图表和计算。本文未读取受控内容或保留个人明细。
- 本报告仅核对公开证据和复算边界，不据此推断故意或造假，也不作临床诊断建议。
