# SHARP 与 Asia‑Pacific：首代肝癌随机试验的基线、结局与安全分母

## 已复核的问题

1. **SHARP 的 602 人：国内综述全列 Child‑Pugh A，FDA 标签列 A、B、C 三层。** 《海军军医大学学报》2025 年 46(2) 印页 177 §1.1 以参考文献 [17] 描述 602 人均为 A 级。英国评估材料把 A 列作计划入组条件；FDA 实组汇总的两臂为 **299／303** 人，A 级 **95%／98%**，B 级 **5%／2%**，另记 **1 名 C 级**。[国内刊印 p.177](https://xuebao.smmu.edu.cn/ajsmmu/article/pdf/20250203#page=2)；[FDA 标签 §14](https://www.accessdata.fda.gov/drugsatfda_docs/label/2013/021923s015lbl.pdf#page=13)；[英国评估材料 §6.3.2](https://www.nice.org.uk/guidance/ta474/documents/committee-papers-5)。
2. **Asia‑Pacific 的原报结局与国内“转为可切除”引语属于不同指标。** 同一国内段落明引 [16]，将试验写作证实转为可切除。Cheng 等 [16] 正式作者摘要列 **OS、TTP、TTSP、疾病控制率及安全性**，以 **226 人随机（150／76）**报告统计；总生存为 **6.5／4.2** 个月，疾病进展时间 **2.8／1.4** 个月。[国内期刊及书目 [16]–[17]](https://xuebao.smmu.edu.cn/ajsmmu/article/html/20250203)；[Asia‑Pacific 正式摘要](https://pubmed.ncbi.nlm.nih.gov/19095497/)。
3. **同段 10.7%／6.0%／3.4% 三项安全率与 Asia‑Pacific 的 149 人组逐格相合。** 国内段落在 SHARP 数字之后列这三个 3–4 级相关不良事件，印 [17–18]。这些数字对应 [16] 亚太试验正式摘要中实验臂的 **16／149、9／149、5／149**，顺序均为手足皮肤反应、腹泻、疲劳。FDA 列 SHARP 安全人群两臂为 **297／302**；按 297 的公开分母，一位小数的三个率中只有 3.4% 有整数解（10／297）。[国内刊印 p.177](https://xuebao.smmu.edu.cn/ajsmmu/article/pdf/20250203#page=2)；[Asia‑Pacific 正式摘要](https://pubmed.ncbi.nlm.nih.gov/19095497/)；[FDA 标签 §6.1 表 2](https://www.accessdata.fda.gov/drugsatfda_docs/label/2013/021923s015lbl.pdf)。

## 逐项校验

| 项目 | SHARP（NCT00105443） | Asia‑Pacific／ORIENTAL（NCT00492752） |
|---|---|---|
| 成人入组界线 | 澳新正式登记中同协议 100554：≥18 岁 | 期刊公开作者预览：≥18 岁 |
| 随机人数 | 299＋303＝602 | 初始进入 271；150＋76＝226 随机 |
| 安全分母 | FDA 297／302 | 原作者正式摘要：实验臂 149 可评 |
| 两个原报时间结局 | OS 10.7／7.9 月；影像学 TTP 5.5／2.8 月 | OS 6.5／4.2 月；TTP 2.8／1.4 月 |
| 摘要中的主结局角色 | OS 与症状进展时间 TTSP 为共同主要结局；影像学 TTP 另列 | 作者摘要列五类评估结局 |

资料：[澳新正式登记](https://www.anzctr.org.au/Trial/Registration/TrialReview.aspx?id=835)；[SHARP 作者摘要](https://pubmed.ncbi.nlm.nih.gov/18650514/)；[FDA 标签](https://www.accessdata.fda.gov/drugsatfda_docs/label/2013/021923s015lbl.pdf)；[亚太作者摘要及公开预览](https://www.sciencedirect.com/science/article/abs/pii/S1470204508702857)。

- **安全率独立复算。** 149 人的 16、9、5 对应 10.738255%、6.040268%、3.355705%。按一位小数舍入枚举，150 人随机组的第三格为空；SHARP 299 人随机臂的第三格也为空；298 人数学示例的整数向量为 32、18、10，为分母条件对照。[录入值](source-values.json)；[脚本](verify.mjs)；[输出](results.json)。
- **国内正控。** 《中华消化外科杂志》2023 年 22(7):824–842 共识表 3 的 SHARP 与 ORIENTAL 两行，虽共用 mPFS 列头，两个单元各明确标 **mTTP**，人数及时间均逐格与原报相合。[原刊表 3](https://boyuancaibian.oss-cn-beijing.aliyuncs.com/Issue/202012140001/2023/8/2023082110195795075960.pdf#page=6)。
- **查重。** 固定审阅树 9679 路径，逐篇实读 21 份近邻，包含 R26 的索拉非尼相关队列、R15 肝癌仑伐替尼、R169 HIMALAYA、R174 CheckMate 9DW、R210 RATIONALE‑301；正式原报、监管披露和原刊既有通信各列为在先材料。[查重记录](prior.json)。

## 证据边界

“转为可切除”的对照只限 [16] 正式摘要所列结局；三率对应是刊值与分母的精确对照，不能反推编写过程、作者意图或全部既有讨论。SHARP 全文、部分再分析和原登记等后遇访问限制，原路径与等价途径停止；只保留此前已取得的正式公开摘要、预览字段及独立机构的刊载统计。完整证源与各自角色见[来源](sources.md)。
