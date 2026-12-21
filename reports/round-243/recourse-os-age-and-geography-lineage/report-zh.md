# RECOURSE：总生存风险比、年龄统计量和入组地区

## 核实的问题

1. **医保局网站公示的一份企业申报把 RECOURSE 的总生存 HR 写成 0.76。** [2023 年企业《申报材料（公示版）》](https://www.nhsa.gov.cn/attach/Ypsn2023/YPSW202300310/YPSW202300310-W1.pdf#page=4)“有效性信息”中的两个表格呈现均将 **0.76** 与中位总生存 **7.1 对 5.3 个月**、95% CI **0.58–0.81** 和 **P<0.001** 并列。[Mayer 等正式原刊摘要](https://pubmed.ncbi.nlm.nih.gov/25970050/)和 [FDA 正式审查 Table 4](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2015/207981Orig1s000ClinPharmR.pdf#page=15)均给出同一全随机比较的 **HR 0.68**，中位数及区间一致。公示文件的陈述来自申报方。
2. **两份传播载体将年龄中位数写成均值。** [数字病理远程诊断与质控平台](https://qhs.chinapathology.cn/Item/5096.aspx)的“结果”段以 **534／266** 两组写“平均年龄63.0周岁”；[Gao 等论文 Table 2](https://journals.sagepub.com/doi/10.1177/1533033820943241)以同一组别和人数在 `Age (mean)` 下分别列 **63／63**。[FDA Clinical Review Table 12](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2015/207981Orig1s000MedR.pdf#page=47)的同一随机全体给出两臂年龄**中位数均为 63 岁，均值均为 62 岁**（SD 分别为 10、11 岁）。
3. **Gao 等把 RECOURSE 的 800 人所在试验标为日本。** [该论文 Table 1](https://journals.sagepub.com/doi/10.1177/1533033820943241)在 Mayer 等 [18] 的 RECOURSE 行，把 `Country` 填为 `Japan`、人数填为 **800**。[FDA 同一全随机基线表](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2015/207981Orig1s000MedR.pdf#page=47)将两臂人数分别分为日本 **178／88** 与另一地理分层 **356／178**；日本部分合计 **266／800（33.25%）**。作者原刊摘要也称为全球研究。

## 来源与同一性

- **母试验。** NCT01607957（RECOURSE，TPU-TAS-102-301）。[Mayer 等](https://pubmed.ncbi.nlm.nih.gov/25970050/)，`New England Journal of Medicine` 2015;372:1909–1919，DOI 10.1056/NEJMoa1414325，Methods 和 Results；随机 TAS-102 为 534、安慰剂为 266。FDA 表 12 两臂最低年龄均为 27 岁。所比较的结局为总生存（OS）。
- **申报定位。** 2023-07-14 国家医保局站点上的曲氟尿苷替匹嘧啶片公示申报，第 4 PDF 页附近，“二、有效性信息 → 试验类型1 → 对主要临床结局指标改善情况”一处，以及其后重复排版的同名结果格一处（公开文本 L107、L146）。这两个位置按同一项申报来源计。
- **监管审查定位。** FDA NDA 207981，Clinical Pharmacology and Biopharmaceutics Review Table 4 的 ITT OS 行（FDA 格式为分层 log-rank，双侧 P<0.0001 的阈值与原刊 P<0.001 相容）；Clinical Review 的 Table 12 和其前正文（L1291、L1295–1315）对读均值、中位数、人数和地理分层。该表将第二分层简写为 `U.S./Europe`，Clinical Review 另在 L646 的参与地区描述中列有澳大利亚。
- **国内外传播层。** 数字病理平台是学术资讯页面，定位到题为《RECOURSE试验III期：TAS-102对比安慰剂治疗已给予最佳支持治疗且能耐受标准化疗的mCRC患者》的“结果”段（L105–108）。Gao 等为中国作者在 `Technology in Cancer Research & Treatment` 发表的 2020 年综述，DOI 10.1177/1533033820943241；Table 1 的 Mayer 等 [18] 行和 Table 2 的两臂年龄格为两项具体位置。[中国临床肿瘤学会 2015 年会讯](https://www.csco.org.cn/cn/ncontent.aspx?oid=6611)在其 534／266 同一段写“中位年龄63岁”，作正确口径对照。

## 复核与排重

- 运行 `python3 verify_recourse.py`；脚本读取 [evidence.json](evidence.json)，核算地区分母和两个 HR 的展示差。若采用常见的对数对称区间，且界限四舍五入到两位，则印出的 CI 0.58–0.81 对应的中心约在 **0.68035 至 0.69049**，与写作 0.68 的舍入区间有交集。该计算只检查同栏值的数值结构。
- 固定审阅树 `d00c3e09579ef253c55dfaabc37666c7c5e374b41005ae2dc58de3a6f7025628`，共 10,758 项且完整。按母试验号和字段实读 R219 TAGS、R242 CONCUR、R163 FRESCO／FRESCO‑2、R194 术后贝伐、R195 TRIBE／TRIBE2、R201 MOUNTAINEER、R205 AVEX、R209 PACCE。与同药的胃癌 TAGS、前一轮 CONCUR 的瑞戈非尼独立母试验分别区分。
- 对 NCT01607957、NEJM DOI、SAGE DOI、企业文件号和数字病理报道标题，组合争议数字、勘误、PubPeer、Academic Audit、Retraction Watch 等词查公开索引；上述正确转述作为正控留档。

## 限界

事实限于已见公示、刊文和审查表；医保局网站托管不构成监管机关认可申报数值。FDA 表中的年龄均值按其显示精度引用，未重建个体年龄或正式生存模型。地理字段只说明综述表中的试验属性写法，不能据此判定荟萃模型使用了哪些地域数据。受限材料和 Blacklight CSV 未补取，公开排查不构成全球首见声明。本报告不判断作者或申报方意图，也不提供治疗建议。
