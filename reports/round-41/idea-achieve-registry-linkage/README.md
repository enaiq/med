# IDEA／ACHIEVE：结肠癌辅助疗程证据链与错挂的黑色素瘤登记号

1. **ACHIEVE 最终论文在两个官方数据库与另一癌种登记交叉挂接。** 结肠癌随机试验终稿 JCO DOI `10.1200/JCO.21.02628`、PMID **35512259** 的印刷页3428列日本登记 **UMIN000008543／jRCTs031180129**；该 PMID 的 PubMed XML 同时挂 **UMIN000008543** 和 **NCT03068455**。后者是随机 **1,844** 人的黑色素瘤 **CheckMate 915**；其 ClinicalTrials.gov 记录的 `DERIVED` 文献又列回 ACHIEVE 的 PMID。用 `NCT03068455[si]` 检索 PubMed，返回 **3** 项，含该结肠癌论文与两篇 CheckMate 915 论文。[JCO 印刷页3428](https://ascopubs.org/doi/pdfdirect/10.1200/JCO.21.02628#page=10) · [NLM XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=35512259&retmode=xml) · [NCT 官方 JSON](https://clinicaltrials.gov/api/v2/studies/NCT03068455) · [PubMed 登记号检索](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=NCT03068455%5Bsi%5D&retmode=json&retmax=100)
2. **中文转述把“优于”写入标题，正文数值分属生存和毒性。** 北京大学肿瘤医院《全球肿瘤快讯》2022-06-15 据同一 JCO DOI 发《Ⅲ期结肠癌 3个月辅助治疗优于6个月治疗》。JCO 最终 **5 年 DFS** 为75.2%／74.2%，HR **0.95 [0.77,1.18]，P=.64**；**5 年 OS** 为87.0%／86.4%，HR **0.91 [0.69,1.20]，P=.51**。可评估患者中逾5年感觉神经病变为 **23/303 对 44/271**，复算 **OR 0.4238 [0.2485,0.7227]，P≈.00162**。疗效的组间检验与长期毒性的显著差异来自两种结局。[院报原页](https://www.bjcancer.org/Html/News/Articles/15038.html) · [JCO 图2及长期安全段](https://ascopubs.org/doi/10.1200/JCO.21.02628)
3. **IDEA 的最终正式非劣效判定使用调整后 P 值。** CAPOX 亚组的 DFS 95% CI 上限 **1.08**，低于 DFS 界值 **1.12**，其单侧多重比较调整后 **P=.027**；OS 同一上限 **1.08**，低于 OS 界值 **1.11**，调整后 **P=.033**。最终统计分析计划以 **P<.025** 判定，两个亚组数字均高于这条阈值。[正式论文表2](https://eprints.gla.ac.uk/275039/1/275039.pdf#page=22) · [终期统计计划§8.4.2](https://eprints.gla.ac.uk/275039/2/275039Suppl.pdf#page=21)

## 1. 登记交叉挂接的原始证据

| 可回查记录 | 身份、结局或链接 |
|---|---|
| [JCO 2022，Clinical Trial Information](https://ascopubs.org/doi/pdfdirect/10.1200/JCO.21.02628#page=10) | ACHIEVE、UMIN000008543 与 jRCTs031180129；图1随机3月657／6月656，mITT 650／641 |
| [日本 UMIN 原始登记](https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_view.cgi?recptno=R000010043)、[厚生劳动省 jRCT](https://rctportal.mhlw.go.jp/s/detail/um?trial_id=jRCTs031180129)、[JFMC 方案 PDF](https://www.jfmc.or.jp/ex/wp-content/uploads/2015/01/jfmc47_1202_c3.pdf#page=3) | JFMC47-1202-C3，日本根治切除Ⅲ期结肠癌（含直乙交界）；UMIN 当前页显示公开日2012-08-01，方案Ver.1.2日期2013-10-25；计划1200人，分配疗程3／6个月 |
| [NLM ACHIEVE 网页](https://pubmed.ncbi.nlm.nih.gov/35512259/)／[EFetch XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=35512259&retmode=xml) | 网页在摘要后以 “Trial registration” 显示 NCT03068455；同记录 XML 的 `DataBankList` 同时存 `ClinicalTrials.gov → NCT03068455` 和 `UMIN-CTR → UMIN000008543` |
| [ClinicalTrials.gov NCT03068455](https://clinicaltrials.gov/study/NCT03068455)／[JSON](https://clinicaltrials.gov/api/v2/studies/NCT03068455) | CheckMate 915，方案 CA209-915，黑色素瘤；随机1,844人，比较两套免疫治疗，主要登记结局为无复发生存；`referencesModule` 以 `DERIVED` 列 [Weber 36162037](https://pubmed.ncbi.nlm.nih.gov/36162037/)、[Long 40645660](https://pubmed.ncbi.nlm.nih.gov/40645660/)和 ACHIEVE 35512259 |

这条错挂同时进入按注册号找论文与按论文反查注册的入口。在本次可重跑的[反向检索](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=NCT03068455%5Bsi%5D&retmode=json&retmax=100)中，三条中一条属于独立的结肠癌试验；直接按该 NCT 抽取疾病、药物和样本量，会让同一个 ACHIEVE PMID 得到与 JCO 正文不同的疾病、干预和分母。需要登记端核对的字段分别为 NLM `DataBankList` 的 ClinicalTrials.gov accession 和 NCT 文件的派生文献行；正式 JCO 正文给出可交叉核验的日本号，且其余正确引用各可据原刊核对。

## 2. 随机比较、界值与研究版本

- **分配对象。** ACHIEVE 和 IDEA 随机的是**疗程**，不是在 CAPOX 与 FOLFOX 之间分配。ACHIEVE 的指定方案由医生在患者登记前选择，跨方案的差异与疗程比较是两层。IDEA 终期表1中，ACHIEVE **969/1,291** 人选择 CAPOX，CALGB/SWOG 则 **0/2,452**，显示试验间用药构成不同。[JCO Methods](https://ascopubs.org/doi/10.1200/JCO.21.02628) · [IDEA 表1](https://eprints.gla.ac.uk/275039/1/275039.pdf#page=21)
- **日本单项。** [JFMC 研究计划 PDF 第3页](https://www.jfmc.or.jp/ex/wp-content/uploads/2015/01/jfmc47_1202_c3.pdf#page=3)以进入 IDEA 合并分析评估非劣性为目的；[ACHIEVE 最终稿 Methods，印刷页3420](https://ascopubs.org/doi/pdfdirect/10.1200/JCO.21.02628#page=2)写明本试验样本量未按独立形式检验规划、没有独立非劣界，双侧 P 为探索性。2019 初刊［mITT=1,291］的3年 DFS HR **0.95 [0.76,1.20]**，[日本监管审阅第14页](https://www.pmda.go.jp/drugs/2020/P20201113001/450045000_21500AMZ00400_A100_1.pdf#page=14)也注明其自身未设非劣界与显著性水平。2022 终稿保留1,291人，5年 DFS 与 OS 见首段。[JAMA Oncology 初刊](https://jamanetwork.com/journals/jamaoncology/fullarticle/2749687) · [JCO 正式稿](https://ascopubs.org/doi/10.1200/JCO.21.02628)
- **国际合并。** [2013 年公开设计更新](https://link.springer.com/article/10.1007/s11888-013-0181-6)记载1月会议把 DFS HR 界值由 **1.10** 改为 **1.12**，计划事件由约4,700改为约3,400；该修订早于2018年主结果刊出。2018 年整体3年 DFS 74.6%／75.5%，HR **1.07 [1.00,1.15]**；按方案分层 CAPOX **0.95 [0.85,1.06]**、FOLFOX **1.16 [1.06,1.26]**。两方案合并的低危组是原文标注的**探索性分析**，HR **1.01 [0.90,1.12]**，印刷上界恰为1.12。[NEJM 原刊](https://www.nejm.org/doi/full/10.1056/NEJMoa1713709)
- **终期判读。** [Lancet Oncology 终期稿](https://www.sciencedirect.com/science/article/pii/S1470204520305271)说明 mITT **12,834→12,835** 来自分期和／或治疗资料补齐；DFS 事件从3,263增至3,781。终期分析预定调整跨截点、终点和分层的多重比较。表2五行的 DFS 和 OS 非劣检验调整后 P 均高于.025；同时总体、FOLFOX和高危组的 DFS 有利于6个月，其**优效**调整后 P 分别为.044、.0061、.031。CAPOX 的结论可作临床权衡参考，与正式达到非劣效阈值是两个命题。[终稿表2](https://eprints.gla.ac.uk/275039/1/275039.pdf#page=22) · [统计计划](https://eprints.gla.ac.uk/275039/2/275039Suppl.pdf#page=21)

## 3. 中文传播与阳性对照

- 《全球肿瘤快讯》正文正确转述 87.0%／86.4%、OS P=.51 和约8%／16%的长期毒性；标题没有注明“优于”指何终点。JCO 还提供 **574** 人的长期毒性评估分母（303+271），相当于 **1,291** 名 mITT 人群的 **44.46%**；全程安全性中 **474/650、526/641** 也可复算为 OR **0.5888**。两套分母和其临床解释分别保留。[院报](https://www.bjcancer.org/Html/News/Articles/15038.html) · [JCO 长期安全，印刷页3426](https://ascopubs.org/doi/pdfdirect/10.1200/JCO.21.02628#page=8)
- 《实用肿瘤杂志》2019年综述§2.2正确转载2018年总体和低危数字，低危结论用“3个月组3年DFS不劣于6个月组”描述；NEJM 的同一句在结果开头标为探索性。该综述发表早于终期调整检验，属于同一发表版本内限定词的传播对照。[国内原刊](https://html.rhhz.net/syzlzz/html/138560.htm) · [NEJM 2018](https://www.nejm.org/doi/full/10.1056/NEJMoa1713709)
- 《中华结直肠疾病电子杂志》CACA 2024版指南于2025年刊行，用“可予”限定低危Ⅲ期（T1–3N1）的3个月 CapeOx 并引用 2018 年 NEJM［47］。CSCO 2024 更新§3.1.1.3注 e 分别引用Ⅲ期 NEJM［95］和**高危Ⅱ期**大会报告［96］，提出“may consider”。高危Ⅱ期后来的同行评审稿是独立的**四试验**合并，采用 HR 1.20、单侧.10，其全组 HR **1.17 [80% CI 1.05,1.31]**、非劣 P=.39。低危Ⅲ期和高危Ⅱ期的建议措辞与两套试验层次可分别溯源。[CACA 中文刊](https://zhjzcjbdzzz.cma-cmc.com.cn/CN/abstract/article/2095-3224/40049) · [CSCO 原刊](https://pmc.ncbi.nlm.nih.gov/articles/PMC11947620/) · [高危Ⅱ期 JCO 正式结果](https://ascopubs.org/doi/10.1200/JCO.20.01330)

## 4. 复核入口

`evidence.json` 包含原始字段与每条可下载原件的 SHA-256，附统计表和读数。运行 `python3 verify.py` 可复算毒性 OR、跨臂分母、登记检索中三条的归属、以及终稿的判定；`python3 verify.py --live` 可从 NLM、ClinicalTrials.gov、日本官方登记、论文存档和公开筛查目录复核。新颖性筛查固定为对 Blacklight 500 条种子目录、Metascience Observatory 418 条 RNG、26 条补件目录的11个 DOI 精确匹配，各命中0；另以两登记号、PMID、DOI与更正、PubPeer关键词核查公开记录。

[补核：登记派生文献与 Arca 的公开显示](addendum-derived-publications-zh.md)

## 限定与待核事项

双向显示只证实当前记录的交叉关联，不能确定录入者、时间和起因，也不证明试验数据有误。国内院报标题可以是对毒性及便利性的综合评价；若作为生存优效性判断，所引正式试验不支持。公开报告未给这里所需的个体随访记录，长期毒性复算限定在原刊列出的可评估队列；不能把其缺少记录的患者默认无事件。试验题名中的亚洲患者来自日本试验，不能自行扩充到其他人群。目录核查范围有限，无法排除未索引记录。本核查不判定意图，也不提供个体治疗建议。
