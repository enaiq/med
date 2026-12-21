# CONCUR：筛查人数、既往靶向治疗比例与总生存 P 值

## 核实的问题

1. **《循证医学》把筛查人数写在纳入人数的位置。** 马冬[《2015年晚期胃肠癌临床研究回顾》](https://www.jebm.cn/fileXZYX/journal/article/xzyx/html/2016/1671-5144-16-1-22.html)的 CONCUR 段写“纳入了243例”，随后给出 2∶1 随机和总生存结果。该段实际所引的 [Li 等试验原刊摘要](https://pubmed.ncbi.nlm.nih.gov/25981818/)分列 **筛查 243 人、随机 204 人（136＋68）**，相差 39 人。综述同段的中位总生存 8.8／6.3 月、HR 0.55 和 P=0.00016 与所引摘要一致。
2. **北肿同一报道将约 40% 配给了既往靶向治疗史的另一侧。** [北京大学肿瘤医院网站《全球肿瘤快讯》2014-10-30](https://www.bjcancer.org/Html/News/Articles/1944.html)称 CONCUR “约有40%既往已接受了靶向治疗”，同页探索分析段又明确标出无既往靶向治疗者 n=82。[NICE 网站公开的拜耳提交材料 Table 8](https://www.nice.org.uk/guidance/ta866/evidence/committee-papers-pdf-11371333357)把 204 人分成 **无既往靶向生物治疗 82 人（40.20%）**、**有既往靶向生物治疗 122 人（59.80%）**；两臂分母及分类逐项闭合。
3. **北肿同页把两项试验的 OS P 值均写成 0.0002。** 报道对 CONCUR 的 8.8／6.3 月列 P=0.0002，也把 P=0.0002 配给下一句的 CORRECT 6.4／5.0 月、HR 0.77。[作者发表的并列 Table 4](https://onlinelibrary.wiley.com/doi/full/10.1111/jgh.14974)分别列 CONCUR **单侧 P=0.00016** 和 CORRECT **单侧 P=0.0052**；[拜耳公开提交材料 B.2.6](https://www.nice.org.uk/guidance/ta866/evidence/committee-papers-pdf-11371333357)的 CORRECT 段也给出 0.0052。CONCUR 的 0.00016 按四位小数显示即 0.0002。

## 出处与数字角色

- **国内同行刊的实际引证。** 《循证医学》16(1):22–24，DOI 10.12019/j.issn.1671-5144.2016.01.006，第 1 节 CONCUR 段和参考文献 [3]。该引文指 Li 等 `Lancet Oncology` 2015;16(6):619–629（DOI 10.1016/S1470-2045(15)70156-7，NCT01584830）；作者摘要 Methods 给出年龄至少 18 岁、OS 为主要终点，Findings 明确区分筛查及随机。
- **北肿页面性质。** 两个字段位于同一编译报道、同一结果段；后面的 n=82 位于探索性分析段。报道列摘要号 500O；[作者 2014 年会议增刊公开摘要片段](https://academic.oup.com/annonc/article-abstract/25/suppl_4/iv168/2241307)所见 CONCUR P=0.0002，并描述约四成无既往靶向生物治疗。本文以提交材料的全随机基线表精确拆分人数，会摘的显示与终刊摘要的精确 P 值分列。
- **拜耳提交材料的定位。** NICE TA866 Committee papers 中 Bayer Plc《Regorafenib for treating metastatic colorectal cancer (ID4002)》（2022），Table 8，申报正文印页 43–44，CONCUR 的随机全体两臂 136／68；该表标注来自 Li 等正式论文 Table 1。两臂“无既往”分别为 56／26，“任一既往”分别为 80／42。CORRECT 结果在同一提交文件 B.2.6 的 CORRECT OS 段，申报正文印页 52。此处为提交方数据摘要。
- **相邻分母正控。** [Xu 等《Journal of Gastroenterology and Hepatology》2020;35:1307–1316，DOI 10.1111/jgh.14974](https://onlinelibrary.wiley.com/doi/full/10.1111/jgh.14974)的后设中国亚组为 172 人（112＋60；三地合计 129＋23＋20），中位 OS 8.4／6.2 月、HR 0.56；其 Table 4 同时将亚洲全随机 CONCUR 204 人和全球 CORRECT 760 人各列一栏。[《中华结直肠疾病电子杂志》2022;11(5):415–419，Table 1 与实际引文 [9]](https://zhjzcjbdzzz.cma-cmc.com.cn/CN/10.3877/cma.j.issn.2095-3224.2022.05.010)正确列亚洲全体 CONCUR 中位 OS 8.8／6.3 月及中位 PFS 3.2／1.7 月。[中国临床肿瘤学会《2015 年度研究进展》](https://www.csco.org.cn/uploadfile/2017/0214/14870427686757.pdf#page=49)对 204 随机、同一 OS 汇总和约 40% 无既往靶向生物治疗也作出同向区分。

## 复核与去重

- `python3 verify_concur.py` 读取 [evidence.json](evidence.json)，复算筛查与随机之差、两臂计数和互斥类别百分比，区分正式 P 值与四位小数显示。
- 固定库 `080c56615d746d62465ff83abb7ff634762ca8a6f1cf5dc7a76580ca2022fcde`，树 10,717 项且完整。已按登记、论文和字段实读 R163 FRESCO／FRESCO-2、R194 术后贝伐证据、R195 TRIBE／TRIBE2、R201 MOUNTAINEER、R205 AVEX、R209 PACCE 与 R238 REGOSARC；前者出现的既往瑞戈非尼治疗角色和后者的肉瘤试验分别区分。
- 以 CONCUR、NCT01584830、母刊 DOI、中文题名和 243/204、同页的 40% 及 P 值检索公开可见的更正、先例与出版记录；与上述正确转述分别记载。

## 限界

“纳入”有宽窄用法；此处凭原句将人数紧接随机和 OS 来辨认角色，并未声称综述逐臂虚构人数。拜耳材料是 NICE 承载的申报方文件，并非 NICE 对这些刊载问题的认定。CORRECT 只用于核对相邻句，不另立审计。P 值用于跨来源字段对读，未从汇总数据重做生存检验；受限正文、等价入口与 Blacklight CSV 未补取。结论不涉及传播起源、主观意图、个体数据或临床建议。
