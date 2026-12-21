# BELLINI：早期总体生存估计的随机对照与中位数

1. 《中华血液学杂志》2022 年一篇单中心研究在讨论的相邻两段，将 BELLINI 的随机比较写成“VEN+BD”对“VEN+地塞米松”。BELLINI 的正式作者报告实际比较的是**维奈克拉加共同背景**与**安慰剂加同一背景**，随机人数为 194 和 97。[国内正式原刊讨论](https://pmc.ncbi.nlm.nih.gov/articles/PMC8980639/)；[试验原刊 Methods/Findings](https://pubmed.ncbi.nlm.nih.gov/33129376/)。
2. 国内刊文把 HR 2.027 连在“中位OS较…差”的表述上。原作者 2019 年会刊与同年申办方公布的早期分析，将 2.027（95% CI 1.042–3.945）明确列为**总体生存风险比**，两臂当时的总体生存中位数为未达到。[EHA 研究者会刊](https://library.ehaweb.org/eha/2019/24th/273254/shaji.kumar.a.phase.3.study.of.venetoclax.or.placebo.in.combination.with.html?f=menu%3D6%2Abrowseby%3D8%2Asortby%3D2%2Amedia%3D3%2Ace_id%3D1550%2Aces_id%3D22585%2Amarker%3D533)；[申办方早期结果](https://news.abbvie.com/2019-06-24-AbbVie-Announces-US-FDA-Lifts-Partial-Clinical-Hold-on-Phase-3-Study-of-Venetoclax-in-Patients-with-Multiple-Myeloma-Positive-for-the-t-11-14-Genetic-Abnormality)。

## 同一分析中的三类数字

BELLINI（NCT02755597）纳入年龄 ≥18 岁的成人。2019 年申办方正文在与 2.027 同段列出死亡汇总：41/194＝21.13%，11/97＝11.34%，差 9.79 个百分点；由同一对粗比例所得的比为 1.864。风险比、粗比例和中位数是三个不同统计字段。[申办方 2019 年 6 月 24 日正式发布](https://news.abbvie.com/2019-06-24-AbbVie-Announces-US-FDA-Lifts-Partial-Clinical-Hold-on-Phase-3-Study-of-Venetoclax-in-Patients-with-Multiple-Myeloma-Positive-for-the-t-11-14-Genetic-Abnormality)；[分数复算](results.json)。

正式首刊的主要终点是独立评审的 PFS。与国内讨论中的 18.7 月随访对应的原刊结果是：全体随机队列的试验臂中位 PFS 22.4 月，对照臂 11.5 月，HR 0.63（0.44–0.90），P=.010。[2020 年正式作者摘要](https://pubmed.ncbi.nlm.nih.gov/33129376/)。

国内《中国首次复发多发性骨髓瘤诊治指南（2022 年版）》表 2 的 BELLINI 行以[30]直接引用首刊，且正确列出比较臂。该表另将 22.4 对 11.4 月、HR .75 放在明确标为“首次复发”的字段；该列与全体原刊 22.4 对 11.5 月、HR .63 分开记录。[国内指南表 2 与参考文献 30](https://pmc.ncbi.nlm.nih.gov/articles/PMC9669622/)。

运行 `node verify.mjs --check` 可核随机总数、两臂粗比例及角色映射。

## 范围与限制

核查范围是国内正式刊面的对照组命名、与早期 OS 估计的对应，不据此判断原因或意图。粗比例比不用于复算时间到事件的 HR。国内目标的参考[2]保留当时读到的正文标识，具体出版版次和国内文对既往治疗、感染归因等未纳入。原刊及会刊页面后续受阻的等价继续停止。该报告不是临床建议；已核的既有材料及可检索范围见[查重记录](prior.json)。
