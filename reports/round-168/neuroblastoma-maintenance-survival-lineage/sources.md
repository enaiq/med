# 公开出处与复算位置

| 编号 | 正式出处 | 直接定位与口径 |
| --- | --- | --- |
| L22 | [梁伟玲等，《中国当代儿科杂志》2022;24:759–764，DOI 10.7499/j.issn.1008-8830.2203049](https://www.zgddek.com/CN/article/downloadArticleFile.do?attachType=PDF&id=25514#page=4)；[NLM正式题录](https://pubmed.ncbi.nlm.nih.gov/35894190/) | 印759双语摘要14例，以及8开始／7完成；印762 §2.4五个比分、率、误差及SE；右列§3中2年与5年合句；印764书目［25］欧洲、［26］美国。聚合文字为核验单位。 |
| C10 | [Yu等，NEJM 2010, 10.1056/NEJMoa0911123](https://pubmed.ncbi.nlm.nih.gov/20879881/) | Methods：实际比较、EFS和OS为ITT；Results：226、2年66／46、86／75、P=.01与未经中期调整的.02；登记NCT00026312。 |
| C21 | [Yu等，Clin Cancer Res 2021, 10.1158/1078-0432.CCR-20-3909](https://pubmed.ncbi.nlm.nih.gov/33504555/) | 正式公开摘要 Results：226名可用，随机114／112，五年EFS56.6／46.1及OS73.2／56.6，各自P值。 |
| S18 | [Ladenstein等，Lancet Oncol 2018, 10.1016/S1470-2045(18)30578-3](https://www.sciencedirect.com/science/article/abs/pii/S1470204518305783) | 梁［25］。正式公开Methods／Findings：两组共同有β药及背景治疗，是否加入IL‑2随机；合资格422，随机406（200／206），主要3年EFS56%／60%，P=.76。 |
| N19 | [挪威药政评估，2019-05-06，页26，表8](https://www.legemiddelverket.no/Documents/Offentlig-finansiering-og-pris/Metodevurderinger/Q/Qarziba_hoyrisiko-nevroblastom_2019.pdf#page=26) | APN311‑302的ITT按未加／加入IL‑2排列，五年EFS53/57与OS63/62，另列3年。 |
| M24 | [国家医保局公开的2024年企业申报材料 YPSW202400181](https://www.nhsa.gov.cn/attach/Ypsn2024/YPSW202400181/YPSW202400181.pdf#page=5) | “有效性信息”中类型1为406人RCT；类型2为844人的非RCT队列，包括历史组466。此文件为申报方公示，和药政独立复核分列。 |
| S20 | [Ladenstein等，Cancers 2020, 10.3390/cancers12020309](https://www.mdpi.com/2072-6694/12/2/309) | §§2.1–2.5及4.2、4.3.2。HTML正式表2含全体、历史、免疫三列计数及生存三元组；定位从“(A) Event Free Survival”到“(B) Overall Survival”，后者“CEM”行有“134/239”和“10/30”。正文§2.3与表2对应“81/210”的五年EFS区间；表4以疗前类别、疗后类别及可评估人数为列。 |
| SYSU25 | [《中山大学学报（医学科学版）》2025.0601，出版页与实际Ladenstein题录](https://xuebaoyx.sysu.edu.cn/en/article/doi/10.13471/j.cnki.j.sun.yat-sen.univ%EF%BC%88med.sci%EF%BC%89.2025.0601/) | 官方索引公开的高危患儿五年EFS、OS及复发／进展汇总对；引文标题和Cancers 12:309可在刊方书目对照。 |
| B25 | [Yu等，BMC Pediatrics 2025, 10.1186/s12887-025-05568-x](https://link.springer.com/article/10.1186/s12887-025-05568-x) | Abstract；Results → Tumor response与Survival analyses。33人疾病残留、29移植及23单移植比例、各疗效分项与CI、51人两年OS。分开的表格入口未作证据。 |

## 复算逻辑

- 梁等同刊五行百分制粗率与100取两点，常规样本均值、SD、SE三项用报告正文公式；舍入允许每项0.5个百分点。独立枚举普通KM所有整数事件及右删失的有理数乘积，逐行列出与印率相容的值。枚举只使用合成样本大小。
- 对普通KM每步，进入风险集的初始人数为 `n`，给定无后续入组，随时间 `r≤nS_prev`。设 `q=(r−d)/r`，因子 `d/[r(r−d)]=(1/q−1)/r≥(1/S_next−1/S_prev)/n`；对各步求和得 `G≥(1−S)/(nS)`。按通常Delta法，变换 `g` 的方差为 `(Sg'(S))²G`。样本总数、范围内事件/删失组合与标准误公式属于不同角色。
- 对于所印整数点 `s`、上下端 `l,u`，各扩张0.005。最大的变换尺度宽度为变换 `l−.005,u+.005` 的端点差。以该宽度除以 `2z` 得最高允许的标准误，结合上一步的保守下界反推有效初始人数，向上取整。对原刊全部对应的26条完整区间作同一筛查；表内反排的区间单列，缺栏的4s单列。四种变换、精确二项区间和小组阳性对照均在[verify.py](verify.py)。
- 常规运行：`python3 -I verify.py | cmp - results.json`。查重脚本 `python3 -I verify_prior.py 书目目录` 读取[prior.json](prior.json)标出的标准化公开书目字段 `title,doi,paper_link`。
