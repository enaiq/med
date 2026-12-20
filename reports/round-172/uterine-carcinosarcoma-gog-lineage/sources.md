# 第172轮证据出处与适用范围

| 来源 | 核查定位 |
|:--|:--|
| [《大连医科大学学报》2019;41:240–245，10.11724/jdmu.2019.03.10](https://journal.dmu.edu.cn/article/doi/10.11724/jdmu.2019.03.10) | 陈倩莹等，中文/英文摘要、表1病例组成、表3（网页公开文本L218–227）。4行系数、SE、Wald、自由度、P、指数系数与区间，均为37例总体。 |
| [《中国癌症防治杂志》2020年版共识具名公开转载](https://www.cogonline.com/info/132551567919848067) | 12(6):599–605。§5「前瞻性RCT」与54%、独立GOG-261四个月数；§8转载标GOG-161为179例复发、14与6月，紧后标GOG-261为55与54%。使用已公开索引文字，未据此称阅过正式印版。 |
| [2024年版具名公开索引](https://www-search.liangyihui.net/doc/135534)；[中国生物医学文献服务系统题录](https://www.sinomed.ac.cn/article.do?ui=2024425306) | 16(4):385–391，相关治疗段已可见[37]和[38]角标及数字。对后续受阻载体停止访问。 |
| [GOG-0232B，Powell 2010，10.1200/JCO.2009.26.8326](https://pubmed.ncbi.nlm.nih.gov/20421537/) | 原刊公开摘要Purpose、Results及文献类型：Ⅱ期、单组、55入/46可评估，13%、41%、54%。 |
| [GOG-0161，Homesley 2007，10.1200/JCO.2006.06.4907](https://pubmed.ncbi.nlm.nih.gov/17290061/) | 原刊摘要的入组范围、214/179/91/88、中位总生存、进展及风险比。 |
| [GOG-0261，Powell 2022，10.1200/JCO.21.02050，NCT00954174](https://pmc.ncbi.nlm.nih.gov/articles/PMC8937015/) | 摘要Results；Introduction L228–230；Statistical Considerations L243–249；Results L261–262；Efficacy L279–294和图2A公开文字，引用[22]。数值例只用刊载文本。 |
| [GOG-0261，2019年会正式摘要5500](https://s3.amazonaws.com/files.oncologymeetings.org/prod/s3fs-public/2019-05/AM19-Proceedings-Full.pdf?null=#page=326)；[NRG官方2019-06-03](https://www.nrgoncology.org/Home/News/Post/june-3-2019-nrg-oncology-trial-sets-new-standard-regimen-for-women-with-uterine-carcinosarcomas/) | 同试验、相同主要ITT合格样本449，OS置信水平标90%，中位PFS整数16/12。 |
| [Duska等2002，PMID12051874](https://pubmed.ncbi.nlm.nih.gov/12051874/) | Results L247–249，卵巢总体28，2二线；16和6的策略局限在一线26人，27.1个月归全28。 |

复算命令：

```sh
python3 verify.py > /tmp/r172-results.json
diff -u results.json /tmp/r172-results.json
```

所有脚本仅依赖 Python 标准库并读取同目录公开汇总。查重记录区分已实读固定库正文、公开搜索以及未能获取的书目下载端点。
