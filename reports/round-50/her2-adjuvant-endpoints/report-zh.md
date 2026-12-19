# HER2 阳性早期乳腺癌：复发、iDFS 和 BMFI 的国内共识转引

## 核查发现

1. **国内《Cancer Innovation》共识将三处 iDFS 的补数写成复发率。** 2026 版共识 §1 中的 KATHERINE **19.2%**、APHINITY **11.6%**、以及 APHINITY 淋巴结阳性组 **13.9%**，分别等于 **100%−80.8%**、**100%−88.4%**、**100%−86.1%**。三处输入均为原试验相应时点的侵袭性无病生存率。两项试验的 iDFS 同时纳入复发、对侧侵袭性乳腺癌和全因死亡。[共识 §1、[7]–[8]](https://pmc.ncbi.nlm.nih.gov/articles/PMC13840676/)；[KATHERINE 终析](https://doi.org/10.1056/NEJMoa2406070)；[APHINITY 原作者更新](https://doi.org/10.1200/JCO.23.02505)。
2. **共识所称 DESTINY-Breast05“亚组无脑转移生存”效应来自全随机组的脑转移间隔。** §4.3 [37] 引 HR **0.64**；原呈报与申办方同日数据表将它标为 818 对 817 人全组的次要 **BMFI**，CNS 事件为 **17 对 26**，95% CI **0.35–1.17**。原预定义间隔终点为自随机至记录脑转移或软脑膜病变。同期全组正式 iDFS HR 则是 **0.47（0.34–0.66）**。共识原段末也将这条证据列为不足以支持常规脑转移预防的有限证据。[共识 §4.3、[37]](https://pmc.ncbi.nlm.nih.gov/articles/PMC13840676/)；[ESMO LBA1](https://www.annalsofoncology.org/article/S0923-7534%2825%2904791-X/abstract)；[原呈报同日申办方表及定义](https://daiichisankyo.us/press-releases/-/article/enhertu-reduced-the-risk-of-disease-recurrence-or-death-by-53-versus-t-dm1-in-patients-with-high-risk-her2-positive-early-breast-cancer-following-neoadjuvant-therapy-in-destiny-breast05-phase-3-trial)。

## 原端点与分母

| 共识 §1 的对象 | 同一时点原刊或原作者会议的 iDFS | 其算术补数 |
| --- | ---: | ---: |
| KATHERINE T-DM1，7 年 | 80.8% | 19.2% |
| APHINITY 加帕妥珠单抗 ITT，8 年 | 88.4% | 11.6% |
| APHINITY 加帕妥珠单抗淋巴结阳性，8 年 | 86.1% | 13.9% |

KATHERINE 的正式结果另列曲妥珠单抗臂 7 年 iDFS **67.1%**。FDA 获批药品说明第14.2节把 KATHERINE 的事件定义为同侧、局部区域或远处的侵袭性复发、对侧侵袭性乳腺癌或全因死亡中最先出现者。APHINITY 最初报告的主终点使用同类复合定义；8.4年是更新的**中位随访**，表中累积比较时点是 8 年。原作者会议报告分别列出远处复发和局部区域复发，与补数为另一口径。这三处做减法重现共识带出的数字；单独复发仍需同事件定义、同时间点并明确竞争事件处理。[FDA label §14.2](https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/125427s125lbl.pdf#page=31)；[APHINITY 原始定义](https://doi.org/10.1056/NEJMoa1703643)；[APHINITY 原作者 VP6](https://www.annalsofoncology.org/article/S0923-7534%2822%2901738-0/fulltext)。

DESTINY-Breast05 原随机 ITT 的粗 CNS 比例为 **17/818=2.0782%**、**26/817=3.1824%**；同日表所刊的三年 BMFI 为 **97.6% 和 95.8%**。前者是截至数据截点的粗分数，后者是时间到事件估计；HR 0.64 的点估计对应相对瞬时风险差 36%，区间跨 1。该 BMFI 和 OS 是分列端点。正式 iDFS 三年 **92.4% 对 83.7%**、差 **8.7 个百分点**，作为同一试验的阳性端点对照。[正式原刊](https://doi.org/10.1056/NEJMoa2514661)；[FDA 说明书表27](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=7e67e73e-ddf4-4e4d-8b50-09d7514910b6)。

## 复核与边界

[evidence.json](evidence.json)保留各字段的原始链接和国内共识公开 JATS 的 SHA-256。运行 `python verify.py`重建表中数值；可从清单取得原 JATS，保存后加 `--jats 文件`核对国内原文两处锚点。2026-12-19 按共识 DOI、期刊更正、PubPeer、试验简称及所引数字检查公开索引。原试验的复合定义及两个独立端点本身早已公开；本报告只定位该共识的具体转引，公开索引并非所有评论。不从词语差异推断起因或患者层面结论，也不用于治疗决定。
