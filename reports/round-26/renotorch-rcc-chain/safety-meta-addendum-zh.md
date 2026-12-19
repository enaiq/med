# RENOTORCH 附核：安全性字段进入系统综述

## 核实的问题

1. **Rao 等 2026 年系统综述表1再次将 RENOTORCH 的治疗期间全归因事件列到治疗相关（TRAE）栏。** 全级为 207/208、209/210，≥3 级为 148/208、141/210；对应原补表的治疗相关人数分别为 **203/208、205/210** 和 **128/208、123/210**。综述图5对五项其他试验进行安全性汇总；RENOTORCH 用于中、高危 PFS 亚组。[综述表1、图5](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1805039/pdf#page=5) · [RENOTORCH 补表 S4](https://ars.els-cdn.com/content/image/1-s2.0-S0923753423040036-mmc1.docx)
2. **同表 KEYNOTE-426 联合臂 ORR 将 262/432 标为 55.7%；人数换算及原试验均为 60.6%。** 55.7% 对应同表另一试验 CheckMate 9ER 的 180/323。该综述 KEYNOTE-426 的 ORR 分子与分母匹配原试验。[综述表1](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1805039/pdf#page=5) · [KEYNOTE-426 五年原论文，扩展资料表1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12532709/pdf/#page=23)
3. **图5中的 ETER100 舒尼替尼组在全级使用 264、≥3 级使用 263。** 综述表1与图5均显示这一变化；ETER100 主论文将两组安全性分析人数均列为 **264**、疗效全分析集列为 263（联合）和 264（舒尼替尼）。[综述图5](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1805039/pdf#page=9) · [ETER100 主论文 Results 及摘要](https://www.sciencedirect.com/science/article/pii/S1470204525003432) · [原刊中文摘要补件，第2页](https://ars.els-cdn.com/content/image/1-s2.0-S1470204525003432-mmc1.pdf#page=2)

### 从五项权重回到结果层

图5两幅均纳入 CheckMate 9ER、CLEAR、ETER100、JAVELIN 与 KEYNOTE-426。按图示人数逐项相加，得到全级 1,756/1,799 对 1,706/1,788，≥3 级 1,272/1,799 对 1,131/1,787。按图所标 Mantel–Haenszel、DerSimonian–Laird 随机效应复算，研究权重、Q 和汇总 RR 均与刊图吻合。任一行的定义需要在合并前保留。

综述图5用 KEYNOTE-426 全级 421/429、408/425 和高等级 326/429、306/425；同五年窗口的 Rini 会议安全性结果，在 Powles 第15页的转载明确列出治疗相关全级 **413/429、415/425**，3–5级 **291/429、270/425**。该幻灯及 [KEYNOTE 五年原论文](https://www.nature.com/articles/s41591-025-03867-5)的分析截止日为 2023-01-23。替换为这两行治疗相关数，再在≥3级将 ETER100 舒尼替尼分母对齐至 264，即得到下表。其余计数保持刊图原值。

| 安全终点 | 由刊图重现 RR（95% CI） | 按可定位来源替换后的敏感性 RR（95% CI） |
|---|---|---|
| 全级 | 1.021（0.998–1.044） | 1.013（0.990–1.037） |
| ≥3 级 | 1.117（1.038–1.203） | 1.123（1.045–1.206） |

[KEYNOTE-426 会议安全性页](https://cor2ed.com/cms/wp-content/uploads/2023/06/Slides_Download_PDF_RCC-Update-from-ASCO-2023_slides_main_Prof.-Thomas-Powles.pdf#page=15) · [综述图5原图](https://www.frontiersin.org/files/Articles/1805039/xml-images/fimmu-17-1805039-g005.webp)

### 同一个四舍五入数的正常对照

2024 年发行人在交易所披露的 RENOTORCH 缓解持续时间（DoR）和 OS 的 HR 都为 0.61。原补件 Fig S2A 给出前者 **0.614（0.340–1.137）**，其中缓解者 119/65，后续事件 29/18；中国公开说明书表7给出 OS **0.61（0.404–0.922）**、死亡 38/210 和 57/211。95 起死亡约为原计划最终分析 204 起的 46.6%。这是两个独立终点在相同显示精度下得到同一 HR 的实例。[发行人公告](https://www.hkexnews.hk/listedco/listconews/sehk/2024/0407/2024040700033_c.pdf) · [发行人早期全精度披露，第2页](https://www.junshipharma.com/wp-content/uploads/2023/11/%E3%80%90%E6%96%B0%E9%97%BB%E7%A8%BF%E3%80%91%E5%90%9B%E5%AE%9E%E7%94%9F%E7%89%A9%E5%9C%A82023-ESMO%E5%B9%B4%E4%BC%9A%E5%B1%95%E7%A4%BA%E7%89%B9%E7%91%9E%E6%99%AE%E5%88%A9%E5%8D%95%E6%8A%9711%E9%A1%B9%E6%9C%80%E6%96%B0%E7%A0%94%E7%A9%B6%E6%88%90%E6%9E%9C.pdf#page=2) · [中国公开说明书，第26页](https://labeling.pfizer.com/ShowLabeling.aspx?id=14498#page=26)

### 复核与范围

`python3 verify-safety-meta.py --sources --catalogs` 复算图5和分母，核对登记在[附核账本](safety-meta-evidence.json)的原件指纹、图件与查重目录。

**证据边界。** 对 KEYNOTE-426 的替换是选定来源的敏感性分析，未确定综述另外四个分子的原始出处或实际采用的安全性截点；对 ETER100 的替换保持事件数原值，未假定如何处理个别分级缺失。RENOTORCH 描述性表的归因差异没有进入图5汇总。两种复算对显著方向的判断相同；没有据此判断数据生成意图，也不作个体治疗建议。公开查重受索引范围限制。
