# R84｜Solanezumab 有症状痴呆项目：两条置信区间、轻度亚组转述与停试归因

## 核实发现

1. **EXPEDITION 2 第80周全组认知表的两项区间分别出现中心偏移与判定冲突。** ADAS-cog11 点估计 −1.3、95% CI [−2.5, +0.3]，印刷中点 −1.1；放宽至末位舍入后，点估计区间与置信区间中点仍相隔 0.10 分。ADAS-cog14 点估计 −1.6、95% CI [−3.1, +0.1]、P=.04；同一两侧检验下，区间列跨 0，P 列落在 .05 以下。首个区间也出现在摘要和正文；2014 年国内梅斯编译图与意大利公共卫生机构 2018 年报告课件共同保留这两行。 [NEJM 原刊表3](https://www.nejm.org/doi/pdf/10.1056/NEJMoa1312889#page=6)；[梅斯编译及原图](https://www.medsci.cn/article/show_article.do?id=46a930355d0)；[意大利公共卫生研究所课件，第19页](https://www.epicentro.iss.it/demenza/pdf/convegno2018/16nov18_IVsessione_pdf/Evidenze%20sui%20nuovi%20farmaci%20nella%20demenza_A_Padovani.pdf#page=19)。
2. **国内原刊把一个 2,129 人试验的停试原因转到另一个 1,457 人延伸研究。** 上海交通大学团队的 [Translational Neurodegeneration 综述](https://link.springer.com/article/10.1186/s40035-022-00292-3) 将 EXPEDITION EXT 的终止归因于该延伸研究自身的主终点评估；[EXT 登记](https://clinicaltrials.gov/study/NCT01127633?tab=results) 的停试栏点名 H8A-MC-LZAX，即 [EXPEDITION 3](https://clinicaltrials.gov/study/NCT01900665?tab=results)。EXT 自有主要字段是安全事件计数。同段并列的 [PRO](https://clinicaltrials.gov/study/NCT02760602?tab=results) 随机 26 人，24 个月主要认知端点分析人数为 0。
3. **轻度合并分析的 34%/18% 在中文二次传播中被放到中度，并改成人数表述。** [梅斯载生物谷 2016 年报道](https://www.medsci.cn/article/show_article.do?id=64d0e8026aa) 写中度组中有 34% 的认知下降和 18% 的行为下降得以延缓；[Siemers 原分析表2](https://alz-journals.onlinelibrary.wiley.com/doi/full/10.1016/j.jalz.2015.06.1893) 的对象是 **1,322 名轻度** 随机参与者；34.3% 与 17.9% 是认知和工具性日常活动**模型均值的相对变化差**。同一来源的 MMSE、ADAS-cog11 得到约 34%，而全项目 ADCS-ADL 则为 16.6%。

## 1．锁表、精度与跨版

- Doody 2014（[10.1056/NEJMoa1312889](https://www.nejm.org/doi/full/10.1056/NEJMoa1312889)），印刷第316页／PDF 第6页表3，表下注为第80周变化的混合模型重复测量对比。先用刊物 PDF 索引锁足标签、符号和小数，再以 [梅斯表3 JPG](https://img.medsci.cn/webeditor/uploadfile/20140208/20140208154532901.jpg) 及意大利研究所课件第19页渲染版肉眼核对。梅斯原图注明原 NEJM 对应表，传播路径明确，图像复用在此为公开编译对照。NLM 的 [原稿摘要](https://pubmed.ncbi.nlm.nih.gov/24450890/) 同样保留第一行差值与区间。
- 令印刷至 1 位小数的值 x 有保守闭区间 x±0.05；若同一线性模型对比以 t/Wald 形式给双侧区间，真值应满足点估计 = (下界+上界)/2。第一行 `−1.35…−1.25` 对 `−1.15…−1.05`，间隔 0.10。第二行 `−1.65…−1.55` 对 `−1.55…−1.45`，放宽后的闭区间仅接触一点；其 P=.04 即 0.035…0.045，与确认跨零的 95% CI 构成独立判据。零恰印作 0.0 的行，如表4中度 MMSE，允许舍入边界，按保守规则通过。
- 脚本只检查表2、表3及表4轻/中度中的 24 个临床量表对比：22 行中点区间重叠，1 行仅边界相接，1 行分离；P 与区间定性冲突 1 行；按两组均值之差作第二项舍入正对照为 24/24 兼容。这里不是从舍入后的 P 重建精确模型。
- 原先 EXPEDITION 1/2 的总体双主端点是 ADAS-cog11 和 ADCS-ADL；分析第1项试验后，第2项修订为轻度 ADAS-cog14。已公开的这次变动是口径对照：表4为 **322 vs 325** 的轻度随机亚组，印 **−1.7 [−3.5,+0.1]，P=.06**；表3的两项异常为 **521 vs 519** 所在的全试验 ITT 表。 [表4](https://www.nejm.org/doi/pdf/10.1056/NEJMoa1312889?listPDF=true#page=7)；[申办方2012公告](https://investor.lilly.com/news-releases/news-release-details/eli-lilly-and-company-announces-top-line-results-solanezumab)；[第2项美方登记](https://clinicaltrials.gov/study/NCT00904683)。
- [欧盟登记所挂 LZAN 申办方原始摘要报告](https://www.clinicaltrialsregister.eu/ctr-search/rest/download/result/attachment/2008-007926-21/1/23932) 印刷页6–7、9（EudraCT 2008-007926-21）列另一 MMRM 口径：轻度 ADAS-cog14 两组 **5.69 vs 7.14，P=.120**，整体 **8.32 vs 9.69，P=.075**，整体 ADAS-cog11 **6.89 vs 8.10，P=.060**。同份摘要分别给整体 ADAS-cog14 LOCF P=.048、斜率 P=.041。NEJM Methods 与 Supplement Table S1 明示两个分析计划存在细节差异；这些是同一研究的不同分析计划的并列结果，不作为 NEJM 某一数字的机械替换。

## 2．开放延伸、早停与分母

| 研究／设计 | 随机或进入该阶段 | 自己的主端点及结果 | 停止字段或边界 |
|---|---:|---|---|
| EXPEDITION 3，NCT01900665／LZAX | 1,057+1,072 随机；1,053+1,067 主分析 | 80周 ADAS-cog14 −0.80 [−1.73,+0.14]，登记 P=.095、论文 P=.10 | 休止的是后续开放期；双盲阶段完成 914+908，开放期开始 881+859，按登记完成 0+0。 |
| EXPEDITION EXT，NCT01127633／LZAO | 723+734（沿用前序随机分配标签；本延伸阶段为开放） | 安全计数：严重事件 308/723、299/734，另列与研究药物有关的其他事件 485、514；EU 结果写此主项以计数呈现。 | 美国登记的终止原因点名 LZAX；欧盟当前总结果页面的“是否提前结束”字段为 No，另列全球结束日 2017-02-17。 |
| EXPEDITION PRO，NCT02760602／LZBE | 13+13 随机；0+0 完成 | 24个月 ADAS-cog14 的可分析人数为 0+0，欧盟端点栏给出提前结束的原因说明 | 美国登记说明当时支持此人群会从用药获益的证据不足；欧盟当前记录标明早停。 |

[Honig NEJM 原文](https://www.nejm.org/doi/full/10.1056/NEJMoa1705971)；[EXPEDITION 3 登记](https://clinicaltrials.gov/study/NCT01900665?tab=results)；[EXT 欧盟 v2](https://www.clinicaltrialsregister.eu/ctr-search/trial/2010-021155-11/results)；[PRO 欧盟 v1](https://www.clinicaltrialsregister.eu/ctr-search/trial/2016-000108-27/results)。Honig 论文 76 周是干预时长，**第80周**是主要评估窗。试验方案的层系使次要临床量表保留描述统计。作为独立正对照，原刊与登记主点估计及两端一致，P=.095 取两位为 .10；已发表 [延迟启动分析](https://pmc.ncbi.nlm.nih.gov/articles/PMC12280706/) 也明确区分双盲完成和本试验的开放期停止。EXT 则是第1/2项试验的后续，本身并非 LZAX 的开放期。

## 3．34%／18%的实际单位

Siemers 研究两项试验合并的是轻度组（基线 MMSE 20–26）；以安慰剂组变化绝对值为分母，复算：
- ADAS-cog14：`(6.21−4.08)/6.21=34.3%`；ADAS-cog11 34.8%，MMSE 33.7%。
- ADCS-iADL：`(6.77−5.56)/6.77=17.9%`，P=.045；完整 ADCS-ADL 为 `(8.55−7.13)/8.55=16.6%`，P=.057。
- 国内 2016 文的数字组合、两项试验合并和药名指向上述结果。其报道没有逐条书目；[Honig 原文导言](https://www.nejm.org/doi/full/10.1056/NEJMoa1705971) 明列轻度与约 34%/18%，给出可独立确认的来源关系。EXPEDITION 3 自己的第80周认知变化差绝对值约为安慰剂变化的 10.75%，属于不同人群与估计。

## 复核入口

`python verify.py` 读取表格公开数字并生成 `results.json`；`python verify_sources.py` 校验可取原件的指纹及关键登记字段，`--cache` 允许离线复核。官方期刊 PDF 的页码与可取的表图、欧盟申办方附件路径分列于 `sources.json`。图件用作独立阅读对照，仓库只保存必要结构化数字与来源位置。

## 检索范围与边界

2026-12-19 以 DOI、NCT、端点及精确数字组合查 PubPeer、Blacklight、Metascience Observatory、期刊更正、2014 同刊 [通信与答复](https://www.nejm.org/doi/full/10.1056/NEJMc1402193)；当前未定位到已指出这两条表格问题与 EXT 指错试验的公开质疑。NEJM 页面已标注 2014-08-07 更新；现版原表仍留有上述格值，公开可读材料不足以确定更正条目的全部字段。中文译文、预定治疗期与试验结果的措辞应分别理解；仅当 CI 与 P 来自同一对比且以同一双侧推断定义时才适用检验判定。EU 和美国登记可能依各自预定阶段定义“提前”；此处不给出同一标志的强制互换。复核指出发表表格及转引层面的差异，无法证明后台真值、主观意图或科研不端。对象限有症状研究和相邻 PRO 运营口径，A4 临床前预防为独立试验。
