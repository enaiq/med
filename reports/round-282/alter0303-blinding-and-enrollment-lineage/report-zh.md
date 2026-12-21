# ALTER 0303：同篇盲法标签及国内分母转引

## 核实的刊载差异

1. **同一篇作者亚组报告给同一母试验标了两种盲法。** [Cheng 等，Cancer Medicine](https://onlinelibrary.wiley.com/doi/full/10.1002/cam4.2913)的摘要 Methods（L348）和引言（L362）写 **open-label**；正文 §2.1（L366–368）写 **double-blind**。引言明确标出同一登记号 **NCT02388919**；其［19］（L629）是 [Han 等的 JAMA Oncology 母试验正式报告](https://pubmed.ncbi.nlm.nih.gov/30098152/)。原报告摘要以及[作者 2017 年大会摘要 #9053](https://ascopubs.org/doi/10.1200/JCO.2017.35.15_suppl.9053)均标 **double-blind**。
2. **2024 年《中国肺癌杂志》共识把筛查人数置于“纳入”位置。** [原刊 §3.3，印页84](https://pmc.ncbi.nlm.nih.gov/articles/PMC10918247/)写“研究纳入606例”，接续叙述排除与随机分组，直接引［14］即 JAMA Oncology 原报告（L131、L240–243）。原报告 Results 分列 **606 人接受资格筛查、440 人入组、439 人实际随机分到两组（296/143）**；440 与439之间相差1人。
3. **2019 年同刊共识把 437 人与“完成研究治疗”并列。** [该共识](https://pmc.ncbi.nlm.nih.gov/articles/PMC6712266/)“三线及以上治疗”小节写437人接受随机分配并完成研究治疗（294/143）。[2017 年作者会摘 #9053](https://ascopubs.org/doi/10.1200/JCO.2017.35.15_suppl.9053)用相同组数，把437标为随机人数；2018 年正式报告另记296人组中有2人随机后撤回同意，[2020 年作者亚组的摘要](https://onlinelibrary.wiley.com/doi/full/10.1002/cam4.2913)将组织学计数置于全分析集，336＋86＋15同为437。

## 复核入口

`evidence.json` 保留页码、引文与字段，`verify_alter0303.py` 复算公开人数差及分层总数。[JAMA Oncology 2018 年勘误](https://jamanetwork.com/journals/jamaoncology/fullarticle/2713803)所列为风险人数与通信资料；[Cancer Medicine 2021 年勘误](https://pmc.ncbi.nlm.nih.gov/articles/PMC7982626/)所列为一处HR及表2的肺鳞癌部分。

## 范围与限制

“纳入”在宽泛叙事中可以指进入筛查，本条核对统计阶段的正式标签。现有引用不能据此判断437人的完成状态或试验实际变更盲法。固定库中的 R37 为同药软组织肉瘤，R188、R219、R252、R256、R266、R280 等为其他母试验；公开索引检索和勘误核对仅覆盖所列词与来源。部分原件后来出现访问限制，核查仅采用此前正常公开获得的文字。本报告只记录刊载差异，不认定差异成因、研究行为或临床含义。
