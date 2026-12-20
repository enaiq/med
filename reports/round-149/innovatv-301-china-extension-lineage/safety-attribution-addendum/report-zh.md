# 补证：两项 innovaTV 试验的安全率、归因和批准依据

## 核实的版面事实

1. **2026 年《Cancers》系统综述把 innovaTV 204 的三项治疗相关率填到 TEAE／重度 TEAE／SAE 栏。** 综述 §3.3 和表 2 刊 **92%／28%／13%**；Ⅱ期原刊 2020-02-06 同一 101 人安全人群明确列相应**治疗相关**人数 **93／28／13**。FDA 原始安全审评同一初始截止的**所有归因**人数为 **101／61／43**，即 **100.0%／60.4%／42.6%**；三项各相差 **7.92、32.67、29.70 个百分点**。同综述正文把 28% 表述为占全部有害事件的比例，原刊以 **28 名受试者／101 人**为单位。[综述 §3.3、表 2][review]；[Ⅱ期原刊结果、表 3][phase2]；[FDA BLA 761208 原始审评 §8.2、表 27、29、30][fda]。
2. **同一综述对 204 的一项公开死亡统计用了两种原因标签。** 表 2 在治疗相关死亡 **1/101** 旁印 **“anafilactic shock”**；正文写 **“septic shock”**，与 204 正式摘要、结果及表 3 的原因标签一致。2026 年综述引言另把美国 2021 年 9 月加速批准连至 301 的Ⅲ期结果；FDA 对 2021-09-20 加速批准明确列 **204**，对 2024-04-29 传统批准明确列 **301**。[综述正文及表 2][review]；[Ⅱ期原刊][phase2]；[FDA 加速批准][fda_acc]；[FDA 传统批准][fda_trad]。
3. **综述表 2、表 3 的 301 栏列头 n=101，七项数值的实际分母是日本亚组接受 TV 的 49 人。** 日本原刊把 **101** 分为随机 **50／51**，安全集 **49／50**。表 2 的重度 TEAE **42.9%**、严重事件 **14.3%**、剂量调整 **44.9%**、停止治疗 **12.2%**，与 **21、7、22、6／49** 对应；表 3 的眼部 **53.1%**、周围神经 **38.8%**、出血 **42.9%**，与 **26、19、21／49** 对应。同一 2023-07-24 截止的全球 TV 安全集为 **250**；日本 PMDA 正式资料并列相同类别全球人数 **132、96、105／250**，即 **52.8%、38.4%、42.0%**。[综述表 2–3][review]；[日本正式原刊结果][jp]；[全球正式原刊][global]；[PMDA 药品检索入口][pmda]（TIVDAK 风险管理资料印页 14、19、24，公开表）。

## 复算

运行 `python3 verify.py`。它按公开分母重算两类归因的三组率、差值，以及日本安全集七项率。[evidence.json](evidence.json) 固定数字和各自出处。“重度”是分级，“严重”是监管事件类别，归因是第三个字段；计算每一类在同一分母下的率。

[review]: https://www.mdpi.com/2072-6694/18/16/2685
[phase2]: https://www.sciencedirect.com/science/article/pii/S1470204521000565
[fda]: https://www.accessdata.fda.gov/scripts/cder/daf/index.cfm?event=overview.process&ApplNo=761208
[fda_acc]: https://www.fda.gov/drugs/cancer-approvals/fda-grants-accelerated-approval-tisotumab-vedotin-tftv-recurrent-or-metastatic-cervical-cancer
[fda_trad]: https://www.fda.gov/drugs/cancer-approvals/fda-approves-tisotumab-vedotin-tftv-recurrent-or-metastatic-cervical-cancer
[jp]: https://www.international-journal-of-gynecological-cancer.com/article/S1048-891X%2825%2903574-1/fulltext
[global]: https://www.nejm.org/doi/full/10.1056/NEJMoa2313811
[pmda]: https://www.pmda.go.jp/PmdaSearch/iyakuSearch/

## 解释边界

本件复核公开的受试者计数和出版标签；不把日本子集与含它的全球组当独立观察，也不由复算推断个体致死机制、数据生成或作者意图。此处列的是初始安全截止，不将后期更新的安全率套入。本文不提供临床建议。
