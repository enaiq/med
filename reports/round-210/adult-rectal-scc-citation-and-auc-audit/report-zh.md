# 成人直肠原发鳞癌：生存引文的部位标签、编码和 AUC 区间

1. **同引 Kang 等研究的两个来源把五年生存 48.9% 分别写为直肠鳞癌、结直肠鳞癌。** 武汉《医学新知》讨论用 48.9% 描述直肠鳞癌，明引 Astaras 等 [16]。该综述同写直肠鳞癌 48.9%，段末引 Kang 等 [4]；沈阳 Shi 等 [7] 引同篇 Kang 研究，写 1991–2000 年的结直肠鳞癌 48.9%。[武汉原刊，讨论及参考文献第 16 条](https://yxxz.whuznhmedj.com/journal/6684.html)；[Astaras 综述，生存段及第 4 条](https://pmc.ncbi.nlm.nih.gov/articles/PMC8193111/)；[Shi 等，讨论及第 7 条](https://tcr.amegroups.org/article/view/19964/html)。
2. **武汉原刊将 C20.9 写为“组织学编码”；NCI 代码表将 C209 列在直肠解剖部位。** 同一句另将 8052、8070–8076、8083、8084 列为形态学编码，入组年龄为 20 岁及以上。[武汉原刊 §1.1](https://yxxz.whuznhmedj.com/journal/6684.html)；[NCI 部位表](https://training.seer.cancer.gov/colorectal/anatomy/colorectal-anatomy-and-icdO3.html)、[NCI 关于 C19/C20 的部位分类说明](https://seer.cancer.gov/seer-inquiry/inquiry-detail/20031117/)。
3. **武汉原刊验证集 k 近邻模型的 AUC 点值为 0.717、95% CI 为 0.652–0.873。** 点值距下端 0.065、距上端 0.156，区间中点 0.7625；其余七个刊载点值与各自区间中点的距离至多为 0.001。[武汉原刊 §2.3 的 ROC 结果段](https://yxxz.whuznhmedj.com/journal/6684.html)。

## 复核与对照

**部位范围。** 武汉论文自己的 833 人生存分析报告五年生存 63.01%。该数与其讨论引述的 48.9% 分属论文估计和文献引用。Astaras 的生存段把 48.9% 放在直肠鳞癌一列，同段另列直肠腺癌 62.1%；Shi 讨论的句子把同一个 48.9% 置于“colorectal SCC”，而其自身研究方案把结肠、直肠乙状结肠交界和直肠分列为部位代码。两引用的书目都指向 Kang 等《Rare tumors of the colon and rectum: a national review》。这里核实的是转引用语的范围。[武汉原刊 §2.2、讨论](https://yxxz.whuznhmedj.com/journal/6684.html)；[Astaras 生存段与文献 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC8193111/)；[Shi 方法、讨论与文献 7](https://tcr.amegroups.org/article/view/19964/html)。

**区间范围。** 若同一 AUC 输出在 AUC 原尺度采用对称 Wald 区间，未舍入的点值应为未舍入区间的中点。按三位小数，每个数字至多移动 0.0005；距离差的刊值为 0.091，舍入最多吸收 0.002，余量至少 0.089。武汉原刊统计方法列 ROC/AUC 评估，区间的具体构造留待核实。训练集 XGBoost 与随机森林同刊 AUC 0.792，验证集分别为 0.758 与 0.750；833 人由 584 训练加 249 内部验证组成，分别复得 70.1%、29.9%。[武汉原刊 §1.3、§2.1、§2.3](https://yxxz.whuznhmedj.com/journal/6684.html)。

出处和有界查重见 [sources.json](sources.json)、[prior-checks.json](prior-checks.json)；`python3 verify.py` 复算 [results.json](results.json)。

## 边界

Kang 原文入口未返回可核的目标内容，保留已核转引的字面差异，不判其原始估计、分期分母或实际病例构成。不以文稿的代码类别标签推测真实登记提取，不按区间算术指定作者方法或替代上界；非对称区间、经变换的区间及不同统计角色需分开。训练点值仅在刊载精度上并列，无法据此比较未舍入模型或验证模型差异的统计显著性。仅取成年人主文及独立书目引文，排除图像、个案和受限等价内容；有限公开查重不构成全量原创证明，刊载差异不确定作者意图。
