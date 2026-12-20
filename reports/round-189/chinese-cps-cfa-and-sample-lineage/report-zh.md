# 照护准备度量表 PCS／CPS：结构效度赋级与样本数的原始引文复核

## 已核事实

1. **综述赋级所述方法与原研究所刊方法分离。** 湖南团队 Chen 等在 [2026 年系统综述 §3.3、表2](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2026.1965977/full) 将 Kuzmik 等的 PCS 结构效度列为 **Doubtful**，给出的理由是原研究只报告探索性因子分析。Kuzmik 等的[公开作者稿 Methods、Results、表4](https://pmc.ncbi.nlm.nih.gov/articles/PMC9514879/) 报告最大似然验证性因子分析（CFA）、多组 CFA 及测量不变性比较；修正单因子模型给出 χ²(17)=44.96、CFI=.979、RMSEA=.075。
2. **综述将回归自由度换算为 289，所引原稿明列 292。** [综述表1 第3条](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2026.1965977/full) 将 t 检验自由度 287 换成 N=289；[原稿摘要、表4和表5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9514879/) 均列 N=292，表4的两组为 140+152。原稿正文将同一自由度用于调整后的回归。
3. **中文版原摘要刊载 α=.925 与单因子贡献 61.647%；普通 α 和同一数据矩阵首主成分的舍入界相差至少 3.776 个百分点。** [《中国实用护理杂志》刘延锦等 2016 年正式摘要](https://rs.yiigle.com/cmaid/895892) 报告 176 名脑卒中照顾者；[综述引文](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2026.1965977/full) 指认其为 8 项 PCS 的中文译本。

## 证据定位与复算

- **同一标识、两种方法描述。** Chen 等参考文献所列 DOI 为 **10.1891/JNM-D-20-00087**。原研究 Data Analysis 明列最大似然 CFA 和后续按组的 CFA；Results 的标题及表4又列出修正单因子和多个不变性模型的统计量。正对照：44.96/17=2.644706，按原稿 N=292 代入普通 RMSEA 得 .075179，均复现印值；表4从模型 A 到模型 B 的 Δχ²=12.09、Δdf=7，按普通 χ² 得 P≈.098。修正前的初始单因子模型与修正后模型在原稿中分列。[原稿](https://pmc.ncbi.nlm.nih.gov/articles/PMC9514879/)
- **人数取值与统计角色。** 287+2=289 对应一种带截距、单解释项的普通回归自由度口径。原稿 Data Analysis 与 Predictive Validity 明列调整分析，表5将 N=292 放在标题中；表4的组内样本相加也是 292。所引原稿宣告人数与综述算法推读人数相差 3；原稿每个回归模型的实际完整病例数是另一字段。[综述表1](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2026.1965977/full)；[原稿摘要、正文与表4–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9514879/)
- **综述的纳入记录。** §2.2 将至少一个测量学属性列为纳入条件，并将只作结局且未报告工具属性的干预研究列为排除类别。表1第8条将 Wang 等（《河北医药》2025，10.3969/j.issn.1002-7386.2025.05.017）标为 CPS 仅作结局、样本 α 项缺报，表2未给该行的结构效度、重测和假设检验评级。这里并列的是综述自己的资格和提取记录。其他流程数字闭合：252−214=38，38−(10+8+7+3)=10，3 篇中文期刊+4 篇中文学位论文+3 篇英文研究=10。[综述 §2.2、§3.1、表1–2](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2026.1965977/full)
- **α 的条件校验。** 按 8 个变量及普通 Cronbach α，令 V 为总分方差、S 为各项方差之和，则 V/S=1/[1−7α/8]。普通协方差主成分的最大特征值占迹比至少 V/(8S)：用全一向量作 Rayleigh 商即可。若使用相关矩阵主成分，与同一协方差矩阵对应时，用各项标准差向量作 Rayleigh 商，得同一下界。α=.925 对应首成分下界 65.5738%；两刊值分别放宽 ±.0005 和 ±.0005 个百分点后，下界 65.4236%，刊贡献上端 61.6475%。[2016 正式摘要](https://rs.yiigle.com/cmaid/895892)；[综述 §1 的规模和真实引用](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2026.1965977/full)
- **国内引文与先验记录。** 杨佳敏等《老年医学研究》2025;6(4):81–85 的[正式书目](https://lnyxyj.cbpt.cnki.net//portal/journal/portal/client/paper/53e0f1727ba9efa983fc9b5f21f5f372) [17] 引刘等 2016、[35] 引朱等 2024，本案只用两个明确书目连接。[2024 年 BMC 同系验证论文 Discussion](https://pmc.ncbi.nlm.nih.gov/articles/PMC11170810/) 已在引 [46] 时将 Kuzmik 归为做过 CFA；新增核查定位是 2026 综述的赋级理由与人数对应。

## 复现

在本目录执行 `node verify.js`，与 [results.json](results.json) 对读。来源与范围见 [sources.json](sources.json)、[prior-checks.json](prior-checks.json)。

## 限制与解释

此处核查来源对应和普通统计恒等式，不代替 COSMIN 重新评级，也不能据此推断作者意图或原始数据真实性。美国痴呆照顾者 PCS 的 CFA 原稿与大陆卒中照顾者中文 CPS 的验证摘要分属不同样本。刘等正式公开摘要写探索性因子分析，未确定提取法及协方差矩阵与 α 同一；主轴/公共因子法、不同分析集、分数权重或统计定义不受上述同矩阵 PCA 比较约束。联合摘要的总体人数与各模型实际有效人数可以不同。综述内纳入条件对比只依据其公开显示字段，不判断 Wang 论文实际测量属性或是否应删。来源受限后的正文及等价路径未纳入；既有检索只限定至所列近邻、公开数据库与实际可读版本。
