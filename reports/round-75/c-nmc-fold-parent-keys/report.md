# C-NMC 白血病基准：整库父键校验与 AIMIC 表4的比较来源

1. 香港城市大学／香港大学团队 Rui Liu 等的 AIMIC 论文，**C-NMC 的 92.77%** 在 §4.3 两次列作 F1（ResNeXt-50-32×4d），表4同值列作 Accuracy；ALL-IDB2 的 **98.85%** 也在 §4.3 列作 F1、表4列为 Accuracy。表4的 Prellberg 对照 **89.88%** 源于初测集 24 次不同种子训练的**最高**准确率，均值 **87.96%**；其原刊在官方最终盲测报告的是加权 F1 **88.91%**。逐项标明指标、选择规则和阶段后，表4表面差是 2.89 个百分点。[AIMIC 原件 §4.3、表4][aimic]；[Prellberg 原文 §4.2–4.3、表2][prell]。
2. [公开 Kaggle 索引 v1][archive]的 **10,661** 条训练图名对应 **73 位供者、2,376 个父视野**；三折各 **3,527／3,581／3,553** 张，任两折共用供者和共同父视野各为 **0**。TCIA 公布的 **47＋26** 位与 **7,272＋3,389** 张都复得；36 个小写 `h` 的正常命名前缀纳入同一规则，三折均为发布方所说的供者成组。索引这一版本覆盖 Phase I；Phase II/III 的发布数另为 1,867、2,586。[TCIA 发布及分组说明][tcia]；[原始 README][readme]；[聚合复验][out]。
3. 名义样本量之外，供者折与逐细胞随机折有可定量区别。用实测群组、只在 Phase I 假设均衡抽到每类 **3,389** 张、以每类 2,711/678 逐细胞均匀分成训练/验证，共用供者期望 **71.54**、共同父视野期望 **761.93**；原三折各为 **0**。这是一组明确条件下的参照值，输入来自 AIMIC §4.1 的重平衡样本配置和图3／§4.3的交叉验证语境。[AIMIC 原件][aimic]；[聚合复验][out]。

## 可复验来源与正反对照

- [AIMIC][aimic]：DOI `10.1016/j.cmpb.2022.107162`，机构提供的 12 页原件摘要指纹 `ea7314004b45b986f8b3f99efb9cdb47d2b0e7a5df1db2cd89edb9dd13419fff`。图3先重平衡随后交叉验证；§4.1同时写名义训练量 12,528、训练已标定癌 7,272／正常 3,389、余量验证。12,528 与源档 I＋II 总量一致，7,272＋3,389 与源档 I 一致。表4是成绩横向比较，表头写 Accuracy。
- 原挑战的 2019 年 [Prellberg 参赛原文][prell]、[作者程序][prellcode]明确将 I 训练、II 调参与不同种子选模、III 最终提交分开；在 II 最高准确率 89.88，III 加权 F1 88.91，是表分期对照。TCIA [官方文档][tcia]已公开三原训练折供者分离，实测用作零共享正控。
- 本轮仅取公开镜像的 ZIP 中央目录和结尾，HTTP 206 范围 `625961262–627060849/627060850`，实收 **1,099,588** 字节，摘要 `f84fbe73a4dca6b49b3a4283765295c6fec7f83b30402fae2de34774c8ea39dc`。逐项匹配文件名里的病人键、图像键、细胞层和已公布类别，所有逐条键留在复算进程内；输出只含聚合，并把 `h` 与 `H` 统一为 `H`。镜像归档的全部条目均闭合至 Phase I 的样本与分类合计。
- 场景对照：若把 Phase I 做 **2,132/8,529** 均匀逐图验证/训练，期望共享 **72.53 人、1,156.50 视野**；同一 2,132 图的分母亦存在整供者划分（测试方5–37人），可达 **0** 共享。HPAT 原文实际还列 8,258 图训练，因此此处只做 2,132 图的同源分母模拟。对明确引同一 Kaggle 条目的[境外对照 Abd El-Aziz 等][sym]，其 §3.2 7264/3397 实为 68.1362∶31.8638；按照图像均匀划分期望共享 **72.91 人／1,417.24 视野**，而 3,397 个图的分母也允许整供者分组（测试方9–46人）。纸面人数与路径计数的差别见该文 §3.1；不把这个境外对照算作境内论文。
- `python3 verify-release.py | cmp - release-results.json`（联网只取 ZIP 尾）；或 `python3 verify-release.py --index <上述字节范围保存文件> | cmp - release-results.json`。无第三方依赖。均匀抽样期望按每组“至少一张在训练且至少一张在验证”的超几何概率求和；分组整量可行域由整数子集和证书计算。

## 解释边界与检索

同一百分数在 F1 和准确率方法下可能碰巧相同，尤以类别均衡和近对称错误为然。表4比较的可核差别是既有研究所用阶段、聚合与重复选择规则，以及同文标签的切换；2.89 个百分点不是等口径性能差。公开索引给的是 C-NMC 训练档镜像而非作者实际分折。作者论文链接的 [AIMIC 公开仓库][aimiccode] 固定检查点 `c8ff7e535ada1ea9efb87dd2da8eb6fddc0aa8bc` 只列说明和工作流图；本轮未见实际分割脚本、随机种子或原预测。上述按图均匀结果不证明真实跨折。原档供者折和[既有随机划分复核][prior]均有在先，本文的新增比较限定于 AIMIC 的表4出处、同文标签和上述精确定量对照。2026-12-19 UTC 检索 AIMIC DOI/题名及 92.77、89.88，并查 [PubPeer](https://pubpeer.com/search?q=10.1016%2Fj.cmpb.2022.107162)、[Blacklight](https://blacklight.science/posts/papers-report-rng-data/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)及 enaiq/med DOI 索引；此次未检出同一表位结论，不能据此排除其他来源。

[aimic]: https://airlab.hku.hk/PaperPublications/44.pdf
[prell]: https://arxiv.org/pdf/1906.09020#page=6
[prellcode]: https://github.com/jprellberg/isbi2019cancer
[aimiccode]: https://github.com/gsdlr/AIMIC/tree/c8ff7e535ada1ea9efb87dd2da8eb6fddc0aa8bc
[prior]: https://arxiv.org/abs/2606.24944
[sym]: https://www.mdpi.com/2073-8994/17/1/24
[tcia]: https://wiki.cancerimagingarchive.net/pages/viewpage.action?pageId=52758223
[readme]: https://www.cancerimagingarchive.net/wp-content/uploads/CNMC_readme.pdf
[archive]: https://www.kaggle.com/datasets/avk256/cnmc-leukemia/versions/1
[out]: ./release-results.json
