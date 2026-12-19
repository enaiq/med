# 癌症联用药敏基准：DSimSynergy 随机拆分与两个外验的三元组复核

## 核实的问题

1. **公开代码把同一标签的两种药序分到拟合、验证和测试。** Lai 等公开的 DrugCombDB 训练 CSV 共 166,324 行，首、后各 83,162 行逐行相配，药序互换，Loewe 分数相同，含 132 条同药行。按作者代码重放，保留测试集中，回归的 **14,932/16,632** 条、分类的 **11,628/12,888** 条在训练/验证池里已有同值配对行，其中异药反序分别为 **14,918** 条和 **11,623** 条。按各折实际拟合子集，测试中的同值配对分别有 **11,875–12,006** 条和 **9,187–9,351** 条；验证集出现同样的交叠。
2. **DrugComb 外验中 56,459/66,273 条（85.19%）与公开训练源表共享同一三元组，1 条连十进制 Loewe 分数相同。** 原刊 Methods 交代两库共享实验数据，并写明去除同三元组和同 Loewe 的记录；本次固定版本按无序药对与相同 DepMap 细胞系键重计。
3. **AZ-DREAM 外验原表 611 条中，159 条共享训练三元组，其中 150 条连十进制 Loewe 分数完全相同。** 159 条对应 131 个独特三元组。按发布特征过滤后仍为 **159/606** 条同键、**150** 条同值；以回归各折的实际拟合为基准，**138–141** 条同值。原刊 Methods 将 DrugComb 与 AZ-DREAM 一并称为独立测试集。
4. **文章两处给 66,273 分配了不同数据集。** Results 第 2 页写用于训练的是 DrugCombDB 66,273 条；Methods 第 13 页把 66,273 分配给 DrugComb 外验，把 DrugCombDB 归为增强前 83,162 条。公开 CSV 对应 166,324 条增强训练行及 66,273 条 DrugComb 外验行。AZ-DREAM 的外验标签表含 611 行、52 个细胞系，对应的表达表含 50 个；套用公开读入器的 ID 门控后为 606 行、50 个细胞系，分类分数门控后的行数由 450 变为 448。

## 原件及核算

- **Lai 等，哈尔滨医科大学。** [原刊](https://doi.org/10.1038/s41746-026-02830-z)，[期刊 PDF](https://www.nature.com/articles/s41746-026-02830-z.pdf)，题名 *Interpretable graph deep learning framework for drug synergy prediction by integrating functional and clinical similarities*。第 2 页 Results 给训练分母与评估指标；第 13 页 Methods 的 Drug synergy data 给数据库、去重与分类门槛；第 15 页 Model training and evaluation 给增强、9:1、4:1、五折、外验及选模，Code availability 指向作者 GitHub。原刊为国际期刊，作者单位在中国。
- **作者代码与三张表。** [固定提交 79cd8da](https://github.com/hanjunwei-lab/DsimSynergy/tree/79cd8da05757f4ccdf82a23bb70d55bcaa3b4caf)：[回归拆分和种子](https://github.com/hanjunwei-lab/DsimSynergy/blob/79cd8da05757f4ccdf82a23bb70d55bcaa3b4caf/Code/Model%20Regression/main.py#L26-L38)、[回归五折](https://github.com/hanjunwei-lab/DsimSynergy/blob/79cd8da05757f4ccdf82a23bb70d55bcaa3b4caf/Code/Model%20Regression/main.py#L121-L155)、[分类门控及分层取样](https://github.com/hanjunwei-lab/DsimSynergy/blob/79cd8da05757f4ccdf82a23bb70d55bcaa3b4caf/Code/Model%20Classification/main.py#L18-L61)、[分类五折](https://github.com/hanjunwei-lab/DsimSynergy/blob/79cd8da05757f4ccdf82a23bb70d55bcaa3b4caf/Code/Model%20Classification/main.py#L170-L203)、[表达和分子 ID 过滤](https://github.com/hanjunwei-lab/DsimSynergy/blob/79cd8da05757f4ccdf82a23bb70d55bcaa3b4caf/Code/Model%20Regression/process_data.py#L62-L75)。
- **源表与刊物引用链。** [DrugCombDB 原刊](https://doi.org/10.1093/nar/gkz1007)（常州大学、中南大学；[正式更正](https://doi.org/10.1093/nar/gkab836)）、[DrugComb 原刊](https://doi.org/10.1093/nar/gkz337)、[AZ-DREAM 原始挑战论文](https://doi.org/10.1038/s41467-019-09799-2)。国内《中国天然药物》[Niu 等综述](https://journal.hep.com.cn/cjnm/EN/10.1016/S1875-5364%2825%2960942-3)表 4 将 DrugCombDB、DrugComb 或 ONEIL 列为多种联用预测模型的数据源；该表用于核实国内领域中的基准传播，与上述模型的拆分问题分开。

### 内部：以每折实际拟合为训练端

训练 CSV 先有一份每三元组一条的 83,162 行，再接入镜像药序。代码回归按行抽样（比例 0.9，种子 0）；分类先取 Loewe > 10 或 < 0，再分别按同一随机种子抽样，拼接后打乱。固定种子 42 做 KFold 或 StratifiedKFold。每个拟合子集与同折验证集、共同保留测试集分别按两药、细胞系、Loewe 的配对原值匹配；配对计数含同药时的相同行，JSON 将异药反向与同药同序分别列出。

| 折 | 回归验证：拟合端已有同值配对 / 验证行 | 回归保留测试 | 分类验证：拟合端已有同值配对 / 验证行 | 分类保留测试 |
|---|---:|---:|---:|---:|
| 1 | 21,444 / 29,939 | 11,875 / 16,632 | 16,584 / 23,200 | 9,288 / 12,888 |
| 2 | 21,694 / 29,939 | 11,981 / 16,632 | 16,643 / 23,199 | 9,346 / 12,888 |
| 3 | 21,472 / 29,938 | 12,006 / 16,632 | 16,725 / 23,199 | 9,340 / 12,888 |
| 4 | 21,532 / 29,938 | 11,950 / 16,632 | 16,732 / 23,199 | 9,351 / 12,888 |
| 5 | 21,498 / 29,938 | 11,916 / 16,632 | 16,630 / 23,199 | 9,187 / 12,888 |

分组对照把药对＋细胞系作为一整个键，外保留和内五折交集均为 0。原文第 6 页、图 3 另报 PairOut、CellOut、DrugOut，与本案追的常规随机内部拆分分列。

按各折拟合部分做查表对照：已见键读取训练标签；新键分类用该折训练阳性率，回归用该折训练中位数。对相同保留测试集的全行计分，查表分类 AUROC 为 **0.9520–0.9633**（五折均值 **0.9600**），准确率 **0.9895–0.9917**；原刊报告内部 AUROC 0.96±0.01、准确率 0.98±0.01。仅在已见键子集，分类预测与标签全符、回归绝对误差为 0；给新键补中位数后的全测试回归 Pearson r 为 **0.8295–0.8449**，RMSE **8.7084–9.0977**。这是原拆分中的标签可得性对照，与论文模型的预测分别看待。

### 外验：三元组键和原始分数分列

药物直接采用共用 DrugBank ID，细胞系直接采用共用 DepMap ACH ID。无序三元组与原始十进制 Loewe 两层分开计数；分数用 Decimal 数值直接比较。第 2、3 条采用所有公开训练源表行，辅助结果逐折只比较该折实际拟合子集。DrugComb 余下 **9,814** 条为新三元组，其中 **6,347** 条连无序药对都是新的；按公开分类门槛，DrugComb 的 50,564 条分类行中有 **42,730** 条同键，其中双方均有二分类标签的 39,569 条里 **222** 条类别相反。AZ 供给 578 个可读入的独特键，共享 131 个，余下 447 个。数据字段、近分数阈值与分层数见结果附件。

### O’Neil 对照：同源声明下的容量校验

Ge 等 [MD-Syn 原刊](https://doi.org/10.3389/fphar.2025.1564339) Methods §Dataset 给 O’Neil 训练 13,243 个去重三元组、Merck 12,411 条，将两者均归源于 O’Neil et al. 2016；Results §Performance evaluation on independent datasets 报 Merck 重合 0%，并披露 Oncology Screen 与训练重合 71.3%。[O’Neil 原始文章](https://doi.org/10.1158/1535-7163.MCT-15-0843)、[Preuer 等 DeepSynergy](https://doi.org/10.1093/bioinformatics/btx806)、[作者标签发布](https://ml.jku.at/software/DeepSynergy/labels.csv)提供复查口径，标签实有 23,052 行、22,737 个无序药名×细胞系三元组；315 个三元组各有两行。若两套数据均为该指定版本的去重子集，按全部行的保守容斥下界是 13,243＋12,411−23,052＝2,602 条；按实际归并键的下界为 2,917 个键，分别占 12,411 的 20.97% 与 23.50%。

## 版本、复跑与先例

    curl -fL 'https://codeload.github.com/hanjunwei-lab/DsimSynergy/zip/79cd8da05757f4ccdf82a23bb70d55bcaa3b4caf' -o dsim-source.zip
    python3 verify-audit.py dsim-source.zip > audit-new.json
    cmp audit-results.json audit-new.json
    curl -fL 'https://ml.jku.at/software/DeepSynergy/labels.csv' -o oneil-labels.csv
    python3 verify-oneil-bound.py oneil-labels.csv | cmp - oneil-bound.json
    python3 verify-prior.py

纯表核对使用 Python 3.12、pandas 2.2.3、NumPy 和 scikit-learn 1.8.0；ZIP 各项的 SHA-256 和字节数收录在 [audit-results.json](audit-results.json)。主论文 PDF SHA-256 为 ff378277b0dd56e5f76c4368b9dcc9ce3d370310dc3ab2804cd0fd606ea61f05。MD-Syn PDF 为 5c99ec829bde4ece23ba2cff150ac16f7013eb0d473048070209ec973ec7c3c3，中国原刊综述 PDF 为 e323584c295e3092d80af9ed68dd285d8c724e618d4faad2e0a03a50914c4f6f。

既有文献已讨论分组与重复问题：[cold-start 基准](https://doi.org/10.1186/s12859-026-06665-z)、[One-hot news](https://pmc.ncbi.nlm.nih.gov/articles/PMC13005728/)。本次新增检索对象是 DSimSynergy 固定源码版本、固定种子逐折反向计数、两个外验的同键同分数量与 AZ 表达特征门控。以文章题名、模型名和 DOI 与 reversed、leakage、overlap、correction、PubPeer 组合检索，并查 Blacklight、Metascience Observatory 的五份公开 CSV，合计 1,020 条索引行中该案 DOI 和模型名命中 0；Crossref 主案、对照案的更新字段为空。保留请求状态、响应哈希及 [有限覆盖](prior-results.json)；结果描述当前检索覆盖。

## 解释边界

审计复得作者给出的一个公开版本及其拆分，未取得正式各模型的已保存权重、逐条预测或提交版本执行日志；正式发表指标与该快照的逐行对应需要这些材料。对外验的分数一致须与不同批次、药量或原始实验 ID 区分，近分数尤其不是共同孔板、剂量或原始测量记录相同的充分证据。AZ 的 606 行是把公开读入器规则套用于公开对应表达表，原发表运行也可能采用额外表达数据。MD-Syn 容量界仅适于同一版本、同一去重键，额外来源或不同定义可改变边界。上述是基准谱系与评估可复核性的发现，不确定作者动机，也不评价患者治疗效果。
