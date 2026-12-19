# Zhao 等脑龄差研究：OASIS 队列、基准统计与公开训练入口复核

## 核实结果

1. **“健康训练与测试”附表的 OASIS 行复现了含 100 名阿尔茨海默病受试者的官方全队列。** 表 S1 的 416 人、男 160／女 256、平均年龄 52.7 岁、年龄总体 SD 25.05 年，逐项复现 OASIS-1 的全部 416 个唯一 MR1 首次访视。该组包含 100 人 CDR>0，官方资料将这 100 人归为很轻至中度阿尔茨海默病；年龄为 18–96 岁。表 S1 的年龄范围 18–94 岁与去掉这 100 人的对照口径相同，该口径共有 316 人、119 男／197 女，年龄 45.09±23.86 岁。原文把五站共 2,011 人归为健康人群。
2. **表 S1 合计行与五站明细给出两套年龄及性别统计。** 各站样本量合计 2,011，年龄按人数加权为 **45.2475 岁**，合并 SD 为 **21.0946–21.1055 年**；合计行刊为 **37.12±12.34 岁**。站点性别栏加总 **862／1,147**，合计行列 **1,016／985**。
3. **两张脑龄基准表有四处判定系数越过同向量上界。** 按同一真实年龄、同一预测年龄与同权重报告标准 (R^2) 和 Pearson (r) 时，印成 **(r=0.91)** 的 (r^2) 上界为 **0.837225**。表 1 的基线、基线＋站点两行刊 (R^2=0.88,0.87)，表 S2 的 MAE 与 MAE＋KL 两行均刊 (R^2=0.88)；各自的刊值下界为 **0.875 或 0.865**。
4. **AD 诊断正文和图 S4 给出不同的指标与离散度。** 正文写五折 **accuracy 0.79±0.28**；图 S4 图例是五折平均 ROC **AUC 0.79±0.04**，五折 AUC 为 **0.75、0.82、0.84、0.73、0.80**。从图中五值重算，总体 SD 为 0.04167；纳入所有显示舍入后，总体与样本 SD 分别至多 0.04631、0.05177。
5. **公开命令把性别对抗损失权重置为 0，并将输入首条同时送入训练池和留出池。** 文章所链接的 GitHub 历史快照含 59 行示例，原切分函数实跑为 42／6／13 行，训练集与验证集恰共享输入首条；五站规模合成复算为 1,407／206／400 行，训练集与测试集恰共享输入首条。固定公开命令的站点权重为 1，性别权重 (1-1=0)。

## 原始来源

- Zhao X 等，*Regulatory Genomic Circuitry of Brain Age by Integrative Functional Genomic Analyses*，GPB 23(5), qzaf064，[DOI](https://doi.org/10.1093/gpbjnl/qzaf064)，[终版 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12996886.1/PMC12996886.1.xml)，[终版 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12996886.1/PMC12996886.1.pdf)，第 3–5、11–12 页；[期刊附表附件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12996886.1/qzaf064_supplementary_data.zip)，其中 `Table S1.xlsx` B3:B8、D3:D8、F3:G8；`Table S2.xlsx` B3:D5；`Figure S4.pdf` 第 1 页图例；`Figure S1.pdf` 双对抗模块示意。
- 原研究引文 [24]：Marcus 等，[OASIS-1 原文](https://doi.org/10.1162/jocn.2007.19.9.1498)；华盛顿大学 [OASIS-1 官方分发页](https://sites.wustl.edu/oasisbrains/home/oasis-1/)、[官方原始工作簿](https://sites.wustl.edu/oasisbrains/files/2024/04/oasis_cross-sectional-5708aa0a98d82080.xlsx)、[官方资料说明](https://sites.wustl.edu/oasisbrains/files/2024/03/oasis_cross-sectional_facts-bcc7a002dfb104f4.pdf)（第 1–2 页、表 2；按 CDR 定义的临床组）。
- 论文链接 [GitHub](https://github.com/ZhaoXM-Lab/BrainAgepredict)；当时可见的冻结版本 [`922c859`（2025-03-18）](https://github.com/ZhaoXM-Lab/BrainAgepredict/tree/922c8591709ff9658cdff294f51eb2e8110b10af) 与 [`0373e4c`（2026-06-16 UTC）](https://github.com/ZhaoXM-Lab/BrainAgepredict/tree/0373e4cf2d7200a246087ba56c04b1ed8b4ff3f8)。共同的 27 份文件字节相同，快照间唯一变化为移除 `SACN/data/example.csv`。论文还列 [BioCode BT007788](https://ngdc.cncb.ac.cn/biocode/tool/BT007788)；该条目公开发布接口在复查时返回空列表，源码结论锁定上述 GitHub 快照。
- GWAS 旁证：[GCST90558034](https://www.ebi.ac.uk/gwas/studies/GCST90558034) 与 [官方机器可读登记](https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90558034) 的发现队列为 35,702，吻合论文 GWAS 结果段；质控段的 38,702 与其 3,000 人微调加 35,702 人预测的流程相加一致。

## 复算与对照

### 1. 用受试者、而非扫描次数作 OASIS 分母

官方工作簿按 `OAS1_…_MR[访视序号]` 提取匿名受试者键。公开表中 436 个访视行覆盖 416 个唯一受试者。选择 MR1，每个键恰出现一次。病例分类采取发行方的 `CDR>0`，官方资料表 2 同时列出 70 名 CDR=0.5、28 名 CDR=1、2 名 CDR=2。

| 分析口径 | 记录数 | 男／女 | 平均年龄 | 年龄总体 SD | 年龄界限 | CDR>0 |
|---|---:|---:|---:|---:|---|---:|
| GPB 表 S1 的 OASIS 行 | 416 | 160／256 | 52.7 | 25.05 | 18–94 | — |
| 官方 OASIS-1 全部首次 MR1 | 416 | 160／256 | 52.701923 | 25.052015 | 18–96 | 100 |
| MR1 的 CDR=0 或空白 | 316 | 119／197 | 45.088608 | 23.858067 | 18–94 | 0 |
| MR1 仅年龄≤94 | 415 | 160／255 | 52.597590 | 24.991748 | 18–94 | 99 |
| 保留重复访视的全工作簿 | 436 | 168／268 | 51.357798 | 25.240866 | 18–96 | 100 |

`CDR=0 或空白` 对照含 135 个显式 0 和 181 个空白；这是按元数据排除 CDR>0 的对照口径，诊断属性以原发行方定义为准。总体 SD 使用分母 416；同批样本 SD 为 25.082180。年龄范围则为第六个独立核对字段。

### 2. 表 S1 五站整体必须保留分组矩

用刊载各站 (n_i,\mu_i,s_i) 得总体均值 (\bar x=\sum_i n_i\mu_i/N)。以各站 (s_i) 当样本 SD，整体方差为 ([\sum_i(n_i-1)s_i^2+\sum_i n_i(\mu_i-\bar x)^2]/(N-1))；若站点值为总体 SD，则按各站人数及总体分母计算。用五站年龄原印刷位数构造舍入区间，整体均值区间是 **45.23320–45.26182**。把各站内部年龄方差悉数设为 0，且容许印刷位数舍入，单用各站均值的组间差异便给出总体 SD **至少 12.74400**，合计行 12.34 的半单位舍入上界为 12.345。表 S1 的 IXI 性别格为 250／311，计 561 对 563；五个站点各自的两列合计缺 2 人，合计行两列计 2,001。

### 3. 对同一向量的 PCC／判定系数关系

记 ((y_i,\hat y_i)) 为同一有限有效配对，令 (s_y,s_{\hat y}) 为按同权重计算的总体标准差，(r=\mathrm{corr}(y,\hat y))。展开 (R^2=1-\sum(y_i-\hat y_i)^2/\sum(y_i-\bar y)^2)：

```text
R² = r² − (s_pred / s_y − r)² − ((mean_pred − mean_y) / s_y)²
```

表 1 明标测试集；两表其余十行的舍入区间具备与此必要条件相容的数值。表 1 的 “ACN baseline” 与表 S2 的 “Encoder + L1 loss + KL loss” 复现同一三元组 **4.09／0.88／0.91**，四行对应三组不同三元组。两组人工向量分别给出单向量相合的 (0.91,0.82) 与 (0.94,0.88)；前者的 PCC 搭配后者的 (R^2) 可造出同型正检出，说明换向量亦可解释见到的值。若两列实为同权重的跨折均值，所需的 PCC 折间 SD 至少为 **0.19436**（(R^2) 显示 0.88）或 **0.16666**（显示 0.87），来自 (E[R^2]\le E[r^2]=(E[r])^2+\mathrm{Var}(r))。

### 4. 图 S4 与公开 AD 示例的算法边界

图 S4 的 5 个 AUC 点平均 0.788、总体 SD 0.04167、样本 SD 0.04658。复算枚举 (2^5=32) 个每折独立舍入端点，取 SD 最大值。图上灰色带为 ROC 网格上逐点 TPR 的折间 SD，折级 AUC 的 SD 另见图例。准确率需指定阈值并以该阈值分类；对应的五折准确率及阈值在此图中没有列示。

[作者 AD 样例脚本第 20–42 行](https://github.com/ZhaoXM-Lab/BrainAgepredict/blob/922c8591709ff9658cdff294f51eb2e8110b10af/SACN/disorder_clssification.py#L20-L42) 先用所有特征和标签计算一次 `GridSearchCV`，再把这一组参数用于各报告折的 ROC。按该顺序，评估折标签进入参数选择；嵌套外折应在每个外折训练集内独立调参。[脚本入口](https://github.com/ZhaoXM-Lab/BrainAgepredict/blob/922c8591709ff9658cdff294f51eb2e8110b10af/SACN/disorder_clssification.py#L95-L102) 请求 10 折，期刊图为 5 折。以上定位公开入口；图的实际运行参数需要折清单、标签和输出日志。

### 5. 公开训练与微调入口

- [主切分第 19–29、69–76 行](https://github.com/ZhaoXM-Lab/BrainAgepredict/blob/922c8591709ff9658cdff294f51eb2e8110b10af/SACN/main.py#L19-L29)：训练池、留出池先分别用 `csv_object[0:1]` 初始化，再加入各 Scanner 正式切分的样本。以完整且可切分的数据为输入，首行必在两个池各存一份，真切分还存一份，故三个最终数据文件合计为 (N+2) 行。记录核查先重放 59 行示例，再以刊载五站人数各视为一个 Scanner 合成 2,011 个唯一输入 ID；只去掉两次预加首行是对照，两组均恢复训练、验证、测试三者交集为 0。正式训练 MRI 清单可进一步查受试者级重叠。
- [CLI 第 128 行](https://github.com/ZhaoXM-Lab/BrainAgepredict/blob/922c8591709ff9658cdff294f51eb2e8110b10af/SACN/main.py#L124-L128) 固定 `DOMAIN_L=1`；[损失第 44–61 行](https://github.com/ZhaoXM-Lab/BrainAgepredict/blob/922c8591709ff9658cdff294f51eb2e8110b10af/SACN/train_c.py#L44-L61) 设性别系数为 `1-DOMAIN_L`。直接执行冻结源码终端函数，用标量有限损失作对照：性别损失增加 3 时，公开 ACN 总损失增量 0，权重改为 0.5 时增量 1.5；默认时站点损失增加 4，ACN 总损失增量 4。默认权重下性别损失的直接梯度为零；分支前向仍可消耗 dropout 的随机状态。这一复算指向权重，未把两种运行的模型曲线当作相同。
- [模型公开测试函数第 237–249 行](https://github.com/ZhaoXM-Lab/BrainAgepredict/blob/922c8591709ff9658cdff294f51eb2e8110b10af/SACN/train_c.py#L237-L249) 在计算每图 MAE 时把另一个浮点误差作为 `np.mean` 的第二位置参数；在独立有限浮点输入上重放，该参数作为 axis 触发 `TypeError`。
- [UKB 微调第 44–58、221–229 行](https://github.com/ZhaoXM-Lab/BrainAgepredict/blob/922c8591709ff9658cdff294f51eb2e8110b10af/SACN/fune_tune.py#L44-L58) 的固定切片按 3,000 行得到 **2,400／300／300**（80%／10%／10%），入口 150 epochs；论文是 **2,100／300／600**（70%／10%／20%）与 100 epochs。公开验证记录的 Scanner 列另取自测试切片，而图片路径、性别和年龄来自验证切片。实际研究名单及排序仍待作者原始清单。

## 运行与查证范围

```bash
python -m pip install openpyxl numpy pandas scikit-learn
python verify.py > rerun.json
# 或预先下载并按 results.json 中五个受校验文件名保存：
python verify.py --source-dir /path/to/inputs > rerun.json
```

[`results.json`](results.json) 汇总每个计数、出版表格配对、对照与来源 SHA-256；患者键、年龄个体值及图像路径均留在官方分发端。检索记录见 [`prior-checks.json`](prior-checks.json)。

[遗传分析附录](mr-addendum-zh.md)另核对图 3 的 95% 区间标注、工具变量数量及异质性计算。

[逐岁图谱附录](age-figure-addendum-zh.md)另从图 1B 两面板重建出 1,905 人；粉色年龄谱更接近排除 CDR>0 后的 OASIS 参照，可作为制图前可能筛选的线索。

## 解释边界

OASIS 的精确对应定位了表 S1 人数、性别、年龄均值和 SD 的公开来源指纹；它本身无法识别真正送进训练、验证或测试的病例。表 S1 若按整个源队列描述而实际训练有筛选，作者运行用的清单可区分两者。指标不变量以相同向量、相同权重和标准 (R^2) 为条件；不同病例、折聚合、输出头、校准或指标定义需分别说明。ROC 和阈值准确率各自是不同统计量。公开代码与论文报告运行的对应关系需用冻结权重、启动参数及评估日志确认。本案证实公开来源、汇总和运行入口之间的具体矛盾，不对研究者动机作判断，也不由此推定全部 GWAS 或遗传因果结果失效。
