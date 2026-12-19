# 多系统萎缩（MSA）：诊断阈值、尸检脑库和年龄复核

## 核查发现

1. **瑞金医院主办期刊的 Taha 等补表 S2 将 PD 组 UPDRS 写为 12.6±1.0，所列范围为 0–5。** 按同一列的观测范围，均值上限为 5。该表共有 **153 人**，总性别格仍写 **58 男、51 女**，与补表 S1 的 **109 人**合计完全一致；S2 三组性别格加总为 **101 男、49 女**，其中对照组表头列 54 人、性别格合计 51 人。[期刊补表 S1–S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC10026428.1/40035_2023_346_MOESM1_ESM.docx)；[主办方说明](https://qk.sjtu.edu.cn/en/journal/11377)。
2. **同刊补表 S5 印 MSA 对健康对照的敏感度 99.9%。** 该模型所在补表 S1 有 30 名 MSA、32 名对照；补件把敏感度定义在 ROC 最佳阈值。按一次阈值、每人等权，30 个阳性对象中全对为 **100.0%**，错一例为 **96.7%**。即使分母放宽到整张 S1 的 109 人，错一例的上界仍为 **99.083%**，低于能舍入成 99.9% 的 99.85%。[期刊正文新标记分析](https://pmc.ncbi.nlm.nih.gov/articles/PMC10026428/pdf/#page=3)；[附录 Statistical analyses 与表 S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC10026428.1/40035_2023_346_MOESM1_ESM.docx)。
3. **Piras 脑库原刊表 1A 的对照年龄为 69.6±6.5 岁，官方 GSE199258 的 19 名对照为 70.895±7.203 岁。** 用存档年龄重做等方差 t 检验，三组 P 分别为 **.757136、.255374、.718228**，均对应原表 .757/.255/.718。正文的队列 1 段写 **19 病例、10 对照**，表 1A 和存档给 **19、19**；统计段对性别和脑库来源各有一对相反的队列标注。[原刊第 3–4 页](https://pmc.ncbi.nlm.nih.gov/articles/PMC7268362/pdf/)；[GSE199258](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199258)。
4. **台州团队 Chen 等同一尸检脑样本的年龄单项 AUC 为 .941973，论文六项表达 AUC 为 .662–.791。** 官方 GSE199715 中的 11 例临床 MSA-C 与 47 名对照共形成 **517** 个跨组比较，年龄较轻方向累计 **487** 个比较分（平局计半）。MSA-C 的 56–73 岁年龄范围只覆盖 **3/47** 对照；组均值相差 **20.62 岁**。原队列研究把年龄用于协变量，后续重用的图 3 按单个表达项绘 ROC。[Chen 原刊表 1、图 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10784378/)；[GSE199715](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199715)；[Piras 数据分析段](https://pmc.ncbi.nlm.nih.gov/articles/PMC7268362/pdf/#page=3)。

## 源表和对照

### 国内刊：同一份补表中的数值边界

Taha 等称新增模型使用前一研究剩余样本，并合并原发现组与原验证组供再测；这套敏感度展示属于新的模型。补材料另说明 500 次 bootstrap 用于 AUC 置信区间。表 S5 的 99.9% 位于新增模型的“Control vs. MSA / Sensitivity”，该行 AUC .993。上述阈值界限由整数计数推出，样本以患者为单位，和 AUC 的排名计算是不同问题。[附录 Materials and Methods、补表 S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC10026428.1/40035_2023_346_MOESM1_ESM.docx)。

| 出版附表 | 标题总人数 | 表中性别总格 | 分组性别合计 |
|---|---:|---|---|
| S1 磷酸化指标子集 | 109 | 58/51 | 58/51 |
| S2 总 tau 子集 | 153 | 58/51 | 101/49 |

年龄加总也是可用来校准同一补件的检验。S1、S2 用各组表头人数加权分别是 **65.804、66.555** 岁，而两张总栏为 **66.8、67.1** 岁；S3 同法为 **67.038** 岁，和出版的 **67.0** 能用一位小数舍入解释。附表脚注标记均值/标准差，年龄有效人数宜与分析原件同报。正文中 tau 测定列 54、51、41；S2 表头为 54、51、48，按测定集与标题纳入集作为两个原记录保留。[Taha 正文第 3 页](https://pmc.ncbi.nlm.nih.gov/articles/PMC10026428/pdf/#page=3)；[补表 S1–S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC10026428.1/40035_2023_346_MOESM1_ESM.docx)。

### 尸检脑：年龄指纹、来源和病理层级

| Piras 表 1A 比较 | GEO 年龄重算 t | GEO 年龄重算 P | 发表 P |
|---|---:|---:|---:|
| 全体 MSA / 对照 | −0.311607 | .757136 | .757 |
| MSA-P / 对照 | −1.167836 | .255374 | .255 |
| MSA-C / 对照 | +0.365501 | .718228 | .718 |

三比较共用同 19 名对照。用印刷的对照均值和标准差替换存档值时，整体 t 的方向转正；另外两比较的 P 也移出发表显示值。GEO 队列 1 的亚利桑那和澳大利亚脑库分别为 **9/9**、**10/10**（病例/对照）；队列 2 来自单一伦敦脑库。原文 p3 将「仅 C2 调性别、仅 C1 调来源」和随后的相反句并列，发布公式/设计矩阵即可定位实际分析。表 1B 明示质控前 48 MSA、排除一例 MSA-P 后 47；GEO 确为后者，说明相邻的不同计数可有明确说明。论文同时明载 C1 的 6 病例与 6 对照供细胞测量子集，质控后 4/5；这是同一供者池的另一次测量，非独立第三队列。[Piras 原刊第 3–5 页](https://pmc.ncbi.nlm.nih.gov/articles/PMC7268362/pdf/)；[C1 存档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199258)；[C2 存档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199715)。

Chen 等的病例是**临床**亚型。原档所列 11 临床 MSA-C 中，病理字段为 9 例 OPCA、2 例混合；36 临床 MSA-P 中另有 6 例病理 OPCA。两种字段各有归属。对台州文的同组死亡后间隔变量，原始元数据等方差 t 的 P 为 **.742101**，复现其表 1 的 .742，作为来源同一性的交叉校准。年龄 AUC 按原样本两两排序，不训练模型。附程序另给 C1 澳大利亚同脑库临床 MSA-C 5 例、对照 10 例的相同年龄排序作对照（固定年轻方向 AUC=.350）；其独立病例、不同年龄支持和不同测量条件分别保留。[Chen 原刊表 1](https://www.frontiersin.org/journals/neuroscience/articles/10.3389/fnins.2023.1269996/full#T1)；[GSE199715](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199715)。

Chen 原刊图 1B 的 MSA 列为 MEmagenta −.39、MEgrey +.32，正文把 magenta 和 grey 合并为 4640 个候选后，与指定集合得到 61 个交集；正规 WGCNA 文档把默认 grey 保留给未分组基因。这是核查候选集合来源的另一个锚点。[期刊原图 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC10784378.1/fnins-17-1269996-g0001.jpg)；[WGCNA 官方参考文档](https://cran.r-project.org/web/packages/WGCNA/refman/WGCNA.html)。


**标记方向的反向校准。** Piras 的正式补表 S6 也报出 Chen 图 3 的两个表达方向：STEAP3 在 C1/C2 的 log₂FC 为 **+1.779/+1.242**，FTH1 为 **−0.641/−0.999**；两队列合并校正后的 P 为 **.00166、.01837**。这是原研究的调整后表达比较，且其中 C1 是另一采样队列；它与同一队列的诊断 AUC 是两种证据。[Piras 原补表 S6，第 72、426 行](https://pmc-oa-opendata.s3.amazonaws.com/PMC7268362.1/40478_2020_950_MOESM2_ESM.xlsx)。

## 可复验入口

- `sources.json` 列正式文件定位、下载字节和 SHA-256；`prior-checks.json` 记录具体检索及索引覆盖；`registered-scope.md` 固定队列边界。
- `python verify.py --cache-dir /path/to/cache --out /path/to/recomputed.json`。需要 Python 3.9+、SciPy、openpyxl 和 Poppler 的 `pdftotext`；原件已齐时可加 `--offline`。输出和 `results.json` 按字段对读，只含聚合。

## 证据边界与补证

- Taha 的范围/均值与性别合计需核原表。敏感度算术只约束一次阈值、无权重的分母；平滑 ROC、跨折平均、另作插值或不同分母可给其他数字。最有用的补件是该阈值的聚合混淆矩阵及方法。标记物的初期结果不用于临床处理建议。
- Piras 的 2022 公开存档是用来核算历史发表数值的具体版本。在三组 t 检验复现的同时，尚不能从原文判断全部生成脚本或年龄字段的修订历程；样本数与协变量标法宜由设计矩阵及版本说明澄清。
- Chen 的年龄 AUC 只是同一尸检抽样的对照，不能替代诊断模型，也不能据此判定六项指标都是年龄代理。病理类型、临床分型和采样条件各自保留；如作者改用自定义颜色或特意纳入未归类基因，应说明该集合规则及去除它后的敏感性。病例代码、逐人年龄和逐人记录均未重发。
- 公共查重结果受站点和索引范围限制。以上事实对应报告和分析口径，不能据此判断作者动机。
