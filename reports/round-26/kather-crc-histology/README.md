# 第 26 轮｜结直肠癌病理切块基准：指标顺位、病例分母与独立复算

1. **同一国内原刊的比较顺位和表格数值相反。**《电子学报》DT-DPath 第 2.2.2 节称 BreakHis 的 F1 94.70% 优于 ImmunoDiff 94.79%；表 2 复算差值为 **−0.09 个百分点**，精确率差值为 **−0.10 个百分点**，准确率差值为 **+0.04 个百分点**。同一节给 NCT 的 ImmunoDiff、UNI 准确率分别为 **98.97%、96.80%**，表 2 分别为 **98.47%、98.80%**；相对 DT-DPath 99.33%，优势分别为 **0.36 / 0.86**、**2.53 / 0.53** 个百分点（正文 / 表 2）。[国内原刊][domestic]
2. **同一消融配置四指标各差 1.00 个百分点。**BreakHis 同时使用重要性采样和 TDCA：表 3 的准确率、精确率、召回率、F1 分别为 **94.85 / 94.67 / 94.85 / 94.70%**，第 2.2.3 节为 **93.85 / 93.67 / 93.85 / 93.70%**。相对同一基线，准确率增幅为 **3.62 / 2.62** 个百分点（表 / 正文）。[国内原刊][domestic-mirror]
3. **病理阶段解释和公开标签对应不同的测量对象。**第 2.1.1 节把 NCT、BreakHis、PCam 合称从癌前至远处扩散的演进时序；表 1 列明三个分类任务为 **九类组织、八种乳腺组织学亚型、淋巴结切块二分类**。NCT 将原发及转移来源的结直肠癌上皮置于同一 TUM 类；PCam 阳性对应前哨淋巴结切块中心区域的肿瘤像素。第 2.2.4 节比较的是**扩散模型去噪时间步**。[原刊][domestic] · [Kather 源论文][plos] · [BreakHis][breakhis] · [PCam][pcam] · [NCI 分期口径][nci]
4. **七千切块的源论文与源仓储写出两个受试者分母：25 和 50。**Kather 的 PLOS Medicine 摘要为 CRC-VAL-HE-7K 的 **7,180 切块、25 名 CRC 患者**，方法为 **25 张全切片**；同作者 Zenodo 发布实例将同名 ZIP 描述为 **7,180 切块、50 名患者**。PLOS 补图 S6 与补表 S8 的另一个“25”是把切块随机分成 **25 个子集**。原档与 PathMNIST 测试分区的九类切块数逐类相等。[PLOS 正文及补件][plos] · [Zenodo 原档][zen] · [PathMNIST][med]
5. **正控复得原源 TCGA 调整和未调整 HR；冻结阈值上有 62 人。**对 PLOS 提供的 TCGA 工作簿和 v0.2 冻结权重，调整模型使用 **483 完全例、99 事件**，复得 **HR 1.98544，95% CI 1.26545–3.11507，P=0.002841**；未调整模型使用 **500 例、106 事件**，复得 **HR 2.11581，95% CI 1.38455–3.23328，P=0.000533**。代码的高组定义为 **≥8.347**，在调整模型中取高组 **276 人**；按严格 **>8.347** 的审计对照改为 **214 人**，调整 HR **2.18886**。[PLOS 结果与图 5][plos] · [冻结代码][rscore] · [复算结果](tcga-results.json)

## 1. 国内原刊：同一测试口径的量化对照

赵赫阳、陈如豪、罗一恺、张鹏、王文剑，《动态时序引导的病理图像分类扩散模型》，《电子学报》54(4):1705–1718，DOI [10.12263/DZXB.20251079][domestic]；[办刊机构为中国电子学会][journal]。本次对照《电子学报》中文网页、其英文入口的原中文正文和出版社镜像。表 1 训练／测试计数为 NCT **70,000／15,000**、BreakHis **5,537／1,186**、PCam **262,144／32,768**；均为图像／切块计数。DT-DPath 的 NCT **99.33%** 对应本文 NCT 15,000 切块；Kather 原刊的 **94.3%** 对应另档 CRC-VAL-HE-7K 7,180 切块，属于不同模型、不同测试集。

| 部位 | 原刊两处数值 | 复算 |
|---|---|---|
| 表 2／第 2.2.2 节，BreakHis F1 | DT-DPath 94.70，ImmunoDiff 94.79，叙述判断前者更优 | 后者高 0.09 个百分点 |
| 表 2，BreakHis PREC／ACC | DT-DPath 94.67／94.85，ImmunoDiff 94.77／94.81 | DT-DPath 精确率低 0.10，准确率高 0.04 个百分点 |
| 表 2／第 2.2.2 节，NCT ImmunoDiff | 表 98.47，正文 98.97 | DT-DPath 99.33 的两种差值为 0.86／0.36 |
| 表 2／第 2.2.2 节，NCT UNI | 表 98.80，正文 96.80 | DT-DPath 99.33 的两种差值为 0.53／2.53 |
| 表 2／第 2.2.2 节，PCam 正控 | DT-DPath 99.45／99.32／99.31／99.32 对 HGPT 99.05／99.01／98.97／98.99 | 四差值 +0.40／+0.31／+0.34／+0.33，与正文一致 |

使用表 1 的固定分母，另检验单次、按切块合并的准确率网格：BreakHis 基线 **1,082/1,186=91.23103%** 对应 91.23%；紧邻 91.66 的整数比例是 **91.65261%、91.73693%**，紧邻 93.55 的是 **93.50759%、93.59191%**。94.85 有一个截断解 **1,125/1,186=94.85666%**；常规四舍五入为 94.86%。按同一检查，NCT 与 PCam 的表 3 各四项准确率均有常规四舍五入的整数解。数值输入与计算见 [published-cells.csv](published-cells.csv)、[verify-dtdpath.py](verify-dtdpath.py)、[dtdpath-results.json](dtdpath-results.json)。

原刊参考文献 30 的 [ImmunoDiff 预印本 v1][immuno] 研究肺癌免疫治疗应答，病例输入包括 CT 与临床资料；表 2 的病理切块数字放在 DT-DPath 的实验语境核对，参考文献本身是模型来源。区分用于组织分类的图像素材、病理分期与时间上的患者内随访：NCT 九类包含脂肪、背景、碎片、淋巴细胞、黏液、肌层、正常结肠黏膜、基质和肿瘤上皮；BreakHis 四种良性及四种恶性分法定义的是组织学类别；PCam 原发布的标签聚焦 **96×96** 切块中心 **32×32**，原始切片来自乳腺前哨淋巴结。NCI 将区域结节 **N** 与远处转移 **M** 分列。

## 2. 源档版本与原生图像排误

[PLOS 方法][plos]：训练源 NCT-CRC-HE-100K 来自 **86 张** NCT 生物样本库及 UMM 病理档案切片；外验源在 NCT 生物样本库列为 DACHS 组织。摘要和结果说明训练／外验患者不同。Zenodo 也声明外验患者组与训练源分离，所写外验患者数为 50。MedMNIST v2 的 PathMNIST 方法把测试源称为另一临床中心；样本库是保管来源，临床招募或取材中心需要另一层标识。这里分别记录患者、切片、取材／保存机构和图像枚举。

| 公开文件／划分 | 切块数 | 核查结果 |
|---|---:|---|
| Zenodo NCT-CRC-HE-100K 标准化版／非标准化版 | 100,000／100,000 | 九类数量完全相同；目录文件名交集 0 |
| Zenodo CRC-VAL-HE-7K | 7,180 | ADI 1338、BACK 847、DEB 339、LYM 634、MUC 1035、MUS 592、NORM 741、STR 421、TUM 1233 |
| [2016 Kather Texture 原档][old] | 5,000 | 八类各 625，作为前身对照 |
| [PathMNIST 28×28 官方 NPZ][npz] | 89,996／10,004／7,180 | 全部解码像素 SHA-256 核查，三组内各图像均独特，跨组交集 0；训练加验证和外验分别逐类闭合两个原档 |

四个 TIFF ZIP 用 HTTP Range 读取 ZIP64 目录，比较 basename 和（CRC32、解压字节数）；CRC-VAL 与另三档的相同字节候选均为 0。其余目录找到两对 CRC+大小相同项：非标准化包内 DEB/LYM、跨版本 DEB/TUM。直接取这四份原件，每对原 TIFF 与解码 RGB 的 SHA-256 均各有两个值，作为短校验值碰撞的负对照。PathMNIST 原 NPZ 全档 205,615,438 字节，MD5 与官方客户端一致。脚本仅输出类别和聚合值。[ZIP 复核](archives-results.json) · [NPZ 复核](pathmnist-results.json)

[PLOS 图 2B 原 PNG][fig2] 直接标 94.3%，SHA-256 `c1b3acad37897f2faa032ae67f4e45ba0e41feaa0942de2f5de7bc7ba8e3033f`；[S6][s6] 和 [S8][s8] 描述的是 25 个任意切块子集上的分布摘要。已发表的继承口径亦分两路：一项 [2023 后续方法研究][control25] 采用 **25 张** NCT 库切片定义；[V7-DiVA][control50] 采用 **50 名** 患者，同时明确切块级模型验证与 WSI 级模型验证分别评估。Kather 临床预后外验的 **409 名 DACHS 人员**又是另一个统计角色，与 7,180 切块的分类测试分开。

## 3. 预后正控与复跑

原文引用的 [v0.2 发布][tag] 会从五类冻结分数构建深度间质评分，协变量为 UICC 分期（线性，1–4）、性别和按十年计的年龄。本次用 Efron 处理并列事件，并报告 Wald 检验；完全例子集中的 62 人恰好位于冻结阈值。把分期改为分类变量的敏感性对照为 **HR 2.02958［1.29188–3.18853］，P=0.00213**。Github v0.2 分析文件清单包含 TCGA 工作簿和两个 R 脚本；应用脚本为 DACHS 分析另调用 `DACHS_MEASUREMENTS.xlsx`。独立复算报告的是原始 **TCGA** 分析及两个敏感性选项。

从本目录运行：

```sh
python verify-dtdpath.py
python verify-archives.py
python verify-pathmnist.py
python verify-tcga.py
python verify-prior.py
```

归档脚本需 Pillow，TCGA 需 numpy、scipy、openpyxl；NPZ 读取约 206 MB。固定档案、源节表位置与原创性检索见 [sources.md](sources.md)。文件内统计与摘要使用公开资料，原病例级行和病理图像留在源发布处。

[domestic]: https://www.ejournal.org.cn/cn/article/doi/10.12263/DZXB.20251079
[domestic-mirror]: https://dzxua.publish.founderss.cn/cn/article/doi/10.12263/DZXB.20251079
[journal]: https://ejournal.org.cn/cn/aboutus/21563
[breakhis]: https://pubmed.ncbi.nlm.nih.gov/26540668/
[pcam]: https://github.com/basveeling/pcam/blob/master/README.md
[nci]: https://www.cancer.gov/types/breast/stages/tnm-staging-system
[plos]: https://journals.plos.org/plosmedicine/article?id=10.1371/journal.pmed.1002730
[fig2]: https://journals.plos.org/plosmedicine/article/figure/image?id=10.1371%2Fjournal.pmed.1002730.g002&size=large
[s6]: https://doi.org/10.1371/journal.pmed.1002730.s006
[s8]: https://doi.org/10.1371/journal.pmed.1002730.s014
[zen]: https://zenodo.org/records/1214456
[old]: https://zenodo.org/records/53169
[med]: https://www.nature.com/articles/s41597-022-01721-8
[npz]: https://zenodo.org/records/10519652/files/pathmnist.npz?download=1
[immuno]: https://arxiv.org/html/2505.23675v1
[tag]: https://github.com/jnkather/deep-stroma-histology/tree/v0.2
[rscore]: https://github.com/jnkather/deep-stroma-histology/blob/97b5448/SCORE_APPLY_v1.R
[control25]: https://pmc.ncbi.nlm.nih.gov/articles/PMC10517936/
[control50]: https://doi.org/10.1186/s12967-026-08794-8

## 证据边界

- 单次切块准确率网格以同次、同分母及常规舍入为前提；多运行均值、不同纳入集、按类或按患者聚合均可能离开该网格。解释表文差异需要冻结预测、汇总规则和实验日志。引用的比较器亦可能经当地适配。
- 完全相同的 TIFF 或 NPZ 像素检测不覆盖同片不同位置、相邻切片、不同染色处理或任何图像变换。相同保存来源、文件命名和类别总数不能单独确认受试者重叠或中心独立性；25／50 的病例分母需由源方清单或更正对齐。
- 本轮复算不从组织切块分类推断患者纵向进展，也不把 TCGA 开发队列的 HR 当作 DACHS 的独立复算。已核的是公开版本间的数值、标签和端点对应关系，无法据此判定作者动机或学术不端。
