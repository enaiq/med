# 尤文肉瘤表达图谱：一套临床芯片在多档、外验和转移汇总中的复现

## 核查事实

1. **Cui 等图7–8标为独立外验的 GEO 母档含全部62个训练登录项。** 训练档 GSE17674 为44份患者来源芯片、18份普通肌肉对照；外验所列 GSE17679 的117列由同一44份临床原始 CEL 各出现两次、11条细胞系芯片和同一18份普通肌肉对照组成。44对临床 CEL 解压后完整 SHA-256 一一相同。原刊将外验组描述为99份患者样本，图8标注 ITGAE AUC 0.953、ITGB7 AUC 0.974。[Cui 等原刊 PDF，第2页 Methods 与第9页图7、图8](https://pmc-oa-opendata.s3.amazonaws.com/PMC13789465.1/PMC13789465.1.pdf#page=2)；[GEO 母档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17679)。
2. **《中华医学杂志》的 NEU1 分析两次列入同一普通肌肉对照，44与87为组织列计数。** 论文公开摘要列 GSE17674 的44份 ES 组织＋18份正常组织、GSE17679 的87份 ES 组织＋18份正常组织。按文中87列取自母档88条临床列的口径，87列覆盖同一44份临床原始 CEL，至少43个登录项就是44列档中的同一项；全取母档18份对照时，对照登录项为同一18个。[刘斌峰、高延征，原刊目录](https://cs.medjournals.cn/cn/toc/62608)；[原刊中英摘要](https://pubmed.ncbi.nlm.nih.gov/37926573/)。
3. **同三档在《Life》转移荟萃形成15次记录，对应至多7份原始转移芯片。** 原刊表1分列 GSE12102、GSE17618、GSE17674 的转移数7、4、4；三档来源的7份可选转移完整 CEL 各自一一相同。因此，共37次转移阵列记录对应至多29份原始测量，按其余四档均独立计算。原刊还列 GSE12102 的13份原发并将另一组称为复发肿瘤；该来源的公开登记把17条 REL 归为**原发肿瘤取样后的复发结局**，另列13条原发肿瘤后 NED 与7条实际转移取样。[《Life》原刊第3页表1及方法](https://pmc-oa-opendata.s3.amazonaws.com/PMC13302273.1/PMC13302273.1.pdf#page=3)；[GSE12102 原登记](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12102)；[Scotlandi 源研究](https://pubmed.ncbi.nlm.nih.gov/19307502/)。
4. **兰州大学团队原刊把18份公共骨骼肌写作肉瘤患者癌旁。** Deng 等对 GSE17674 与 GSE17679 两段均如此标注；原档18条复算关系逐一链接至两个外来普通肌源档：GSE6798 13条，GSE3526 5条。两档合并使用时，共用的是同一批18份对照。[Deng 等原刊第2页 Methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC6876326.1/PMC6876326.1.pdf#page=2)；[GSE6798](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6798)；[GSE3526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3526)。

## 底本和交叉验证

A、B、P、X 在下文分别指 [GSE17618](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17618)、[GSE17674](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17674)、[GSE17679](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17679)、[GSE12102](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12102)。Savola 等源作者的 [原刊第2页 Methods §2.1–2.3](https://research.cs.aalto.fi/pml/online-papers/savola11.pdf#page=2) 已把临床肿瘤按两种参照分析，比较对象分别是11条肿瘤细胞系芯片和18条普通骨骼肌芯片。GEO 母子关系为公开设计；本轮将同一测量在这些下游使用中的流向与可复算分母连接起来。

| 比对对象 | 正式档案读数 | 独立可核证据 |
|---|---|---|
| A 对 B：临床芯片 | A 为44临床＋11细胞系；B 为44临床＋18普通骨骼肌 | 44/44同码 CEL 解压逐字节哈希相同；错位44×43＝1,892次中相同0次。同一44条原登记原发32、转移7、复发5；源诊断32 Ewing、10 PNET、2 Askin。 |
| P 母档与 A、B | 117列＝88临床列＋11细胞系列＋18普通骨骼肌列 | P 为 A/B 的 GEO 登录项并集；序列矩阵各54,675行，A全部55列及B全部62列在P中按列完全相同。A与B同一临床原始芯片按不同背景组处理后，可表现为两个不同的归一化列。 |
| X 对 A/B 临床原阵列 | X 的37条公开来源均可作代码候选比对 | 36/37对完整 CEL 相同：7/7转移，17/17原发后REL，12/13原发后NED；1条源代码相同但原 CEL 内容不同，保留为另一原始测量。X 的错位1,591组中相同0次。 |
| 普通肌对照 | B矩阵的公开补述关系逐条指向原档，13＋5 | GSE6798 为骨骼肌研究；GSE3526 为正常供者死后器官组织图谱。普通肌来源分组与肿瘤患者取材的登记分开。 |
| 结构对照：COG | [GSE63155](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63155) 与 [GSE63156](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63156) 的并集为 [GSE63157](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63157) 的85个登录项 | 两个子档登录项交集为0。用相同流程可以识别真正互斥的登录项集合；此对照的证据层次为登录项。 |

## 下游图表与影响

- **Cui 等（中国日照、锦州团队，《Healthcare Informatics Research》）。** 原刊第2页第1节指明训练/外验与分母，第9页的 [图7、图8](https://pmc-oa-opendata.s3.amazonaws.com/PMC13789465.1/PMC13789465.1.pdf#page=9) 分别为表达与ROC图。按其所列两个完整来源，外验来源的新增临床原阵列、对照原记录均为0。独立外验的证据等级因此取决于补列真正互斥的输入。 
- **《中华医学杂志》（河南团队）与兰州大学团队。** NEU1 的两次档内组织差异证据建立在高度重合的样本来源上；18条外部普通肌肉列用于组间比较。Deng 等的癌旁归属与登记不同，即便同一个普通肌对照多次分析合法，标为患者配对癌旁也对应另一种设计。报告保留不同于表达两档的 ICGC 生存分析与细胞系功能研究。
- **Li 等（浙江团队，《OncoTargets and Therapy》）。** 同篇 [图1A/C 与 B/D 原图](https://pmc-oa-opendata.s3.amazonaws.com/PMC6549663.1/OTT-12-4153-g0001.jpg) 对应 X 的428个和 A 的298个差异表达结果，图1C 的内嵌数据档号写成 GSE12012，与图注及正文 GSE12102 对应的数字次序不同；[原刊第4页图1](https://pmc-oa-opendata.s3.amazonaws.com/PMC6549663.1/PMC6549663.1.pdf#page=4) 及正文明确两来源。两档可用的7份转移原测量全部相同，X 的原发中至少29份原测量也存在于 A 原档。两组 DEG 数差属下游结果，训练样本互斥是另一个问题。
- **《Life》的随机效应荟萃。** 原刊摘要称七套独立表达研究，表1列入 A、B、X；仅这三档的15次转移表列在原始测量层最多是7份，37−15＋7＝29。跨档重复影响样本量与研究间独立性表述。表1的13对17分组恰与源档原发 NED/REL 数相符；若按该规则选样，原发组同时受取样事件和随访结局筛选。报告按原始来源读数，保留重新指定选择及模型的空间。
- **Wang 等另有 COG 外测。** [原刊 PDF 第2页 §2.1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13125098.1/PMC13125098.1.pdf#page=2) 明示合并 A/B 训练；两档44＋44条临床记录在原测量层落回44。该原刊另外列出两个 COG 外部验证档，其中两个 COG 档登录项相互分开。

## 复验与排重

1. [来源清单](sources.json) 固定 NCBI GEO 系列矩阵、原登记、正式原刊图版与 PDF/XML 的下载地址和 SHA-256。[核查范围](registered-scope.md) 列分母、原始定义和校验。执行下列命令重取公开底本、解压 CEL 并复现 [聚合结果](results.json)。
   
       python -m pip install numpy Pillow
       python verify.py --cache ./ewing-cache --out recomputed.json

2. 在本地计算每条 CEL 解压后从首字节至尾字节的 SHA-256；同码只是候选，哈希相同才认作原始测量相同。A/B 与 X 采用错位反对照；不同归一值与同一底本作为加工对照。报告仅发布聚合与来源定位。
3. [既有披露索引](prior-checks.json) 包括目标 DOI 的公开更正关联、PubPeer、撤稿库、Blacklight 和 Metascience Observatory，以及源研究本来明示的复用。检索窗口为2026年12月19日。核查新增内容为逐 CEL 实测、原对照外链和对应下游统计分母。 

[补核：原刊图 1 的两个面板对应同一批七份转移芯片](../ewing-lineage-figure1/report-zh.md)。

## 解释边界

同一完整 CEL 只确定同一原始芯片文件，对生物学机制、临床预测性能或作者动机不作推断。GEO 历史 ESFT 诊断名称、采样状态、后续结局和当前分类各有独立含义；父档与子档的公开组织方式本身正常。Cui 等未随档刊出逐列分析清单，实际输入若另有筛选或外部文件，独立性仍需对应具体登录项与原测量核对；本文也不重算其 AUC。国内 NEU1 原刊用公开摘要取证，87列判断附同源临床列口径，并不判断其他独立试验或生存队列。Li 等图1及《Life》表1的边界来自公开可用来源和文章描述，真实入模列表需要作者确认；29是按固定来源可证的上限，并非供者总数或重新荟萃的显著性结论。公开搜索覆盖可检索披露，不能替代编辑调查或保证全网首报。
