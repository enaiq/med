# 跨刊图版、独立外验与效应归属：七案原件复跑索引

1. **肾上腺皮质癌：63/63 原始芯片字节相同，GEO 样本登录号交集为0。** GSE90713 与 GSE143383 各63芯片；Yang 等分别用作发现和“独立”外验。芯片完整字节、仪器文件标识与强度块三个对照各为63/63；另外3,906个跨库非对应配对构成阴性检验。[复算报告](../../round-56/acc-provenance/report-zh.md) · [原始 GEO 档案之一](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90713) · [另一档案](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143383)
2. **乳腺癌 MRI：两种机构和年份叙述，共享三幅病例图、16项准确率和四图的288个可比点。** 郭等稿件写国内本院2021–2023年的178人；Sutton 等写纽约机构2006–2011年的178人。四图同条件最大差0.8个百分点；另12个错配条件的最小平均差6.881个百分点。[主报告](../../round-69/breast-mri-cohort-output-reuse/report-zh.md) · [曲线复算](../../round-69/breast-mri-four-curves/report-zh.md) · [国内原PDF pp.100–102](http://www.diagnoschina.com/upload_file//240910/1725929951727.pdf#page=2) · [Sutton 作者稿](https://escholarship.org/content/qt7870681j/qt7870681j.pdf#page=12)
3. **结直肠腺体分割：同刊 GlaS 与 CRAG 两个图注下面，28/28格逐位对应。** 同位 r＝.932648–.997182；84个同列错行对照最高 r=.551675。结果包含四幅底层组织图和24幅分割结果，图注将它们归入不同基准。[复算报告](../../round-98/glas-crag/report-zh.md) · [中北大学学报原刊](https://cjournal.hep.com.cn/1673-3193/CN/PDF/10.62756/jnuc.issn.1673-3193.2024.07.0016#page=8)
4. **腹膜假黏液瘤：同一组织区域分别标为腹膜和阑尾。** Guo 等图4A/B跨标签区域在出版PDF和期刊JPEG分别得 **152／126** 个几何内点、亮度相关 **.9814／.9788**。PDF 图4A/C有3内点；另对照同为腹膜的2011/2012图版有792内点。[复算报告](../../round-58/pmp-provenance/report-zh.md) · [World Journal of Gastroenterology 原刊图4](https://www.wjgnet.com/1007-9327/full/v17/i30/3531.htm)
5. **黑色素细胞病理：三刊九个对应面板、24个数据分组数、6个图像质量数和16个诊断结果数。** 三文载同一上海三中心、同一入组窗、711人及981张玻片。复跑以图版位置、出版PDF与数字表对应为主；固定裁剪的探索性亮度相关范围为 .49654–.99192。[复算报告](../../round-70/melanocytic-three-publications/report-zh.md) · [石等原刊](https://pmc.ncbi.nlm.nih.gov/articles/PMC9927722/) · [Bian 刊版](https://journal.uthm.edu.my/index.php/jscdm/article/download/18105/7349/101374#page=7) · [Nasir、Setiawan 刊版](https://journal.unpacti.ac.id/index.php/JSCE/article/download/2697/1413#page=8)
6. **脑肿瘤 MRI：两家国内期刊的80个表格数、8条训练曲线和30格主图对应。** 两稿首作者相同，共同主图的30格相关 .8902–.9985，60个错行对照最高 .5829。原研究还分别给出三类肿瘤的 Figshare 母集与带无肿瘤组的多源公开目录。[复算报告](../../round-99/meningioma-mri/report-zh.md) · [《传感器技术与应用》](https://doi.org/10.12677/jsta.2025.133021) · [《河北大学学报（自然科学版）》](https://doi.org/10.3969/j.issn.1000-1565.2025.04.008)
7. **痴呆亮光干预：森林图八个效应在唯一置换中逐行回配。** 《护理学杂志》图1原排0/8；枚举40,320个排列后唯一一个达8/8，同时满足效应、区间与权重。原试验两年到访最多16/10，纳入行写49/45；移去该行，合并SMD 0.403（.025–.782）变为0.375（−.096–.845）。[复算报告](../../round-57/dementia-light-meta/report-zh.md) · [《护理学杂志》刊版图1](https://hlxzz.tjh.com.cn/hlxzz/article/pdf/20251210#page=3)

## 工作流：由刊载对象推到结论层

[Casey Handmer 公开自述](https://science.caseyhandmer.com/alzheimers/) 将候选筛查、原件逐图核对、图像变换及同类对照分开；2026年12月追加同篇及跨篇图、表格和原刊数字复核。本索引沿用该顺序，再分别记录三层：**对象身份**（字节或几何）；**刊载归属**（图注、机构、时间、试验分析集）；**对推论的影响**（实际外验是否共享、森林图或结局能否复得、敏感性是否跨界）。身份成立和关于临床或模型可信度的推论各自依赖不同证据。应优先处理三个层面同时可检查的案件，其次把纯图文修订和模型假设问题转入各自队列。

本次在固定仓库提交对八个结果文件重新运行原有核查程序并逐字节比较，**8/8 与已发表结果文件相同**。其中乳腺 MRI 主表和曲线为两份结果；曲线复跑从郭文 PDF重新提取，Sutton 侧使用冻结的绘图坐标，主表复跑直接读双方原始发布文件。亮光案另通过12个来源件和主森林图的原嵌图锚。若只复核此索引，运行 `python3 verify_index.py` 会读取固定提交的8个公开聚合文件；已有仓库时可指定 `--repo-dir PATH`。程序分别验证文件与 Git 对象摘要，再做跨案断言；原件级复算入口与来源在各案目录。见 [清单](evidence-manifest.json) 和 [索引输出](results.json)。

## 范围

这是对七个既有案的独立复跑，不把旧发现计为新案，也不估计任何期刊或领域的发生率。证据强度来自同一材料跨标签的约束与正负对照；配准、聚合一致及文献传播都不单独判定原始成因或个人意图。本索引不公布病例图或身份数据。用于筛查的随机数确定性与发现发表数据来源是两类问题；本索引未作论文随机种子发现的声明。
