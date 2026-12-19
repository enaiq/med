# 蕈样肉芽肿原刊核查：754 与 764、健康对照来处、CD103 多重比较

1. **原文写 754 个差异蛋白，指定补表和 iProX 定量矩阵均给出同一组 764 个。** 中山大学肿瘤防治中心主办的 *Cancer Communications* 原文把 754 指向 Table S4。S4 按蛋白登录号组有 764 个唯一项，全部 BH q<.05。iProX 的 11 个健康对照、4 个早期及 10 个进展期样本列按原补充方法得到 1,439 个完整测量的蛋白组；log₂、单因素 ANOVA 和 BH 得到 764 个，与 S4 的登录号集合完全相同。S4 对应图1A三组，炎症对照对应另外的比较。[原刊 PDF，第558–559页](https://pmc-oa-opendata.s3.amazonaws.com/PMC9198347.1/PMC9198347.1.pdf#page=1)；[正式补表，S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC9198347.1/CAC2-42-558-s004.xlsx)；[iProX 定量矩阵](https://download.iprox.cn/IPX0002635000/IPX0002635001/Allprotein_idenfications.xlsx)。
2. **补充方法把健康组织写为包皮环切；出版补表与 iProX 同列 11 份来自四肢、躯干、颈或面的发现对照。** 两版本发现组均标 *skin surgery*，部位为四肢 6、躯干 3、颈 1、面 1，性别栏为女 8、男 3。验证组单列 9 份，部位栏均为 *prepuce*，性别栏为女 4、男 5。发现组病例在刊表全归 MF，档案保留 MF 12、GMF 1、SS 1 三个原标签。[补充方法 §1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9198347.1/CAC2-42-558-s003.docx)；[刊表 S1–S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC9198347.1/CAC2-42-558-s004.xlsx)；[iProX 原上传样本表](https://download.iprox.cn/IPX0002635000/IPX0002635001/AllSample_information.xlsx)。
3. **《中华皮肤科杂志》CD103 计数的总体 P=.042 可复现，同一误差项的两项 Tukey P 为 .03537 和 .14946。** 原摘要按 HMF 对经典型、HMF 对嗜毛囊型顺序报告 P<.001、P=.005；由相同 8/20/8 人、均数和标准差得到 P=.03537、.14946。第二项跨过 .05。作为同篇对照，经典型斑片和斑块的 CD103/CD45RO 比值重算 P=.01263，按原精度印为 .013。[原刊双语摘要](https://cs.medjournals.cn/article/doi/full/10.35541/cjd.20250389)。

## 证据链

**Leng 等，DOI 10.1002/cac2.12266。** [ProteomeXchange 记录 PXD022798](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD022798) 链接 [iProX 项目 IPX0002635000](https://www.iprox.cn/page/project.html?id=IPX0002635000)；其中 31 个分样本 DIA 运行（发现对照 11、早期 4、进展期 10、炎症 6）与 10 个 DDA 分级运行分别计数。处理后矩阵的列 B:L、M:P、Q:Z 为图1A三组，AA:AF 为炎症对照。B:Z 按组计有信号的登录号组为 3827、3693、4380，三组交集 3483、并集 4456，与[补图 S1C](https://pmc-oa-opendata.s3.amazonaws.com/PMC9198347.1/CAC2-42-558-s007.png)和图注一致。检测集合以“组内至少一列有数值”计，ANOVA 集合以“三组25列齐备”计。

S4 第5–768行、B:I 列，簇 1–8 依次为 35、267、140、188、3、47、27、57 个。完整案例 log₂ 三组比较重现了全部 764 个显著登录号组；按未变换线性值比较也得到 764 的总数，但与 S4 交集仅 716，若把炎症作为第四组则有 835 项、交集 725。两种对照用于定位可重现的具体统计对象。

刊表 S2 与 iProX Supplementary Table 1-2 的 C、F、G 列为性别、来处、部位；发现阶段与验证阶段分开。两版病例表分别为 S1 与 Supplementary Table 1-1，F 为 Classification、G 为早/晚期。以实验阶段、早/晚期和局部编号在内存对齐，输出仅含汇总。GMF 和 SS 保持档案字面代码；MF 与 Sézary syndrome 在项目引用的 [WHO–EORTC 2018 分类表](https://doi.org/10.1182/blood-2018-11-881268)中分列。两个异标均在进展期；除了分类列，参与核对的 10 个字段各有 14/14 条相符。固定 1,439 个测试，去掉档案标为 SS 的列得到 765 项，其中 739 项与原集合相交；同时去掉档案标为 GMF 与 SS 的两列得到 697 项，其中 679 项相交。这是按档案标签做的敏感性检查。验证组的部位与性别两字段保留原样，供原团队厘清术式和编码。国内15中心诊断登记[原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13505667/#ref10)引用了这项研究，此处仅核原研究。

**黎等，DOI 10.35541/cjd.20250389。**

| 公开摘要比较 | 原刊 P | 由公布均值、SD 和 n 重算 Tukey P |
| --- | ---: | ---: |
| CD103 计数：HMF 对经典型 | <.001 | .035373 |
| CD103 计数：HMF 对嗜毛囊型 | .005 | .149462 |
| CD103/CD45RO：HMF 对经典型 | .002 | .020088 |
| CD103/CD45RO：HMF 对嗜毛囊型 | <.001 | .008092 |
| CD103/CD45RO：经典型斑片对斑块 | .013 | .012630 |

患者级三组普通 ANOVA 复算的计数 F(2,33)=3.499277、P=.041855，与摘要 3.50/.042 同精度；Tukey–Kramer 由该误差均方及学生化极差分布计算。在均值及SD的 ±.005 舍入区间下，两项计数对比仍得到相近结果，范围见 JSON。计数 Welch 二组 P 为 .000478 和 .034139，作为不同检验的对照；摘要指定 Tukey。

## 原图核验与复现

[邱等《中华医学杂志》原刊图2及图注](https://cs.medjournals.cn/article/doi/full/10.3760/cma.j.cn112137-20250731-01927)提供同视野放大对照：B（×40）和 C（×200）共见表皮下方细胞团和角质层走向，图注 C 仅描述所见。两窗经几何配准有 39/40 内点，局部高通相关 .721，同图其它九对的内点为 0；Leng 图1中 PDF 原图与档案网页 JPG 的四个同窗对照保留 28–45 个内点。图像复核的几何及高通量值见 JSON。同块组织、邻切片、同视野放大和互斥标签分别判断。

依赖 Python 3、numpy、scipy、lxml、openpyxl、Pillow、opencv-python-headless、PyMuPDF。下载与离线结果对照：

~~~sh
python verify.py --cache-dir ./source-cache --out ./round65.json
python verify.py --cache-dir ./source-cache --offline --out ./recheck.json
cmp ./round65.json ./recheck.json
~~~

[sources.json](sources.json) 给出下载地址、源定位及 SHA‑256；[results.json](results.json) 给出汇总及原图坐标；[prior-checks.json](prior-checks.json) 保存公开评论、勘误、Blacklight 和 Observatory 的 DOI 排重及阳性校验。图窗坐标以原文件左上角为 (0,0)。仓库仅载聚合统计、坐标及程序。

## 边界与说明

上述证据分别指向原文计数、对照取材文件、档案与出版版的分类归属以及摘要的检验口径，不证明病例的最终诊断、数据伪造或主观动机。发现和验证的独立性、实际采集部位与疾病编码有待源台账确认。CD103 使用公开摘要汇总复算；原样本值、图和分析日志可以区分原统计单位与转写差异。排重覆盖公开索引与保存快照，部分国内 DOI 的 Crossref 接口无记录；它不能保证穷尽未索引或非公开讨论。
