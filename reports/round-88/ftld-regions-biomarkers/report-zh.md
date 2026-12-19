# 痴呆脑组织复核：热图来源、跨脑区供者和分析分母

1. **阿尔茨海默病热图将 69 个分析列标为一个八份肝细胞的归档。**复旦团队 Jin 等的[原版补图 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC10205980.1/Data_Sheet_1.PDF#page=1)每个表达行及两个注释带画出 **213 列：86 AD、127 对照**；[正文](https://doi.org/10.3389/fnmol.2023.1152279)为 **212 列：87 AD、125 对照**。粉色 **GSE44580** 对应 **20 AD、49 对照**；[该正式归档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44580)有 **8 条人肝细胞培养表达记录**。正文列出的脑组织 [GSE48350](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48350) 的额上回记录为 **21 AD、48 对照**，也是 69 条。另一归档 [GSE5281](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5281) 的补图与官方额上回均为 **23 AD、11 对照**，正文写 **23 AD、10 对照**。
2. **同一 Jin 研究的候选筛除与一种 ROC 验证涉及同组 230 位供者的不同脑区。**方法先用 [GSE44768 小脑](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44768) 筛除候选，再以 [GSE44770 前额叶](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44770) 报 DCN/RGS1 的 AUC **.8595/.8675**，组合 **.869**。两档共有 **230 个档案数字供者键、0 个 GSM**，归属[同一多脑区母档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44772)。以整个候选筛除档为排除参照，前额叶归档剩余的新供者数是 **0**。[原刊图 5](https://www.frontiersin.org/journals/molecular-neuroscience/articles/10.3389/fnmol.2023.1152279/full#F5)。
3. **额颞叶变性 PYGM 图 1H 的 56 个统计观测对应 27 个公开供者键。**厦门大学 Cao 等图注的 **15 突变、24 散发、17 对照**为三个脑区的芯片数，具有公开键的供者分别为 **6、10、11**。正式 PYGM 探针 205577_at 复得图版均值和 Tukey 星号；供者等权后，散发／突变相对对照的 **P 从约 .000001/.000133 变为 .000879/.005531**，额叶单独为 **.00654/.01218**。同文补图 S2G 的 GYS1 比较，芯片层 **.04406/.04871**、供者层 **.04639/.09219**。[Cao 原刊图 1H](https://pmc.ncbi.nlm.nih.gov/articles/PMC12910249/#alz71202-fig-0001)；[补图 S2G](https://pmc-oa-opendata.s3.amazonaws.com/PMC12910249.1/ALZ-22-e71202-s003.pdf#page=2)；[GSE13162](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13162)。
4. **《检验医学》三项 Aβ42 相关随公开数据处理口径而变。**侯等摘要所印 SNAP25、SYT1、SLC12A5 Pearson r 是 **−.354、−.283、−.310**，均列 P<.05。按刊文指明的公开颞下皮层档、55 份生化值完整组织、三条注释探针及归档原值，分别得到 **r=−.23854、−.29186、−.24748**，相应 **P=.07946、.03061、.06850**。对 Aβ42 取 log₂ 后，三项 P 为 **.01580、.00989、.03341**。[境内原刊摘要](https://www.shjyyx.com/CN/abstract/abstract9399.shtml)；[GSE106241](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106241)。

## 逐项复核

**Jin 补图与样本。**从 PDF 第 1 页底端原点计的 y=692 和 704 两行，以同一个 x 坐标连接 Geo/Type 色带的矢量矩形。四个分类的完整账：

| 正文来源 | 正文 AD / 对照 | 补图来源 | 补图 AD / 对照 |
|---|---:|---|---:|
| GSE131617 | 19 / 52 | GSE131617 | 19 / 52 |
| GSE48350 | 21 / 48 | GSE44580 | 20 / 49 |
| GSE5281 | 23 / 10 | GSE5281 | 23 / 11 |
| GSE84422 | 24 / 15 | GSE84422 | 24 / 15 |
| 合计 | 87 / 125 | 合计 | 86 / 127 |

官方 GSE48350 与 GSE5281 为 GPL570；[GSE131617](https://www.ncbi.nlm.nih.gov/gds?LinkName=bioproject_gds&from_uid=544416) 为同厂商 Exon 1.0 ST 的 GPL5175/GPL5188，[GSE84422](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84422) 列 GPL96/GPL97/GPL570。同厂商与同一阵列型号分开引用。母档三组织标题去掉各自脑区后缀，两两同为 230 个共有数字键、0 共有 GSM，符合官方跨组织配套设计。Jin 把小脑用于特征候选筛除，与模型拟合是不同环节；这里的复核不涉及它另报的 GSE33000 ROC。

**Cao 统计单位。**图 1H 原 PDF 第 7 页的三柱读数约 **6.7964、7.9037、7.7653**，与归档公开探针均值 **6.82307、7.93471、7.78000** 最大差 **.0311**。极端组均未改变方向，分层和供者等权运算的幅度按下表报告。

| 口径 | 对照 / 散发 / 突变 n | PYGM Tukey P：散发 / 突变 |
|---|---:|---:|
| 图版全部芯片 | 17 / 24 / 15 | ≈.000001 / .000133 |
| 供者等权平均 | 11 / 10 / 6 | .000879 / .005531 |
| 额叶单独 | 8 / 10 / 6 | .00654 / .01218 |
| 小脑单独 | 7 / 6 / 4 | .000295 / .02936 |
| 海马单独 | 2 / 8 / 5 | .08904 / .19696 |

[原 Chen-Plotkin 等人脑研究](https://pubmed.ncbi.nlm.nih.gov/18223198/)列原研究 17 位病例，其中 7 带 GRN 变异，另 11 对照。本包的 6/10/11 指当前 GEO 有可复核标题键的供者。PYGB、PYGL 在所列两种单位的对照均为阴性；补图所列 GYS1 差异随单位而变。

**《检验医学》境内原刊的 Aβ42 参照复算。**[侯玉丽等，10.3969/j.issn.1673-8640.2022.07.013](https://www.shjyyx.com/CN/abstract/abstract9399.shtml)刊 SNAP25、SYT1、SLC12A5 与 Aβ42 的 Pearson r 为 **−.354、−.283、−.310**，并列 P<.05。用该文指明的颞下皮层 [GSE106241](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106241)，取生化值完整的 **55/60** 份和各基因在矩阵中唯一的 [GPL24170](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL24170) 正式注释探针：

| 基因 | 期刊 r | 矩阵与生化原值 Pearson r / P | 矩阵原值对 log₂ Aβ42 r / P |
|---|---:|---:|---:|
| SNAP25 | −.354 | −.238540 / .079458 | −.324059 / .015795 |
| SYT1 | −.283 | −.291860 / .030611 | −.345018 / .009889 |
| SLC12A5 | −.310 | −.247484 / .068502 | −.287350 / .033405 |

追加两个对数表达方案、秩相关以及病理分层详见 JSON。四种 Pearson 口径保持方向，精确值和阈值因口径而变。全部 60 份原表达的 Braak 0–VI 独立七组 ANOVA 对 SNAP25、SYT1、PVALB 给 P=.08051、.07092、.32348，其他基因及变换分列。[原始归档研究](https://doi.org/10.1016/j.nbd.2018.12.009)。

## 可重复核对

[正式原件](source-links.json) · [复算程序](verify-audit.py) · [聚合输出](audit-results.json) · [既往证据](prior-checks.md)。

    OPENBLAS_NUM_THREADS=1 python3 verify-audit.py --cache .inputs
    sha256sum -c SHA256SUMS

离线运行加 --offline 并指向已准备的缓存目录。依赖 Python ≥3.11、curl、NumPy、SciPy、PyMuPDF、lxml。来源清单中动态期刊 HTML 的校验值是本次快照，复算程序另核对文章的精确数字。公开包只有汇总，个体键不写入结果。

## 解释边界

GSE44772 三组织同一研究、GSE13162 的原采集脑区早有公开披露。本报告新增的是针对特定下游图版、筛选／验证阶段、统计量与供者单位的闭合。Jin 补图的错误归档标签和分母不能证明输入肝组织，GSE48350 相同总列数也不能指定具体记录。共享供者的不同脑区表达不是同一芯片；这里不估计 ROC 性能膨胀。Cao 的公开人脑结果不外推至其其他实验，海马对照只有 2 个，供者聚合亦受脑区缺测构成影响。侯等的精确变换及入组衔接仍需作者提供；四种候选处理不等同原模型。既往公开索引搜索见清单。上述证据不判断作者意图，也不作临床诊断或处置。
