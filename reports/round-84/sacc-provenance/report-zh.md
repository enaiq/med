# R84｜涎腺腺样囊性癌：两套表达队列中的同一芯片、移植瘤外验与刊载编号

## 查证结果

1. **GSE88804 与 GSE153002 共享 20 份逐字节相同的原始 CEL：13 份人手术瘤组织、7 份正常涎腺。** 两套归档使用不同的 GSM，20 对的 gzip 容器各有不同。两套人手术瘤和正常涎腺合计 57 个入库记录，按 CEL 计为 37 份不同测量：肿瘤 43→30、正常 14→7。两套发布矩阵的 33,297 个共同探针组中，去除各档共同基底后，20 对仍全部互为最近邻。
2. **两篇下游原刊把两个归档合并分析。** 侯等的 [DLGAP5 论文，图1A–E](https://doi.org/10.62347/XDTQ6840) 将两套表达数据分别筛选、合并去批次、再取结果交集；严等 [NUF2 论文，图1和图3B](https://doi.org/10.3892/ol.2026.15467) 明列 13 瘤＋7 正常与 30 瘤＋7 正常，合并归一后用图3B验证 NUF2。按原 CEL 计，全部 7 个正常样本与 13 个手术瘤样本各进入两个原始档案。在同一份公开处理矩阵重演这些重复权重，每 CEL 计一次与计两次相比，DLGAP5 的标准误从 0.1791 变为 0.1321，NUF2 从 0.1531 变为 0.1160。
3. **山大国内原刊的 mRNA 验证资源为 12 人的 12 对组织。** 郝红等在[《山东大学耳鼻喉眼学报》](https://ebhyxbwk.njournal.sdu.edu.cn/CN/10.6040/j.issn.1673-3770.0.2022.278)指定 GSE36820、GSE88804 作发现，GSE59702 作验证，刊载 6/10 个 mRNA 基因表达升高。GSE36820 的 11 份肿瘤全为人源鼠移植物；GSE59702 的 GPL6244 子档 GSE59701 提供 12 对肿瘤/同一患者正常组织。固定这些配对后，配对 t 检验及两侧精确符号翻转各复得相同的 6/10；各自按 10 个候选作 BH 校正后为 3/10（DTL、ANLN、BUB1B）。
4. **NUF2 外验图的来源和图轴使用两种单位。** 严等图3C标注纵轴 log₂(TPM+1)，指定 GSE36820 为验证来源；GEO 原档用 GPL570 芯片，肿瘤臂 11 份人源鼠移植物、正常臂 3 份人正常涎腺。按 GPL570 注释取 NUF2 探针 223381_at，33/33 个跨组排序对方向一致，精确双侧 Mann–Whitney P=0.0054945，对应图中 P<0.01。
5. **同仁医院 PRAME 论文的方法和结果给了两个指向不同材料的编号。** [Clinical and Translational Medicine，§2.15、§3.1、图1A–B](https://doi.org/10.1002/ctm2.70787) 方法写 GSE57901，结果写 GSE59701；前者是酿酒酵母转录因子 ChIP-exo，后者是人涎腺肿瘤 mRNA 芯片。图1B 画出 GSE88804 的 7 份人手术瘤、7 份正常涎腺，14/14 的原始 CEL 在 GSE153002 有逐字节相同的副本。源档另含 6 份手术瘤和 2 份异种移植物。固定同一 PRAME 探针，图示 7、其余 6 和全 13 份手术瘤相对同一组 7 份正常组织的探针均值差分别为 +3.4654、+3.4951、+3.4791 芯片对数单位。

## 证据路径与原刊用途

| 定位 | 原始资料 | 核查对象 |
| --- | --- | --- |
| 两套基准 | [GSE88804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE88804) · [原 CEL](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE88nnn/GSE88804/suppl/GSE88804_RAW.tar)；[GSE153002](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153002) · [原 CEL](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153002/suppl/GSE153002_RAW.tar) | 按原站分类分别读 CEL，保留 22×37 聚合及原始和表达矩阵匹配 |
| 合并筛基因 | [侯等出版社原 PDF](https://e-century.us/files/ajcr/16/2/ajcr0169084.pdf)、[PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC13000147/)；[严等出版原 PDF](https://www.spandidos-publications.com/10.3892/ol.2026.15467/download)、[原图3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12853080.1/ol-31-03-15467-g02.jpg) | 侯：GEO 数据获取及图1C、E；严：ACC dataset、Statistical analysis、图3B/C |
| 病例配对及组织来源 | [GSE59702](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59702)、[GPL6244 mRNA 子档 GSE59701](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59701)、[GPL8786 miRNA 子档 GSE59700](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59700)、[GSE36820](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36820) | 父档写明同一组病例做两个平台；各 24 条的子档 GSM 互斥且并集精确等于父档 48 条；mRNA 标题可按融合状态和 biological replicate 恢复 12 对；GSE36820 的 source 字段标出小鼠宿主 |
| PRAME | [Wiley 论文](https://onlinelibrary.wiley.com/doi/10.1002/ctm2.70787)、[正式 PDF，物理第5页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13521806.1/PMC13521806.1.pdf)、[正式 Fig.1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13521806.1/CTM2-16-e70787-g005.webp)、[GSE57901](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57901) | §2.15、§3.1；用图1B 横轴与原矩阵列位置对应；图注确认 microarrays |
| 跨论文使用 | [Kalisipudi 等 Cureus 2024，方法及图1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10961157/)；[Yang 等 Exp Mol Med 图5e、f](https://www.nature.com/articles/s12276-025-01600-3) | Cureus 分别写 9+7、30+7、8+3，交集 339 上调、643 下调；Yang 分库比较组织表达，PLIN2 在两套矩阵的手术瘤方向均为降低 |
| 国内补充对照 | [《上海口腔医学》公开摘要](https://shkqyx.magtechjournal.com/CN/abstract/abstract9027.shtml) | 记载 GSE59701、GSE88804 和诊断 ROC，界定两个 GPL6244 资源在国内基因筛选中的用途 |

Cureus 的两套 GPL6244 合计名义 39 个肿瘤材料和 14 个正常记录。在所写 9 个 GSE88804 肿瘤材料取自该档 15 个肿瘤记录时，其中至少 7 个、至多 9 个与 GSE153002 的 CEL 相同；14 个正常记录对应 7 次独特测量。第三个档 GSE36820 正式登记为 GPL570，正文印作 GPL571；所写的 8 个肿瘤记录取自 11 个移植瘤记录。

## 方法、敏感性与复跑

1. 对两套官方 tar 的全部 CEL 成员分别解开 gzip，比对完整 CEL 的 SHA-256；解压前容器摘要和组织标签作对照。GSE88804 的 2 份移植瘤归入严匹配阴性；GSE153002 另有 17 份手术瘤。全档 59 条记录包含 39 份不同 CEL，其中 2 份移植瘤。
2. 各自预处理的两个 GPL6244 矩阵，配对向量原始 Pearson 为 0.998205–0.998427。逐探针减去各档样本中位数后，匹配对的最小/中位/最大 Pearson 为 0.883269/0.922775/0.971622；其余配对最大 0.856965。共 814 个比较，20 对互为最近邻。
3. 重复计权反事实：固定 GSE153002 的公开预处理值，对 20 份确有跨档副本的数组各复写一次。17 份新增手术瘤与同 7 份正常构成另一项敏感性检查。

| 探针（GPL6244） | 重复计权 43+14：均值差 / Welch SE | 每 CEL 一次 30+7：均值差 / Welch SE | 新增肿瘤 17+同7正常：均值差 |
|---|---:|---:|---:|
| DLGAP5 7979307 | +1.9409 / 0.1321 | +2.0381 / 0.1791 | +2.2840 |
| NUF2 7906930 | +1.9589 / 0.1160 | +2.0826 / 0.1531 | +2.3956 |
| PLIN2 8160297 | −1.2769 / 0.0780 | −1.2169 / 0.0969 | −1.0652 |
| PRAME 8074856 | +3.3629 / 0.1232 | +3.3262 / 0.1668 | +3.2335 |

4. 严等验证：GSE36820 全 11＋3 组，NUF2 双侧精确 P=2/C(14,3)=0.0054945055；连续性校正的渐近值 0.0127313643，两者给出 1% 阈值的计算口径对照。郝等：12 对组织做配对 t、Wilcoxon 及枚举 2¹² 个符号翻转，并列非配对 Welch 作参照。两侧 t/精确翻转均复得摘要六基因；Wilcoxon 的 TOP2A P=0.07715，该口径得五个。
5. [verify-audit.py](verify-audit.py)、[audit-results.json](audit-results.json)、[入口清单](source-links.json)。可运行 `OPENBLAS_NUM_THREADS=1 python3 verify-audit.py --cache ./sources > fresh-results.json` 下载官方输入；已有源文件加 `--offline`。用 `cmp audit-results.json fresh-results.json` 和 `sha256sum -c SHA256SUMS` 回放与校验；图证在所列官方链接。发布范围为聚合量和输入路径，图中列位置与配对键限于本地计算。

## 先例与局限

[先例检索](prior-checks.md)区分公开 GEO 谱系、后续论文用途和本次新增的字节对数、原图子集与重复计权反事实。相同 CEL 表明同一次测量，不能判定提交或论文处理中各自的意图。侯等公开了去批次和筛选路线，缺少逐列清单；反事实未重跑其差异基因清单、临床分期或实验。严等明列两个档的分母；同期实验与 TIMER 跨癌结果不在本次范围。Cureus 的实际九个肿瘤材料无法由公开方法锁定，故为范围。PRAME 两编号的相似性支持录入换位解释；同源 14 份并不表示该研究把 GSE153002 用于验证。图轴发现指向单位和处理说明；显著性复得并不证明采用同一具体图形转化。郝等与正式摘要对照，未取得完整分析表及程序；BH 是敏感性口径。这些证据不用于判定故意，也不用于临床诊断。
