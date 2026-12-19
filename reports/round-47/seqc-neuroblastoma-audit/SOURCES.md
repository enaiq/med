# 来源与复查

| 所取对象 | 发布入口 | 复核位置 |
|---|---|---|
| Kocak 649 神经母细胞瘤阵列 | [GSE45547](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE45547) | Series Matrix，GPL16876，临床字段、`!Sample_description`、每样本补件链接 |
| SEQC 498 微阵列 | [GSE49710](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE49710) | Series Matrix，源样本名、两结局和 249/249 标签；每样本 Agilent Feature Extraction 公开附件 |
| 同组 RNA 原档与再处理 | [GSE49711](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE49711)；[GSE62564](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62564) | Series Matrix 临床元数据和源键；再处理说明 |
| Henrich 训练支路 | [GSE73517](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73517) | 105 个 GEO 附件路径中的末端物理子阵列码；INSS 分期字段 |
| 物种对照 | [GSE16475](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE16475)；[GSE16476](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE16476)；[GSE85047](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85047) | GEO 样本单位、物种、平台及矩阵输入摘要 |
| 探针注释 | [GPL16876](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL16876) | GEO 平台 GPL16876 注释的 GeneSymbol 栏 |
| 天津队列模型 | [He E 等，Scientific Reports](https://doi.org/10.1038/s41598-023-35401-3) | §Results, §Data acquisition and processing、图2、图8；6 档合并亚型和 643→493 分类 |
| 南京合并模型 | [Chen 等，Frontiers in Immunology](https://doi.org/10.3389/fimmu.2022.1016683) | 摘要、Data collection and preprocessing、图4A；图6的三基因 ROC |
| 郑州四基因生存评分 | [Fu 等，Discover Oncology](https://doi.org/10.1007/s12672-025-02414-5) · [PDF](https://link.springer.com/content/pdf/10.1007/s12672-025-02414-5.pdf) | §2.1、§3 的 PFS 句（PDF 第9页）、图5（第11页）和图6 |
| 暨南大学／天津 TLS 模型 | [Liu 等，PeerJ](https://pmc.ncbi.nlm.nih.gov/articles/PMC12292307/) | 方法、图2的模型选择、图3G–L结果段与图注、图4临床 ROC |
| AME 肿瘤原刊组织和分层对照 | [Gao 等，Translational Cancer Research](https://doi.org/10.21037/tcr-24-14) | Methods, Table 1 对应 GSE85047 与 GSE73517 |
| 境内主办期刊、明确披露同人正控 | [He X 等，Cancer Communications](https://doi.org/10.1002/cac2.12016) | §2.1，摘要的 2120 是跨来源样本列总数；正式文明确两档同 498 人 |
| 平台及其他预测历史 | [SEQC 技术原论文](https://doi.org/10.1186/s13059-014-0523-y)；[HetEnc](https://doi.org/10.1186/s12864-019-5997-2)；[Tranchevent 等，表5](https://doi.org/10.1186/s12920-019-0628-y) | 样本来源、按人划分、多平台和 Maris／Versteeg 独立面板对照 |

Fu 期刊 PDF 的所取版本 SHA-256：`c201ce7d2e69b32bc4100f5af731a5d10b481404acbded669e9df7b59f6a5a08`；图5来自该文件第11页的 1700 高度逐页源码渲染。矩阵字节摘要由脚本写入结果。下载只读官方公开层；仓库保存聚合量、脚本及公开来源链接。

## 冷取运行

需要 Python 3、NumPy、SciPy 和 curl。把各原件存到当前子目录之外也可，通过单个路径参数指定矩阵目录。以下下载的是 GEO Series Matrix，不是整档原始数据。原始附件检验于运行时按 GEO 文件里的 URL 读取。

```sh
mkdir -p ./input
for n in GSE49710 GSE49711 GSE62564 GSE45547 GSE16475 GSE16476 GSE85047 GSE73517; do
   curl --fail --location --retry 3 \
      "https://ftp.ncbi.nlm.nih.gov/geo/series/${n%???}nnn/${n}/matrix/${n}_series_matrix.txt.gz" \
      --output "input/${n}.matrix.gz"
done
OPENBLAS_NUM_THREADS=1 python3 verify-lineage.py input > /tmp/r47-lineage.json
cmp /tmp/r47-lineage.json lineage-results.json
python3 verify-barcodes.py input > /tmp/r47-barcodes.json
cmp /tmp/r47-barcodes.json barcode-results.json
python3 verify-prior.py > /tmp/r47-public-index-current.json
sha256sum -c SHA256SUMS
```

首次运行条码步骤分批读取 498 个公开附件前三行。也可采用同一 GEO 的 [完整官方 TAR](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE49nnn/GSE49710/suppl/GSE49710_RAW.tar)，以第二项路径传入 `python3 verify-barcodes.py input GSE49710_RAW.tar`，只解附件头。该 TAR SHA-256 为 `d3287ecaad1b813105b90156fc891696a6ef8d01e5f276cf904967c5117b22fa`。公开先例的单次外部快照会随索引及 HTTP 状态变化。

## 检索口径

2026-12-19 UTC：以两个有明确划分的下游 DOI、南京原文 DOI、期刊题名及组合 `GSE45547 GSE49710 same patients`、`duplicate samples`、`overlapping patients`、`FeatureExtractor_Barcode` 检索原文、PubMed、PubPeer 与已有仓库。Blacklight 及 Metascience 的直接 CSV 由 [verify-prior.py](verify-prior.py) 获取，记录 HTTP 状态、内容哈希和各字串命中数。[Blacklight](https://blacklight.science/posts/papers-report-rng-data/)；[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)；[PubPeer 检索](https://pubpeer.com/search?q=s41598-023-35401-3)。历史研究对两档的共同使用与明示 SEQC 跨平台复用分类见报告；公开索引结果描述的是查询覆盖范围。
