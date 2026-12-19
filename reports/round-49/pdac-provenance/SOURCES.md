# 原件、运行和检索

## 正式发表记录

| 内容 | 原件及定位 |
|---|---|
| 中国出版的 *Translational Cancer Research*，Xu Z、Zhang Y、Wang Y（UBA6） | [期刊全文](https://tcr.amegroups.org/article/view/115047/html)、[期刊 PDF](https://tcr.amegroups.org/article/download/115047/pdf)（SHA-256 `819fd5d6bf3d88ac36b28b6fbd3ae6d1a76d967e60918706358b2d38b9fc1df9`）；Methods「Data acquisition and preprocessing」，图1C/F/H、图2A/D/E。 |
| 陈东杰等，*Theranostics*（SEMet） | [期刊 PDF，3292–3293 页和图2](https://www.thno.org/v13p3290.pdf)、[图2原图](https://www.thno.org/v13/p3290/thnov13p3290g002.jpg)、[正式补表 ZIP](https://www.thno.org/v13/p3290/thnov13p3290s1.zip)。ZIP内为 `s1/Supplementary Table S2.xlsx`、`s1/Supplementary Table S12.xlsx`，包及两个工作簿摘要由复算 JSON 记录。 |
| Jia Ge 等，*Journal of Translational Medicine*（DPIRGs） | [期刊全文](https://link.springer.com/article/10.1186/s12967-024-05590-0)、[图4原图](https://pmc-oa-opendata.s3.amazonaws.com/PMC11328457.1/12967_2024_5590_Fig4_HTML.jpg)（SHA-256 `bcc43a2012c412ca437ededad34e84d8ecc40c88bbf27c7f4f734d4d0e3d333b`）。 |
| 源队列与披露对照 | [Puleo 等，2018](https://doi.org/10.1053/j.gastro.2018.08.033)、[NCI 系列配对来源论文](https://doi.org/10.1158/0008-5472.CAN-10-4238)、[AIDPS 的明确 Meta 去重](https://elifesciences.org/articles/80150)、[BIMS-GA 的 90 阵列映射](https://pmc.ncbi.nlm.nih.gov/articles/PMC13705738/)、[2020 免疫图谱去重](https://pmc.ncbi.nlm.nih.gov/articles/PMC7171261/)。 |

## 官方数据与重跑

Python 3.11、NumPy、SciPy、openpyxl。到本目录运行以下命令；仅从正式档案下载数据，程序写出的内容是档案号、汇总而非受试者键或行级结局。每条原件摘要另见计算结果 `source_hashes`。部分网络镜像会重打包 gzip，可对照解压后字段、计算结果并核验本地快照。

```bash
mkdir -p input
for n in GSE85916 GSE28735 GSE62452 GSE78229 GSE183795; do
  p="${n%???}nnn"
  curl -fLsS "https://ftp.ncbi.nlm.nih.gov/geo/series/${p}/${n}/matrix/${n}_series_matrix.txt.gz" -o "input/${n}.matrix.gz"
done
curl -fLsS https://www.ebi.ac.uk/biostudies/files/E-MTAB-6134/E-MTAB-6134.sdrf.txt -o input/E-MTAB-6134.sdrf.txt
curl -fLsS https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz -o input/GPL6244.annot.gz
curl -fLsS 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13667&targ=self&form=text&view=full' -o input/GPL13667.annot.txt
curl -fLsS https://www.thno.org/v13/p3290/thnov13p3290s1.zip -o input/semet-supp-final.zip
curl -fLsS https://www.thno.org/v13/p3290/thnov13p3290g002.jpg -o input/semet-fig2-final.jpg
curl -fLsS https://pmc-oa-opendata.s3.amazonaws.com/PMC11328457.1/12967_2024_5590_Fig4_HTML.jpg -o input/ch-fig4.jpg
OPENBLAS_NUM_THREADS=1 python3 verify-provenance.py input | cmp - provenance-results.json
OPENBLAS_NUM_THREADS=1 python3 verify-model-selection.py input provenance-results.json | cmp - model-selection-results.json
python3 verify-nci-raw.py input | cmp - nci-raw-results.json
sha256sum -c SHA256SUMS
```

NCI 原始 CEL 的抽取由 GEO 矩阵的正式 Supplemental File URI 决定，哈希前解压，比较源字节且保留错配样本。平台分别为 [GPL6244](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244) 和 [GPL13667](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13667)；机器复算的诊断信息及探针选择见脚本。

## 既有争议检索

2026-12-19 UTC，按 DOI/文章名、系列号、`SEMet`、`duplicate`、`overlap`、`corrigendum` / `correction` 和 `retraction` 组合，核期刊、Crossref、[PubPeer](https://pubpeer.com/search)、[Blacklight](https://blacklight.science/posts/papers-report-rng-data/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)。[站点脚本](verify-prior.py)记录 [机器检索结果](prior-results.json)，所有列出的索引入口均返回 200；来源同档复用已有官方公告及上表同行分析。查询返回的记录中，跨 EBI/GEO 这条 80/79 对合、SEMet S12 排序变化、UBA6 原分母的 30 日敏感性和 DPIRGs 图4 合并上界是本次单独复算项。站点和当前索引仅反映检索时间截面。
