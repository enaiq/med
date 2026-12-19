# R49补证｜布鲁塞尔两档原始阵列字节对照

## 已核事实

在 [GSE85916](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85916) 的 80 个与 [E-MTAB-6134](https://www.ebi.ac.uk/biostudies/ArrayExpress/studies/E-MTAB-6134) 比利时组一一对应的完整 A2299 原始阵列号中，按稳定排序等距固定取 11 个。NCBI 原档取到 11 个，EBI 对应公开文件实际读到 9 个。**可比的 9 对解压原始 CEL 全字节 SHA-256 逐一相同；首尾交换的 2 个错配对全异。** 另两个仅计入计划数。[聚合记录](raw-cel-results.json)；[主报告](../pdac-provenance/REPORT.md)。

## 重跑

按[主包取件清单](../pdac-provenance/SOURCES.md)准备输入，再增加 NCBI 正式 [GSE85916_RAW.tar](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85916/suppl/GSE85916_RAW.tar) 为 `input/GSE85916.raw.tar`。其归档摘要在聚合记录。EBI 单阵列下载路径由[官方 SDRF](https://www.ebi.ac.uk/biostudies/files/E-MTAB-6134/E-MTAB-6134.sdrf.txt)列名推导；采用 [EBI 官方明细入口](https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-6134/files) 交叉核对，使用 BioStudies 的单文件路由。

```bash
curl -fLsS https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85916/suppl/GSE85916_RAW.tar -o input/GSE85916.raw.tar
OPENBLAS_NUM_THREADS=1 python3 ../pdac-provenance/verify-provenance.py input --raw > /tmp/r49-brussels-check.json
python3 -c 'import json; j=json.load(open("/tmp/r49-brussels-check.json"))["brussels"]["raw_CEL"]; print(json.dumps(j,indent=2,sort_keys=True))'
sha256sum -c SHA256SUMS
```

## 解释边界

原始字节结论限实际比过的 9 对；下载实收数量取决于公共服务访问。80 个对应与 79 个结局分别来自主包的完整阵列元数据及完整可比 OS 字段，不以 9 个下样本替代全档核对。
