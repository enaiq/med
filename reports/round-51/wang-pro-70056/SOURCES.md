# 公开取件与复算

- [高等教育出版社期刊 PDF](https://journal.hep.com.cn/pro/EN/PDF/10.1002/pro6.70056)，方法 §2.1、§2.4–2.5、表1、表3–4。PDF 内外验 ICC 选择句可由 `pdftotext -layout` 独立定位。
- [HN137/HN1 归档](https://www.cancerimagingarchive.net/collection/head-neck-radiomics-hn1/)（v2、v3 临床与[数据字典](https://wiki.cancerimagingarchive.net/download/attachments/52762760/Data_dictionary_for_HEAD-NECK-RADIOMICS-HN1_Clinical_data%20July%2029%202020.txt?api=v2)）；[MDACC HNSCC](https://www.cancerimagingarchive.net/collection/hnscc/)（现临床表、历史版、Atlas 与病例共用清单）；[OPC-Radiomics](https://www.cancerimagingarchive.net/collection/opc-radiomics/)。
- 2026-12-19 UTC 用 DOI、题名与 HN137、HNSCC、surgery、ICC threshold、correction 组合查正式期刊、[PubPeer](https://pubpeer.com/search)、[Blacklight](https://blacklight.science/posts/papers-report-rng-data/) 和 [Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)。既有 TCIA 更正限定在公共端点版本；本报告新增的是特定发表表1/筛选和 ICC 验证角色的核算。

Python 3.11+ 和 openpyxl。下载清单各行左侧为保存名，右侧为官方 URL；只下载开放的临床表与已公开的索引元数据。

```bash
mkdir -p input
while IFS="$(printf '\t')" read -r f url; do
  curl -fLsS "$url" -o "input/$f"
done < downloads.tsv
python3 verify-cohorts.py input | cmp - cohort-results.json
sha256sum -c SHA256SUMS
```
