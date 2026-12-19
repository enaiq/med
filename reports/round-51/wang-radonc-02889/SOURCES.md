# 正式源与运行

- 2026 年 Wang 等 [Radiation Oncology 正式论文](https://link.springer.com/article/10.1186/s13014-026-02889-8)，[原 PDF](https://link.springer.com/content/pdf/10.1186/s13014-026-02889-8.pdf)（实际取件 URL 在下表），Methods pp3–4、Results pp6–7；Supplementary Tables 1、2、4、5、8、9、10 位于 DOI 关联唯一 DOCX。原刊及补表的 SHA-256 在 [指标输出](metric-results.json)。
- TCIA 的 [RADCURE v4](https://www.cancerimagingarchive.net/collection/radcure/)（集合简介、映射、公开临床字典和公开系列索引）、[旧 OPC-Radiomics](https://www.cancerimagingarchive.net/collection/opc-radiomics/)（记录与失败定义说明）、[外部 HNSCC/MDACC](https://www.cancerimagingarchive.net/collection/hnscc/)（单独来源对照）。
- 来源列为各官方入口直接发布的元数据与临床资料。模型没有公开个体级分割和分数。工作目录的检测脚本不输出病例号及日期，也不下载访问受限影像。
- 2026-12-19 UTC 按 DOI、题名、RADCURE 与 OPC-Radiomics，辅以 556/637、`overlap`、`correction`、`retraction` 在期刊、[PubPeer](https://pubpeer.com/search)、[Blacklight](https://blacklight.science/posts/papers-report-rng-data/) 与 [Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings) 核查。已知版本关系由 TCIA 官方披露；本轮的三项发表数值或分组核算见报告正文。

Python 3.11+ 及 openpyxl；各原件位置随本目录的下载清单。

```bash
mkdir -p input
while IFS="$(printf '\t')" read -r f url; do
  curl -fLsS "$url" -o "input/$f"
done < downloads.tsv
python3 verify-metric-tables.py input | cmp - metric-results.json
python3 verify-parentage.py input | cmp - parentage-results.json
sha256sum -c SHA256SUMS
```
