# 原件入口与定位

| 证据 | 原件与复算定位 |
|---|---|
| 中国抗癌协会期刊归属 | [《整合肿瘤学》创刊词 10.1007/s44178-022-00005-w](https://link.springer.com/article/10.1007/s44178-022-00005-w) |
| Liu 等国内综述 | [10.1007/s44178-026-00294-5 正文](https://link.springer.com/article/10.1007/s44178-026-00294-5) §2.2–2.3、图2与参考文献。本地 `hio.html`、[表1](https://link.springer.com/article/10.1007/s44178-026-00294-5/tables/1) `hio-tab1.html`、[表2](https://link.springer.com/article/10.1007/s44178-026-00294-5/tables/2) `hio-tab2.html`、[表3](https://link.springer.com/article/10.1007/s44178-026-00294-5/tables/3) `hio-tab3.html`。 |
| Huang 等原始研究 | [原刊 10.1002/mp.17763](https://aapm.onlinelibrary.wiley.com/doi/abs/10.1002/mp.17763)、[PubMed正式摘要](https://pubmed.ncbi.nlm.nih.gov/40111352/)；[通讯作者公开审稿回函](https://pages.mtu.edu/~whzhou/lab/publications/MedicalPhysics_MS24-1945_responseletter_R1.pdf) 第2–3页表1、2，第8页图8，第9页图9及§3.2；本地 `huang-response.pdf`。前稿 [arXiv:2402.02349](https://arxiv.org/abs/2402.02349) 的私有队列部分仅作版本对照。 |
| Huang 作者代码 | [固定版本仓库](https://github.com/chenzhao2023/lymphoma_seg/tree/633d7af24947e0dd7c823a03ae5bcc73b894a197)；`utils.py` 本地 `huang-utils.py`，`main.py` 本地 `huang-main.py`。 |
| Fang 等 mmSAM | [10.1186/s40658-026-00887-z 正文](https://link.springer.com/article/10.1186/s40658-026-00887-z) `fang.html`、[表1](https://link.springer.com/article/10.1186/s40658-026-00887-z/tables/1) `fang-table1.html`。摘要、Patient datasets、Segmentation method comparison、Results、Discussion。 |
| PSMA 与 FDG 原始发行 | [TCIA PSMA](https://www.cancerimagingarchive.net/collection/psma-pet-ct-lesions/) 的 Image acquisition details、Clinical TSV 放 `psma-meta.tsv`；[TCIA FDG](https://www.cancerimagingarchive.net/collection/fdg-pet-ct-lesions/) 的 Clinical Metadata CSV 放 `fdg-meta.csv`。原始研究 [Jeblick 2026](https://www.nature.com/articles/s41597-026-07821-z) 和 [Gatidis 2022](https://www.nature.com/articles/s41597-022-01718-3)；这些归档只在复核者本地使用。 |
| AutoPET 原竞赛 | [AutoPET III 数据和测试方案](https://autopet.org/autopetiii.html)；[AutoPET I正式发表](https://www.nature.com/articles/s42256-024-00912-9)。其官方隐藏测试与此处公开回顾资料划分独立表述。 |

固定本地输入的 SHA-256：

```text
737bf9666814a2f90c7201f42ae2f0a2f8e049901a3773b322fa4182b89fbb99  psma-meta.tsv
0c25094925c1cc0596b9449cc2fe66968eaf766e548b8e18707b667a2c3b38cc  fdg-meta.csv
f763a2ff796760915678cd3611d12156b43776d818d2b6ab8f544019cbf9f467  huang-response.pdf
b3a20799620745ed03ea0b043bbba2258856e5039cce51137573bbb8650d4c9a  huang-utils.py
734a4e489d279ea71015dd0340d94a9e6dbb849e63a85907744ca5c2f1874e7e  huang-main.py
```

HTML是动态页面；复算使用固定标题、表号、文献号、聚合数据和口径短语。需要 Python 3.10+、lxml 与 Poppler `pdftotext`。
