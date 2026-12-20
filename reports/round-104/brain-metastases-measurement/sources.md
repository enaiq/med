# 原件与复算

| 出版物 | 可定位原件 | 核对部位 |
|---|---|---|
| 李嫣然等，《中国临床解剖学杂志》2023;41(5):608–613 | [正式原文](https://www.chjcana.com/CN/10.13418/j.issn.1001-165x.2023.5.19)；[出版 PDF](https://www.chjcana.com/CN/PDF/10.13418/j.issn.1001-165x.2023.5.19) | p.608 摘要；pp.609–610 §1.2.5–1.2.6；p.610 §2.1、表1；pp.611–612 §2.3、图3；p.613 ROI 数上限 |
| 哈传传等，《分子影像学杂志》2026;49(11):1427–1432 | [正式原文，DOI 10.12122/j.issn.1674-4500.2026.11.07](https://www.j-smu.com/fzyxx/CN/10.12122/j.issn.1674-4500.2026.11.07)；[出版 PDF](https://www.j-smu.com/fzyxx/CN/PDF/10.12122/j.issn.1674-4500.2026.11.07) | pp.1429–1430 表3、表4 |
| Wu 等，Medical Physics 2025;52:e18001 | [DOI 10.1002/mp.18001](https://doi.org/10.1002/mp.18001)；[作者公开全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12685438/) | §3.1–3.4、表3、文献21。对应 NLM JATS 的 T3 表 |
| BraTS-METS Team，2024 v3 | [2024-12-09 固定预印本](https://arxiv.org/abs/2306.00838v3)；[同版 PDF](https://arxiv.org/pdf/2306.00838v3) | §4.3–4.4、§5.1、表2–3、表6、图9 |
| BraTS-METS Team，MELBA | [终版 DOI 10.59275/j.melba.2025-9bd3](https://doi.org/10.59275/j.melba.2025-9bd3)；[终版 PDF](https://www.melba-journal.org/pdf/2025%3A011.pdf) | pp.216–222 相同列、口径和分母，作版本对照 |
| Rudie 等，Radiology: Artificial Intelligence 2024;6:e230126 | [DOI 10.1148/ryai.230126](https://doi.org/10.1148/ryai.230126)；[公开刊稿](https://pmc.ncbi.nlm.nih.gov/articles/PMC10982817/) | Results 的图1、表1及 5,136 病灶、560 次检查、412 人、病灶体积分布 |

在本目录离线运行：

```sh
sha256sum -c SHA256SUMS
python3 verify-audit.py | cmp - audit-results.json
```

如同时校验 Wu 的表3，可从 NLM PMC 的论文文本服务获得 PMC12685438 的 JATS 版本，保存一份本地 XML，再运行 `python3 verify-audit.py --meddc-xml article.xml | cmp - audit-results.json`。输入仅为刊稿表格、原稿汇总以及合成掩膜定义。

取件时核到的公开源版本 SHA-256：

- 李 PDF：`2ee7dff70656581b36f201032389af4164bcda0c1970ec6e77b52505dd5a54ef`。
- 哈 PDF：`110954e3ad9113080cd832bf591981a67bf68486a1a6e0b574e142f00bae823f`。
- BraTS 预印本 v3 PDF：`d504e65ef5fd045bd6c1f8f460c097d1078ec8a7fb7f90a7e76ec75930650dfa`；MELBA 正式版 PDF：`f0479db27eae0056f41b94692f0db83d65c161f1025954911fc4ce37d3088c2f`。
- Wu NLM 文章 XML 快照：`e5df915270aff7405110a1ba4868307c804db8aa8728fe89c99214356564371d`。

[手工聚合转录](source-values.json)与[算出结果](audit-results.json)分列。
