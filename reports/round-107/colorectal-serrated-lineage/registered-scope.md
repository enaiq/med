# 结直肠锯齿病理：筛查框与复跑

- 2026-12-20 UTC。锚定国内期刊原版芜湖微小息肉病理型及两套国内患者原著：上海东方医院 Yao 等（SSL 与 SSLD/腺癌）、无锡人民医院 Chen 等（SSL 对 SSLD）。三者研究单元与时间分开。
- 先区分检查次数、独立患者、病灶、病理亚型和模型阈值。核心复核：结局两组内暴露比例及标准 OR、常规模型有效信息界、计分权重与病理边缘、同阶段假设下入组数与病理结果数。模型界和结果方向均按照明示统计口径解释。
- 校验：上海病理构成闭合到 51、5.40% 由原数重现；无锡低中两组率、模型 3 指标和计分公式；芜湖分型、部位和病理类的组内加总。
- 外部病理范围对照：[中华病理学杂志共识](https://pubmed.ncbi.nlm.nih.gov/31914527/)、[2020 病理综述](https://pubmed.ncbi.nlm.nih.gov/33287530/)、[2026 浅表锯齿状腺瘤原刊摘要](https://pubmed.ncbi.nlm.nih.gov/42379846/)、[《新医学》锯齿状/传统腺瘤原著](https://doi.org/10.12464/j.issn.0253-9802.2025-0209)。后二份为不同组织定义和病例来源。
- 仓库排除 R41 AI 结肠镜结局、R74 CRC 癌结节、R95 CRC 腹膜转移及以前 CRC 筛查治疗案。查同行关注用 PubPeer、Crossref/Retraction Watch、Blacklight 和 Observatory；芜湖以原题名与期页查询。此次无数列种子分析。
- [Casey Handmer 的公开索引](https://science.caseyhandmer.com/alzheimers/) 和 [Blacklight 的数据档](https://blacklight.science/posts/papers-report-rng-data/) 为原件追溯与校验设计参照。交付文件只含汇总、出处与程序。
- 复跑依赖 Python 3、lxml 6.1.1、SciPy 1.17.0、Poppler pdftotext。本目录执行：

      python verify.py --cache ./source-cache --fetch --out /tmp/r107-ssl-replay.json
      cmp results.json /tmp/r107-ssl-replay.json

  也可按来源清单命名公开原件，移除 --fetch 离线复跑。PDF 哈希固定，JATS 响应外层时刻允许变化。
