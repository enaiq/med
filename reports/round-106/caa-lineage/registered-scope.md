# CAA 组织谱系：筛查框与复跑

- 2026-12-20 UTC 先由国内主办《解剖学报》的河北脑库人源病理锚定同机构后续公开图/表，沿其明确引用的北京 483 人尸检 CAA 原著追同病题首报；另用原始刊方摘要查北京声明涉及的早期同病种。病例单位优先于切片或技术亚组，存档、纳入和阳性各记。
- 北京主查：四格分组的正文–摘要–表头守恒、ABC 分项的总列与分层、ECog 完整计数/反推百分比。性别、四档普通 ABC 与同段双病分式为本论文校准。近邻整数表是分析后补做的方向敏感性，不用于选中候选，也不替作原记录。
- 河北主查：整档与阳性快照的 cutoff、表 2 百分比分母、表 3 全部 21 组在 `n=49` 的原刊精度。对 `P<.001` 用上限，对普通三位 (P) 同时遍历 (r) 的舍入区间。需定位的异常以后取最大 49 和单协变量的标准近似作边界；19 个相容项仅为阳性校验。图版只比期刊原图设计、同图的明示视野/染色关系与尺度，并记录整 PDF 指纹；图像筛查候选保留在稿外。
- 教材、样本级数据、病理操作和真实病例映射均在本包范围之外。仅原刊上已公开的汇总与标记；未把相似组织或研究时段计作同一受试者。
- 仓库排重：R21 仁济 CSVD、R30 Boston 2.0 临床/病理参照、R31 CADASIL、R33 创伤性脑损伤认知（与脑出血 CAA 主体另列），以及 R77 已办的北京/多脑库 DLB、R105 Centiloid。R77 已用 `10.1093/brain/awaf039` 与 `10.1002/alz.14369`，用作排除而不作为本专题新发现。读取快照范围和 exact DOI 命中见 [prior-checks.json](prior-checks.json)。
- 方法背景： [Casey Handmer 的阿尔茨海默病研究索引](https://science.caseyhandmer.com/alzheimers/) 及 [Blacklight 数列研究](https://blacklight.science/posts/papers-report-rng-data/) 的公开可重验理念；本案用原刊计数、组织谱系和可检验替代假设，覆盖范围与这些项目的案例不同。
- 复跑环境：Python 3，`lxml 6.1.1`、`scipy 1.17.0`、Poppler `pdftotext`。在本目录运行：
  ```sh
  python verify.py --cache ./source-cache --fetch --output /tmp/r106-caa.json
  cmp results.json /tmp/r106-caa.json
  ```
  也可把七份原件依 [sources.json](sources.json) 的键命名至专用缓存，移除 `--fetch` 离线运行。OAI 外层执行时刻、刊方 HTML 页眉及 PubMed 元数据会更新，程序比较原版 PDF 哈希并断言正文定位，结果另列 JATS 正文规范哈希。只输出聚合，缓存原件留本地。
