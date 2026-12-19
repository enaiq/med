# 先例及排误

- 2026-12-19 UTC。[Blacklight RNG](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) 500 行及 [Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings) 四个公开结果表 418／26／38／38 行，按目标 DOI、中文原题、MSFA-Net 和 PraNet 等字段逐字搜索，命中均为 0。见 [快照](prior-results.json) 与 [重取脚本](verify-prior.py)。在 PubPeer／数据库及刊发站以论文 DOI 和“勘误／更正／correction／erratum”检索，未见相同的原表字段或 S1 复算；Crossref 针对两条境内 DOI 的 404 状态保留，使用原刊作正证。
- CVC-300 是 EndoScene 子集、原来源包含 CVC-ColonDB，原作者 [Vázquez 等](https://doi.org/10.1155/2017/4037190) 已披露；[既有分析一](https://arxiv.org/abs/2611.13970)公开报 55/60，[既有分析二](https://arxiv.org/abs/2612.19192)公开报 54/60。它们可能使用不同的复刻和图像同一性口径；此处新核验是冻结 PraNet 原作者包同名 60/60 全 RGB 像素、58 个不同图像内容、59+1 真值关系、60 个预测字节及境内期刊的后续度量口径。
- [既有基准说明](https://huggingface.co/datasets/MaybeRichard/MedSeg-7D)已警示 PraNet 划分存在同源视频混用；前报警示作正对照。此处按原作者正式发布训练/测试包和与源帧逐像素匹配独立复得 62/62，并报告最近发布编号、阈值量化及同序列掩膜对照。MSFA-Net 的 S1 赋值、验证折复用、配对统计是另一篇的具体新证据。
- BA-KD 对照引用 PraNet 在原文已披露。本轮只比对该引用表的列身份、不同测试分母和公开代码入口，未将存在转载引用本身视为问题。
