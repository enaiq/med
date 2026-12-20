# 来源定位和复算

| 对象 | 原始公开出版入口 | 取值 |
|---|---|---|
| 尹梓名等，《上海交通大学学报（医学版）》2025;45(9):1221–1231 | [期刊原文](https://xuebao.shsmu.edu.cn/CN/abstract/article/1674-8115/14196)；[正式 PDF p.1223](https://xuebao.shsmu.edu.cn/CN/PDF/10.3969/j.issn.1674-8115.2025.09.014#page=3)、[p.1227](https://xuebao.shsmu.edu.cn/CN/PDF/10.3969/j.issn.1674-8115.2025.09.014#page=7) | §1.1、§1.8、§2.1–2.2、表1和表2 |
| 杨世珍、胡海洁，《中国普通外科杂志》2025;34(8):1751–1757 | [期刊开放入口，DOI 10.7659/j.issn.1005-6947.250452](https://cjournal.hep.com.cn/1005-6947/CN/1190614118132175423) | 人工智能在胆道肿瘤诊断的 GBCHV 段及 Hasan 原著书目 |
| Hasan 等，Scientific Reports 2025;15:7120 | [期刊原文 DOI 10.1038/s41598-025-89232-5](https://www.nature.com/articles/s41598-025-89232-5)，[PMC全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11868569/) | §Dataset description、p.11 图10正文、p.13 图10、p.14 表3–4 |
| Basu 等，CVPR 2022, 20886–20895 | [会议原稿](https://openaccess.thecvf.com/content/CVPR2022/html/Basu_Surpassing_the_Human_Accuracy_Detecting_Gallbladder_Cancer_From_USG_Images_CVPR_2022_paper.html)；[官方资源说明](https://gbc-iitd.github.io/data/gbcu) | 正式稿 §4 与表1；类别、留出与十折的宣称 |
| Li、Zhou，PLOS One 2025;20:e0330781 | [发表全文](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0330781)，[表1](https://doi.org/10.1371/journal.pone.0330781.t001)，[表5](https://doi.org/10.1371/journal.pone.0330781.t005) | pp.10–11 患者级分折、十折与成对 t；pp.14–15 消融 |
| Gupta 等，The Lancet Regional Health – Southeast Asia 2026 | [发表全文，DOI 10.1016/j.lansea.2026.100737](https://pmc.ncbi.nlm.nih.gov/articles/PMC12992070/) | Methodology 的 GBCU 重新归组、Results 病例数、表1 Center 2 |

原始发布 PDF 本轮快照摘要（报告不随附图像）：

- Hasan，Nature 版 PDF：`f0e3811987133362b64577ce7414a952bfe76741551744309a52752b67acb1da`。从已保存的出版 PDF 运行 `pdfimages -f 13 -l 13 -j gbchv.pdf gbchv-p13`，第三个对象 `gbchv-p13-002.jpg`（1146×932）为图10统计矩阵，SHA-256 `58df98e428f639d1d60765468b1fada5b09e2bc587892b54a95c9df49dcd7b4e`。读图热力图的纵轴真标签、横轴预测标签，各为正常、良性、恶性。脚本输入为九个聚合数。
- Basu，CVF 版 PDF：`6b4c467d02527bc94d09f42ab73e067a23343b20199b055f599829ee3d1c30c4`。
- Li、Zhou，PLOS PDF：`91baba0885c7ce387727abe3ee33c0d0e13a6ae7dd39b05c24a5a214d36e7b07`。
- 国内 CT 取值用正式 PDF 页码中的印刷正文和表格；普通外科定位为期刊公布的可检索版本。Gupta 为同刊 PMC 正文的表格。以上三种网络版位置与表项由人工转录；静态汇总文件为本轮计算输入。

在本目录以 Python 3 标准库离线复算：

```sh
sha256sum -c SHA256SUMS
python3 verify-audit.py | cmp - audit-results.json
```

输入与输出均为文章图表的聚合信息。
