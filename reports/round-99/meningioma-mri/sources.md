# R99 脑膜瘤 MRI · 主证定位与复算

| 文件名（本地自备） | 公开出处和页位 |
|---|---|
| fu.pdf | [河北大学学报编辑部](https://xbzrb.hbu.edu.cn/CN/abstract/abstract8756.shtml) → PDF；[正式页](https://xbzrb.hbu.edu.cn/CN/article/downloadArticleFile.do?attachType=PDF&id=8756)。物理第 7/8 页即 p.404/405 表 1–3；物理第 8/9 页即 p.405/406 图 6/7。原彩图 6 对象 46、图 7 对象 51。|
| hans.pdf | [传感器技术与应用正式 PDF](https://pdf.hanspub.org/jsta2025133_12960475.pdf)。物理第 8/9 页即 p.218/219 表 1–3；物理第 9/10 页即 p.219/220 图 6/7。原彩图 6 对象 37、图 7 对象 41。 |
| jmir-ep.pdf | [JMIR 正文](https://www.jmir.org/2023/1/e44119)、[期刊 PDF](https://www.jmir.org/2023/1/e44119/PDF)、[Europe PMC 保存的期刊版](https://europepmc.org/articles/PMC10757229?pdf=render)。物理第 4 页表 1、图 2，第 5 页模型 1 CI、图 3–4，第 6 页表 2、模型 2 CI，第 7 页模型 3 CI、第 9 页表 3。发布方 [华西医院研究介绍](https://www.wchscu.cn/public/department/Neurosurgery/dynamics/81221.html)亦录四中心 Dice。 |
| jmir-metrics.pdf | 由 [JMIR 正文](https://www.jmir.org/2023/1/e44119) 的 **Multimedia Appendix 3** 获取，1 页定义；使用本地文件名。 |
| source.pdf | [LaBella 等数据论文 PDF](https://www.nature.com/articles/s41597-024-03350-9.pdf)，第 2 页 Data splits 与第 3 页表 1。同源 [MELBA 挑战正式总结](https://www.melba-journal.org/papers/2025%3A003.html)同样列 1,000/141/283。 |
| nick.zip（可选） | [Nickparvar 官方 Kaggle 发布页](https://www.kaggle.com/dsv/2645886)，v1；只将正规取得的 ZIP 置本地以枚举类别×目录，脚本只读文件目录。审计快照 SHA-256：048b7413ce05bb52627046cfa5cde097b12e865aa80f6110959f547fd6fe4ef1。|

- [Cheng 等 PLOS ONE 原始论文](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0140381) 的病例来源和三类切片计数；[Figshare 原始数据发行入口](https://figshare.com/articles/dataset/brain_tumor_dataset/1512427)，v5 / v8 的同一系列，列 3,064 切片。用于来源分类对照。Nickparvar 主版本原档目录 5,712/1,311 张；独立 [ECCV 研究的补充表](https://www.ecva.net/papers/eccv_2024/papers_ECCV/papers/04582-supp.pdf#page=1) 同组别验证。
- [Zhang 等 SegR3D](https://www.mdpi.com/2313-433X/11/7/216) §2、表 1、§3.1、Data Availability；[npj Precision Oncology UMMGAT](https://www.nature.com/articles/s41698-025-01173-4) Results—Study population 和 Methods—Study cohort；[Karabacak 等病例去重对照](https://www.nature.com/articles/s41598-024-78311-8) Methods—Data source and study population。
- PNG 由出版 PDF 内对象无损解码后用于尺度归一，并非原始 MRI；仓库只留统计和图位。本脚本不访问网络、不保存原始样本或个人层映射。

运行：

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify-audit.py --cache /path/to/local-inputs | cmp - audit-results.json
    sha256sum -c SHA256SUMS

依赖 Poppler（pdftotext、pdfimages），Python 3、NumPy、Pillow、SciPy。SHA 检查锁定首次下载编辑版；发行方重打包的 PDF 应从页面与摘要逐项判断。已有标准 Kaggle ZIP 时可加 --check-kaggle，打印结果一致。
