# 跨论文图像对照：肝癌与鼻咽癌的 117 个图对

## 核实结果

**正文主图对照：**[图源清单](manifest.json)收录 6 篇论文的 30 幅有编号主图；[配对清单](pairs.csv)列 117 个跨论文整图对，[机器输出](image-results.json)中达阈值者为 **0/117**。模拟裁剪、翻转、缩放和对比度变换的阳性对照恢复 148 个主匹配内点。

## 图源与配对

- **EYA4 肝癌：**[2018 年 RAP1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5993152/)与[2019 年 MYCBP](https://pmc.ncbi.nlm.nih.gov/articles/PMC6778622/)；匹配作者全名、机构与研究方向，后文引用前文。6×5=30 对。
- **同刊肝癌通路：**RAP1 与 [2021 年 YB1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8286141/)，6×8=48 对。作者辨识用出版全文的姓名和机构，图号以 JATS XML 为准。
- **鼻咽癌影像与内镜：**[2013 年坏死影像](https://pmc.ncbi.nlm.nih.gov/articles/PMC3845539/)、[2018 年内镜研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC6156962/)、[2018 年坏死手术](https://pmc.ncbi.nlm.nih.gov/articles/PMC6303844/)；3×5＋3×3＋5×3=39 对。见[期刊沿革及主办方](https://spj.science.org/page/cancomm/about)。

## 方法与复现

按[Handmer 原始调查](https://science.caseyhandmer.com/alzheimers/)的图像配准思路，测正文单幅 JPG 的原向及水平镜像，允许旋转和等比缩放。长边限制 1700 像素，SIFT 最多 3000 特征点，近邻比值 <0.72 且互为最佳；RANSAC 部分仿射阈值 3 像素，要求至少 6 内点、目标凸包 ≥250 像素²、横纵跨度各 ≥12 像素、缩放 0.15–7。测试将 YB1 Fig.1 中央四分之一区域翻转、缩至 78% 并改对比，半径 28 像素邻域的中位相关为 0.9988；预设跨领域对照达到阈值数为 0。[图源清单](manifest.json)含出处、图号、尺寸和 SHA-256。

Python 3、NumPy 2.3.5、OpenCV 5.1.0.95：依次执行 [图源下载与校验](download_figures.py) `python download_figures.py ./local-data` 和[配准筛查](scan_figures.py) `python scan_figures.py ./local-data`，以本机输出对照[仓库机器结果](image-results.json)。

## 证据边界与说明

从 Europe PMC 检索所得 180 条候选中按疾病、作者、引文与正文图可获取性定向选样；并非随机抽样，2019 年日本期刊论文仅作跨刊参照。117 个图对不含人工对照，并非独立实验数，不能估计重复图像的流行率。补图、无正式图号素材、极小或低纹理条带、非刚性变化等未标定。合成阳性不能估计真实敏感性；配准阈值并非错误概率，也不能用于归因。原图按原文许可从出处获取。
