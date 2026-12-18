# 跨论文图像对照：肝癌与鼻咽癌的 117 个图对
**2026-12-18 UTC；样本内结果：117 个配对未产生满足筛查条件的空间一致候选。** 分母为两篇论文之间的整幅图版配对数，既不是独立病人数、独立实验数，也不代表 117 篇论文。不可据此估计重复图像的流行率。

## 选样与研究关系
在 Europe PMC 用 `(JOURNAL:"Cancer Communications" OR JOURNAL:"Chinese Journal of Cancer") AND (TITLE:nasopharyngeal OR TITLE:hepatocellular OR TITLE:pancreatic) AND OPEN_ACCESS:y AND NOT PUB_TYPE:Review AND NOT PUB_TYPE:"Editorial"` 得到 180 条记录。以题名疾病、作者表与引文数寻找候选；人工要求临床内镜/MRI 或实验图像、可访问原始主图。未遍历全部论文，亦无随机抽样。这两个刊名指同一家中山大学肿瘤防治中心主办的期刊，见[主办方/期刊说明](https://spj.science.org/page/cancomm/about)。

- **肝癌 EYA4 谱系。** 国内主办期刊 [2018 年 RAP1 研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC5993152/)与[2019 年 MYCBP 后续研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC6778622/)：两篇均研究肝细胞癌 EYA4，包括 Huh-7 与 PLC 细胞。Jian-Peng Cai、Xun Hou、Xiao-Yu Yin 的完整姓名、相关机构和方向吻合；后文直接引用前文。后文为跨刊参照（日本 *Cancer Science*），不计作中国国内主办期刊。比较 6×5=30 对。即使命中，仍需区别同组公开复用、共享材料和图注错配。
- **同刊肝癌通路对照。** 前述 RAP1 论文与 [2021 年 YB1 研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC8286141/)，6×8=48 对。最初短姓名索引造成的重叠经出版全文纠正：不能据此认定同一研究组。作者照片等无正式图号的素材被排除；图号以 XML 为准，不从 JPG 文件名猜测。
- **鼻咽癌影像和内镜。** [2013 年放疗后鼻咽坏死影像与结局](https://pmc.ncbi.nlm.nih.gov/articles/PMC3845539/)、[2018 年鼻咽恶性病变内镜深度学习研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC6156962/)、[2018 年放疗后鼻咽坏死手术研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC6303844/)；同机构、存在完整姓名可核对的共同作者。3×5＋3×3＋5×3=39 对。跨论文病例或教学图例即使重复，也须检查同一患者和声明，不能凭相似作归因。

六篇共 30 幅有正式 JATS 图号的正文图；与跨论文选择无关的图种（流程图、曲线、示意图）仍保留在这个聚合分母中，以避免事后挑图。此轮未测补充图及无图号素材；所有图源、版本、像素尺寸、SHA-256 在 [manifest.json](manifest.json)，五组全部图对在 [pairs.csv](pairs.csv)。不再分发论文原图和患者图像。

## 对齐筛查与对照
参考 [Handmer 的流程](https://science.caseyhandmer.com/alzheimers/)，用论文存入 PMC 的单幅原始 JPG 计算几何一致性，而非截图或视觉猜测。较长边限制为 1700 像素，OpenCV SIFT 每幅最多 3000 特征点；每对同时以原向和水平镜像试配、允许旋转与等比缩放。双方近邻比值 <0.72 且互为最佳匹配，随后 RANSAC 部分仿射估计；阈值 3 像素，至少 6 内点、目标凸包面积 ≥250 像素²、长宽跨度各 ≥12 像素、缩放介于 0.15 与 7。这些门槛为候选筛选标准，不是错误概率。局部相关值只作为变换后的辅助证据，绝非主观意图检验。

在 117 个真实跨论文图对的两种方向中，零个变换通过上述条件。[机器输出](image-results.json)另含测试对照：把 YB1 研究 Fig.1 中央四分之一区域裁下、左右翻转、缩至 78%、改变对比后重检，恢复了 148 个主匹配内点，半径 28 像素邻域的中位相关 0.9988；其余两小拟合同属这一次人工对照，未纳入真实图对。预设跨领域非匹配对照（YB1 Fig.1 对鼻咽外科 Fig.1）未过阈值。图对数不含两类对照。

多数图为排版拼图，单一模拟阳性不能标定真实数据的敏感性。极小或低纹理的 Western blot 条带、局部替换、灰度反相、非刚性变形与细微拼接仍可能漏检；这是按已述方法完成的一轮未命中筛查，并非对上述文章整体作保证或对作者作判断。

## 复现
需要 Python 3、NumPy（本次 2.3.5）、OpenCV（本次 opencv-python-headless 5.1.0.95）。执行 `python download_figures.py ./local-data` 从原始出处下载并逐一验哈希；`python scan_figures.py ./local-data` 生成本机的 `local-data/match-results.json`，可对照本报告的机器输出。本仓库仅含定位、哈希、代码与衍生核验量，原图依各论文许可。
