# 取件与证据定位

| 输入 | 定位及所用内容 | SHA-256 |
|---|---|---|
| [Golub 原表教学镜像 ZIP](https://www.kdnuggets.com/data_mining_course/data/ALL_AML_original_data.zip) | 归档内三张原作者表，表达矩阵的 38/34 原分割，样本表只读取原数据键和 ALL/AML、B/T 亚型 | b46bd9e87a83bb21b8f8587dd79f12062bccee68be4cbc54429cfbbc21de8f27 |
| [ASU ALLAML](https://jundongl.github.io/scikit-feature/files/datasets/ALLAML.mat) | 72×7,129，变量 X 与 Y；[ASU 数据集总表](https://jundongl.github.io/scikit-feature/datasets.html) | 068afe0fe1021932e1e7d801294c267de8aeaa9d41899acfac024e72b0d44c1e |
| [深圳大学公开项目档案（固定提交）](https://codeload.github.com/SZU-AdvTech-2022/271-An-Evolutionary-Multitasking-based-Feature-Selection-Method-For-High-dimensional-Classification/zip/3401299d49c92c9f04e83da3e73f1cc47c6fd0f7) | ZIP 中 Leukemia1.mat；固定成员的哈希见结果 JSON。外层 ZIP 可因打包路径变化而异 | 见成员指纹 |
| [GEMS Leukemia1 原档](https://web.archive.org/web/20180625075744id_/http://www.gems-system.org/datasets/Leukemia1.mat) | MATLAB data 首列类别，后 5,327 列表达；72 条 | 66bce714f4f92a8334ed330a08b500f17bc5d1c3f7deaeefb55885e9b8b9e5e7 |
| [GEMS Leukemia2 原档](https://web.archive.org/web/20180625075744id_/http://www.gems-system.org/datasets/Leukemia2.mat) | 同尺寸样本数阴性控制；首列类别，后 11,225 列表达 | b4a9cbda30828264de939c7d40c9b1e760281b30b627f91492a387b50c3642a5 |
| [《软件学报》原刊 PDF](https://rjxb.alljournals.cn/jos/article/pdf/4644) | 第 2051–2053 页流程和筛选式，第 2055–2056 页数据/实验设置，第 2060–2064 页 Leukemia 实验 | eb64d2a245df6481ce3dcd48cdb961d570dd5cf906d3915285ed77cfef605b80 |
| [Zhang 2021 原刊 PDF](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2021.631505/pdf) | 第 2 页 §Datasets、Table 1 的两套白血病表述与分母 | a70da912f19833555c2e4622f5a5a9076ebbf4b7cd9a96ed060c63ea61719bdb |
| [Zhang 所引 Sun 2019 原刊](https://doi.org/10.3390/e21020138) | §4.1 与表 2 的 Leukemia 行，72×11,225，3 类，引用 Broad | 直接定位出版网页 |
| [GEMS 作者存档原刊](https://ccdlab.org/paper-pdfs/IJMI_2005.pdf) | 第 496 页表 1 分列 Leukemia1 与 Leukemia2；第 500–501 页另报其跨队列实验 | 54d58bd933fe8f86e5de320e53351ef4ba45039750f56805fa5059d5fd4c4686 |

此包发布聚合计数与验证代码，原资料保留在其发布或归档出处。现行代码以 200 次固定初始化运行，单次快速对照可追加参数 --runs 30。
