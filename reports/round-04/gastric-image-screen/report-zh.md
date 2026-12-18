# 胃癌转移同作者研究线：三篇国内刊图版的配准对照

## 筛查结果

- 以同一南京医科大学团队在《Cancer Communications》发表的三篇胃癌转移论文为入口，将 89 幅原始正文图用于 **1,634 对**跨论文空间配准。[筛选清单](selection.json)；[跨文输出](cross-results.json)
- CENPF 正文图 6B 的 HGC27 与补图 S3B 的 AGS 使用相同组别文字、时间文字和四列排版。初筛空间内点聚集在这些版面元素；两张图的划痕边缘与细胞纹理可直接对照。[原刊图版](https://pmc-oa-opendata.s3.amazonaws.com/PMC10259669.1/CAC2-43-685-g005.jpg)；[原刊补件](https://pmc-oa-opendata.s3.amazonaws.com/PMC10259669.1/CAC2-43-685-s001.docx)；[候选配准数据](supplement-results.json)
- 同项目 Leptin 正文图 1E 的四对同组全景／放大照片提供阳性对照：源图保留标出的局部框，此法在每对标记对应的组织纹理，取得 **80–137** 个几何内点，实测倍率 **1.786–1.897**。[原刊 PDF 第 7 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC11337928.1/PMC11337928.1.pdf#page=7)；[坐标与复算输出](assay-results.json)

## 来源、筛查方法和可比对的范围

锚点三篇：[TGM2，DOI 10.1002/cac2.12386](https://doi.org/10.1002/cac2.12386)、[CENPF，DOI 10.1002/cac2.12443](https://doi.org/10.1002/cac2.12443)、[Leptin，DOI 10.1002/cac2.12583](https://doi.org/10.1002/cac2.12583)。以 Europe PMC 共同作者检索式、胃癌、运动相关实验以及开放原始图版筛去综述等条目；加入按该次引文排序的九篇同线原始研究。基金监督委员会公布的十篇涉事论文作为[明确的排除项](https://kyc.zcmu.edu.cn/info/1167/5641.htm)。保留 DOI、原图直链、图注 XML 与文件指纹，便于交叉复查。

|筛查层|比较数|输出|
|---|---:|---|
|跨篇正文整图，直向与反向配准|1,634|[结果](cross-results.json)|
|由两份正式补件增加 13 幅 TIFF，比较包含至少一幅补图的图对（含同图扫描）|1,248|[结果](supplement-results.json)|
|三篇锚点的原刊 PDF 图像对象，固定照片候选窗和同类条件|2,642|[结果](assay-results.json)|

空间方法为 SIFT 描述符、双视向、RANSAC 几何拟合、亮度与高通纹理相关；全图目录中的左上角为像素原点。全图复算先执行 `python scan.py cross` 与 `python scan.py supplement`，照片候选窗执行 `python assay.py`（Python 3、NumPy、OpenCV、PyMuPDF）。程序按[清单](manifest.json)下载公开原刊原件，核对 SHA-256，并打印或写出候选定位。原件与补图由期刊及 PMC 保存。

## 证据边界与说明

这批跨论文整图匹配中，0 对达到本次的候选纹理与空间门槛；补件的 21 项空间候选落在重复版式、同图、同一细胞的分通道显示等情境。133 个候选窗的 9 个几何候选中，四项来自作者标注的放大图片，其余候选含文字或局部版式；病理核纹理不能从字标的相关性推出。阴性只涵盖本输入和匹配法，小范围裁切、变形、跨图未发布原件和低分辨率均可漏检。TGM2 中有 6 个具独立图注的正文对象纳入整图统计；排版标作续页或拆分的其他对象不纳入该统计。三篇锚点各图及脚注的实验结论不由本筛查验证。
