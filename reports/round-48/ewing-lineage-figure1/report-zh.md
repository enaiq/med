# 2019 年尤文肉瘤转移图1：同一批7份转移芯片出现两次

[Li 等（浙江大学）原刊图1](https://pmc-oa-opendata.s3.amazonaws.com/PMC6549663.1/PMC6549663.1.pdf#page=4) 的 A、B 面板各展示7条绿色转移列。**A 面板7条均来源于 GSE12102；B 面板由 GSE17618 的3条和 GSE17674 的4条组成，图注将 B 全组标为 GSE17618。** 从图列继续追至 GEO 原 CEL，两个面板的7份转移芯片逐一相同；从两图各7个对象形成的49个配对中，恰好7对完整解压哈希相同。

正文第3页将298个差异基因的 GSE17618 指向1A、428个的 GSE12102 指向1B；第4页图注则将1A指向 GSE12102、1B指向 GSE17618。图1C内嵌标号为 **GSE12012**，第4页图注及第3页正文使用 **GSE12102**。第4页 A、B 原图绿色列的样本档案归属可以独立核对。

## 复验

- [原刊整幅 JPEG](https://pmc-oa-opendata.s3.amazonaws.com/PMC6549663.1/OTT-12-4153-g0001.jpg) 与 PDF 原嵌图同时核读。对原刊 PDF 第4页执行 pdfimages，嵌入 JPEG 为3776×3642，SHA-256 为 ba7de63fe8abac469d9d5aa8183f9c90e5004ba61c682aecf87da309959aaab3。原嵌图从左上为坐标零点，y＝250 的绿色连续范围为 A 的 x＝363–691、B 的 x＝1914–2244；切取两条栏目头做 OCR，对照原图人工复读。
- [A的原档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12102)、[B的一档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17618) 和 [B的另一档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17674) 用 [主报告来源清单](../ewing-lineage/sources.json) 固定。辅助脚本将公开图头与源档连回，仅保存图像坐标和汇总数。
   
      python verify-figure.py --cache ../ewing-cache --output recomputed.json

- 需要 Poppler 的 pdfimages、Tesseract 和主报告的 Python 依赖。[聚合结果](results.json) 含扫描边界、图面来源计数和哈希一致计数。

## 解释边界

该结论针对原刊两幅已展示的转移组织图列，识别的是同一原始芯片文件。它不确定火山图或全部检验的实际模型输入，也不推断操作动机或代替独立实验。
