# RSNA 多框标注：公开转换脚本的末框覆盖

**公开转换脚本对同一影像的多条阳性矩形覆盖保存，只绘制一个框。** 在 EVA-X 分割测试的 1,776 张影像中，997 张有多条框标注；这 997 张的任意单框均小于原框并集。以公开行顺序和原矩形栅格比较，前景从 215,048,738 像素变为 129,908,755，少 39.591%。在受影响的影像上，逐图末框与并集的面积比例中位数为 50.123%。

- [EVA-X 固定版转换代码](https://github.com/hustvl/EVA-X/blob/eedd642c85339b25682ceb574b644cb9afe88e62/segmentation/data_splits/rsna/prepare_rsna.py)按影像键向字典反复赋值，之后每影像调用一次矩形绘制。[RSNA 竞赛标注](https://www.kaggle.com/competitions/rsna-pneumonia-detection-challenge/data)的原始行由[复算程序](verify-rsna-masks.py)连接作者发布的训练和测试名单。运行 `python3 verify-rsna-masks.py` 对照[聚合结果及来源摘要](rsna-mask-results.json)。
- 末框掩膜相对原矩形并集的整体像素 Dice 为 .753187、IoU 为 .604090。这两个数比较的是标签定义。公开 MGCA 70/15/15 代码所得的集合另有差异，作为公开实现之间的对照。

## 解释范围

复算基于固定版源代码和公开标注；原框并集仍是矩形标注，不是病灶精细真值。证据不足以确定实际运行所用预处理版本、生成掩膜或模型预测，也不能把上述差值解释成已发表模型分数的改变量。
