# MIRIAD 版本对照｜同一组分类点估计与两套训练曲线

**两篇 2025 年正式发表论文的表1拆分、两数据库的六组分类点估计（表2，18 个数）与分类详报（表3周边）数值一致。** 图4均标为 ResNet50-Softmax 的训练/验证结果，均描述 100 轮；MIRIAD 验证损失曲线的第 66–70 轮区间，6 月版的近似最高值为 **1.12**，12 月版为 **0.059**。[六月原文](https://www.itmedicalteam.pl/articles/a-cnnbased-feature-extraction-and-machine-learning-approach-is-used-to-analyze-brain-mri-scans-for-the-diagnosis-of-alzheimers-dis-135312.html) · [十二月原文](https://www.frontiersin.org/journals/neuroscience/articles/10.3389/fnins.2025.1664418/full)

| 版本 | 图4来源 | MIRIAD 验证损失，约第 60–75 轮 | 第 66–70 轮近似最高值 |
|---|---|---:|---:|
| 2025-06-13 | [从上数第三个面板](https://www.walshmedicalmedia.com/articles-images-2025/ipjnn-approach-15025-g004.png) | 最高约 1.123（约第68轮）；列峰中位约 0.335 | 1.123 |
| 2025-12-15 | [左下角面板](https://www.frontiersin.org/files/Articles/1664418/xml-images/fnins-19-1664418-g004.webp) | 最高约 0.084；列峰中位约 0.052 | 0.059 |

逐幅以坐标轴刻度对齐横轴 epoch、纵轴损失，在 MIRIAD loss 面板分出图例所指的橙色验证曲线，比较沿 x 的暖色像素上沿。程序记录两个出版商图像的 SHA-256、原尺寸和配准坐标。18 项复印的点估计按（准确率、特异度、敏感度）为：

| 数据库 | Softmax | SVM | Random Forest |
|---|---:|---:|---:|
| ADNI | 99/98/99 | 92/91/87 | 95.7/88/79 |
| MIRIAD | 96/95/96 | 90/91/87 | 84.4/84/73 |

`python verify-jabli-figures.py` 可复验，依赖 Pillow/NumPy；结果见 [jabli-figures-results.json](jabli-figures-results.json)。

## 解释范围

两版有共同前两位作者；结果点估计一致而图线不同，支持追问重训、画图数据、模型与分母的沿革。图中损失为坐标轴配准后的近似读数，并非作者逐轮日志。模型重训后测试分类器得出相同的舍入点估计是可能的；图的差异与出版关系本身不证明捏造、复制图或违规重复发表。
