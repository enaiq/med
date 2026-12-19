# GasHisSDB 像素复核附录：跨尺寸局部组织完全重合

**80×80 后段的 68 张裁块，与 160×160 前段 67 张裁块的角落逐 RGB 像素相同；120×120 后段另有 13 张与 160×160 前段 13 张逐像素相同。** 两种尺寸合计 81 个精确包含配对，匹配均位于同一类别文件夹。依据公开档案的零填充数字名，每尺寸每标签固定选 160 的首 800 与 80／120 的末 800。解码实际参与计数分别为 160 组 1,590 张、80 组 1,597 张、120 组 1,583 张；另有 30 张采用 RAR 压缩模式，由此复算的直接读件路径跳过。

## 来源与逐对定位

[GasHisSDB 作者发布 Figshare v1](https://doi.org/10.6084/m9.figshare.15066147.v1)，file ID 28969725，RAR 4,379,656,835 字节；实测 MD5 与官方记录一致：4b1f2fb48532bbe3998833a9e591a8a9。[Loddo 等正式论文](https://doi.org/10.3390/jimaging10080195) 表 8/9 公布 160 训练、120／80 测试；论文关联 [固定提交](https://github.com/MurkoZawa/HistopathologyClassification/tree/cf4df65ef322ac8d74f25d53324b5c80b4e55042) 的 [Riadattamento.mlx](https://github.com/MurkoZawa/HistopathologyClassification/blob/cf4df65ef322ac8d74f25d53324b5c80b4e55042/Riadattamento.mlx) 对归档 160 以 80% 按类分区进行拟合，[Combination.mlx](https://github.com/MurkoZawa/HistopathologyClassification/blob/cf4df65ef322ac8d74f25d53324b5c80b4e55042/Combination.mlx) 从本地 80 目录按类分相同比例并在 20% 端给出预测。[MathWorks 的 splitEachLabel 文档](https://www.mathworks.com/help/matlab/ref/matlab.io.datastore.imagedatastore.spliteachlabel.html)说明顺序方式与 randomized 选项。

按原 RAR 路径的尺寸、类别和数字位置找图；对 160 原图四个角分别取目标大小的子块，对两边在 D4 八种 90°旋转或反射中做相同的内容规约，并核对完整 RGB 字节 SHA-256。像素取样标准差、色值差排开平滑背景；阈值和所有裁窗坐标由脚本固定。结果 [results.json](results.json) 含若干可复跑对，坐标以 160 图文件中的存储方向计，零基。计数是已复得的精确实例，适用于相应训练前段与测试末段候选。

    curl -fL 'https://ndownloader.figshare.com/files/28969725' -o gashissdb.rar
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify-targeted.py gashissdb.rar --per-label 800 | cmp - results.json
    sha256sum -c SHA256SUMS

## 解释边界

复算以公开 RAR 的编号顺序模拟该代码的分区角色；论文实际本地目录顺序、缓存逐图清单及 120 的实际切分仍需原执行记录确认。此附录既不估计总体重合率，也不推断作者意图。完整的训练/测试像素覆盖、转角或非角落匹配属于另一个计量问题。
