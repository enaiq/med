# 骨肉瘤 TCIA 补证：已发布 1024 像素图块的实际视野交叠

1. **按档案图块名字标出的相对坐标，原分辨率支持 3 对图块共享局部组织视野。** 重合区域占每张原图面积 **30.65%–56.34%**；在坐标直接对齐后，原分辨率灰度纹理高通相关 **0.8648–0.8911**，灰度平均绝对差 **1.0030–2.8559**（8位强度）。预设对齐位置在四个方向各移动24像素的对照最高高通相关 **0.0020**。这组匹配来自同父片命名下的1024×1024图块。
2. **Gouda 等 §3.1 对同一来源的原始 1,144 块写作彼此无空间重叠的整切片裁块。** 其 §5重申这项描述，并另行提示同患者交叉风险。表2四行所列类别数 **426+208+263+234=1,131**，表内总数印 **1,144**，两处相差 **13**。[Journal of Orthopaedics 原刊 10.1016/j.jor.2025.12.013，§3.1、表2与§5](https://jortho.org/optimized-data-augmentation-for-osteosarcoma-detection-in-deep-and-lightweight-networks/)
3. **源文件与图块身份分层核实。** 公开图块镜像的 **1,144/1,144** 个条目与 [TCIA 官方特征表](https://www.cancerimagingarchive.net/collection/osteosarcoma-tumor-assessment/)的文件标签一一闭合；整张 JPEG 字节重复组及整张解码 RGB 重复组均为 **0**。本次原分辨率确认的交叠对中，公开图块类别不同的有 **0** 对，跨档案两个打包目录的有 **0** 对。目录的共同源患者组为 **4**；这是归档的字段层而非论文分折。

## 方法和复算

在本地将 [TCIA 发布入口](https://www.cancerimagingarchive.net/collection/osteosarcoma-tumor-assessment/)的版本1特征表放入缓存为 `tcia-features.csv`；将来源目录已验证的 [CAIR-M3LLM 归档镜像主页](https://huggingface.co/datasets/CAIR-M3LLM/OsteosarcomaTumorAssessment)中对应同一发行的压缩包放入缓存为 `tiles.tar.zst`。两个输入的发行文件 SHA-256 见 [聚合结果](overlap-results.json)。图块数据保留在复核者本地。

先按本地文件名结构在同父片候选内计算矩形交集，初筛限定几何交集至少25%。将原图缩成128×128灰阶，去除高斯平滑背景后，按坐标对齐并筛选 (r>0.90) 候选。几何正控与排误：检验原 X/Y 顺序、转置顺序及位置尺度为1、2、4；只有原顺序、尺度1得到强匹配。以该预测的原像素平移坐标在1024图像内评估共同区域，依据原图纹理高通 (r>0.85) 和四方向24像素错移对照均低于0.50得到汇总。没有以像素相关去搜索最优平移。

```sh
OPENBLAS_NUM_THREADS=1 python3 verify-overlap.py --cache ./source-cache > rerun.json
cmp rerun.json overlap-results.json
sha256sum -c SHA256SUMS
```

需要 Python 3.11+、Pillow、NumPy、SciPy 和 `zstd`。原始 [Arunachalam 等来源文章](https://doi.org/10.1371/journal.pone.0210706)说明1024像素图块随机选取，更下游128像素子块另有重叠生成；本补件检验公开档案的1024父图块，区别于来源已明示的子块重叠。已按 Gouda DOI、标题、overlap、PubPeer、Blacklight、Metascience Observatory 查询；本次索引命中原刊、来源及既有患者级混用讨论，未找到上述几何和像素对照的同项审计。

## 边界

原图块的局部重叠与整张文件重复不同；重叠区域与整图块占优组织类别是不同单位。不同图块标签可能源于各自非重叠区域的组织构成。论文实际训练、验证与测试图块清单未由这项几何对应确定；表2未给出把原三类／原特征表四类变为其分析标签的逐块规则。该结果针对公开部署资料和论文描述，不判断作者意图或模型的真实泛化能力。
