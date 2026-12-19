# StateNet 细胞系识别基准：五折模型状态与发表日志

## 核对结果

1. **作者公开实现把模型与 Adam 只初始化一次，并交给五折循环依次更新。** 第一折训练集就是其余四折验证集的并集。若循环按这条状态路径完成，第二至第五折的所有验证细胞均在第一折训练过。每折末尾的清梯度操作保留模型权重和优化器状态。
2. **发表补表 S5 的 200 个准确率值逐一还原为完整数据的训练／验证整数计数。** 159,372 个细胞中 15,938 个留为 10% 测试，五折池为 143,434 个；前四折训练／验证分母各为 114,747／28,687，末折为 114,748／28,686。公开读入脚本的默认试跑分支另抽取 1,000 个记录。
3. **五折日志的开折轨迹与状态延续相符。** 第一折第 1 轮训练准确率为 87.622%、训练损失 0.3439；第 2–5 折的第 1 轮分别为 99.910%–99.931%、0.0341–0.0454，接近前折末值。
4. **论文列出的 BioCode 与 GitHub 两份归档包含相同的 9 个文件。** 两个 ZIP 的封装字节不同，注释指向同一提交，解包后的文件路径和字节逐项一致。
5. **公开脚本把一次无参数模型调用传给保存操作。** 保存点在第一折末尾，模型 `forward(self, data)` 的数据参数为必填；若执行到这一行，调用即中断。

## 证据与复算

Wen 等，[*Genomics, Proteomics & Bioinformatics*](https://gpb.big.ac.cn/about)，[DOI 10.1093/gpbjnl/qzaf123](https://doi.org/10.1093/gpbjnl/qzaf123)。[正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13833375/)的 StateNet 方法描述先随机划分 90%/10%，再对训练段执行五折；[发表补件](https://pmc-oa-opendata.s3.amazonaws.com/PMC13833375.1/qzaf123_supplementary_data.zip)的 `Verification Results Record`（S5）含五折各 20 轮的训练、验证准确率和损失。

刊文直接链接的 [GitHub 固定代码](https://github.com/ZebinWen/Pan-cancer-Cell-Line/tree/9a94474516a37055877e08e9f0d243fc50b2d26b)：[`Train.py` 106–145](https://github.com/ZebinWen/Pan-cancer-Cell-Line/blob/9a94474516a37055877e08e9f0d243fc50b2d26b/StateNet/Train.py#L106-L145)在循环外构造模型和 Adam，并在轮内持续更新；[`Train.py` 169–174](https://github.com/ZebinWen/Pan-cancer-Cell-Line/blob/9a94474516a37055877e08e9f0d243fc50b2d26b/StateNet/Train.py#L169-L174)显示保存调用和清梯度。[`data_loader.py` 35–47](https://github.com/ZebinWen/Pan-cancer-Cell-Line/blob/9a94474516a37055877e08e9f0d243fc50b2d26b/StateNet/data_loader.py#L35-L47)固定了试跑分支和 90%/10% 比例。发布路径的验证损失把每批的均值相加，除以细胞数；训练损失则先按每批细胞数加权。两条曲线的纵坐标因此对应不同汇总公式。

五个互斥折记为 V₁ 至 V₅。第一折以全集去除 V₁ 为训练数据，故 V₂ 至 V₅ 的成员全部出现在第一折训练；后续模型与第一折使用的是同一组状态。运行 `python3 verify.py` 可对分折成员做任一互斥五折划分的集合核验及三个合成顺序的对照复算，输出 [results.json](results.json)。若每折新初始化，合成对照五折的重叠均为零。运行 `python3 verify_table.py`（openpyxl）重建发表的最小公分母并计算计数误差，输出 [table-checks.json](table-checks.json)。

从 [国家基因组科学数据中心 BioCode BT008033](https://ngdc.cncb.ac.cn/biocode/tools/BT008033) 的 Download 选择 v1.0（2025-11-23）下载 `Pan-cancer-Cell-Line-main.zip`，并下载 [GitHub 固定提交 ZIP](https://codeload.github.com/ZebinWen/Pan-cancer-Cell-Line/zip/9a94474516a37055877e08e9f0d243fc50b2d26b)。运行 `python3 verify_archives.py BioCode.zip GitHub.zip` 核对两份 ZIP；[校验值及逐档案结果](archive-checks.json)保留了封装和每个文件的 SHA-256。

样本门槛、补表标识与两列指纹另见[样本范围补充核查](sample-scope-zh.md)；生存分析中所报样本数与项目病例数另见[临床分母核查](clinical-units-zh.md)。

## 核对边界

论文完整日志的分母与公开默认小样本设置不同，且公开脚本存在中断点；没有取得产生 S5 的完整执行记录。日志和公开状态路径相容，但尚不足以判定作者实际运行参数、每折初始化方式或研究者意图。也不把五折记录当作发表的未接触 10% 留出集成绩。建议提供每折索引、初始化或权重摘要及独立留出运行结果，以区分出版轨迹与公开示例。

公开查重见 [prior-checks.json](prior-checks.json)。固定提交是论文所链 GitHub 的公开版本（提交时间 2025-02-02）；BioCode BT008033 与该版本逐文件相同，两处归档共同表明所公开版本的行为，仍不能确定出版日志所用的运行副本。
