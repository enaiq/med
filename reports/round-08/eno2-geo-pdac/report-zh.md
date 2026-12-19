# ENO2 胰腺癌图 1a：芯片表达单位、参照探针和样本数

## 查证结果

1. **方法把两个 GEO 数据集的表达描述为相对 β-actin 的 FPKM；两个归档都提供 Affymetrix 芯片的 RMA 信号。** [GSE28735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28735) 的平台是 GPL6244，[GSE15471](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15471) 的平台是 GPL570。[FPKM](https://docs.gdc.cancer.gov/Encyclopedia/pages/FPKM/) 以比对的测序片段为计量对象。见 Zheng 等 2020 年 [原刊 Methods，第 10 页](https://www.nature.com/articles/s41392-020-0146-6.pdf#page=10) 与 [图 1a](https://www.nature.com/articles/s41392-020-0146-6/figures/1)。
2. **第二个数据集的双侧配对检验对 ACTB 处理敏感。** 原图 1a 标为 β-actin 相对表达且 P < 0.001；GSE15471 使用其公开的三个仅标注 ACTB 的非技术控制探针，分别以 RMA 对数强度差归一化，P=0.06037、0.05857、0.14485。原 ENO2 探针强度直接比较为 P=4.03×10⁻⁸，肿瘤平均值高于正常。结果同时保留这两个可复算口径。
3. **同篇组织样本数字出现两种记录。** 图 1e 的 ENO2 印迹和图 3i 的 ENO2 K394 乙酰化图各列出 12 对肿瘤与邻近组织；方法在 271 例组织芯片队列外明列 5 对和另 8 例按肝转移分组的组织。见[原刊 PDF 第 3、6、10 页](https://www.nature.com/articles/s41392-020-0146-6.pdf)。图 1f/3j 的 4+4 转移状态样本与方法所列 8 例相符。

## 核查口径

论文 [DOI 10.1038/s41392-020-0146-6](https://doi.org/10.1038/s41392-020-0146-6)，发表于[四川大学华西医院主办期刊](https://www.nature.com/sigtrans/partner) *Signal Transduction and Targeted Therapy*。图的正文段确实称原始资料为先前发表的芯片数据；方法另载 FPKM，因此本项核查首先对齐处理单位和原件。

- 根据原作者提交的 [GSE15471 series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15471/matrix/GSE15471_series_matrix.txt.gz)，78 个芯片条目中含 6 个 `_rep` 技术重复，按同一受试者配对后为 36 对。以保留主测定为主分析；先在样本内平均技术重复给出相近区间。
- [GSE28735 series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE28nnn/GSE28735/matrix/GSE28735_series_matrix.txt.gz) 含 45 对。GEO 平台注释确认为 [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570) 的 ENO2 探针 `201313_at`、ACTB 探针 `200801_x_at`、`213867_x_at`、`224594_x_at`，以及 [GPL6244](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244) 的 ENO2 `7953532`、ACTB `8137979`。GPL570 多基因探针及 AFFX 技术质控探针另属其他口径。
- 以 `log2(ENO2)-log2(ACTB)` 为同一样本的对数尺度归一化信号，另作线性尺度 `2^(ENO2_RMA-ACTB_RMA)` 配对检验。图中给的是配对 t 检验，分析始终用受试者配对。程序仅输出组级数值。

| 数据 | 配对 | 直接 ENO2 RMA：P | ACTB 对数尺度：P | ACTB 线性尺度：P |
|---|---:|---:|---:|---:|
| GSE28735 | 45 | 4.49×10⁻⁸ | 0.0005200 | 0.0024234 |
| GSE15471，ACTB 200801_x_at | 36 | 4.03×10⁻⁸ | 0.0603688 | 0.1903950 |
| GSE15471，ACTB 213867_x_at | 36 | 同上 | 0.0585704 | 0.1080980 |
| GSE15471，ACTB 224594_x_at | 36 | 同上 | 0.1448489 | 0.3039239 |

运行 `python verify.py`（NumPy、SciPy）可下载 GEO 及期刊原件、核对哈希并复现[汇总](results.json)；[排重快照](prior-checks.json)包含带阳性对照的既有记录查询。

## 解释与证据边界

原始 ENO2 芯片信号重现较高的肿瘤表达。直接将两个已取对数的数值相除也可重现显著差异，和线性相对表达或对数差是不同定义。文章图面未给原始处理代码、具体探针和相对尺度；归一化敏感性指向应核对的计算环节。5 对与 12 对可由多批材料或队列交叠解释，核实需要组织流转表。这里的证据支持核对表达单位和图表构成，作者意图与功能实验结论不从这些检查外推。
