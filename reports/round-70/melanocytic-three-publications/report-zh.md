# 黑色素病理全切片：同一组材料与诊断结果在三刊复现

## 已核事实

1. [石田蕾等 2022，图5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9927722/)、[Bian 等 2025，Figure 5，刊第92页](https://journal.uthm.edu.my/index.php/jscdm/article/download/18105/7349/101374#page=7) 与 [Nasir、Setiawan 2026，Figure 5，刊第262页](https://journal.unpacti.ac.id/index.php/JSCE/article/download/2697/1413#page=8) 刊载对应的九个病理图版：同一张染色模板，两张外验病理图块及每张各三种校正结果。上排红框、下排不规则黄色描线及组织结构逐幅对应，后两刊英文图注和字母顺序一致。
2. 三文均记载上海三个中心、2001–2018年、711 位患者（218 恶性、119 不典型、374 良性）、981 张玻片（457/142/382）。三张数据分组表 **24 个计数格**、染色结果表 **6 个数值**、诊断结果表 **16 个数值**全部对应。诊断值包括外验 **90.70% 与 macro-F1 0.949**；对这两值的患者单位和弃判穷举另见本轮《43 人外验的准确率、F1 和弃判口径》。
3. 石文和 Bian 文均署张家意（Jiayi Zhang）。Bian 全文第93页贡献栏将数据收集列给 Qian Bian，成果分析列给 Qian Bian 与 Elcid A. Serrano；其参考文献表的石文 DOI 出现 0 次。Nasir 与 Setiawan 正文、引文表引用 Bian 2025，并在§3.1沿用同一上海中心及入组年限。Nasir 刊网页署名一人，正式 PDF 首页署两人；本文按后者称呼。

| 期刊原件 | 数据分组 | 染色和诊断 | 图5 |
|---|---|---|---|
| [石 2022，10.7507/1001-5515.202203080](https://pmc.ncbi.nlm.nih.gov/articles/PMC9927722/) | 表1 | 表4、5 | [NIH 图版](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/f161/9927722/3bb3dd95f9b0/swyxgcxzz-39-5-919-5.jpg) |
| [Bian 2025，10.30880/jscdm.2025.06.01.006](https://journal.uthm.edu.my/index.php/jscdm/article/view/18105) | 第91页表1 | 第92页表3、4 | PDF 第7页 |
| [Nasir、Setiawan 2026，10.61628/jsce.v7i3.2697](https://journal.unpacti.ac.id/index.php/JSCE/article/view/2697) | 第262页表1 | 第263页表3、4 | PDF 第8页 |

诊断表同序四行为 `93.38/.933/76.74/.843`、`91.18/.889/88.37/.901`、`92.65/.902/88.37/.859`、`94.12/.938/90.70/.949`。图像质量同序 SSIM 为 .902/.880/.963，PSNR 20.024/22.821/32.622 dB；印尼稿 PSNR 用小数逗号。

## 复核

[脚本](verify-chain.py) 对两篇刊版 PDF 的表格文本使用原件提取，与石 2022 NIH 正文的表1、4、5转录量逐格核对；另从刊版内嵌图直接取作图区，对九个同位图块做裁边归一和灰度相关。 [机器可读结果](chain-results.json) 保留公开原件的 SHA-256、原图分辨率及对应值。依赖 Python 3、NumPy、Pillow 与 Poppler 的 `pdftotext` / `pdfimages`：

```sh
python3 verify-chain.py | cmp - chain-results.json
# 已下载原件时也可指定 --shi-image、--bian、--nasir。
```

## 检索与边界

截至 2026-12-19 UTC，按三刊 DOI、题名及重复、勘误、撤稿关键词查公开记录、PubPeer、Blacklight、Metascience Observatory 与 med 既有目录，未定位已公开的这组三刊逐图逐数对照。Nasir 正文的印尼语境是背景，明确列出的数据来源是上海。论文的版面复现不能判定复用授权、原始数据归属、患者个体身份或研究人员动机；是否重分析与三稿间披露范围仍需原始文件核实。

