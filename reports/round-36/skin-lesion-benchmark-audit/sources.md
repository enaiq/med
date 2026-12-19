# 原件、版本与复算入口

取件日期：2026-12-19 UTC。仓库只附聚合记录、已发表图表数字的转录和复算程序。

## 中文原刊与比较源

| 文献 | 证据位置 |
|---|---|
| [白世强、蔡益人、李丽宏：基于伽马变换与小波卷积的皮肤癌精确检测](https://castjournals.cast.org.cn/joweb/wxdtxjs/CN/10.3969/j.issn.1003-3114.2025.05.012)；[编发目录副本](https://wxdt.cbpt.cnki.net/portal/journal/portal/client/paper/a1490b1c70305e49ab1d4b697b9013cd) | 《无线电通信技术》51(5):993–1007；§4.1 数据集，§4.4 指标和图 11 轴定义，§4.5 表 3/4 比较及参考文献。|
| [出版 PDF](https://castjournals.cast.org.cn/joweb/wxdtxjs/CN/PDF/1251893510224425537) | 13,780,887 字节，SHA-256 `4deed11d559e19e2100eff0f666ec4435425ea3514f64458b7547d02017cdd98`；第 7 页（p.999）§4.1、图 8，第 9–10 页（p.1001–1002）表 2、§4.4，第 10 页（p.1002）图 11，第 11 页（p.1003）表 3/4。|
| 原图 11 由出版 PDF 第 10 页的 1,788×1,496 JPEG 提取 | 404,772 字节，SHA-256 `949e21355d7676db094385f64ed9640fa9d098c183b14a8fed10b11dcc4434dd`；一份原图手工转录在 `verify-sft.py` 的 `FIG_ROWS` 中。|
| [Patil 等原刊 PDF](https://www.irjms.com/wp-content/uploads/2024/10/Manuscript_IRJMS_01289_WS.pdf#page=3) | 10.47857/irjms.2024.v05i04.01289，二元数据章节和表 1 “ResNet (16)”行；对应白文参考文献 45。|
| [Yang 等 MedMNIST v2](https://www.nature.com/articles/s41597-022-01721-8)；[基准作者代码](https://github.com/MedMNIST/MedMNIST) | 28×28 的 DermaMNIST 为 HAM10000 的衍生分折。白文参考文献 32–33 将 MedMNIST v1/v2 用作比较。|
| [Abhishek 等原始队列审计](https://www.nature.com/articles/s41597-025-04382-5)、[其固定复核仓库](https://github.com/kakumarabhishek/Corrected-Skin-Image-Datasets/tree/ac655ac5a5b93264c57d69d6d520778d915bfc89)、[数据注册](https://zenodo.org/records/12739457) | 已公开 DermaMNIST 原分折的训练/验证/测试病灶交集；仓库存原版 NPZ、逐序 split/影像联结、原始及修正版源表。|
| [Tschandl 等 HAM10000](https://www.nature.com/articles/sdata2018161)、[源数据注册](https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/DBW86T) | 10,015 图，多图可对应同一病灶键，源冠名与病理标签方法。|
| [ISIC 2019 官方下载](https://challenge.isic-archive.com/data/#2019)、[挑战原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9295694/) | 公布 25,331 张官方训练图、8,238 张官方测试图；官方训练来源包括 HAM10000，官方测试另按病灶划分。|
| [Sarker 等 LGGC-Net](https://www.nature.com/articles/s41598-026-48724-8)、[表 2 发行版 PDF 第 5 页](https://pmc.ncbi.nlm.nih.gov/articles/PMC13247237/pdf/#page=5) | Dataset、Table 2、Data availability；仅核七分类 ISIC 2019 → HAM10000。|
| [Sarker 作者 notebook 版本](https://github.com/aminur-sarker6232/Skin-Lesion-Analysis-Using-CNNs/blob/94ff81a7d6251ad69d2de672a1dd7e37af0cd4fb/Skin%20lesion%20classification%20using%20ISIC2019%20dataset.ipynb) | 冻结版本 `94ff81a7d6251ad69d2de672a1dd7e37af0cd4fb`；第 4 个单元读取目录，第 11、15 单元保存两个测试路径的不同启用状态。|

## 本地冷验

两份复算脚本的 `SOURCES` 或 `FILES` 给出固定的下载 URL 及 `--source-dir` 需要的文件名。每个原件的快照 SHA-256、字节数和 URL 分别写入 [sft-results.json](sft-results.json) 和 [lggc-results.json](lggc-results.json)。对固定缓存运行：

```sh
python verify-sft.py --source-dir /path/to/cold-inputs > sft-audit.json
python verify-lggc.py --source-dir /path/to/cold-inputs > lggc-audit.json
```

SFT 用 NumPy 核对 NPZ、用 PyMuPDF 原字节提取出版图；仅做算术时 `--arithmetic-only` 使用 Python 标准库。LGGC 用 Python 标准库读取 CSV 和 notebook 的 JSON 文本。
