# 原件与复核入口

| 输入 | 原件/出处 | 核对位置 |
|---|---|---|
| `wang.pdf` | [中华消化内镜杂志 PDF](https://zhxhnjzz.ijournals.cn/zhxhnjzz/article/pdf/NJ210020) | 印刷 785–786；PDF 15–16 |
| `wjg-tables.htm` | [WJG 正式表格](https://bpgweb.azurewebsites.net/1007-9327/tables/v31/i41/111184.htm) | 表 2、3、5、9 |
| `wjg.pdf` | [WJG 正式 PDF](https://f6publishing.blob.core.windows.net/e675d596-bb28-4559-92d8-b93720ba0527/WJG-31-111184.pdf) | 表 3、表 9，后者 PDF 24；方法式 4–6、11 |
| `edd-org.pdf` | [Ali 等挑战原刊](https://eprints.whiterose.ac.uk/id/eprint/190507/1/1-s2.0-S1361841521000487-main.pdf)，[官方归档入口](https://doi.org/10.21227/f8xg-wb80) | 挑战表 1、图 1 |
| `edd-mirror.tar` | [固定转换版本的公开下载指引](https://github.com/dataset-ninja/edd2020/blob/91f77d7f0c4a62e649b75809eb62918294955566/DOWNLOAD.md)，[转换程序](https://github.com/dataset-ninja/edd2020/blob/91f77d7f0c4a62e649b75809eb62918294955566/src/convert.py) | 从其首个 Supervisely 公开下载入口取得。只解码图片及必要位图字段，镜像不进仓库 |
| `endo-nature.pdf` | [Scientific Data 原刊PDF](https://www.nature.com/articles/s41597-026-07567-8_reference.pdf) | 技术验证第 4 页与 Table 4 |
| `endo-fig-api.json` | [Figshare 数据发布元数据](https://api.figshare.com/v2/articles/32056260) | 版本 2；本线只读发布元数据 |
| `menbi-dataset.py` 等四件 | [CAD-MENBI 作者源代码](https://github.com/xulouzhe/CAD-MENBI/tree/3cd812c9b0092d8cd8ffab225c5742197152439b) | 文件版本与摘要见 JSON |

Python 3.10+，Poppler `pdftotext`、Pillow、NumPy、PyMuPDF。脚本默认取上述原件；已有同名本地资料时：

```sh
python verify-wang.py --source-dir /path/to/sources
python verify-wjg.py --source-dir /path/to/sources
python verify-menbi.py --source-dir /path/to/sources
python verify-prior.py
```

各结果文件包括源摘要及核查数值。动态 HTML、API 页面摘要标识核查时快照；静态正式 PDF 和镜像集合胜于页面模板作为版本锚。期刊/归档原件与真实患者级行数据留在各来源。
