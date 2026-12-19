# 第 27 轮来源与复核路径

核查日期：2026-12-19 UTC。仅留表格录入、聚合、算法及输入校验摘要，病例影像及个体字段留在公开原档。

| 材料 | 版本与定位 | 取证范围 |
|---|---|---|
| [熊等，《生物医学工程学杂志》原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10600435/) · [PubMed](https://pubmed.ncbi.nlm.nih.gov/37879920/) | 10.7507/1001-5515.202211079；40(5):912–919。中文 §1.2、§2.1–2.3、表 3、摘要。 | 512×512 双线性、同预处理和跨库测试；四条固定 Dice/Jaccard/SE/ACC 数。 |
| [NLM Montgomery 手工掩码目录](https://data.lhncbc.nlm.nih.gov/public/Tuberculosis-Chest-X-ray-Datasets/Montgomery-County-CXR-Set/MontgomerySet/ManualMask/index.html) · [左肺](https://data.lhncbc.nlm.nih.gov/public/Tuberculosis-Chest-X-ray-Datasets/Montgomery-County-CXR-Set/MontgomerySet/ManualMask/leftMask/index.html) · [右肺](https://data.lhncbc.nlm.nih.gov/public/Tuberculosis-Chest-X-ray-Datasets/Montgomery-County-CXR-Set/MontgomerySet/ManualMask/rightMask/index.html) · [Jaeger 等数据原刊](https://qims.amegroups.org/article/view/5132/html) | 138 对二值手工掩码；本次按两个目录共用文件键，将每对源 PNG SHA-256 拼合再作总摘要。 | `3cfc52b3c788bd6c34687bf6794ae77ba3e3c226c86c1653385e62ddfa057533`。原始 CXR 和病史字段未参与统计。 |
| [毕等，《放射学实践》原刊](https://fsxsj.tjh.com.cn/ch/reader/view_abstract.aspx?file_no=20211223&st=alljournals) · [出版 PDF](https://fsxsj.tjh.com.cn/ch/reader/create_pdf.aspx?file_no=20211223&flag=1&journal_id=fsxsjzz&year_id=2021) | 10.13609/j.cnki.1000-0313.2021.12.023；36(12):1582–1586。印刷第 1583 页研究队列、第 1584 页结果、图 3，PDF 原始 2,527,390 字节。 | PDF SHA-256 `a128e8549ba159fc9b04d244f00a2397e8a733adba3f8f6ba38211b9d6c778c1`。复核时可使用 `pdftotext -f 3 -l 3 -layout file.pdf -`，双栏断行的原数字以印刷档为准。 |
| [储等，《信息与控制》原刊表 1–3](https://xk.sia.cn/cn/article/id/4508) · [期刊 DOI 摘要](https://xk.sia.cn/article/doi/10.13976/j.cnki.xk.2020.0242) · [原期目录](https://xk.sia.cn/fileXXYKZ/journal/img/cover/202006ml.pdf) | 10.13976/j.cnki.xk.2020.0242；49(6):728–734，中文原版表 1 的两列疾病特征及表 3 的阳性检出。 | 逐级表格与 JSRT 官方标签核对，另保留总命中 131/140 的复现控制。 |
| [Shiraishi 等主源](https://doi.org/10.2214/ajr.174.1.1740071) · [日本放射技术学会已经公布的坐标勘误](https://imgcom.jsrt.or.jp/caution/) · [英文修订表](https://imgcom.jsrt.or.jp/imgcom/wp-content/uploads/2015/03/CLNDAT_EN.txt) · [日文修订表](https://imgcom.jsrt.or.jp/imgcom/wp-content/uploads/2015/03/CLNDAT_JN.txt) | 原著 AJR 174(1):71–74，154 有结节、93 无结节。官方说明指出 2004 年 3 月之前的 CD-ROM 坐标需替换。 | 修订表两语各 154 行、坐标一一一致；读出必要分组后保留聚合。早版坐标问题属于已披露先例。 |
| [van Ginneken 等 SCR 源刊](https://doi.org/10.1016/j.media.2005.02.002) · [作者档案](https://zenodo.org/records/7056076) · [JPEG](https://zenodo.org/records/7056076/files/jpg.zip?download=1) · [TIFF](https://zenodo.org/records/7056076/files/masks.zip?download=1) | Med Image Anal 10(1):19–40、Zenodo 10.5281/zenodo.7056076。 | 247 JPG 与 247 TIFF 公共键一致；用 JPG 对照另一发布的低分辨率图像。 |
| [miniJSRT 官方页面](https://imgcom.jsrt.or.jp/minijsrtdb/) · [Segmentation02 固定下载](https://imgcom.jsrt.or.jp/imgcom/wp-content/uploads/2019/07/segmentation02.zip) · [学会教学档说明](https://www.jsrt.or.jp/data/wp-content/uploads/2020/04/1gazou_2019_10_secure.pdf#page=12) | 教学方公开 199／48 及 24 子集，并提示标签的教学性质。固定 ZIP 23,368,008 字节 SHA-256 `f1432af4fcbd69342cf1bf2ca3d0d43b9535cdc6b160b86191b5b67de2fdbf3c`。 | 识别两发布都是 JSRT；定量核查训练、测试与小子组的结节构成。 |
| [BME-MIT BSE-JSRT 原发布说明](https://www2022.mit.bme.hu/en/news/2013-04-18/bone-shadow-eliminated-images-of-the-jsrt-database) | Budapest University of Technology and Economics 的 Chest Diagnostic System Research Group，2013 年。 | 同源 247 胸片的算法骨影去除版本。毕等原文的 241 对是其使用的子集。 |
| [Chiu 等补充阳性来源对照](https://www.mdpi.com/2227-9059/10/11/2839) | 10.3390/biomedicines10112839，表 3，原组 154 有结节片。 | 全 154 的尺寸分组、年龄、性别数字对照。 |

## 公开先例与检索

[Casey Handmer 的源材料审计](https://science.caseyhandmer.com/alzheimers/) 提供从候选回到原件的流程。本轮的 JSRT 坐标修订、SCR 同源和 BSE 同源均已有项目方公开说明；本轮新增用于本次核查的是完整 NLM 掩码的准确率边界、刊 PDF 的 SSIM 汇总约束、140 组的逐级表界、以及以原档像素配准得到的 miniJSRT 组别结构。

[verify-prior.py](verify-prior.py) 实查 Blacklight 500 行索引和 Metascience Observatory 的 RNG、补件、作者、图像四索引（418、26、38、38 行），对 6 个 DOI、相关原文标识、模型与档案关键词的逐字命中均为 0。[冻结索引摘要](prior-results.json) 保留端点、返回状态及 SHA-256。国内三个 DOI 的 Crossref 查询返回 404、以原刊和 PubMed／期刊目录确认。对题名／DOI 与“勘误、撤稿、correction、retraction、PubPeer”的搜索保留官方 JSRT 勘误为已知对照。早期研究已有从 JSRT 154 阳性片中选 140 片的策略，例如[开放期刊原文](https://doi.org/10.1186/s12911-020-01220-z)，本轮的检测分母控制既使用历史先例，也把良恶粗分层与固定分层分别计算。检索范围限于上述可查条目。
