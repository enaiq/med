# RELEVANCE 追补：非劣再分析的登记终点和检验人群

## 已查证的问题

1. **2024 年公开方案和系统综述登记指定 PFS、完全缓解；2026 年再分析报告的是第 120 周研究者 ORR。** RELEVANCE 原刊的第 120 周研究者 ORR 由 CR／CRu 加入部分缓解（PR）构成；第 120 周研究者 ORR 格为 335/513、353/517；原共同主要终点的独立评审 CR／CRu 格为 247/513、274/517。[PROSPERO CRD42024607711](https://www.crd.york.ac.uk/PROSPERO/view/CRD42024607711)；[RELEVANCE 原刊表 2](https://www.nejm.org/doi/full/10.1056/NEJMoa1805104)；[2026 年再分析](https://link.springer.com/article/10.1186/s12885-026-16836-z)
2. **2024 年项目方案把按方案人群列为主分析、ITT 列为敏感性；2026 年论文实际为 ITT。** 2024 年方案的接受规则要求两种分析都支持非劣；2026 年正式刊文在 Methods 和 Limitations 主动说明：团队仅取得 ITT 组的结果。[2026 年再分析，Methods 和 Limitations](https://link.springer.com/article/10.1186/s12885-026-16836-z)

### 出版时钟

- [PROSPERO 登记](https://www.crd.york.ac.uk/PROSPERO/view/CRD42024607711)题为 *Clinically meaningful important differences in clinical outcomes for untreated, advanced follicular lymphoma*；正式落地的 Version history 列 v1.0 发布于 2024-10-30、v1.1 发布于 2024-11-14。现行 Main outcomes 分别列 PFS 与 CR 的最小重要差异（MID）；Notes 对修订列出排除进展期无症状受试对象及澄清偏倚评价方法。
- Farmer 等，*The re-analysis of the RELEVANCE trial to assess non-inferiority: Project protocol*，PenTAG／University of Exeter，2024-11-04，NIHR131921，NIHR Journals Library 文献号 2047148。扉页书目信息、p.2 的 PROSPERO 定位、p.6 与 p.8 表 1 的 PFS／CR、p.11 的 PP 首先与 ITT 后续均可逐项核对。p.8 另允许纳入不同缓解定义的研究并在分析中考虑差异。方案按可行性、方法细化、分析分阶段；阶段 2 再定具体方法和结局。
- 作为版本正控，[母试验欧盟登记](https://www.clinicaltrialsregister.eu/ctr-search/trial/2011-002792-42/results) “Substantial amendments” 明载 2016-02-08 将第 120 周 CR／CRu 分析从 644 人扩到所有随机者，另加第 120 周确认 CR 次要终点；2024-01-08 给终末 PFS 加入原事件触发以外的时间触发。[2026 年 Blood 母试验终刊](https://doi.org/10.1182/blood.2026033126)同样写明 456 个 PFS 事件或随访中位达 9.5 年，两者先到；10 年 PFS 46.4%／46.6%，与再分析的第 120 周 ORR 分属两个终点。2024 年中国共识引的 60%／59% 仍是正确的六年 PFS 数据。

### 同一 ITT 行的复算定位

以 R² 减 R‑化疗表示粗率差。均使用 513／517 随机分母，95% Wald 区间是同表的诊断性复算，单位为百分点。原正式优效检验和事后贝叶斯外推另据各自方法。

| NEJM 表 2 的 120 周项目 | R²／R‑化疗应答 | 粗差值（95% Wald 区间） |
|---|---:|---:|
| 独立评审 CR／CRu | 247／274 | −4.85 [−10.95, 1.25] |
| 独立评审 ORR | 312／336 | −4.17 [−10.07, 1.72] |
| 研究者 CR／CRu | 283／299 | −2.67 [−8.72, 3.39] |
| 研究者 ORR | 335／353 | −2.98 [−8.73, 2.77] |

调用同目录 [verify.py](verify.py) 的 `wald_rd(a, 513-a, b, 517-b)` 可复算四行。

### 限度与声明

PROSPERO 是文献综述环节的登记，PP／ITT 接受规则依据项目方案；二者均与原临床试验登记分开。出版级比较对应已定位版次，阶段 2 完整修订史和原分析程序不在此证据中；未获 PP 是正式刊文给出的限制。该比较不判断更改动机，也不给出个体治疗结论。
