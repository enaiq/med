# scATAnno 基底细胞癌图 3：原簇对应表与参考库拆分

## 查证结果

**原研究图 4B 的编号把两个各 23 细胞的亚群分别定位为 Cluster6（Th1）与 Cluster8（CD8 TEx）。** 在 scATAnno 的图 3G，Cluster6 的 23 个细胞都归为 unknown，Cluster8 的 23 个细胞都标为原类型。把 [Satpathy 等图 4B](https://www.nature.com/articles/s41587-019-0206-z/figures/4) 的 14 个原免疫簇编号与 [作者提供的原图版本](https://github.com/Yijia-Jiang/scATAnno-main/blob/a45de92bc98ff2e7fb6ab9146c12c895ae399ed4/doc/_static/img/1.Reference_details-TIL.png)及 GEO 原始分组表对照，14 个簇各自的人数逐项吻合 scATAnno 图 3G 对应类型的人数。[对应表与条件复算](mapping-checks.json)，运行 `python3 verify_mapping.py` 可重算。

## 参考库的样本留出和供者留出

[刊文方法和 BCC 结果](https://pmc.ncbi.nlm.nih.gov/articles/PMC13568823/)说明参考库取自 17 个样本、22,008 个免疫细胞，两份测试样本在参考建库时留出。GEO 另有治疗前测试样本所属供者的治疗后访视，含 38 个原簇免疫细胞。可公布参考库供者和访视层级的纳入表，以核查留出层级。

[后续直接读取公开参考库](reference-atlas-addendum-zh.md)已确定实际成员，与下面的条件枚举分开。

## 核对边界

将原 GEO 的 14 个免疫簇全量纳入作为附加条件，排除两份测试样本，22 选 17 的 26,334 种组合中有 2 种恰好达到 22,008，两种都包括该另一访视。该条件强于论文的取细胞描述；若允许选用各样本的部分细胞，排除两个测试供者后仍有 4,622 种组合在人数上达到或超过 22,008。上述组合无法凭总数判定参考库真实的供者成员，且不构成重叠确证。
