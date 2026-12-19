# CPTAC-CM 黑色素瘤全切片：82 张公开子库的谱系与字段核对

## 已核事实

1. [Yoon 等 2026 表1](https://www.nature.com/articles/s41597-026-08123-0/tables/1) 的 82 张黑色素瘤切片，逐键匹配 [TCIA PathDB 现行目录](https://pathdb.cancerimagingarchive.net/system/files/collectionmetadata/202407/cptac_metadata_07-09-2024.csv) 的 **82 张切片、82 个标本、32 位供者**。四个 [Figshare v1 归档](https://doi.org/10.6084/m9.figshare.c.8010805) 的 SVS 目录各与表1的标签组完全对应：SSM 30、NM 31、LMM 18、ALM 3。标签组有 7 位供者出现于多个亚型；32 位供者中，30 位的其它切片也存在于当前母目录。
2. 当前 PathDB 与表1的同一切片键存在三类字段差异：一位供者的四张切片在表1均为男性、在 PathDB 均为女性；一张切片的 Race 为 Other 对 White；一位供者的两张切片在表1为 LMM、在 PathDB 的标本类型为 `normal_tissue`。后二者的 PathDB 患者疾病组织学字段仍列黑色素瘤。数据说明的 Stage 1 将当时归档中 114 张正常对照列入排除项目。
3. 在论文所印的 82 和 322 张分母下复算人口学比较：性别 53/82 对 183/322 得 Pearson *p* = **.20065**（刊 .19）；种族 81/82 对 300/322 得双侧 Fisher *p* = **.05945**（刊 .13）。与刊印的人口学比例及外组人数上限共同兼容的整数分母中，没有一个仅靠改变外组有效分母而复得该组印刷 *p*。

## 来源和方法

- [TCIA CPTAC-CM 版本清单](https://www.cancerimagingarchive.net/collection/cptac-cm/)：v11（2024-04-29）为 404 张 WSI/92 位，亦为 [Yoon 论文](https://doi.org/10.1038/s41597-026-08123-0) 的引用版本；v12（2026-10-21）为 777 张 WSI/182 位。当前 PathDB CSV 的文件名含 2024，但直接过滤 `Tumor=CM` 得 777 张、182 位，按 v12 现行目录口径对照。两版分母独立标明。
- 表1有 82 张、53 张标男性、81 张标 White。按论文 Stage 1 外组印 56.8% 男性与 93.2% White，固定 322 张时恰得到整数 183、300。性别按 df=1 Pearson 卡方，种族按概率不高于观测表的 Fisher 双侧精确检验。所有可行外组分母枚举结果和元数据缺失另见 [汇总](lineage-results.json)。
- 四个归档固定版本：[SSM](https://doi.org/10.6084/m9.figshare.32749864.v1)、[NM](https://doi.org/10.6084/m9.figshare.32748578.v1)、[LMM](https://doi.org/10.6084/m9.figshare.32748457.v1)、[ALM](https://doi.org/10.6084/m9.figshare.32749508.v1)。归档只做尾目录范围读取；本地按官方切片键、供者键计算。公开包仅留聚合和验证脚本。
- 复查需要 Python 3.9+、pandas 和 lxml：

```sh
python3 verify-lineage.py | cmp - lineage-results.json
# 可选：--table-html article-table1.html --pathdb-csv pathdb-2024-named.csv
```

## 先例与边界

原论文已经披露该数据是 CPTAC-CM 的子集，且亚型、肿瘤细胞比例等经过重新审阅。本次新增的是发布归档与临床表对照、目录字段差异、供者级交叠及印刷统计复算。截至 2026-12-19 UTC，按 DOI、题名及字段差异查 PubPeer、Blacklight、Metascience Observatory、勘误和当前仓库，未找到针对这些逐键或算术点的公开在先报告；[Crossmark](https://crossmark.crossref.org/dialog/?doi=10.1038%2Fs41597-026-08123-0) 所示版本以查询当时为准。

分类标签由病理审阅重订，当前标本类型字段与病例疾病组织学字段的含义不同；这些差异不裁定哪条记录正确。现行目录存在其它未选片，不意味着本次或任何下游模型的训练和测试已交叉。v11 的逐片旧表与作者原始统计名单仍需核验；重复切片和不同病例构成限制把按切片所得普通检验解释为患者级代表性。这是独立国际基础资源对照，并非国内主论文使用了这些数据。

