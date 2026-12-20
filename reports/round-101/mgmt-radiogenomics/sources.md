# 正式来源与本地复算输入

固定日期：2026-12-20。原始患者资料随其发布机构流转；本包只存发表的聚合数字、公式、像素校准位和审计结果。以下临床表均为其机构公开发行版，只在本地读取本次核查必需字段。

| 本地输入名 | 官方入口及原名 |
|---|---|
| `brats-2021-mapping.xlsx` | [RSNA-ASNR-MICCAI-BraTS-2021 TCIA](https://www.cancerimagingarchive.net/analysis-result/rsna-asnr-miccai-brats-2021/) 的病例映射 `BraTS2021_MappingToTCIA.xlsx`，或同一[官方历史目录](https://wiki.cancerimagingarchive.net/pages/viewpage.action?pageId=163873316)。使用源库列、原库公开键、BraTS 键、两个任务角色和二元标签。 |
| `ucsf-v2.csv`、`ucsf-v5.csv` | [UCSF-PDGM 官方发布页](https://www.cancerimagingarchive.net/collection/ucsf-pdgm/)的临床元数据旧版 `UCSF-PDGM-metadata_v2.csv`、当前 `UCSF-PDGM-metadata_v5.csv`；Detailed Description 的6个随访别名更正。版本说明与数据源论文 [10.1148/ryai.220058](https://doi.org/10.1148/ryai.220058)互为正控。 |
| `upenn-v21.csv`、`upenn-avail.csv` | [UPENN-GBM 官方发布页](https://www.cancerimagingarchive.net/collection/upenn-gbm/)的 `UPENN-GBM_clinical_info_v2.1.csv`、`UPENN-GBM_data_availability.csv`。数据来源论文 [10.1038/s41597-022-01560-7](https://doi.org/10.1038/s41597-022-01560-7)。 |
| `jiao-F003.png` | [焦等《磁共振成像》正式图3](https://www.med-sci.cn/cgzcx/article/cjmri-202311/images/1674-8034-14-11-005-F003.png)。只含汇总 ROC 的公开出版图。 |

[原刊聚合与固定附件 SHA-256](source-values.json)。程序仅接受上述指定本地文件，不负责下载临床、MRI或档案。用于目视核对的正式稿及图：

- [焦等，10.12015/issn.1674-8034.2023.11.005 原刊 PDF](https://www.med-sci.cn/cgzcx/article/cjmri-202311/1674-8034-14-11-005s.pdf)，SHA-256 `6aef337f992c40961e6cf181346ae0c23cef8a86757682cab32fd67cfffedd01`。p.25中英文摘要，p.26 §1.1、p.27随机划分及统计方法、p.28表1、p.29图3、表3。英文期刊公开索引亦有[同摘要](https://www.med-sci.cn/cgzcx/articlexml_en.asp?doi=10.12015%2Fissn.1674-8034.2023.11.005&html=)。
- [沙等，10.12015/issn.1674-8034.2022.07.002 原刊 PDF](https://www.med-sci.cn/cgzcx/article/cjmri-202207/1674-8034-13-07-002s.pdf)，SHA-256 `d7dd853ebac837729b02d422a9c0bbf902fb7d8ee86729f60faffebb76abf1bc`；p.6摘要及 p.9图4与表2给目标、病例数及 AUC。
- [沙等，10.3390/cancers15051440 原刊](https://www.mdpi.com/2072-6694/15/5/1440)，摘要、§3.2、§3.4–3.5与表1–3；图5原 PNG `61cb8dcc836c9d0be2614c17910d608ad556c05248d3ddaaa12edc94c3fd4a7d`，图9 `e6a3f283539a645ea3eddb78c236e3bb06bb04d4a0ae2f58cde0edfe6d92f09e`，图10 `9b2325a998c4fb6d5dcdff433657742689094b6425a1ff235fbcdfb10cc13144`，从期刊图表栏目取得。
- [吕等，10.12015/issn.1674-8034.2025.10.006 原刊 PDF](https://www.med-sci.cn/cgzcx/article/cjmri-202510/1674-8034-16-10-006s.pdf)，SHA-256 `22d87a199a88cadd45cb4a4a3f0d0a3860385199a66d458695f78a66bf4acffe`；p.35摘要，§1.5、表2及表3、§3讨论。
- [Baid 等挑战规范](https://arxiv.org/abs/2107.02314)，§2.1.2 是 MGMT 的竞赛二元标签定义。外验排重正控：[Chen 等，10.1002/acm2.70373](https://doi.org/10.1002/acm2.70373)，§2.1；[Astaraki 等，10.3389/fonc.2025.1679634](https://doi.org/10.3389/fonc.2025.1679634)，§2.1、§3.3。
