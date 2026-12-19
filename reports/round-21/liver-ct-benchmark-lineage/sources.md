# 原件、版本及复算路径

| 记录 | 证据位置 |
|---|---|
| [中国图象图形学报](https://www.cjig.cn/zh/article/doi/10.11834/jig.220423/) | DOI 10.11834/jig.220423；[发布 PDF](https://www.cjig.cn/rc-pub/front/front-article/download/56189762/lowqualitypdf/%E5%A4%9A%E5%B0%BA%E5%BA%A6%E8%87%AA%E9%80%82%E5%BA%94%E8%9E%8D%E5%90%88%E7%9A%84%E8%82%9D%E8%84%8F%E8%82%BF%E7%98%A4%E6%A3%80%E6%B5%8B.pdf#page=13) 第 13 页，小目标对比、表 5／6；20,281,870 字节，SHA-256 `5a431dfdbf1a9e5b0064bfbfa67dfba665c6ddcbee6ac39403ff3cb5dd7a063d`。 |
| [信息与控制](https://xk.sia.cn/cn/article/id/242c2934-57f9-4fcb-918b-ee0ca780b3ed) | DOI 10.13976/j.cnki.xk.2024.3203；[发布 PDF](https://xk.sia.cn/cn/article/pdf/preview/10.13976/j.cnki.xk.2024.3203.pdf#page=7) 第 7 页写层数、随机 8∶1∶1 及训练在线扩充；3,420,905 字节，SHA-256 `8e8777c636842e30d733c08f70ded89576ff00e32ca1c52c2f47c72d2f43d9b3`。预处理切片发布见 [ScienceDB](https://doi.org/10.57760/sciencedb.11107) 与 [DataCite](https://api.datacite.org/dois/10.57760/sciencedb.11107)，列 V1、两个文件、10,829,637 字节，访问标 Restricted。 |
| [npj Digital Medicine 2026;9:193](https://www.nature.com/articles/s41746-026-02371-5) | DOI 10.1038/s41746-026-02371-5；期刊 Results 的 “Evaluation metrics”、“Generalization to unseen domains” 及独立表页。[PMC 期刊版](https://pmc.ncbi.nlm.nih.gov/articles/PMC12949035/)；表页 HTML 摘要为当前快照，数值可按稳定表 URL 核对。 |
| [LiTS 组织者论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10631490/) | DOI 10.1016/j.media.2022.102680；数据部分将 3DIRCADb 原公档列入 LiTS 训练母池，且标签包含多种原发和转移病灶。 |
| [IRCAD 原 DICOM 档案入口](https://www.ircad.fr/research-and-development/data-sets/liver-segmentation-3d-ircadb-01/) | 20 例逐例下载，15 例有肝肿瘤；原目录同时提供患者影像、结构掩膜。 |
| [CADS 的具名 LiTS 副本](https://huggingface.co/datasets/huggingface/CADS-dataset/tree/main/0004_lits/images) | 对照器使用 `LITS_volume-<数字>_0000.nii.gz`，并保留明确前缀排除同号的 `LITS_test-volume-...`。 |
| [Task03_Liver 镜像的公开训练标签](https://huggingface.co/datasets/MedOtter/msd-liver/tree/main/labelsTr) | 对照器使用 `liver_<数字>.nii.gz` 训练标签；[MSD 数据发布论文](https://www.nature.com/articles/s41467-022-30695-9)。只用公开有标签训练子集，比较对象与原 IRCAD体积单独登记。 |
| [CHAOS 原始数据说明](https://chaos.grand-challenge.org/Data/) | 健康腹部器官；[参考标记页](https://chaos.grand-challenge.org/Evaluation/)定义 CT 仅肝、MRI 四个器官。 |

```sh
python verify-lits-slices.py
python verify-prompt-tables.py
python verify-ircad-volumes.py       # 默认 20 对；可传入 1 18 作快速核对
```

Python 3、NumPy、SciPy。直接发布的公用体积键只用于复算来源关系。数据处理仅输出聚合/公开标本键和二进制摘要，不转存任何影像或与任务无关的 DICOM 字段。几何报告对每例登记例级链接、CADS CT 与 MSD 标签 SHA-256、IRCAD 两个内部 ZIP SHA-256。IRCAD 外层 ZIP 为服务器动态输入快照，重复请求以两个内部 ZIP 为准。CADS 检索版本 `eee3c0a993636264fd04104f7e2a090c507c0c43`，MedOtter `6a5aad7ca262f2420d1bd4c2517b37b265db53eb`。
