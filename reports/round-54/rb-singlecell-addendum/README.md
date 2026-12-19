# R54 补证：原始单细胞档按患眼计量

## 结果

[王等《眼科学报》2026，图7](https://journal.gzzoc.org.cn/article/5880) 的单细胞分析使用 [GSE166173](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166173)。用发布的[834 MB GEO原档](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166173/suppl/GSE166173_RAW.tar)逐个读取13个10x计数矩阵，核到 **112,661个原矩阵细胞条码**，其中9份胎儿/胚胎视网膜95,497、2份患眼配对正常区域5,647、2份同患眼肿瘤11,517。王等图7B所示 TISCH2 标注图的八类统计量合计90,603。母档病例设计仍是两个独立患儿。

将同一组织文库内各细胞的基因计数先相加，再按每万总 UMI 校正，以同患眼肿瘤减正常区；比较王等正文的12项整合组织表达方向。两个患眼均符合方向的是 **7项**（ANXA4、CDC20、DPP4、FMN2、HES6、IRS1、SALL1）；两个患眼均呈反向的是 **4项**（CCDC146、ESRRB、HSPA2、ZNF385B）；CLIC1 两对呈不同方向。例：

| 基因 | 王等整合组织方向 | 原始单细胞按患眼聚合的方向 | 两对平均差（每万 UMI） |
|---|---|---|---:|
| SALL1 | 高 | 两对均高 | +0.9650 |
| IRS1 | 低 | 两对均低 | −0.0565 |
| HSPA2 | 高 | 两对均低 | −0.1868 |
| ZNF385B | 低 | 两对均高 | +0.1715 |

这种汇总让每个患眼提供一个差值；两对方向相同时，双侧配对精确 P=.5。结果文件仅存各组计数范围、组汇总和一致方向数。

```sh
export OPENBLAS_NUM_THREADS=2
python3 verify-pseudobulk.py --download --cache geo > rerun.json
cmp singlecell-results.json rerun.json
```

Python 3.11+、NumPy、SciPy、threadpoolctl。程序直接访问GEO官方压缩包，保留 SHA-256、样本组汇总及方向统计。无需解包进仓库。

## 范围

该复算使用全部发布的原始计数，比较同一患眼两种组织区域的整体组成；王等图7C按 TISCH2 注释的特定细胞类型比较，并列的是细胞层 q 值。两种定义回答不同问题，细胞过滤可改变90,603的分母与方向。本补证提供供者层与组织层敏感性，不将两种分析直接等同。
