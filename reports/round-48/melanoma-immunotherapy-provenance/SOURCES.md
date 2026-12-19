# 来源、方法和复跑

## 发行版定位

| 对象 | 正式出版、归档或附件 | 核查位置 |
|---|---|---|
| 境内主办的期刊 Wang 原文 | [Cancer Communications 45:747–773](https://doi.org/10.1002/cac2.70021) / [NIH 开放全文 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12328091.1/PMC12328091.1.xml) | §3.6 对五队列联合；图6G；主图6的 XML 资源为 g003 |
| Wang 原始图和补件 | [主图6原图](https://pmc-oa-opendata.s3.amazonaws.com/PMC12328091.1/CAC2-45-747-g003.jpg) · [正式补件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12328091.1/CAC2-45-747-s001.docx) | DOCX `word/media/image6.tiff` 为 S6，图 A 逐行抄录于 `wang-s6a-rows.csv`；图 B 有显示的风险集、癌种及横轴 |
| Gao 正式论文 | [Scientific Reports 15:10235](https://doi.org/10.1038/s41598-025-94931-0) · [NIH 开放全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11937249/) | 表1/2/3、训练和验证人数、模型投票定义、讨论 N=590 |
| Gao 训练组成正式附件 | [MOESM4 阴性表达 CSV](https://pmc-oa-opendata.s3.amazonaws.com/PMC11937249.1/41598_2025_94931_MOESM4_ESM.csv) · [MOESM5 阳性表达 CSV](https://pmc-oa-opendata.s3.amazonaws.com/PMC11937249.1/41598_2025_94931_MOESM5_ESM.csv) · [MOESM7 阴性行索引](https://pmc-oa-opendata.s3.amazonaws.com/PMC11937249.1/41598_2025_94931_MOESM7_ESM.csv) · [MOESM8 阳性行索引](https://pmc-oa-opendata.s3.amazonaws.com/PMC11937249.1/41598_2025_94931_MOESM8_ESM.csv) | 直接穷举训练预处理矩阵；以三字段机械确认实际训练集，只输出总匹配数 |
| Gao 正式代码 | [MOESM10，逆向对](https://pmc-oa-opendata.s3.amazonaws.com/PMC11937249.1/41598_2025_94931_MOESM10_ESM.r) · [MOESM13，稳定对](https://pmc-oa-opendata.s3.amazonaws.com/PMC11937249.1/41598_2025_94931_MOESM13_ESM.r) · [MOESM16，调用流程](https://pmc-oa-opendata.s3.amazonaws.com/PMC11937249.1/41598_2025_94931_MOESM16_ESM.r) | R 代码的列索引、阈值和流水线，仅阅读及哈希，复算用本仓库独立代码 |
| Gao 其他外验 | [MOESM2，表 S3/S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC11937249.1/41598_2025_94931_MOESM2_ESM.docx) | GSE168204 的组合药物和 8 样本准确率分母 |
| Nie 中山大学团队 | [Aging 11:11520–11534](https://doi.org/10.18632/aging.102556) · [正式原始 XLSX 补表2](https://pmc-oa-opendata.s3.amazonaws.com/PMC6932919.1/aging-11-102556-s003..xlsx) | 文章随机分组法、图2/3及补图2；`clinicopathological feature` 中读取原分数、反应、治疗与时点，原表只走本地读取 |
| Riaz 原试验与表达 | [Cell 原论文](https://doi.org/10.1016/j.cell.2017.09.028) · [GSE91061 数据档](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061) · [FPKM](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91061/suppl/GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz) | 官方 GEO 标题中 `Pt` 案例前缀、同一编号时间窗，已发表序列组内才用于连接 |
| Hugo 原研究与样本 | [Cell 原论文](https://doi.org/10.1016/j.cell.2016.02.065) · [GSE78220](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78220) | 公开 28 条、27 治疗前与 1 治疗中，标题前后字母属于同原病例号 |
| MGH 两批与对照 | [GSE115821](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115821) · [GSE168204](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168204) · [Du 原文](https://doi.org/10.1038/s41467-021-26299-4) | 按不同样本角色与时间；同患者复测为上游已披露的设计 |
| Prat 原队列 | [正式 Cancer Research 论文](https://aacrjournals.org/cancerres/article/77/13/3540/619915/Immune-Related-Gene-Expression-Profiling-After-PD) · [GSE93157](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93157) | Methods、Table 1 原病种、GEO 的公开 PFS 字段 |
| 其他试验源与注释 | [GSE123728](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123728) · [Entrez Homo sapiens 映射](https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz) | 患者编号为明示原字段；FPKM 是数值 Entrez 行、基因符号使用正规对应 |

## 复跑

环境：Linux 小端、Python 3.11+、NumPy、SciPy、openpyxl、g++（OpenMP）。作者原代码只读。附表、图、GEO 原件由各公共归档下载，仓库只留脚本、公开来源和聚合输出。

```sh
set -e
mkdir -p input
for n in GSE91061 GSE78220 GSE123728 GSE93157; do
  url="https://ftp.ncbi.nlm.nih.gov/geo/series/${n%???}nnn/$n/matrix/${n}_series_matrix.txt.gz"
  curl -fL --retry 2 "$url" -o "input/$n.matrix.gz"
done
for n in GSE115821 GSE168204; do
  url="https://ftp.ncbi.nlm.nih.gov/geo/series/${n%???}nnn/$n"
  curl -fL --retry 2 "$url/soft/${n}_family.soft.gz" -o "input/$n.soft.gz"
  curl -fL --retry 2 "$url/suppl/${n}_MGH_counts.csv.gz" -o "input/$n.counts.csv.gz"
done
curl -fL --retry 2 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91061/suppl/GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz' -o input/GSE91061.fpkm.csv.gz
curl -fL --retry 2 'https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz' -o input/hg-gene-info.gz
b='https://pmc-oa-opendata.s3.amazonaws.com/PMC11937249.1'
for i in 4 5 7 8 10 13 16; do
  case "$i" in 4|5|7|8) ext=csv;; *) ext=r;; esac
  curl -fL --retry 2 "$b/41598_2025_94931_MOESM${i}_ESM.$ext" -o "input/gao-s$i.$ext"
done
curl -fL --retry 2 'https://pmc-oa-opendata.s3.amazonaws.com/PMC12328091.1/CAC2-45-747-s001.docx' -o input/w-supp.docx
curl -fL --retry 2 'https://pmc-oa-opendata.s3.amazonaws.com/PMC12328091.1/CAC2-45-747-g003.jpg' -o input/w-fig6-final.jpg
curl -fL --retry 2 'https://pmc-oa-opendata.s3.amazonaws.com/PMC6932919.1/aging-11-102556-s003..xlsx' -o input/nie-aux.xlsx
g++ -O3 -fopenmp pair-histogram.cpp -o input/pair-histogram
OMP_NUM_THREADS=3 python3 verify-pair-testing.py input input/pair-histogram | cmp - pair-testing-results.json
OPENBLAS_NUM_THREADS=1 python3 verify-audit.py input | cmp - audit-results.json
OPENBLAS_NUM_THREADS=1 python3 verify-cohort-context.py input wang-s6a-rows.csv | cmp - cohort-context-results.json
sha256sum -c SHA256SUMS
```

Python 依输入各训练列的原表字节，全部基因对的数学比较在另写的 C++ 之中完成。区间重建以已公布两位小数界为精度；REML 数值容差可能跨 SciPy 小版本轻微浮动。最新可公开索引单独用 `python3 verify-prior.py` 复查，滚动网页或短期 HTTP 状态会变化。

## 先例范围

截至 2026-12-19 UTC，逐 DOI、标题、GSE 组合及“same patients”“data leakage”“FDR”“p.adjust”“Pooled”等定向检索原文、勘误、公开质疑和本仓库（GSE91061 / GSE78220 / GSE115821 / IMvigor210 默认分支索引）。Blacklight 与 Metascience 的直接 CSV 检验见 [prior-results.json](prior-results.json)，含每一公开查询的状态和哈希；[PubPeer Gao DOI](https://pubpeer.com/search?q=s41598-025-94931-0) · [PubPeer Wang DOI](https://pubpeer.com/search?q=10.1002%2Fcac2.70021)。共同人群的上游公开事实有原始出处，范围外出现的批评不能据此排除。
