# MRC COIN：总生存的组序与三层人数

## 已核刊载差异

1. **中国临床肿瘤学会官网资讯在同句先列加用西妥昔单抗组、后列对照组，再刊中位总生存 17.9 对 17.0 个月。** 对齐这个组序，Maughan 等原刊在 KRAS 野生型成人比较中分别列 17.0 和 17.9 个月；原刊原句明示 17.9 属对照组、17.0 属加药组。两处数相同，按所列组序的对应相反。[CSCO 官网资讯，COIN 段](https://www.csco.org.cn/cn/ncontent.aspx?oid=7554) · [Lancet 原刊 Findings](https://www.sciencedirect.com/science/article/pii/S0140673611606132)

## 三层刊载人数

| 数字 | 出版统计角色 |
|---:|---|
| 2,445 | COIN 三臂整体随机人数，即国内句中的试验背景数 |
| 1,630 | 原刊 A、B 两臂的比较，815＋815 |
| 729 | A、B 文的主要总生存比较所列 KRAS 野生型部分，367＋362 |

开放原文把 2,445 和 1,630 放在同一分流句；作者伴随发表另比较 A、C 两组，每组 815。英国 NIHR 正式证据表列出成人资格为 18 岁及以上。[开放原文 Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC3159415/) · [A/C 伴随原刊摘要](https://pubmed.ncbi.nlm.nih.gov/21641867/) · [NIHR 证据表](https://www.ncbi.nlm.nih.gov/books/NBK262658/)

## 复验

`node verify.mjs` 读取 `evidence.json`，复核三层人数和把原刊中位数换到中文句所列组序后的对应。参考输出见 `results.json`，覆盖见 `prior-check.md`。

## 边界

国内资讯的三臂总数在这里当作试验背景，不据此认定该网页另报了一个两臂样本量。中位数问题是同句的组序与原文明确对应之间的差别；未判断作者本意、疗效、治疗实施或更广泛传播。另一期会议资料的直接入口错误后原及等价继续停，任何早期应答值均未纳入。
