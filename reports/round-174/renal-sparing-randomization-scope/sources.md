# 可追溯出处

| 标签 | 正式出处 | 取值和位置 |
|:--|:--|:--|
| CN-1 | 陈等，《临床泌尿外科杂志》2024;39(11):950–953,959，DOI [10.13201/j.issn.1001-1420.2024.11.003](https://lcmw.whuhzzs.com/article/doi/10.13201/j.issn.1001-1420.2024.11.003) | [出版方PDF印951](https://lcmw.whuhzzs.com/data/article/lcmw/preview/pdf/lcmnwkzz-39-11-950.pdf#page=2)表1、方法的基线分位数；[印952](https://lcmw.whuhzzs.com/data/article/lcmw/preview/pdf/lcmnwkzz-39-11-950.pdf#page=3)全组术后eGFR、病理分期、表2及长随访29人句；[印953](https://lcmw.whuhzzs.com/data/article/lcmw/preview/pdf/lcmnwkzz-39-11-950.pdf#page=4)讨论中的[7–8]。 |
| EU-1 | Van Poppel 等，《European Urology》2011，DOI [10.1016/j.eururo.2010.12.013](https://pubmed.ncbi.nlm.nih.gov/21186077/) | 正式公开摘要，随机两臂及两个检验，确诊及合格的分析集、进展与肾癌死亡；EORTC [主办方公开结果文章](https://www.eortc.org/blog/2011/04/28/nephron-sparing-surgery-and-radical-nephrectomy-compared-in-the-treatment-of-renal-cell-carcinoma-in-eortc-trial-30904/)独立对读。 |
| EU-2 | Scosyrev 等，《European Urology》2014，[10.1016/j.eururo.2013.06.044](https://www.sciencedirect.com/science/article/abs/pii/S0302283813006593)；NCT00002473 | 正式出版摘要及Methods，273/268随机，按随访测量/资料完整度减少为259/255，三档阈值和差的印数。 |
| CN-2 | Yao 等，《Cancer Medicine》2024，[10.1002/cam4.7336](https://onlinelibrary.wiley.com/doi/full/10.1002/cam4.7336) | 上海交大新华医院等，Discussion L530–534与参考书目[26] L719，混合印版的HR和P以及按病理限定口径。 |
| TR-1 | 《Journal of Urological Surgery》2020，[10.4274/jus.galenos.2020.3217](https://jurolsurgery.org/articles/predictive-factors-for-postoperative-decline-in-renal-functions-following-partial-nephrectomy-preliminary-results/jus.galenos.2020.3217) | Discussion L180及参考[18]，同一组数于2020年已公开刊载；只用于区分先行表述。 |

```sh
python3 verify.py > /tmp/r174-results.json
diff -u results.json /tmp/r174-results.json
```

只需Python标准库。脚本仅复算公开文献的汇总数、整数区间及合成的风险集候选；对Fisher各格和风险集96另以独立实现冷核。
