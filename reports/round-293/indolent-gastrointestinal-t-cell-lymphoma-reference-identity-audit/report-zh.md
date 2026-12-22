# 第293轮｜胃肠道惰性T细胞淋巴增殖性疾病：参考文献身份与版本差异

## 已核问题

1. **同篇原刊的参考文献［12］和［15］是同一篇论文。** 两条均列 `Haematologica` **105(7):1895–1906** 和 DOI **10.3324/haematol.2019.230961**。［12］以 **Soderquist** 开头，［15］以 **Lewis** 开头；来源期刊的正式作者表把两人分别列作第一、九位。HTML与PDF均保留两个编号。[Yuan等，HTML参考文献][y]、[正式PDF][p]；[Haematologica正式题录][h]
2. **同刊网页［8］、［9］的两个中国原刊DOI，与正式PDF的对应字段不同。** PDF中的两条均与来源期刊题录相合。[Yuan等，HTML参考文献][y]、[正式PDF][p]；[《中华医学杂志》原刊目录][lu]；[《中华病理学杂志》正式题录][s]

| 参考号与原刊 | HTML显示的串 | 正式PDF与来源题录的串 |
| --- | --- | --- |
| ［8］《中华医学杂志》2020，100:2537–2540 | `10.3760/cma.jcn112137-20191206-02669` | `10.3760/cma.j.cn112137-20191206-02669` |
| ［9］《中华病理学杂志》2019，48:762–766 | `10.3760/cma.jissen.0529-5807.2019.10.003` | `10.3760/cma.j.issn.0529-5807.2019.10.003` |

## 复核

［12］所列六个姓名是来源题录的第 **1–6** 位；［15］所列六个姓名是第 **9–14** 位。两行的刊年、卷、页、题名和 DOI 均指向同一正式出版身份。［8］和［9］的卷页与各自题录对应，差异在 HTML 所显示的 DOI 字符串。[Yuan等的两版参考文献][y]；[正式PDF][p]；[来源题录][h]；[离线复算](audit-results.json)

[出处和版位](source-links.json) · [书目输入](aggregate-inputs.json) · [查重记录](prior-search.json)

`sha256sum -c SHA256SUMS && python3 -I -S verify-audit.py | cmp audit-results.json -`

[y]: https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1530149/full
[p]: https://public-pages-files-2025.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1530149/pdf
[lu]: https://cs.medjournals.cn/cn/toc/55987
[s]: https://pubmed.ncbi.nlm.nih.gov/31594039/
[h]: https://haematologica.org/article/view/9941

## 边界

核查对象是公开版本中的题录、显示文字及引文身份，未测试链接跳转，未定位差异产生环节，也未证明原稿存在同一差异。两个编号指向同一出版物，不能据此认定文章把患者、结果或统计权重计算两次。检索有索引边界；本件不涉及个体、图像、临床统计复核或科研意图。
