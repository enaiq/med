# ENDEAVOR：同一对照臂总生存中位数的刊载差异

## 核实事项

1. **《中国实验血液学杂志》表1列中位总生存 47.6／24.3 个月；ENDEAVOR 作者 2017 年期中分析列 47.6／40.0 个月。** 按 Kd／Vd 顺序，试验组同为 47.6，对照组两印值相差 **15.7 个月**。两臂随机人数 **464／465**，表中的中位无进展生存 **18.7／9.4 个月**与作者 2016 年首报相同。[中文期刊稿 PDF 第3页表1][CN] · [作者首报][PFS] · [作者期中总生存摘要][OS]。
2. **2018 年 *Oncotarget* 表1已经刊载同一对 47.6／24.3。** 两篇综述的两臂人数、无进展生存中位数和总生存中位数共 **6 个所核单元格逐一相同**。中文参考文献［27］明确收录 Shah 等的这篇综述；［10］另列 2016 年试验首报。[2018 年综述表1][PRIOR] · [中文书目末页][REF]。

## 出处与复算

| 刊载位置 | Kd／Vd 中位总生存（月） | 两臂中位数之差（月） |
| --- | ---: | ---: |
| 2018 年 *Oncotarget* 表1、2019 年中文表1 | 47.6／24.3 | 23.3 |
| 2017 年作者期中分析、FDA 2019 历史表21 | 47.6／40.0 | 7.6 |
| 2019 年作者较晚随访稿 | 47.8／38.8 | 9.0 |

原试验登记 **NCT01568866**，纳入成年受试者。2016 年作者首报在无进展生存分析层；2017 年期中和 2019 年较晚随访另行排列。上表最后一列只对各行所印中位数做减法。[FDA 历史表21][FDA] · [作者较晚随访][UPD] · [中文正式题录][DOI]。运行 `node verify_endeavor.js` 复算，刊位与固定查重见 [evidence.json](evidence.json)。

[CN]: https://orbi.uliege.be/bitstream/2268/316094/1/%E5%8D%A1%E9%9D%9E%E4%BD%90%E7%B1%B3%E6%B2%BB%E7%96%97%E5%A4%9A%E5%8F%91%E6%80%A7%E9%AA%A8%E9%AB%93%E7%98%A4%E7%9A%84%E7%96%97%E6%95%88%E5%8F%8A%E5%AE%89%E5%85%A8%E6%80%A7%E7%9A%84%E7%B3%BB%E7%BB%9F%E8%AF%84%E4%BB%B7.pdf#page=3
[REF]: https://orbi.uliege.be/bitstream/2268/316094/1/%E5%8D%A1%E9%9D%9E%E4%BD%90%E7%B1%B3%E6%B2%BB%E7%96%97%E5%A4%9A%E5%8F%91%E6%80%A7%E9%AA%A8%E9%AB%93%E7%98%A4%E7%9A%84%E7%96%97%E6%95%88%E5%8F%8A%E5%AE%89%E5%85%A8%E6%80%A7%E7%9A%84%E7%B3%BB%E7%BB%9F%E8%AF%84%E4%BB%B7.pdf#page=7
[DOI]: https://pubmed.ncbi.nlm.nih.gov/31839055/
[PFS]: https://www.thelancet.com/article/S1470204515004647/pdf
[OS]: https://pubmed.ncbi.nlm.nih.gov/28843768/
[PRIOR]: https://www.oncotarget.com/article/25281/text/
[FDA]: https://www.accessdata.fda.gov/drugsatfda_docs/label/2019/202714s027lbl.pdf#page=50
[UPD]: https://pubmed.ncbi.nlm.nih.gov/31160237/

## 范围

中文表及原作者期中摘要取受限前正常可见部分。所核公开记录尚未确定 24.3 的原始统计出处或对应截点。先例中的相同印值与这次中文对应核对分别记录；这里只比较已刊字段，不判断写作过程、研究不端或临床决策。
