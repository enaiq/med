# 卒中后情感失禁：成年随访区间标签与转述分母

## 核实事项

1. **韩国 Kwon 等的成人随访，摘要把50–70个月列为四分位间距，结果把相同数字标为“range”。** 结果同一句另列随访全距 **35–83个月**；摘要列中位数 **59.5个月**，正文括号列 **60个月**，两者符合通常的整数舍入。[《Journal of Stroke》2021，摘要印页263](https://www.j-stroke.org/upload/pdf/jos-2020-04637.pdf#page=1)；[正文结果，印页266](https://www.j-stroke.org/upload/pdf/jos-2020-04637.pdf#page=4)
2. **APA期刊一段具名转述把 Kim、Choi‑Kwon 的情感失禁数据刊为50/122（34%）。** 其中列22名出血性卒中；Kim 和 Choi‑Kwon 的2000年作者摘要列卒中总数148，即126名梗死与22名出血，并列50人（34%）。按印数复得 **50/122＝40.98%**、**50/148＝33.78%**；后一数字舍入为34%。[APA期刊文章讨论段的公开收录摘录，句末［27］](https://psychiatryonline.org/doi/full/10.1176/appi.neuropsych.20230114)；[《Neurology》2000，作者摘要 Methods、Results](https://www.neurology.org/doi/10.1212/WNL.54.9.1805)

## 分母对照

- Kwon 等的纳入年龄为至少20岁；7个中心过去入组356人，222人参加该随访。表1的随访参加者在基线有19人列为情感失禁；**19/222＝8.6%**。[方法，印页264](https://www.j-stroke.org/upload/pdf/jos-2020-04637.pdf#page=2)；[结果和表1，印页265](https://www.j-stroke.org/upload/pdf/jos-2020-04637.pdf#page=3)
- 香港 Tang 等在卒中后三个月筛查516人，列39人（**39/516＝7.6%**）与另39人作匹配对照。其正式书目列 Kim 和 Choi‑Kwon 的2000年《Neurology》原刊，香港计数对应 Tang 等自己的研究。[香港原刊摘要及书目](https://www.cambridge.org/core/journals/journal-of-the-international-neuropsychological-society/article/abs/emotional-incontinence-and-executive-function-in-ischemic-stroke-a-casecontrolled-study/57221D36D6262804F0A1559884720D0B)

运行 `node verify.mjs` 可复得[计算输出](results.json)；原刊字段与固定版本分别见[来源](sources.json)和[在先查核](prior-checks.json)。

## 核验边界

随访区间系同一成人稿件的标签核查。APA［27］完整书目未见，转述的比对依据是具名作者、22名出血和50名情感失禁这几项公开刊字；实际引文条目和122的来源仍待核。韩国2000年和香港研究的年龄下限在采用字段中未明确，两项仅作组级出版记录，各研究人群独立列示。
