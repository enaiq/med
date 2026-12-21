# QUAZAR AML-001：复发终点标签、实际受治人数与5年估计

## 核查发现

1. **10.2／4.8个月是RFS。** 德州学院生命科学学院所载生物谷转载，在同一句先称“无复发生存期（RFS）”，再把10.2／4.8个月（P=.0001）括注为“中位PFS”；同页下段与试验作者均列中位RFS。[学院转载](https://dzuswx.dzu.edu.cn/info/1081/4137.htm) · [试验作者摘要](https://pubmed.ncbi.nlm.nih.gov/33369355/)。
2. **随机人数与实际受治人数。** 国内iHemato译介把238／234写作两组的受治人数；它直接引用的*Blood*综述也使用“were treated”。试验作者正式原报把238／234列为随机分配人数，同母试验安全分析列实际受治236／233。[国内译介](https://www.ihemato.com/Detail?id=234) · [综述](https://www.sciencedirect.com/science/article/pii/S0006497124026624) · [正式安全分析](https://pubmed.ncbi.nlm.nih.gov/34454540/)。
3. **五年时点差的区间。** iHemato与其所引*Blood*把长期随访中26.5%／20.1%的五年生存率写为“显著更高”。试验作者2023年更新对该时点的刊载差值为+6.3个百分点，95% CI −2.1至+14.7个百分点，包含0。[国内译介](https://www.ihemato.com/Detail?id=234) · [综述](https://www.sciencedirect.com/science/article/pii/S0006497124026624) · [正式随访更新](https://onlinelibrary.wiley.com/doi/10.1002/ajh.26847)。

## 出处与复算

- **转载链。** 学院官网L101的PFS括注与署名的[生物谷2021版](https://www.bioon.com/article/6788124.html)相同，相关[2020生物谷版](https://news.bioon.com/article/738ce052798f.html)亦已有同一括注。学院同页L111正确写RFS。iHemato的关键表述在L104；该页文末列Roboz与Canaani的《How I use maintenance therapy in acute myeloid leukemia》，DOI 10.1182/blood.2024024010，正式卷期2025;145(12):1273–1281。两国内对象分别为机构转载与学术资讯译介。
- **试验原刊。** Wei等，*N Engl J Med* 2020;383:2526–2537，DOI 10.1056/NEJMoa2004444，NCT01757535。研究纳入55岁及以上成人；随机472（238／234），实际受治469（236／233）。全程总生存期（OS）主要比较为24.7／14.8个月；无复发生存期（RFS）为10.2／4.8个月。PFS为无进展生存期，是前述转载所印的另一标签。
- **同截点对照。** 2023年更新DOI 10.1002/ajh.26847，2022年3月截点（中位随访55.5个月），L395–396同时报告三年差+9.5个百分点（95% CI +0.9至+18.1）和五年差+6.3个百分点（95% CI −2.1至+14.7）。固定时点率差与全随访OS是两种比较。
- [结构化证据](evidence.json)；同目录运行 `python3 verify_quazar.py` 核对计数、标签与区间。

## 范围

复算限已公开的成人汇总值及文献表述；这些差异不足以认定转写意图或研究不端。
