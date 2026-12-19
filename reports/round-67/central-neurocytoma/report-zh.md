# 第67轮｜中枢神经细胞瘤：分子图的分型、5年生存曲线与病理归属

## 核实事项

1. **北京三博 Sun 2024：同一全切单独治疗组的5年 PFS，正文为90.00%，原图在60个月约为100%。** §3.4 给全切单独／未全切加放疗为90.00% ± 9.49%／50.00% ± 35.36%。原刊 Fig. 4c 在60个月标线的红／绿台阶约为100%／50%，红线约67个月下降至约89%。同页 Fig. 4b 的全切及未全切两线分别约100%和50%，对应§3.4另一组五年数值。[原刊 Fig. 4 与 §3.4，PDF 第6–7页](https://pmc-oa-opendata.s3.amazonaws.com/PMC11283444.1/PMC11283444.1.pdf#page=6)。
2. **同刊 Fig. 5a 把两套表达结果标作典型 CN；§2.3 把院内 RNA 测序材料定义为初发非典型 CN。** 院内临床队列为50非典型、11典型；§2.3.1 的比较为院内肿瘤对 GTEx 尾状核。另一来源 [GSE35499](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35499) 的10列为5个神经细胞瘤、2个松果体细胞瘤、2个松果体母细胞瘤和1个正常脑；源标签粒度为组织类型。Fig. 5a/c 报告上调4,022和58、交集38；核对分型和比较对象直接影响对此交集的解读。[原刊 §2.2–2.3.1 与 Fig. 5](https://link.springer.com/article/10.1007/s12672-024-01172-0)；[源平台 GPL2895](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL2895)。
3. **两篇原刊的正文与图注把图版分别指向不同对象。** Sun 原刊 §3.2 将2例血管增生标到 Fig. 2、9例坏死标到 Fig. 3；Fig. 2 图注标大片坏死，Fig. 3 标血管增生。湘雅101例 Xie 2022 的病例结果把 Fig. 1 指向 HT 组2例，原图图注标1名 IMRT 病人的剂量分布；同篇分箱将32 IMRT、4 3DCRT、2 HT、1 SRS分别计列。[Sun 原版第5–6页](https://pmc-oa-opendata.s3.amazonaws.com/PMC11283444.1/PMC11283444.1.pdf#page=5)；[Xie 原刊 Results 与 Fig. 1](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2022.881460/full)。
4. **国内《临床与病理杂志》刘颖等13例的英文摘要称术后放疗联合化疗可降低复发率，中文摘要写疗效待研究，队列实际化疗为0/13。** 原刊表1对应全切手术单独7例、全切加放疗2例、次全切加放疗4例；全组1例复发。中文讨论分列本队列的放疗和化疗暴露。[原刊 PDF 第1949–1950、1953页](https://cdn.amegroups.cn/journals/lcbl-main/files/journals/29/articles/40628/public/40628-PB1-9581-R1.pdf)。
5. **北京63例放疗原著与下游临床系列附表的同分组五年终点相异。** Chen 2014 次全切加放疗组五年 OS／PFS 是96.4%／100%；Yaşar 2025 表2明确回引该篇，称该组五年 PFS 为96%，而全切加放疗组同一 PFS 指标在两处均为95%。[Chen 原著 Results](https://link.springer.com/article/10.1186/s13014-014-0242-2)；[Yaşar 主文表2及参考文献37](https://www.frontiersin.org/journals/surgery/articles/10.3389/fsurg.2025.1534566/full)。

## 证据链

### 原图中的时间与风险集

以原刊 PDF 内嵌图原像素计数，坐标从0起、左上为原点。Sun 图4是原 PDF 第6页对象109（2032×1429）；Fig. 4c 的0、60个月分别在横坐标约127.5、531.5；100%及0%纵向标定约771、1308。围绕60个月三个横向窗口的高饱和红、绿曲线位置和台阶坐标在 results.json。图4b 的100%与50%同页读数作比对。曲线的 P 是整条比较的发表值，本复算量测已发布曲线高度。

同中心 [Han 2020](https://www.frontiersin.org/journals/neurology/articles/10.3389/fneur.2020.00834/full) 的入组窗是2008年6月至2019年8月，67例；[Sun 2024](https://link.springer.com/article/10.1007/s12672-024-01172-0) 为2009年4月至2019年8月，61例；Yang 与 Han 两位作者均参与。Han 原 Fig. 2d（全切单独治疗红线）与 Sun 原 Fig. 4c 红线各见约67、82月两个下降台阶；Han 原 Fig. 2f（非典型次全切＋放疗黄线）与 Sun 原 Fig. 4c 绿线各见约35、65月两个下降台阶。Sun §3.4 指出7名非典型未全切者均接受放疗，其中2例复发。四个台阶约为 Han 66.947／81.937、35.032／65.011 月，对应 Sun 66.980／81.980、34.975／64.901 月；四个差值均在约0.11月以内。此对应支持按同中心、重叠纳入时间窗审查，入组总数分别取自各篇。Xie 图2c 中约83及124个月的0.5交点与该篇正文报告的 STR／GTR 中位 OS 作交叉校准。

### 组织与图像

GSE 计数直接重读源作者提交的10列表达矩阵的 Sample_source_name_ch1、Sample_characteristics_ch1 和 Sample_platform_id，包含54,359探针位置。所有列为 CodeLink GPL2895；疾病分型与松果体瘤／正常脑类别分开记录。正常脑为源方原始比较对象，GTEx 尾状核是 Sun 另一个对照来源。5列神经细胞瘤的10对逐列比对，阵列值完全相同的对数为0；配对共同有限探针的 Spearman 范围0.827–0.928。

冻结3篇公开原始PDF的15幅组织学面板：刘 Fig. 2–7（6）、Sun Fig. 1–3（3）、Xie Fig. 4A–F（6）。从 PDF 内嵌对象以面板内部坐标取像素，分别测试原向和水平镜像、局部特征配准与背景扣除相关；4个明确同源的裁切、镜像及JPEG再编码实例用于校准。105对共210次方向比较，跨文达阈值0对。4个已知变换正控为84–189内点、相关0.893–0.957。湘雅 Fig. 4A/B 的图注明示 H&E ×200／×400；对应内容呈1.994倍换尺（11内点、高频相关0.716），作同组同视野校验，独立于跨文筛选阈值。完整取样位置及得分见结果。

## 复核

[sources.json](sources.json) 固定公开原始字节、下载地址和哈希；[verify.py](verify.py) 复算，[results.json](results.json) 保留聚合输出，[registered-scope.md](registered-scope.md) 记录入选规则，[prior-checks.json](prior-checks.json) 保留排重证据。依赖 Python、NumPy、SciPy、opencv-python、PyMuPDF、Pillow、lxml 和 Poppler 的 pdftotext。取得原件后执行：

```sh
OPENBLAS_NUM_THREADS=1 python verify.py --download --cache ./sources --output ./rerun.json
cmp results.json rerun.json
```

## 边界与替代解释

图版的现代放疗技术命名可能在不同分类层级重叠；本核查仅定位该论文自身已分列的组别和所指对象。原曲线台阶近同不能指认同一患者；需要纳入条件、作者声明或合规的去标识链接才能确定重叠人数。图像筛查针对列出的面板和变换，区分共享视野和不同标本，不能覆盖原始全切片，也不作患者识别。院内 RNA 的文句可能表达每例组织分取，不能据此直接推断文库数；原文未给外部 GEO2R 比较的完整分组、探针映射与导出，38基因交集的特异性仍需源文件。英文摘要也可能概括他人研究，不能把其化疗声明读成该13例的疗效实证。本次仅在已列公开勘误／撤稿索引、PubPeer、Blacklight 和 Metascience Observatory 快照中排重，Crossref 三个 DOI 查询的状态留在记录。本文定位图文与来源口径，不据此推断动机或提出临床建议。
