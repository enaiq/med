# 肾小管囊性肾细胞癌：范围综述的 AJCC 第 8 版 M 字段

1. **《Urologia Internationalis》综述声明按 AJCC 第 8 版评估病理 TNM，随后把 18／30 写作 pMx、4／30 写作 pM0。** 原刊同栏另列 pM1 **3／30**，资料不可用 **5／30**。AJCC 第 8 版肾分期表 §4.3 给可用于病理分期组合的 M 类别 **cM0、cM1、pM1**。[综述 Results](https://academic.oup.com/uin/advance-article/doi/10.1159/000552596/9221817)；[AJCC 第 8 版官方规则入口](https://www.facs.org/quality-programs/cancer-programs/american-joint-committee-on-cancer/staging-education/rules/)、肾分期表定位见[出处清单](sources.json)。
2. **综述另列临床明确记录远处转移 9／30；病理 M 栏列 pM1 3／30。** 这两项分别是文献所报的临床远处转移状态和分期栏代码，作为不同栏目保留。[同一综述 Results](https://academic.oup.com/uin/advance-article/doi/10.1159/000552596/9221817)

### 复核口径

综述纳入 25 篇、共 30 个报道病例，年龄范围 **15–90 岁**。病理 M 栏的四项计数 **18＋3＋4＋5＝30**；两项印刷标签 pMx 与 pM0 合计 **22** 个栏目计数。本稿只比较标签所对应的规则版本。AJCC 的通用入口列第 8 版规则；同版 *Cancer Staging Form Supplement* 的 Part XIV、Chapter 60 “Kidney” §4.3 给出肾章对应文字；[美国 NCI 正式肾癌分期入口](https://www.cancer.gov/types/kidney/hp/kidney-treatment-pdq)列同版肾章书目。

**国内成年对照。** 2012 年《中华病理学杂志》北京友谊医院原作者摘要按其当时的肾小管状囊性癌名称收录 **3 名 44–71 岁**患者。本稿将其作为独立成人出版对照，口径与混龄范围综述分列。[正式作者摘要 Methods/Results](https://pubmed.ncbi.nlm.nih.gov/23157747/)

[原刊和规则定位](sources.json) · [排重记录](prior-checks.json) · [复算](verify.py)。运行 `python3 verify.py | diff -u results.json -`。

### 证据边界

原综述已把 pMx 解释为分期未赋值，缺失或未知状态可以作为元数据保存；指出的是按所声明的 AJCC 版本，pMx/MX 与 pM0 并非可分配的 M 分类。22 仅是印刷栏目的计数，不是22项临床错判。9 与 3 的栏目定义、可用性和观察时间可能不同，不能由表面差异判断研究数据逻辑。混龄综述仅核出版标签，未外推成年转移率。国内早期系列的病理命名按发表时角色保留，未重判任何个体。未归因作者意图，已查公开索引有覆盖边界。
