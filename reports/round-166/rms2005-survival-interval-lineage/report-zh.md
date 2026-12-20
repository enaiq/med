# 儿童横纹肌肉瘤：湘雅刊表的生存区间与 RMS2005 的随机证据传递

## 核实发现

1. **《中国当代儿科杂志》湘雅20例研究的44个生存点值全部高于所配95%区间上限。** 两年总体生存（OS）79.5%配20.1–24.3，两年无事件生存（EFS）72.0%配19.5–23.9，中英文摘要与正文§2.4同印。表2明确以百分数为单位，21行两项终点的42格逐格同向分离。给点值及上限各放宽0.05个百分点，最小余差仍有15.6个百分点。 [正式摘要](https://www.zgddek.com/CN/10.7499/j.issn.1008-8830.2204033)；[原刊§2.4、表2](https://www.zgddek.com/CN/article/downloadArticleFile.do?attachType=PDF&id=25562)。
2. **北京大学肿瘤医院的2018年ASCO专题把79%的≤10岁比例放在女性，ASCO同期公开报道放在全部371位随机受试者。** 北京同段把低血细胞计数描述为“轻微”；2019年首刊的维持治疗的安全集合181人中，3–4级白细胞减少136人（75.1%），3–4级中性粒细胞减少148人（81.8%）。同期会刊的发热性中性粒细胞减少25%属于另一具体事件。 [北肿LBA2专节](https://www.bjcancer.org/Html/News/Articles/8390.html)；[ASCO同期报道](https://ascopost.com/News/58903)；[ASCO会刊](https://www.asco.org/abstracts-presentations/161695)；[Lancet Oncology首刊](https://pubmed.ncbi.nlm.nih.gov/31562043/)。
3. **中国抗癌协会两版发展报告把省略多柔比星概括成整体疗效保持，原试验检验加入多柔比星的优效。** 该项先随机484人，3年EFS为67.5%（加入）与63.3%（基础方案），HR 0.87（95% CI 0.65–1.16），P＝0.33；监测委员会在无效性分析后停止继续入组。另一次维持治疗随机纳入371人；协会两版［17］对照的全项目报告另收录1,733人。 [2023版，§2.1.2.2](https://wap.cacakp.com/appnews/detail/id/17746)；[2024版，同节](https://wap.cacakp.com/appnews/detail/id/22672)；[首次随机原刊](https://pubmed.ncbi.nlm.nih.gov/29941280/)；[全项目报告](https://ascopubs.org/doi/10.1200/JCO.22.02093)。

## 复算与对照

**湘雅刊表。** 按刊载比例和括号数字直接相减，两年OS点值比上限高55.2个百分点，EFS高48.1个百分点；给定末位舍入后分别至少55.1和48.0个百分点。远处转移、IRSG分期与危险度三组对比的OS/EFS点值对、两套χ²/P同位复现；处于有转移/IV期/高危的60.0% OS一侧，区间上限却分别印24.5、25.5、25.5。总体另报3人死亡。按普通KM，以每一分组公开总人数为起点，枚举递减的整数风险集因子，10套完整分组的两年事件总数交集分别为OS 3与EFS 4，阳性回核为同表20个χ²/P都可由所印三位数字的舍入窗相容。这两项复核将点值和P字段与括号区间的问题分开。 [原刊§2.4、表2](https://www.zgddek.com/CN/article/downloadArticleFile.do?attachType=PDF&id=25562)；[复算](verify.py)及[输出](results.json)。

**湘雅引言的阶段边界。** 引言把5年OS超过70%用于IV期并挂［4］。［4］题录是2012年COG证据综述。作为独立原刊对照，欧美九项合作组研究的788例转移性队列3年OS为34%（95% CI 31%–38%），COG ARST0431的109例为56%（46%–66%）；按各自同一生存曲线，五年率的上界分别为各自已刊三年率。相邻的EpSSG全项目则是1,733例非转移性病例，五年OS为80.4%，其中高危851例为76.7%。这些数值随阶段与选择条件变化。 [湘雅原刊引言及书目［4］](https://www.zgddek.com/CN/article/downloadArticleFile.do?attachType=PDF&id=25562)；[788例原刊](https://ascopubs.org/doi/10.1200/JCO.2007.14.7207)；[109例原刊](https://ascopubs.org/doi/10.1200/JCO.2015.63.4048)；[EpSSG全项目](https://ascopubs.org/doi/10.1200/JCO.22.02093)。

**维持随机分三版比较。** 以下依次为维持组、停止组；P按各来源列在对应终点后的比较值。371例来自670例资格评估，分组185与186。中山大学肿瘤防治中心的LBA2正式摘要译稿保留会刊的三年数字，作为国内另一项版本对照。 [试验组项目页](https://www.epssgassociation.it/trials/completed-trials/rms-2005-study,2,226)；[中山译稿，第一页](https://www.sysucc.org.cn/sites/cc.prod.sysucloud2.sysu.edu.cn/files/import_files/uploads/1/20180815/2018%E5%B9%B4ASCO%E5%84%BF%E7%AB%A5%E8%82%BF%E7%98%A4%E6%B2%BB%E7%96%97%E8%BF%9B%E5%B1%95.pdf#page=1)。

| 版本 | 估计时点 | 首列终点及两组率；P | OS两组率；P |
|---|---:|---|---|
| [2018年LBA2会刊](https://www.asco.org/abstracts-presentations/161695) | 3年 | EFS 78.4%／72.3%；.061 | 87.3%／77.4%；.011 |
| [2019年首刊](https://pubmed.ncbi.nlm.nih.gov/31562043/) | 5年 | DFS 77.6%／69.8%；.061 | 86.5%／73.7%；.0097 |
| [2025年成熟原刊](https://ascopubs.org/doi/10.1200/JCO-24-02850) | 10年 | DFS 77.1%／66.5%；.025 | 82.9%／70.8%；.0099 |

北肿2018报道采用与随后2019首刊相同的四项五年估计；[ASCO六月载体](https://ascopost.com/News/58903)的对照DFS是68.8%，[同刊七月载体](https://ascopost.com/issues/july-10-2018/maintenance-therapy-improved-5-year-survival-in-rhabdomyosarcoma/)为69.8%。六月与北肿都用确诊后五年这一文字。2025年原刊把自确诊122.1个月、自随机114个月明确列为两个不同的中位随访口径；这里并列原标签，保留不同定义。2025年同一随机集合103个复发、进展或死亡事件，维持组42，对照组61。 [北肿LBA2](https://www.bjcancer.org/Html/News/Articles/8390.html)；[2025正式摘要](https://ascopubs.org/doi/10.1200/JCO-24-02850)。

**首轮随机的阳性对照。** [EuCTR登记](https://www.clinicaltrialsregister.eu/ctr-search/trial/2005-000217-35/IE)另列第二次随机需在标准阶段后达到缓解或仅剩轻微异常。全项目报告分层80＋652＋851＋150＝1,733，标准危及低危的五年OS分别为90.6%与96.7%；中国抗癌协会两版概括这两层超过90%，与其正式［17］对应。全项目包括相关随机和观察部分，两个随机样本另列，P＝.33对应的是第一项比较的3年EFS。 [EpSSG项目](https://www.epssgassociation.it/trials/completed-trials/rms-2005-study,2,226)；[JCO正式［17］](https://ascopubs.org/doi/10.1200/JCO.22.02093)；[第一次随机](https://pubmed.ncbi.nlm.nih.gov/29941280/)。

## 查重及证据边界

固定审阅提交完整树7,642项，另实读12份相邻主报告。两份公开书目快照分别核500、26条；精确检索与已知讨论列于[查重记录](prior.json)。2018年两篇ASCO报道已公开各自的年龄与时点文字；2020年已有两篇来信与作者答复，2021年WHO专家评阅也已区分“可管理”与安全事件分级。此次新增的是所列国内具体表格、分母和同一表述的跨版逐项对照。

湘雅括号数字的原量纲与正确区间有待期刊确认；这里仅报告其印为比例区间时的算术事实。标准KM枚举使用聚合人数，并未确定真实删失顺序。［4］综述的正文入口受限，阶段比较只采用另行发表的原始队列；2019年Lancet采用公开摘要，五年估计的精确时钟不由本案补定。各研究、随机阶段和终点保持其原定义。报告只用于已发表证据核验，不判断个人意图或提出诊疗建议。
