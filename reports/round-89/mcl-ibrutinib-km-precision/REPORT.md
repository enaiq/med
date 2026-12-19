# 套细胞淋巴瘤伊布替尼队列：两年区间宽度与缓解持续时间

## 可核查发现

1. **两项标为 95% 的两年生存区间，比 88 人 Kaplan–Meier/Greenwood 的最小线性 95% 区间各窄 8.1、6.8 个百分点。** 正文印两年 PFS **48.2%（41.8%–54.6%）**，两年 OS **79.1%（74.0%–84.2%）**。在同一全队列的普通、未加权 Kaplan–Meier/Greenwood 口径下，线性 95% 最小半宽分别为 **10.44、8.50** 个百分点，原区间半宽为 **6.40、5.10**。log、log-log、logit、反正弦平方根四个常见变换也给出更外侧的下限和上限，保留显示舍入后结论一致。[正文 p.275–276](https://pmc-oa-opendata.s3.amazonaws.com/PMC7968880.1/PMC7968880.1.pdf)；[补方法](https://pmc-oa-opendata.s3.amazonaws.com/PMC7968880.1/CAC2-41-275-s002.docx)；[S1C 正式图](https://pmc-oa-opendata.s3.amazonaws.com/PMC7968880.1/CAC2-41-275-s001.jpg)。
2. **前线治疗与伊布替尼应答者的持续缓解（DoR）都印为 26.7 月（22.5–31.1）；伊布替尼 DoR 图的 50% 台阶在约 27.56–27.75 月。** S1B 印刷的 26.7 月在图上对应生存阶梯约 **0.522**；紧邻之后的 50% 台阶位置约在原像 x=972–974，而 26.7 月对应 x≈963。相同方法在 S1A 的 PFS 对照中复得约 20.84–20.93 月，接近印刷的 20.8 月。S1B 横轴标为“自伊布替尼开始”，给出了与以首次应答为时间零点不同的起算标签。[正文 p.275 两处 DoR](https://pmc-oa-opendata.s3.amazonaws.com/PMC7968880.1/PMC7968880.1.pdf)；[图 S1A–C 原件](https://pmc-oa-opendata.s3.amazonaws.com/PMC7968880.1/CAC2-41-275-s001.jpg)。
3. **同一队列的两年 OS 出现 79.1% 与 79.5% 两个印刷数。** 正文、补图图注与 S1C 内印 79.1%；表 1 最后一行 Current study 印 79.5%。像素估读在 24 月为约 79.1%，独立的文字交叉可分辨两处报告值。[表 1 与正文 p.276](https://pmc-oa-opendata.s3.amazonaws.com/PMC7968880.1/PMC7968880.1.pdf)；[补图原件](https://pmc-oa-opendata.s3.amazonaws.com/PMC7968880.1/CAC2-41-275-s001.jpg)。

## 原刊与对象

Yi 等 2021 年，[10.1002/cac2.12150](https://doi.org/10.1002/cac2.12150)，*Cancer Communications*，韩国 18 家医院，88 名接受伊布替尼治疗的复发或难治性套细胞淋巴瘤患者。期刊与中山大学肿瘤防治中心联办，见[期刊说明](https://spj.science.org/page/cancomm/about)。本次复核的是公开载体、统计口径和图中的估计量。

## 95% 区间的独立检查

原补件“Statistical analysis”列明 Kaplan–Meier，并用 IBM SPSS Statistics 21。设 N=88，第 i 次事件前在险数为 nᵢ、当次事件数为 dᵢ，事件前后估计分别为 Sᵢ₋₁、Sᵢ。删失只会减少后续在险人数，所以 nᵢ ≤ N·Sᵢ₋₁。Greenwood 每次增量如下：

```text
dᵢ/{nᵢ(nᵢ−dᵢ)}
  = (Sᵢ₋₁/Sᵢ − 1)/nᵢ
  ≥ (1/Sᵢ − 1/Sᵢ₋₁)/N
```

相加后 `Var_Greenwood(S) ≥ S(1−S)/N`，这个下界允许任意事件并列和右删失；无删失合成例达到等号。[IBM 的 KM 算法说明](https://public.dhe.ibm.com/software/analytics/spss/support/Stats/Docs/Statistics/Algorithms/14.0/km.pdf)列出 Greenwood 标准误；[SPSS 21 手册页 156](https://public.dhe.ibm.com/software/analytics/spss/documentation/statistics/21.0/en/client/Manuals/IBM_SPSS_Advanced_Statistics.pdf#page=156)区分生存率与标准误。

| 24 月结局 | 刊载范围 | N=88 的标准误下界 | 按中心值的最窄线性 95% 区间 | 线性模型产生刊载半宽至少需的 N；允许刊载舍入后 |
|---|---:|---:|---:|---:|
| PFS | 41.8%–54.6% | 5.3266 pp | 37.76%–58.64% | 235；231 |
| OS | 74.0%–84.2% | 4.3343 pp | 70.60%–87.60% | 245；240 |

变换复核在 S 与两个公开端点各允许 ±0.05 个百分点舍入。用变换导数在整个 S 区间上的下界，计算保守的端点包络；五个常见口径中，PFS 最靠内的下端上界为 38.863%、上端下界为 58.086%；OS 对应为 71.102% 与 86.166%。逐方法数值在 [results.json](results.json)。

**尺度对照。** 将区间改成 `S ± 1 SE`，两个印刷范围在 N=88 的合成 Greenwood 结构下都有可行解。枚举两个事件时点的整数在险及事件数，允许事件前或其间右删失，PFS 得 56 组、OS 得 19 组分别匹配刊载舍入。例：PFS 的两个 `(风险人数, 事件数)` 取 (88,29)、(32,9)，得到 S=0.481889、SE=0.064317；OS 取 (88,6)、(53,8)，得到 S=0.791166、SE=0.051187。合成例彼此独立，是尺度验证；并非从病例反求而来。

## DoR 图与分析单位

- 正文 p.275 先在前线治疗结果段给出 DoR 三数，随后在伊布替尼应答者段再次印出三数。S1B 的正式图和随附图注也印出同样三数。图的 x 刻度为 0、6、…、42 月，y 刻度为 1.0、0.8、…、0.0；拟合原件像素与两轴刻度定位。使用亮度门限 100、125、150、175、200，S1B 在 x≈963 附近五列均为约 0.522，第一次低过一半到稳定低于一半的像素 x=972–974。用同规则测 S1A 在 24 月得 0.48255，S1C 在 24 月约 0.79137。像素用来核对印刷曲线与注记的对应，S1C 的 0.4 个百分点版本差以印刷字为准。
- S1B 横轴的药物启动日和由首次确认应答起算的 DoR 是不同口径。以同病种使用 Lugano 的监管实例为对照，[EMA 成人复发/难治 MCL 评估报告](https://www.ema.europa.eu/en/documents/variation-report/breyanzi-vr-0000265024-epar-assessment-report-variation_en.pdf#page=40)将 DoR 从首次 CR/PR 起算。对一个应答者，药物起算还包含启动到应答的时间。原补方法明确 PFS 和 OS 的时间零点，与报告 DoR 应分别指明的时间零点属于不同信息。
- 两个单位正对照：57/88=64.77%，与普通 ORR 显示 64.8% 相合；20 个中断、19 个减量、8 个同时出现，合计 31 人。停药原因 27+6+2+8=43，AE 在全组中为 6/88=6.82%、在停药者中为 6/43=13.95%，对应原刊分别报告的两种分母。表 1 的外部参考 Rule 等 370 人使用不同端点，原参考 [doi:10.3324/haematol.2018.205229](https://doi.org/10.3324/haematol.2018.205229) 中 OS 中位 26.7（月 22.5–38.4）只作为跨研究口径对照。

## 复验

```sh
python -m pip install numpy Pillow
python verify.py > rerun.json
cmp rerun.json results.json
# 或使用已冻结的三个公开原件
python verify.py --source-dir /path/to/public-files > rerun.json
```

[公开源定位与哈希](sources.json)；[查重记录](prior-checks.md)。脚本比较原刊 XML、含聚合数据的三表 Word 附件以及正式补图，输出汇总和坐标。

## 边界

宽度约束针对同一 88 人或更少的未加权 Kaplan–Meier 曲线、通常 Greenwood 方差及上述点时渐近区间；文章没有披露这两项两年区间的具体生成选项。替代风险模型、不同数据或非标准置信程序需要作者原始输出识别，合成一标准误对照不等于识别原计算。S1B 的约 27.56–27.75 月是图中所画的 Kaplan–Meier 常规下穿位置；图轴写错、使用另一个分析群体或时间起点，以及采用另外的中位数程序，均需原时间和风险集日志鉴别。图或摘要的差异本身不能解释产生原因或判定意图。
