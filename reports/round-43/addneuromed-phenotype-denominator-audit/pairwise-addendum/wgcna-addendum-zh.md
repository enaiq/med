# WGCNA 成对分母：教程调用的合成对照

## 发现

1. **WGCNA 作者的教程以成对完整观测求相关系数，再把表达矩阵的总行数作为单一分母传给 P 值函数。** 教程同时规定相关系数展示两位有效数字、P 展示一位。Xu 等两幅主热图对认知和脑影像的汇总数值与这一调用方式相容，论文表 1 报告的表型可用人数小于表达矩阵行数。[作者教程，2014，§3.a 第 2 页](https://edo98811.github.io/WGCNA_official_documentation/FemaleLiver-03-relateModsToExt.pdf#page=2) · [论文图 2a、3a 与表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7504646/#Tab1)
2. **四格的合成复验保持相关系数与缺失模式，仅改分母，双侧 P 增加约 4,081 至 167,956 倍。** 每格构造两种缺失位置；配对可用的人数、精确相关系数和相应 P 在两种位置下保持一致。把全行都设为有观察值时，两种算式输出同一 P。

## 合成对照及复算

对每格先求一个落在刊载 $r$ 舍入盒内的细值：
若 $q$ 是全组自由度 $N-2$ 的双侧 $t$ 临界值（按刊载 P 求），取 $|r_*|=q/\sqrt{q^2+N-2}$。然后在 $n$ 个已观察位置上造两条中心化且正交的单位向量 $u,v$，取合成响应 $r_*u+\sqrt{1-r_*^2}\,v$。全行资料中剩余的 $N-n$ 个响应置为缺失。根据正交构造，实际成对的 Pearson 系数为 $r_*$。下表只给汇总，数组由脚本生成。

| 刊载位置 | 全行／成对行数 | 同一合成相关下的全行 P | 同一合成相关下的成对 P |
|---|---:|---:|---:|
| 2a tan／认知变化率 | 415／144 | 5×10⁻⁷ | .00324130 |
| 2a orange／右内嗅皮层 | 415／132 | 7×10⁻⁹ | .00117569 |
| 3a lightcyan／左海马 | 411／120 | 3×10⁻⁶ | .01224254 |
| 3a lightcyan／右海马 | 411／120 | 1×10⁻⁶ | .00870296 |

用于复核的输出可同时保存每格 Pearson 系数、P 和有效人数。例如 WGCNA 的成对接口返回与相关矩阵同维的 nObs；交付前可将其逐格对照预先确认的表型缺失表。[WGCNA 成对计算文档](https://search.r-project.org/CRAN/refmans/WGCNA/html/corAndPvalue.html)

~~~sh
python -m pip install numpy scipy pymupdf
OPENBLAS_NUM_THREADS=1 python verify_wgcna.py > reread.json
diff -u wgcna-results.json reread.json
~~~

[来源和原 PDF 的 SHA-256](wgcna-sources.json) · [公开复算汇总](wgcna-results.json)

## 解释边界

教程按其演示数据使用全体行数是一个计算范例；这里展示的是把此写法移植到部分表型缺失时的结果，不证明 Xu 等运行了特定教程或程序。合成 $r_*$ 仅为刊载粗粒度相关系数的一个可行细值，不是原始病例数据的重建。
