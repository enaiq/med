# IMADGIST 图 2A：43 个事件对同风险集常见检验的条件界

**图 2A 的 43 个 DFS 事件及 HR 0.40 分别约束两种常规模型的计算结果。** HR 显示两位，取有利于更小 P 的下界 r=0.395。普通模型方差 Cox–Wald 的双侧 P 至少 0.002323；无并列失败且与同一个二分类治疗 Cox 使用相同风险集/分层的 log-rank，其双侧 P 至少 0.001599。原图明确印分层 log-rank P=0.0083，摘要印 P=0.0008。[原图 2A](https://ars.els-cdn.com/content/image/1-s2.0-S0923753424039243-gr2ab_lrg.jpg)；[原刊摘要](https://www.sciencedirect.com/science/article/pii/S0923753424039243)。

## 从图上计数推导

1. **Wald。** 治疗编码为 0/1，单事件的治疗列信息等于一个加权 Bernoulli 方差，至多 1/4。标准 Breslow 或 Efron 并列处理每个事件的加权风险集项也有该界；采用通常的模型信息矩阵时，其他协变量只会降低治疗系数的有效信息上界。故 $I_{\beta,\mathrm{eff}}\le d/4$，$|z_W|\le |\log r|\sqrt{d}/2=3.045502$。
2. **Log-rank。** 在每个无并列失败的同一分层风险集，记零模型中治疗臂权重份额为 $a_i$，HR 为 r 时对应 $b_i=r a_i/(1-a_i+r a_i)$。同一个仅含治疗二分类的 Cox 拟合满足 $\sum_i (D_{Ti}-b_i)=0$。故零模型的 log-rank 分数 $U=\sum_i(D_{Ti}-a_i)=\sum_i(b_i-a_i)$，其方差为 $V=\sum_i a_i(1-a_i)$。由 $1-a_i+r a_i\ge 2\sqrt{r a_i(1-a_i)}$，继而按 Cauchy–Schwarz 得 $|U|/\sqrt V\le \sqrt d(1-r)/(2\sqrt r)=3.156175$。同一比较方向下，任一在显示值 HR 0.40 的四舍五入区间内的 r 都受上述上限约束。

```python
from math import erfc, log, sqrt
d, r = 28 + 15, .395
zw = -log(r)*sqrt(d)/2
zs = (1-r)*sqrt(d)/(2*sqrt(r))
print([(z, erfc(z/sqrt(2))) for z in (zw, zs)])
```

图中可区分继续/停药曲线和累计事件数；公开图版没有给出精确并列信息、随机中心的逐个风险表或摘要检验模型。上述推导只排除陈明条件下用同一 HR 与事件数生成摘要 P 的解释；它不排除其他风险集、锁库、方差定义、带协变量的分数或似然比检验，也不判定图版抄录原因。
