# Deconer 附录：scTAPE 1.1.2 的 500 细胞是直接入口默认值

## 查证事实

1. **论文图 5 对 TAPE 固定训练混合数 500，版本 1.1.2 同时提供可设训练混合细胞数的生成接口。** Deconer 正文 *Impact of training data generation on deep learning-based deconvolution methods* 把 500 描述为版本 1.1.2 的方法级限制。该版本发行包里，顶层 Deconvolution 从原始单细胞表直接启动时采用生成器默认值；公开生成器 generate_simulated_data 接收参数 n，并在 TAPE/simulation.py 第 121 行以它计算每类要抽的细胞数。生成的 AnnData 对象或 H5AD 文件可直接交给同一版本的顶层入口。
2. **原始轮包的实际重放显示 n 生效。** 固定四行两类 one-hot 合成输入、随机状态 7、每次六份混合样本，执行 1.1.2 发行包原函数。默认、n=100、n=500、n=1000 的实际总抽样数分别为 499、99、499、999，每种设置的六个重复一致。该双类输入每份混合的两类数分别向下取整，得到所列实际整数和。

## 来源与核对

- [Deconer 原文](https://academic.oup.com/gpb/article/23/1/qzaf009/8020071)的同节写明图 5 的对比设计：Scaden 训练混合细胞数设七档、测试混合固定 3,000；TAPE 训练混合细胞数固定 500、测试混合设五档。图 5 的两面板因此对应不同的变量改变。
- [scTAPE 1.1.2 版发布记录](https://pypi.org/project/scTAPE/1.1.2/)、[发行包 wheel](https://files.pythonhosted.org/packages/7d/a2/09e34d37a5182932c276c1a31ca1617dea7baebce9b1743a5b5df71da590/scTAPE-1.1.2-py3-none-any.whl)与 [作者使用说明](https://sctape.readthedocs.io/usage/)给出两步入口，包含先模拟再去卷积。
- 本核查以版本轮包为准；其 SHA-256 为 c8ab65a0287888469e6b1178545c91e6d82467d1756ffcd24d1f26f26275739b。TAPE/simulation.py 第 8–12、120–136 行分别给出参数、抽样、比例重算和返回对象；TAPE/deconvolution.py 第 46–63 行给出默认生成及预生成数据分支。[复算脚本](verify_tape_interface.py)校验轮包与两份源文件，解析顶层入口并仅执行原版模拟函数。[输出](tape-interface-results.json)保留每份混合两类细胞的整数数目。

依赖 NumPy、pandas、anndata 和 tqdm；此处复验以 anndata 0.10.9、tqdm 4.67.1 执行。

~~~sh
python3 verify_tape_interface.py > tape-recomputed.json
~~~

## 边界

顶层从原始单细胞表直接运行的分支确实未暴露 n；本核查区分那个入口默认值与整个版本支持的生成器/预生成输入路径。合成输入重放未重新训练模型，也未重演小鼠图 5，故不判断图 5 的预测分数或 TAPE 改变训练混合数后的实际性能。该图对 TAPE 只比较固定训练数下的不同测试数，不能单独作为 TAPE 改变训练数的直接实验结果。以 DOI、TAPE 包名、版本和相关句式搜索，截至 2026-12-19 未检到针对该表述的公开更正。
