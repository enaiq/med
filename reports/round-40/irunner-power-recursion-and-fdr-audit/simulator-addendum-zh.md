# iRUNNER 补核：模拟输出缓存键与两套发布实现

1. **功效模拟的缓存键由输出目录、单臂样本量和重复编号构成。** 在合成对照中，保持目录和编号、单独更改 OR、MAF 或遗传模型，三种情况都命中已有的 400/400 个结果名；每个新场景使用单独目录时均为 0/400。
2. **作者同一仓库发布的两套工件调用不同的最终拟合方法。** 模拟器内附 JAR 的 `diGeneMutationBurdenTest` 调用 `caculateResidueByRIterativeMultiThreadDigene`；同一提交单列的交互源码 ZIP 走 `caculateResidueRUNERGeneInteractionThread`。主报告的递归终止检查对应后者。

[作者公开代码固定版本](https://github.com/pmglab/KGGSeq/tree/d71c81d690feb2dd90e4f321258e94526f0a01ca)包含 [GGIsimulator.zip](https://github.com/pmglab/KGGSeq/blob/d71c81d690feb2dd90e4f321258e94526f0a01ca/GGIsimulator.zip) 和 [iRUNNER 交互源码 ZIP](https://github.com/pmglab/KGGSeq/blob/d71c81d690feb2dd90e4f321258e94526f0a01ca/src_include_GGI-RUNNER.zip)。前者的 `GGIsimulator/src/SimulationMain.java:97–104` 在每次生成前检查对应结果名；结果存在便进入下一次重复。134–136 行将同一前缀传递给计算步骤。源码按输入样本量分别为病例、对照分配等长数组。复算对应图示总样本量 1000/2000/3000/4000，以每臂 500/1000/1500/2000、每种 100 次建立合成内存集合，以共同目录与拆分目录作为正反对照。

同文件 87–89 行显示：公开快照的 `main` 默认调度祖源分层入口，调用功效和普通Ⅰ类错误方法的两行保留为注释；529–537 行的功效路径通过传入目录调用外部 `kggseq.jar`。复算读取模拟器所带 JAR 的 class-file 方法引用（旧调用偏移 2136），并与同版公开源码的调用比较；整个过程只读文件字节，不执行 JAR，也不接触病例数据。

复现：运行 `python verify_simulator.py | cmp - simulator-results.json`，持冻结原件时加 `--source-dir 原件目录`。[原件与哈希](simulator-sources.json) · [输出](simulator-results.json)。

## 适用边界

这是可核的条件性复用机制，不是表 S5 刊载数值的生成史。当前仓库无历史功效运行的目录、版本和缓存清单。主报告中更严格 α 的 OR5/OR10 格有不同结果，因此若假设两个阈值共用分类前的一套 P 值，简单的缓存复用本身不足以解释两张表。模拟器内附 JAR 的版本区别也不证明论文历史运行调用过哪个文件。
