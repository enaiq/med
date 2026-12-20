# 系统型 ALCL 核查范围及复现

- 主锚为《中华血液学杂志》浙江40例和随后引用该文的《临床血液学杂志》协和48例，另外锁定北大92例先期队列、福建36例病理分型。四篇各按自己的入组年代、机构、随访钟和检测条件对待；原发皮肤型、乳房假体相关型和泛PTCL试验分开。
- 单位按患者、受检、完全缓解可评估、IHC分型、NGS重排和随访图区分。主检表内行列闭合、有限样本统计界、原刊图注与生存曲线、同图双检测轨。正对照为陈表2四个Wald数、结果第3节化疗组Fisher、魏总体26/45与32/45、Wang总数与年龄子组人数闭合。
- 截止 2026-12-20 UTC。既往专题通过审阅分支的冻结文本、公开题录及既刊讨论索引排除。交付为聚合数、发表落地页、原版表图位置、整篇发表版指纹和复算。
- 标准库离线复算：在本目录运行

      set -o pipefail
      python3 -I -S verify.py | cmp results.json -

- 核验者持有本地正式版时可选下列参数；角色见来源表，可以重复给四篇。另加 --validate-figures 可在本机用 PyMuPDF 验证 Wei、Wang 聚合曲线位置及 Zhong 两轨汇总。输出仍为完全相同聚合。本机图像参与校验而留在本机。

      python3 verify.py --original wei-publication /path/to/your/local-copy --validate-figures | cmp results.json -
