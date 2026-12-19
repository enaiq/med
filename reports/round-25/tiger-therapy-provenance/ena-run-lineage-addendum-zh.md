# TIGER 补证：32 份伊匹木单抗标本的官方测序运行目录

**32/32 份 TIGER IPI 标本的公开测序运行键均精确匹配 ENA，均归属 BioProject PRJNA82747；32/32 的 ENA 实验名称也原样含 TIGER 的 IPI 标本别名。** 同一 TIGER 下载中的 121 个 Liu 抗 PD-1 测序运行键与这组 IPI 运行键独立。补证连接主案的测序标本别名与独立公共存档。临床疗法与错误的五元组连接仍见[主报告](report-zh.md)。

来源为 [ENA 公共检索文档](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/advanced-search.html)、[BioProject PRJNA82747](https://www.ncbi.nlm.nih.gov/bioproject/82747)及[TIGER 公开临床下载](http://tiger.canceromics.org/tiger/Download/immunotherapy/clinical/tsv/Melanoma-phs000452.Response.tsv)。[verify_ena_run_lineage.py](verify_ena_run_lineage.py)从 TIGER 表中生成仅用于公开 ENA 元数据查询的测序键，只请求项目号与实验标题等元数据。[ena-run-lineage-results.json](ena-run-lineage-results.json)保存聚合和哈希；运行 `python verify_ena_run_lineage.py` 重查，或用 `--source-dir PATH` 读取冻结快照。冻结原件保留原始 SHA-256；在线输出按四个公开字段排序后核验同一记录集合，以容纳服务端返回顺序变化。

这里只连接公开的测序标本身份；研究内真实疗法由原刊与临床公开存档提供。报告、程序输出与结果都仅给集合计数，不发布逐个标本号、受试者组合或测序读段。
