# scATAnno 图 3：参考库与治疗前测试样本共享供者

## 查证结果

**作者公开的 BCC TIL 参考库收录了测试供者 SU010 的治疗后访视（38 个免疫细胞）；测试使用其治疗前访视（188 个进入图 3G–H 的细胞）。** 22,008 个参考细胞跨 5 位供者、17 个样本。两个测试访视本身在该参考库各为 0 个细胞。该设计按样本/访视留出，给出了已知原簇条件下的标签迁移结果。

| GEO 样本 | 第一阶段测试总数 | 第二阶段图 3G–H | BCC TIL 参考细胞 |
|---|---:|---:|---:|
| [SU007_Total_Post](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3722058) | 666 | 618 | 0 |
| [SU010_Total_Pre](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3722070) | 1,071 | 188 | 0 |
| [SU010_Total_Post](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3722069) | — | — | 38 |

[原研究图 4E](https://www.nature.com/articles/s41587-019-0206-z/figures/4)及 [GSE129785 样本清单](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129785)将 SU010 的两份活检分别标为治疗前与治疗后。[scATAnno 刊文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13568823/)表述为两份样本留出；[作者教程 In[23]–[27]](https://scatanno-main.readthedocs.io/en/latest/tutorials/demo_BCC_multiple_samples.html)公示参考数据文件及测试样本名、第二阶段细胞数。在[作者公开的 1,105,010,700 字节 AnnData 文件](https://www.dropbox.com/s/ky4jezsj3pf2qwi/BCC_TIL_reference_atlas_final.h5ad?dl=1)中只读取 `obs/_index` 与细胞类型便可汇总；初查使用正常公开字节区间共 2,957,324 字节，原始下载响应 ETag 与样本汇总见 [reference-atlas-counts-first.json](reference-atlas-counts-first.json)。[补充程序](verify_reference_atlas.py)按完整样本名及细胞条码核对 GEO 公开来源，仅输出样本和类型汇总，可指定本地作者文件和 GEO 压缩表运行 `python3 verify_reference_atlas.py --h5ad <作者文件> --geo <GEO压缩表>`，或省略参数以公开来源复算。直接读取 HDF5 需要 Python 的 h5py。基于成功初查汇总的 GEO 独立计数复核见 [reference-atlas-checks.json](reference-atlas-checks.json)，可运行 `python3 verify_reference_atlas.py --first-counts reference-atlas-counts-first.json` 重算；17 个样本的参考细胞数与 GEO 免疫原簇逐份相等。

图 3G 与上游簇对应可将同一图的逐细胞一致率拆到访视：SU007 的供者在参考库计数为 0，一致率 601/618（97.25%）；SU010 的另一访视进入参考库，一致率 182/188（96.81%）。分别有 17 和 6 个 Th1 细胞归于 unknown。检验对新供者的迁移时，可按供者拆分后重建参考峰集合和图谱，并分别报告原分组、独立重新分群和单细胞预测三种结果。

## 核对边界

同一供者的两份活检发生于不同访视；这里确认的重叠单位是供者，而非细胞或被声称留出的样本。这不是作者宣称完成了供者级留出的证据，也不确定移除同供者访视后的成绩。两个已有访视的一致率是描述性复算，无法隔离供者拆分的因果影响。此前仅依据总数做的候选组合枚举见[条件复算](cluster-mapping-addendum-zh.md)，本节的直接读取确定了候选的实际成员。定向公开查询访问到作者教程和原 GEO 记录；未发现同一参考文件供者核对的既有报告，索引能力有范围。
