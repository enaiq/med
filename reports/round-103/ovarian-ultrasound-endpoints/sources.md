# 来源与重跑

| 对象 | 源定位 | 本包转录或版本 |
|---|---|---|
| 洪雅婷等，《分子影像学杂志》2026;49(4):502–507 | [正式文章](https://www.j-smu.com/fzyxx/CN/10.12122/j.issn.1674-4500.2026.04.12)，[期刊 PDF](https://www.j-smu.com/fzyxx/CN/PDF/10.12122/j.issn.1674-4500.2026.04.12) | pp.503–505，病例图数、§1.3、表1–4。实取整页期刊PDF，SHA-256 `a78254cb46afaf103ef3b6d41e80e9c1abbc6e256d833a2cb74536f0dd5d63d3`；关键两页目核与文字提取一致。 |
| Zhao、Lyu 等，MMOTU 首发源稿 | [arXiv 2207.06799v4，2023-11-30](https://arxiv.org/abs/2207.06799v4)，[最终出版](https://doi.org/10.1016/j.patcog.2025.112311) | 具体源数值固定到 v4 的表1、图2、表10及§5.2；正式出版链接为版本谱系。取 v4 PDF SHA-256 `65fc0c3f7a20506466b3abc8d28483f96c7abf23708892709cc26136c1d69b57`，图2逐格目核。 |
| MMOTU 作者公开训练配置 | [固定提交](https://github.com/cv516Buaa/MMOTU_DS2Net/tree/be8455e70d2f73bdc9143236eacce4b5b38b604c) | 仅解析静态目录路径、步数和评估配置，文件定位见下。 |
| Li 等，PMFFNet，PLOS ONE 2024;19:e0299360 | [原刊 DOI 10.1371/journal.pone.0299360](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0299360) | pp.12–18、表1–7和式(6–8)；印刷式(6)目核。取 PLOS PDF SHA-256 `bc63d02e4ead8c1ebece363db300ac90f8dee63680f67306a578af48ce7ebb07`。 |
| Musa 等，UM-TOTA，Electronics 2026;15:3662 | [原刊](https://www.mdpi.com/2079-9292/15/16/3662)，[公开评审](https://www.mdpi.com/2079-9292/15/16/3662/review_report) | §§3–4的分组、表2的横比、表3及表7配对检验、表4两种评估。 |
| Xie 等，SMoFFI-SegFormer，Front. Oncol. 2025;15:1555585 | [原刊 DOI 10.3389/fonc.2025.1555585](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2025.1555585/full) | 既有先例：讨论 SovaSegNet 不同分区并重做、区分同模态和新模态评估；该项不计入本轮新发现。 |

本包分别采用论文聚合转录及静态源码定位。可离线复算：

```sh
sha256sum -c SHA256SUMS
python3 verify-audit.py | cmp - audit-results.json
```

如需同时审查源码，把以下三个**仅代码**文件从固定版本取为指定本地名，运行 `python3 verify-audit.py --code-cache /path/to/code | cmp - audit-results.json`。脚本用 Python AST 读取静态赋值，所需输入限三个配置文件、源码行中的字段和本包聚合表。

- `data-base.py`：[二维基础数据配置，L34–57](https://github.com/cv516Buaa/MMOTU_DS2Net/blob/be8455e70d2f73bdc9143236eacce4b5b38b604c/configs/_base_/datasets/mmotu.py#L34-L57)，SHA-256 `f3b53ae074a93fc38ac0b51155c8da42c75f843df881fc31ce183d75de3723cd`。
- `data-adap.py`：[2D→CEUS 基础数据配置，L34–61](https://github.com/cv516Buaa/MMOTU_DS2Net/blob/be8455e70d2f73bdc9143236eacce4b5b38b604c/configs/_base_/datasets/mmotu_adapseg.py#L34-L61)，SHA-256 `30cfad4e65b0c9a020da78d69b5a3c82264532b59e59842c2d89b5bca43365ad`。
- `ds2-seg-transform.py`：[DS2Net-T 公开示例](https://github.com/cv516Buaa/MMOTU_DS2Net/blob/be8455e70d2f73bdc9143236eacce4b5b38b604c/experiments/DS2Net_segformerb5_769x769_40k_MMOTU/config/DS2Net_segformerb5_769x769_40k_MMOTU.py#L118-L132)，SHA-256 `1c67712fc57b8f6ac78c7093531e379e5be5240d37b7359a44e7264fa1688aef`；[固定末步测试命令](https://github.com/cv516Buaa/MMOTU_DS2Net/blob/be8455e70d2f73bdc9143236eacce4b5b38b604c/experiments/DS2Net_segformerb5_769x769_40k_MMOTU/test_command)。

[输入](source-values.json)为作者已发表的汇总；[输出](audit-results.json)为计数、整数解和统计区间。
