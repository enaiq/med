# R44 补证：申请人安全性表的第三条试验编号链接

**BLA 761240 的申请人安全性表将论文配套方案 HMO-JS001-II-MM-02（CT‑8）链接到 NCT04462965，表列 73 人；论文发表文本链接的是 NCT03178123。** NCT04462965 自己的登记使用方案号 JS001-ISS-CO148，以特瑞普利单抗加化疗比较安慰剂加化疗；出版附件 CT‑8 比较特瑞普利单抗与高剂量干扰素。

| 原件 | 可定位的字段 |
|---|---|
| [FDA 公开审评，PDF 第 309 页／印刷 274](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2023/761240Orig1s000MultidisciplineR.pdf#page=309) | 表 74 题为 *Trials to Support the Safety of Toripalimab Monotherapy* |
| [表 74 CT‑8，PDF 第 310 页／印刷 275](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2023/761240Orig1s000MultidisciplineR.pdf#page=310) | Trial Identity＝HMO-JS001-II-MM-02（CT‑8）；NCT #＝NCT04462965；研究对象为切除后黏膜黑色素瘤、终点 RFS、`# Enrolled`＝73、1 个中国中心 |
| [表后 FDA Assessment，PDF 第 311 页／印刷 276](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2023/761240Orig1s000MultidisciplineR.pdf#page=311) | 审评正文把前面的表归于申请人提交，监管段对前表未提出评论 |
| [NCT04462965 官方 JSON](https://clinicaltrials.gov/api/v2/studies/NCT04462965) | 机构编号 JS001-ISS-CO148；随机、双盲、安慰剂对照；两组共同包含替莫唑胺及顺铂，试验组加入特瑞普利单抗；实际启动 2020-05-30，登记预计 294 |
| [Annals 论文方法](https://www.annalsofoncology.org/article/S092375342201849X/pdf#page=2)与[出版附件](https://ars.els-cdn.com/content/image/1-s2.0-S092375342201849X-mmc1.docx) | 正文写 NCT03178123；出版附件方案号 HMO-JS001-II-MM-02，v3.1，计划 148；论文实际随机 73 名特瑞普利和 72 名干扰素，结束入组 2019-05 |
| [申办方另一份公开方案的开发项目清单，第 35 页](https://cdn.clinicaltrials.gov/large-docs/69/NCT03829969/Prot_SAP_000.pdf#page=35) | CT8 对应 HMO-JS001-II-MM-02，行内明确药物与高剂量干扰素对照；该清单行按内部方案号定位 |

复核时用官方 PDF 原件（4,428,633 字节），SHA-256 为 `8bcd19631cf726b39cdae31377e62239c5ee8663edaa8c24fab2729a65facb02`；补件、两个登记及论文的固定入口见 [evidence.json](evidence.json)。单药安全性表中的 73 值恰等于正文特瑞普利单抗臂的人数，属于可核的数字对应；与总体随机的 145 不作同口径比较。这条发现定位于申请人提交表的编号字段，不是 FDA 对黏膜黑色素瘤适应症的批准或对申请编号的确认。区分转录、另有交叉编号或监管档案结构，仍需申请人的方案—注册号对照表及安全数据库来源构成。
