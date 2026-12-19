# AutoPET 补证：分割公开清单及模型选择中的同一200次检查

1. **Liu 等的分割预印本写明200次检查仅用于测试；作者发布的三个分割名单均将完全相同的200次同时标为验证和测试。** 三档训练量分别为 **70、210、700**；三档 `is_val=yes`、`is_test=yes` 分别各200行，各档双列交集200；三档测试清单逐检查相同，计200名供者。[arXiv:2605.21835v1，§III](https://arxiv.org/html/2605.21835v1#S3)；[作者固定代码版](https://github.com/liu-xiaofeng/Foundation-Model-for-PET-CT/tree/1e9d31bacfdedf804f61473e1dbd095fb319ce55)
2. **16个公开下游 notebook 的24条训练分支，均以 `test_loader` 的标注 Dice 选出“最佳”检查点。** 代码从单次扫描者中选200进入该加载器，每20轮用测试标签汇总Dice，并在指标超过既往值时保存最佳模型。预印本的100轮流程对应 **5次**模型选择检查。以 nnU-Net 100% MAE notebook 第1个代码单元为例，行128、158、175–181、325–363显示名单角色、测试加载与保存链；同[固定代码版](https://github.com/liu-xiaofeng/Foundation-Model-for-PET-CT/tree/1e9d31bacfdedf804f61473e1dbd095fb319ce55)中还有从头训练的对照及 SwinUNETR 的三档流程。
3. **同一团队的后续检测论文使用完全相同的200检查作为其测试，并发布实质上分离的训练／验证名单。** 按官方发布的检查键，检测任务的700训练与分割100%档700训练完全一致；检测的114验证逐检查等于分割100%版清单的114个 `unused`；检测200测试逐检查等于分割三档的200 `val_test`。检测三组人数分别 **586、114、200**，任何两组的供者交集 **0**。这是检查身份与患者隔离的正控，也是两个任务对同一评估名单角色的直接对照。[Physics in Medicine & Biology 10.1088/1361-6560/aebf1c](https://doi.org/10.1088/1361-6560/aebf1c)；[后续检测固定发布版](https://github.com/liu-xiaofeng/PETCTfoundationdetection/tree/8750bd02328fc4da66199d3b3c00d7491979d03d)

## 复算

用 Python 3.11+，将官方两个仓库的指定版本取入本地缓存。分割 `downstreamsplit/autopet_seg_split_{10,30,100}pct.csv` 保存为 `liu-foundation-{10,30,100}.csv`；目录 `nnunetv2` 和各 `swinv2*` 的下游 `*.ipynb` 仅取脚本列出的16项，本地将相对路径中的斜线换为连字符并加 `fm-` 前缀。后续检测版的 `splits/{train,val,test}.txt` 存为 `liu-{train,val,test}.txt`。核对结果文件所列本地输入摘要。

```sh
set -o pipefail
python3 verify-roles.py --cache ./source-cache | cmp - roles-results.json
sha256sum -c SHA256SUMS
```

2026-12-19依 arXiv号、题名、Git仓名及 `val_test`、`test_loader`、checkpoint、PubPeer、Blacklight、Metascience Observatory 筛查，见文章本身、模型目录及 AutoPET 档案；本次范围未定位相同检查全交集与公开检查点选择逻辑的既有独立审计。该美国团队是同一数据基准的补充，国内原刊证据见同轮主报告。

## 边界

发布代码和名单显示模型选择访问标签的阶段；历史训练日志与表格使用了哪个检查点，与代码呈现属于不同证据。原论文的自监督 MAE 预训练与下游有标注的分割选模分开；这组结果不证明预训练阶段见过测试检查，也不证明后续检测复用了受测试标签选择的分割权重。后续论文所述初始化来自 MAE 模型，是不同训练阶段。检查名单及个体映射仅在原发布方与复核者本地留存。
