# 单细胞公共代码来源

下表固定本次整理采用的来源版本。标准流程按分析步骤重新编排，单项方法保留各自的独立入口。项目示例、第三方报告模板和已有结果未随公共流程发布。前两项来源采用原仓库主分支。迁移备份中的 `R_scRNA.bundle` 和 `Python_scRNA.bundle` 同时保留了其他分支的历史，包括额外的亚型分析和 VDJ 代码。

| 分析内容 | 原仓库 | 来源提交 |
| --- | --- | --- |
| Seurat 标准流程及亚群分析 | `R_scRNA` · [当前入口](00-workflow/standard_Seurat/) | `7fc823479d43d33e8b024153b76c5958bd374d55` |
| Scanpy 标准流程 | `Python_scRNA` · [当前入口](00-workflow/standard_Scanpy/) | `fcd572719bfbd2238f53de7bc1cd4b9cfee0c2fb` |
| CellChat | `R_CellChat` · [当前入口](00-workflow/communication/R/cellchat.R) | `e64b889072a424f3cfe49e0925618d5715595814` |
| CellPhoneDB | `Python_CellPhoneDB` · [当前入口](00-workflow/communication/Python/cellphonedb.py) | `b40460436e5c17ffa97933c8be90e38f1a16247d` |
| 富集、GSVA 和 AUCell | `R_Enrichment` · [当前入口](00-workflow/enrichment/R/) | `645d39f33b8d29dde43fdbe572e4cbede85dea57` |
| Module score | `Python_Enrichment` · [当前入口](00-workflow/enrichment/Python/module_score.py) | `cdd2784119885d91def8a6950146e173468ac1fd` |
| Monocle2、Monocle3、Slingshot、tradeSeq 和轨迹重绘 | `R_Trajectory` · [当前入口](00-workflow/trajectory/R/) | `35c07a2b2e5b3e930d7d4e648a58aa4ee9468655` |
| PAGA 和 scVelo | `Python_Trajectory` · [当前入口](00-workflow/trajectory/Python/) | `fc1ac13a5557b7f366c372c13db0109183f6a225` |
| CopyKAT 和 inferCNV | `R_CNV` · [当前入口](00-workflow/CNV/R/) | `5546db116842026ae76e7d4c2dd930038ea57eb4` |
| infercnvpy | `Python_CNV` · [当前入口](00-workflow/CNV/Python/infercnvpy.py) | `0f4102e3c4416ea8e87e543d8e00822bfba0508e` |
| SCENIC | `R_SCENIC` · [当前入口](00-workflow/SCENIC/R/scenic.R) | `f0fc2dd727b506081f5d9367f2aa83ef36fa0de2` |
| pySCENIC | `Python_SCENIC` · [当前入口](00-workflow/SCENIC/Python/pyscenic.py) | `2628dc1164bba8b811646bc68e99493342e20f45` |
