# Xenium 代码来源

| 入口 | 来源 | 版本 |
| --- | --- | --- |
| [Python 标准流程](00-workflow/standard_Python/) | Minkakaku/Python_Xenium 的主分支，含读取、QC、过滤、RAPIDS、marker、注释和四项空间分析 | `6c6cab8134a05fa2c5e1f6ae1ee977dc7c479fe3` |
| [DotPlot](00-workflow/standard_Python/11_markers.py) | 同仓库 `agent/standardize-analysis-template` 分支的 NPG 连续色、最小点面积、外框和关闭内网格 | `53cefb1fabd9069295d3174a5a3660a6fa1ae3e1` |
| [Seurat 预览](00-workflow/preview_Seurat/01_preview.R) | [bio-coding 的 Xenium_fun.R](https://github.com/Minkakaku/bio-coding/blob/73eb4aee584d0f2e6ff9a99cb66a2eb5bc20af39/transcriptomics/spatial/Spatial_transcriptom/Xenium_fun.R) | `73eb4aee584d0f2e6ff9a99cb66a2eb5bc20af39` |

整理时把原有步骤展开为编号脚本，保留原有九个结果目录、GPU 参数和中间对象名。新增 Scanpy CPU 路线，按样本保留 QC 阈值，按分辨率区分注释表。原来自动运行的 Enrichr 富集改为显式开启。

空间分析沿用样本级统计，增加视野隔离和同坐标细胞的自身排除。从原始 `xenium5k_report.ipynb` 补充最近邻距离分布、分组中心性和 CN 全细胞表。分组中心性先分别建图并按样本汇总。外部报告系统、第三方来源目录和具体项目资料不随公共流程分发。

原版 Git 历史可在迁移备份的 `Python_Xenium.bundle` 中按上表提交号查看。
