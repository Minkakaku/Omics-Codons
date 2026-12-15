# Visium HD 代码来源

来源版本按原仓库的 main 提交固定。下表链接到合并后的脚本，提交号用于核对旧版和本地 Git 备份。

| 原仓库 | 来源提交 | 当前入口 |
| --- | --- | --- |
| Minkakaku/R_VisiumHD | `7780745400037c15f70e68d7e8a9f03ba9d0368b` | [Seurat 01–09](00-workflow/standard_Seurat/) 和 [可选分析 10–14](00-workflow/optional_Seurat/) |
| Minkakaku/Python_VisiumHD | `074806afa927c61757a1a06682a40a93e313e250` | [Space Ranger 和 Scanpy 00–12](00-workflow/standard_Scanpy/) |

## 整理范围

- 原版 `src/R` 和 `src/python/visium_hd_workflow` 的分析步骤按编号编排，移除工作区加载器。R 和 Python 共用样本表和 Nature/NPG 配色，分别配置分析参数。DotPlot 保留外框，关闭内网格。两条主流程沿用原有固定结果目录。
- R 合并切片时连接 assay 图层，按切片提取 Moran’s I 排名，按条形码对齐 RCTD 参考标签和双组分权重。为兼容稀疏矩阵，[BANKSY](00-workflow/standard_Seurat/07_BANKSY.R) 改为逐切片调用 Banksy 公开接口，切片内标准化后联合降维，保留原聚类和人工注释。
- R 旧版 `legacy/original/muti_group_cellchat_Spatial.R` 的空间通信、网络、分片绘图和通信模式整理为 [10](00-workflow/optional_Seurat/10_spatial_CellChat.R)、[11](00-workflow/optional_Seurat/11_CellChat_networks.R)、[12](00-workflow/optional_Seurat/12_CellChat_spatial.R)、[13](00-workflow/optional_Seurat/13_CellChat_patterns.R)。从 `spatial_dat_analysis.R` 提取 [marker KEGG](00-workflow/optional_Seurat/14_marker_KEGG.R)，沿用筛选阈值，并增加本地注释模式。
- Python 按条形码或分割实例对齐坐标，保留手调 QC 阈值，按分辨率生成注释表。Moran’s I 可查询全基因对数表达。邻近度复用原版的累积计数方法，最近邻按目标标签批量查询。
- 参考 `legacy/original/HD_V4.ipynb` 和 `visium_hd_report.ipynb` 补入[分组中心性](00-workflow/standard_Scanpy/07_spatial_statistics.py)、[逐片邻接计数矩阵](00-workflow/standard_Scanpy/09_proximity.py)和 [marker GO](00-workflow/standard_Scanpy/11_marker_GO.py)。GO 接入 05 的 Wilcoxon 正向 marker。新增 [H&E 视野入口](00-workflow/standard_Scanpy/12_HE_fields.py) 调用已有的取景、色阶和导图工具。
- 项目特定的样本、比较组、硬编码路径、历史输出、第三方脚本目录和探索笔记本原件仅保留在原始备份中。这里提供可复用的分析步骤。详细输入、参数和结果目录见 [README](README.md)。

## 验证范围

在两张各 288 个 bin 的模拟切片上，使用模拟单细胞参考和本地基因集进行流程测试。为缩短测试时间，降低了部分特征数、图像分辨率及 CellChat 重采样次数。

- Seurat 5.5.1 全量和 sketch 投射均覆盖到完整切片。验证了 RCTD（spacexr 2.2.1）、BANKSY（Banksy 1.6.0，含开关方向梯度）、空间统计和邻域组成。另用 CellChat 2.2.0.9001 生成网络、代表通路与配体受体图、通信模式和相似性图。KEGG 本地模式使用 clusterProfiler 4.18.4。
- Scanpy CPU 从读取到最近邻完成测试。逐片用成对距离独立核对 50 µm 有向邻接矩阵。用打乱顺序的 288 个模拟分割轮廓测试质心与表达表对齐。验证本地 GO、整片和局部 H&E 视野的带标签与无标签输出。
- Space Ranger 仅核对了计数命令。真实样本、实际计数、GPU、线上富集服务及大切片内存占用未验证。模拟数据用于检查代码和图表，不能验证生物学结论。
