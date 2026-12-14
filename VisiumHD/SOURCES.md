# Visium HD 代码来源

| 原仓库与固定提交 | 迁入内容 |
| --- | --- |
| [Minkakaku/R_VisiumHD · 77807454](https://github.com/Minkakaku/R_VisiumHD/tree/7780745400037c15f70e68d7e8a9f03ba9d0368b/src/R) | Seurat 的平台识别、质控、sketch、投射、marker、人工注释、组织图、RCTD、BANKSY、Moran’s I 和 kNN |
| [Minkakaku/Python_VisiumHD · 074806af](https://github.com/Minkakaku/Python_VisiumHD/tree/074806afa927c61757a1a06682a40a93e313e250/src/python/visium_hd_workflow) | Space Ranger、bin 与分割读取、QC 面板、CPU/GPU、注释、空间统计、CN、邻近度、最近邻与 H&E 绘图工具 |

原版的工作区加载器和短入口已合并到编号脚本。保留各路线的九个固定结果目录和图表类型，配置按语言分开。图形沿用 Nature/NPG，DotPlot 仅保留外框。原仓库的示例项目、第三方脚本目录和专用数据均留在原处。

- R 合并切片时连接 assay 图层，适配 Harmony 参数并按切片提取 Moran’s I 表，兼容嵌套的排名列。调整了 RCTD 参考标签的条形码对齐和双组分权重的列名。
- Python 检查条形码、坐标单位和样本唯一性。保留人工 QC 阈值，按分辨率生成注释表。Moran’s I 可查询全基因对数表达。邻近度改用原仓库的累积计数算法，最近邻按目标标签批量查询。
- 四张模拟切片已验证 R 全量与抽样投射、marker、注释、空间图、Moran’s I、kNN，以及 Python 方形 bin 的 CPU 路线和四项空间分析。GPU、真实分割输入、Space Ranger 实际计数、RCTD 和 BANKSY 仍需结合相应环境与参考数据验证。
