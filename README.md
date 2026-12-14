# Omics Codons

公共组学分析脚本。当前收录 [单细胞转录组 scRNA](scRNA/README.md)、[Xenium](Xenium/README.md) 和 [Visium HD](VisiumHD/README.md)。

| 我想做什么 | 从哪里开始 |
| --- | --- |
| 从 10x 矩阵做常规分析，使用 R | [Seurat 标准流程](scRNA/standard_Seurat/) |
| 细分一类或几类已注释的细胞 | [Seurat 亚群分析](scRNA/subcluster_Seurat/) |
| 用 Python 做常规分析 | [Scanpy 标准流程](scRNA/standard_Scanpy/) |
| 做通讯、富集、轨迹、CNV 或调控网络 | [单细胞下游分析](scRNA/METHODS.md) |
| 从 Xenium 输出做质控、聚类、注释和空间分析 | [Xenium 标准流程](Xenium/README.md) |
| 预览单张 Xenium 视野的计数分布 | [Seurat 空间图](Xenium/preview_Seurat/01_preview.R) |
| 从 Space Ranger 做 Visium HD 分析 | [Seurat 和 Scanpy 两条路线](VisiumHD/README.md) |

按分析方案打开文件夹，直接看编号脚本。每一步的参数和主要分析代码放在一起。可选方法独立运行。

## 获取公共库

安装 Git 后，首次克隆运行以下命令。

```sh
git clone https://github.com/Minkakaku/Omics-Codons.git
```

以后在公共库目录运行 `git pull --ff-only`。Windows 也可以下载 [sync-windows.ps1](sync-windows.ps1)，在下载目录打开 PowerShell，执行 `powershell.exe -NoProfile -File .\sync-windows.ps1`。默认同步到 `D:\Omics-Codons`，可用 `-Destination` 指定其他目录。脚本只从 GitHub 下载，遇到本地改动会停止。

## 开始一个独立项目

从公共库的上级目录运行以下命令。把 `my_project` 换成新的本地目录名。示例使用 Bash 或 Git Bash。将 `HEAD:scRNA` 中的 scRNA 换成对应组学的目录名，例如 `HEAD:VisiumHD`。

```sh
mkdir my_project && git -C Omics-Codons archive HEAD:scRNA | tar -x -C my_project
git -C my_project init
git -C Omics-Codons rev-parse HEAD
```

把最后一行输出的提交号记入新项目的操作总记录 `logs/README.md`。在项目内编辑配置并运行脚本，按需要做本地 Git 提交。项目没有远程仓库，公共库同步不会改动项目。只将通用方法维护在 GitHub，样本表、项目代码、结果和操作记录保留在本地。
