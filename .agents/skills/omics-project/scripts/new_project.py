"""从本地 Omics-Codons 的同一提交导出组学模板和 Codex skill。"""
import argparse
import io
import os
import subprocess
import sys
import tempfile
import zipfile
from datetime import datetime
from pathlib import Path, PureWindowsPath

OMICS = ("scRNA", "Xenium", "VisiumHD", "bulkRNA", "smallRNA", "proteomics",
         "metabolomics", "microbiome", "epigenomics", "genomics")
SKILL = ".agents/skills/omics-project"


def git(folder, *args):
    return subprocess.check_output(["git", "-C", str(folder), *args])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("omics", choices=OMICS, help="组学目录名，区分大小写")
    parser.add_argument("destination", type=Path, help="尚未创建的项目路径")
    parser.add_argument("--library", type=Path,
                        help="Omics-Codons 本地克隆根目录")
    args = parser.parse_args()
    # 独立安装的 skill 也可以在公共库根目录运行。
    base = args.library or next((p for p in Path(__file__).resolve().parents
                                 if (p / "scRNA/config/palette.yaml").is_file()), Path.cwd())
    library = base.expanduser().resolve()
    dest = args.destination.expanduser()
    if os.name != "nt" and PureWindowsPath(str(dest)).drive:
        parser.error("请在 Windows 运行此路径，或改用已挂载的本机路径。")
    if dest.exists() or dest.is_symlink():
        parser.error(f"目标已存在，未修改 {dest}")
    dest = dest.resolve()
    if library in dest.parents:
        parser.error("请把独立项目建在公共库以外。")
    if not (library / ".git").exists() or not (library / args.omics / "config/palette.yaml").is_file():
        parser.error("请用 --library 指定本地 Omics-Codons 克隆根目录。")

    commit = git(library, "rev-parse", "--verify", "HEAD^{commit}").decode().strip()
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        project = Path(tmp) / "project"
        # 两次导出固定同一个提交，排除工作区里未提交的配置、数据和临时改动。
        for spec in [(f"{commit}:{args.omics}",), (commit, "--", SKILL, ".gitattributes")]:
            archive = git(library, "archive", "--format=zip", *spec)
            with zipfile.ZipFile(io.BytesIO(archive)) as files:
                files.extractall(project)
        for name in ("config/samples.tsv", "config/palette.yaml", "logs/README.md",
                     ".gitignore", f"{SKILL}/SKILL.md"):
            if not (project / name).is_file():
                parser.error(f"提交 {commit} 缺少模板文件 {name}")
        for name in ("00-data/raw", "00-data/reference", "00-data/processed",
                     "00-data/summary", "docs/reports"):
            (project / name).mkdir(parents=True, exist_ok=True)
        git(project, "init", "-q", "-b", "main")
        timestamp = datetime.now().astimezone().isoformat(timespec="seconds")
        label = dest.name.replace("|", r"\|").replace("\n", " ").replace("\r", " ")
        with (project / "logs/README.md").open("a", encoding="utf-8", newline="\n") as log:
            log.write(f"| {timestamp} | 初始化 {label}，new_project.py | {args.omics} 模板，"
                      f"Nature/NPG | Omics-Codons `{commit}`，Python {sys.version.split()[0]} "
                      "| 本地 Git 已初始化，尚未运行分析 | config/palette.yaml，00-workflow/，00-data/ |\n")
        git(project, "add", "--", ".")
        project.rename(dest)
    print(f"{dest}\nOmics-Codons {commit}\n模板已暂存到本地 Git，未创建远程仓库。")


if __name__ == "__main__":
    main()
