# my-first-rnaseq

## 真实论文复现预览

拟南芥 fc2 与野生型比较：[论文](https://doi.org/10.1186/s12870-025-06703-7)、[GEO GSE268259](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268259)。6 个生物学样本、33,602 个输入基因；原文与重算各检出 1,532 个差异基因，共同 1,531 个（Jaccard 0.998695），共同基因变化方向一致率 100%。阈值按已确认的 S3 包含边界口径，GO 富集仅部分一致。

| PCA | 火山图 |
|---|---|
| ![PCA](docs/previews/Comparison_PCA.png) | ![火山图](docs/previews/Comparison_volcano.png) |

[查看完整英文案例及图集](README.md#real-published-data-real-reproduction)

**Learn RNA-seq by reproducing a real paper.** · [English](README.md)

面向第一次接触植物 bulk RNA-seq 的学生。这套 Agent Skill 和命令行工具可以审查论文、核对作者差异表，并从原始基因计数重新做统计分析。命令行教学和错误提示以中文为主。

|手上的材料|从哪里开始|
|---|---|
|DOI、PMID、公开论文链接|[发现公开材料并审查](references/import-paper.md)|
|论文、PDF、样本表|[证据与元数据检查](references/input.md)|
|作者差异表达表|[Beginner](references/beginner.md)，区分已筛选与全量结果|
|原始基因计数与样本信息|[Standard](references/standard.md)，使用 R 和 DESeq2|
|只有 FASTQ|Advanced 仅做规划，当前不下载读段或运行比对|

**首选教学案例** · [拟南芥 fc2 对 wt，逐项回答指南](references/cycling-light.md)

## 先看离线导览

下载源码并解压，在包含 SKILL.md 的目录打开终端。使用 Python 3.12 或更高版本。导览只依赖 Python 标准库。若使用支持 Agent Skills 的客户端，将整个 my-first-rnaseq 文件夹放入该客户端的技能目录，保留脚本和参考资料的相对位置。

```sh
python -X utf8 scripts/teach.py --learn --tour
```

## 安装依赖

Windows PowerShell 使用以下命令。若无法激活环境，可直接使用 .venv 下的 Python 可执行文件。

```powershell
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
```

在同一个 PowerShell 窗口操作。激活受限时，运行下面第一行代替 Activate.ps1。先安装 R。如果找不到 Rscript，将示例路径换成实际安装目录。无需修改系统设置。

```powershell
$env:Path = "$(Resolve-Path .venv/Scripts);$env:Path"
if (-not (Get-Command Rscript -ErrorAction SilentlyContinue)) { $env:Path = "${env:ProgramFiles}\R\R-4.6.0\bin;$env:Path" }
python -c "import sys; print(sys.executable)"
Rscript --version
```

要单独存放 R 包，可在安装前执行以下两行。重新打开终端后也要执行，确保使用同一个包目录。

```powershell
New-Item -ItemType Directory -Force .venv/R-library | Out-Null
$env:R_LIBS_USER = (Resolve-Path .venv/R-library).Path
```

Linux / macOS

```sh
python3 -m venv .venv
source .venv/bin/activate
```

确认 python --version 满足要求。安装 [R](https://cran.r-project.org/) 并将 Rscript 加入 PATH。使用与 R 匹配的 [Bioconductor](https://bioconductor.org/install/)。以下安装过程可能联网，写入当前 Python 环境与 R 库。Linux 服务器编译绘图包可能需要 Cairo、字体、XML 与开发工具。只做论文导入时可省略 R。

```sh
python -m pip install -r requirements.txt
python -m pip check
Rscript --vanilla scripts/install.R
python -X utf8 scripts/teach.py --check
```

请等 R 安装脚本结束并打印包版本，确认环境检查返回 `problems: []` 后再启动完整案例。首次安装可能需要数分钟。若注释已经下载但环境检查失败，修好依赖后按提示从本次生成的项目继续。以下示例使用默认目录。

```sh
python -X utf8 scripts/teach.py --learn --project runs/lesson/analysis-ready/project --annotation runs/lesson/analysis-ready/annotation --out runs/recovered
```

这种恢复方式下重放时请保留相同的 --project 和 --annotation，并使用 --run --config runs/recovered/confirmed.json 和新输出目录。

只运行 Standard 时，可在安装脚本后加 --standard，并用下方项目级检查。完整检查还覆盖富集和图形依赖。

## 最小练习 · 合成数据

```sh
python -X utf8 scripts/teach.py --check --project examples/standard
python -X utf8 scripts/teach.py --guided --project examples/standard --out runs/first
python -X utf8 scripts/teach.py --run --project examples/standard --config runs/first/confirmed.json --out runs/replay
```

先核对示例的 treated / control、批次和筛选规则，再按提示输入 yes。此练习只有 Standard。结果见 runs/first/standard/report.md、sample_qc.pdf 和 sessionInfo.txt。合成数据不能作为生物学发现。每次使用新的输出目录。

## 第一篇论文 · 循环光下的拟南芥

先完成上面的完整安装。只需 DOI 启动，无需提前下载表格。下列两条任选一条，第一次建议用第一条。

```sh
python -X utf8 scripts/teach.py --learn --paper 10.1186/s12870-025-06703-7
python -X utf8 scripts/teach.py --guided --paper 10.1186/s12870-025-06703-7
```

默认保存到 runs/lesson，再次运行请加 --out 指定新目录。先看[逐项回答指南](references/cycling-light.md)。核实 GEO 原始计数、样本标题、S3 方向与阈值。注释提示处输入 wizard，选择 S7 并确认富集规则。首次可输入 fetch 下载注释，后续可复用完整缓存。程序创建项目、整理上下调 GO 表并生成报告，不需要手改 JSON。不能确定时输入 ? 暂停。

打开 runs/lesson/analysis/reproduction/reproduction_report.html。思考两份名单各有 1,532 个基因时，为什么共同基因可能只有 1,531 个。这个数字来自一次实测，不是必须达到的目标。

保留同级的 analysis-ready 目录。完成向导后，以下命令离线重放已确认的分析。

```sh
python -X utf8 scripts/teach.py --run --config runs/lesson/analysis/confirmed.json --out runs/replay-paper
```

[进阶案例 · 混合 ID](references/arabidopsis.md)

--learn 逐步讲解，--guided 在关键决策处暂停，--run 检查已确认的输入和代码后重算。不要将 TPM 或 FPKM 当成原始计数，不要为匹配论文调整阈值。遇到 MSTRG 或版本冲突时先核实证据。用户数据留在本地。

[完整项目](references/custom-paper.md) · [ID mapping](references/id-audit.md) · [GO / KEGG](references/enrichment.md) · [评估](references/reproduction.md) · [排错](references/teaching.md)

## 测试和许可

```sh
python -X utf8 -m unittest discover tests
Rscript --vanilla tests/test_standard_checks.R
Rscript --vanilla tests/test_standard_real.R
Rscript --vanilla tests/test_enrichment.R
```

后两个脚本使用合成输入调用真实统计后端。论文原件、第三方数据库和本地运行结果不随源码分发。

[LICENSE](LICENSE) · [Third-party materials](THIRD_PARTY.md) · [SKILL.md](SKILL.md)
