# my-first-rnaseq

**Your first RNA-seq analysis starts with a real paper.**

[![Python](https://img.shields.io/badge/Python-3.12%2B-3776AB)](https://www.python.org/) [![DESeq2](https://img.shields.io/badge/R-DESeq2-276DC3)](https://bioconductor.org/packages/DESeq2/) [![Agent Skill](https://img.shields.io/badge/Agent-Skill-7357C6)](SKILL.md) · [简体中文](README.zh-CN.md)

Turn a published plant bulk RNA-seq study into a guided, reproducible analysis. Start with a DOI, inspect the authors' evidence, rerun differential expression from public gene counts, and compare your results gene by gene. The CLI and Agent Skill offer interactive teaching and replayable workflows. Teaching prompts and detailed reports are primarily in Chinese.

## Real published data, real reproduction

**Featured case · Arabidopsis thaliana under cycling light**

[Read the paper](https://doi.org/10.1186/s12870-025-06703-7) · [Download public data from GEO (GSE268259)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268259) · [Follow the lesson](references/cycling-light.md)

Six biological samples (three fc2 and three wild type), 33,602 input genes, and the authors' supplementary Table S3 were used to compare the published results with an independent DESeq2 run.

| Metric | Published | Reproduced |
|---|---:|---:|
| Differentially expressed genes | 1,532 | 1,532 |
| Up-regulated | 1,230 | 1,230 |
| Down-regulated | 302 | 302 |
| Shared significant genes | | 1,531 |
| DEG Jaccard similarity | | 0.998695 |
| Shared-gene direction agreement | | 100% |

Thresholds follow the confirmed inclusive Table S3 criteria (adjusted p ≤ 0.01 and absolute log2 fold change ≥ 1.5). The paper's Methods uses strict inequalities. GO comparisons were partially concordant across different enrichment methods and annotation snapshots. Each significant list contains one unique gene.

### Actual analysis previews

| Sample PCA | Differential expression |
|---|---|
| ![PCA](docs/previews/Comparison_PCA.png) | ![Volcano plot](docs/previews/Comparison_volcano.png) |
| **Published vs reproduced gene sets** | **GO enrichment comparison** |
| ![UpSet comparison](docs/previews/all_upset.png) | ![GO comparison](docs/previews/Comparison_GO.png) |

These figures are from the completed GSE268259 reproduction run. The source data remain available through GEO and the article supplements.

## Choose your starting point

|Available material|Start here|
|---|---|
|DOI, PMID or public article link|[Public discovery and review](references/import-paper.md)|
|Paper, PDF or sample table|[Evidence and metadata](references/input.md)|
|Published differential expression table|[Beginner](references/beginner.md) for full or filtered results|
|Raw gene counts and sample metadata|[Standard](references/standard.md) with R and DESeq2|
|FASTQ alone|Advanced is planning only. No read download or alignment.|

**First lesson** · [Arabidopsis fc2 vs wt, step-by-step guide in Chinese](references/cycling-light.md)

## Offline tour

Unpack the source and open a terminal in the directory containing SKILL.md. Use Python 3.12 or newer. The tour uses only the standard library. For an Agent Skills client, place the entire my-first-rnaseq directory in its skills location and preserve the relative paths.

```sh
python -X utf8 scripts/teach.py --learn --tour
```

## Install dependencies

On Windows PowerShell, use the following commands. If activation is restricted, use the virtual environment’s Python executable directly.

```powershell
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
```

Stay in the same PowerShell window. If activation is blocked, use the first line below instead of Activate.ps1. Install R first. If Rscript is missing, replace the example path with your installed R bin directory. These changes are session-only.

```powershell
$env:Path = "$(Resolve-Path .venv/Scripts);$env:Path"
if (-not (Get-Command Rscript -ErrorAction SilentlyContinue)) { $env:Path = "${env:ProgramFiles}\R\R-4.6.0\bin;$env:Path" }
python -c "import sys; print(sys.executable)"
Rscript --version
```

For a separate R user library, run these lines before installation and again in every new terminal.

```powershell
New-Item -ItemType Directory -Force .venv/R-library | Out-Null
$env:R_LIBS_USER = (Resolve-Path .venv/R-library).Path
```

Linux / macOS

```sh
python3 -m venv .venv
source .venv/bin/activate
```

Check python --version. Install [R](https://cran.r-project.org/) with Rscript on PATH and use the matching [Bioconductor](https://bioconductor.org/install/) release. Installation may access the network and writes to the active Python environment and R library. Building graphics packages on Linux may require Cairo, fonts, XML and compiler development packages. Paper import alone does not require R.

```sh
python -m pip install -r requirements.txt
python -m pip check
Rscript --vanilla scripts/install.R
python -X utf8 scripts/teach.py --check
```

Wait for the installer to print package versions and exit. Check for `problems: []` before starting the full lesson. If the environment check failed after annotation download, fix dependencies and resume from the newly prepared project. For the default layout use the following command.

```sh
python -X utf8 scripts/teach.py --learn --project runs/lesson/analysis-ready/project --annotation runs/lesson/analysis-ready/annotation --out runs/recovered
```

For replay after this recovery, keep the same --project and --annotation and use --run --config runs/recovered/confirmed.json with a new output directory.

For Standard only, append --standard to the R installer and use the project check below. The full check includes enrichment and graphics dependencies.

## Minimal exercise · synthetic input

```sh
python -X utf8 scripts/teach.py --check --project examples/standard
python -X utf8 scripts/teach.py --guided --project examples/standard --out runs/first
python -X utf8 scripts/teach.py --run --project examples/standard --config runs/first/confirmed.json --out runs/replay
```

Review treated versus control, batch and cutoffs before typing yes at each prompt. This exercise runs Standard only. Look under runs/first/standard for report.md, sample_qc.pdf and sessionInfo.txt. Synthetic output has no biological interpretation. Always use fresh output directories.

## First paper · Arabidopsis under cycling light

Complete the full installation above. Start with just a DOI. Choose one command. The first explains each stage in Chinese. The second pauses for decisions.

```sh
python -X utf8 scripts/teach.py --learn --paper 10.1186/s12870-025-06703-7
python -X utf8 scripts/teach.py --guided --paper 10.1186/s12870-025-06703-7
```

The default directory is runs/lesson. Add --out with a fresh path for another attempt. Check the [paper](https://doi.org/10.1186/s12870-025-06703-7) and [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268259). Choose feature_counts.txt and Table S3 by their displayed numbers. Use wt as denominator and fc2 as numerator, three independent 16h replicates each. Exclude constant light and double mutants for this pairwise comparison. Confirm BH, <= 0.01 and absolute log2FC >= 1.5 per S3. Methods uses strict inequalities. Do not silently resolve this discrepancy. Use Arabidopsis thaliana, Ensembl Plants gene, TAIR10, sum:0 and independent filtering alpha 0.1 only after reviewing the evidence.

Choose GO alone. At the annotation prompt enter wizard, select Table S7, cite ShinyGO 0.80 Fig. 3 and confirm FDR <= 0.01. Check athaliana_eg_gene and ath before entering fetch to download annotations or supplying a complete cache directory. The wizard prepares both directions without JSON edits. Enter ? to pause if unsure. This is a cross-method comparison with clusterProfiler.

Open runs/lesson/analysis/reproduction/reproduction_report.html. In one run both lists had 1,532 genes but shared only 1,531. Do not tune the analysis to reach this number. Keep analysis-ready next to analysis to replay the confirmed workflow offline.

```sh
python -X utf8 scripts/teach.py --run --config runs/lesson/analysis/confirmed.json --out runs/replay-paper
```

[Advanced example with mixed identifiers](references/arabidopsis.md)

Use --learn for teaching, --guided for key decisions and --run to rerun checked inputs and code. Do not use TPM or FPKM as raw counts or tune thresholds to match the publication. Resolve ID and version conflicts before interpreting overlaps. User datasets stay local.

[Projects](references/custom-paper.md) · [ID mapping](references/id-audit.md) · [GO / KEGG](references/enrichment.md) · [Assessment](references/reproduction.md) · [Troubleshooting](references/teaching.md)

## Tests and licensing

```sh
python -X utf8 -m unittest discover tests
Rscript --vanilla tests/test_standard_checks.R
Rscript --vanilla tests/test_standard_real.R
Rscript --vanilla tests/test_enrichment.R
```

The last two commands run real statistical backends on synthetic inputs. Papers, annotation databases and local outputs are excluded from the source distribution.

[LICENSE](LICENSE) · [Third-party materials](THIRD_PARTY.md) · [SKILL.md](SKILL.md)
