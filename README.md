# my-first-rnaseq

**Learn RNA-seq by reproducing a real paper.** · [简体中文](README.zh-CN.md)

An Agent Skill and command-line toolkit for beginners working with published plant bulk RNA-seq studies. Review the evidence, inspect the authors’ gene list and rerun statistical analyses from gene counts. Interactive prompts, reports and detailed guides are primarily in Chinese.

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
