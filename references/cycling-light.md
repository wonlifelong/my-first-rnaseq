# 同样的差异基因数量，名单相同吗？

本次从 GitHub 的 766fe87 全新克隆，另建 Python 环境，沿用本地 R 用户库与 TAIR10 BioMart 缓存。原代码没有关闭预过滤和包含 FDR 边界的选项，本次补上后完成分析。以下结果来自 Windows、R 4.6.0、DESeq2 1.54.2、clusterProfiler 4.22.1。

## 从 DOI 开始

按 README 安装后运行以下命令。只输入 DOI 启动，仍需人审。先输入 ? 暂停，查阅下载的原件。

```sh
python -X utf8 scripts/teach.py --guided --paper 10.1186/s12870-025-06703-7 --out runs/cycling
python -X utf8 scripts/teach.py --guided --project runs/cycling/draft --out runs/fit
```

1. 在 [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268259) 选择 feature_counts.txt，按 [论文](https://doi.org/10.1186/s12870-025-06703-7) 附件 2 Table S3 选择已筛选表。GEO deseq2.xlsx 的 fc2 vs. wt_16h 是全量结果，另作交叉核对。候选编号以本次 inventory.json 为准。
2. 按 SOFT 标题和处理核实样本。分母 wt 选 wt_16h_rep_1.sorted.bam 至 wt_16h_rep_3.sorted.bam，分子 fc2 选 fc2_16h_rep_1.sorted.bam 至 fc2_16h_rep_3.sorted.bam。输入完整列名，英文逗号分隔。核对时去掉 .sorted.bam 并把 rep_1 等对应到 rep1 等。六个样本逐一匹配，按 independent，每组三个生物学重复。其余组填 none，因为 Methods 说明按条件两两比较，不纳入恒光或双突变体。
3. 按 DESeq2 默认 BH 校正，S3 第 3 行指定 padj <= 0.01、绝对 log2FC >= 1.5。Methods 使用严格不等号。本次运行前用户选定 S3，S3 无等于边界的记录。依据 GEO 默认 DESeq2，确认使用 sum:0 保留全部计数行，独立过滤 alpha 0.1。拟南芥 Arabidopsis thaliana，TAIR10，按 Ensembl Plants gene 做原样匹配，不改名。DESeq2 历史版本不详。
4. 只选择 GO。暂停后核对 runs/fit-project。按下列命令构建注释，已有完整缓存可去掉 --fetch。在线版本可能变化。

```sh
python scripts/plant_annotation.py runs/cache runs/ann runs/fit-project athaliana_eg_gene ath --fetch
```

5. 在新建的 runs/ann/GO.json 将 alpha 设为 0.01，添加字段 `"fdr_op": "<="`，与 Fig. 3 一致。默认未指定比较符时仍严格小于。核对 S7 的 Up-regulated 和 Down-regulated 两段，分别取 Pathway 开头的 GO 编号，保存到 runs/fit-project/terms.tsv，制表符列 database、direction、term_id，值分别为 GO、up 或 down、GO 编号。在 project.json 加入 `"published_terms": "terms.tsv"`，在 assessment.json 的 paper_enrichment 记录 S7、ShinyGO 0.80 及背景不同。保留原件。本次通过本地脚本提取后核对。
6. 运行 `python -X utf8 scripts/teach.py --guided --project runs/fit-project --annotation runs/ann --out runs/fit`。检查 status.json 和 reproduction/reproduction_report.html。

## 实测结果

全部 33,602 个输入 ID 与 GEO 全量表一一匹配。按 S3 规则从 GEO 筛选，与 S3 名单相同。重算和 S3 都是 1,230 上调、302 下调。共同 1,531，并集 1,533，Jaccard 0.99869537。共同显著基因全部同向，log2FC Pearson r 为 0.99999970。全量表两侧均有数值的 25,045 对 log2FC 的 r 为 0.99932703。不能将这些指标当作整篇论文的成功率。

- 仅原文显著的 AT5G39190，GEO padj 0.00997442，重算 0.01018604，跨过固定边界。
- 仅重算显著的 AT1G24807，wt 计数全零，fc2 为 157、135、141。GEO log2FC 2.459、padj 缺失，重算 9.223、padj 约 2.26e-13。无法从现有证据确定原因，不将缺失值当作 1。

GO.db 3.24.0，按可检验且映射成功的 21,410 个基因作背景，条目大小 10–500，分方向 BH。原文与重算上调条目 165 和 136，共同 88。下调 31 和 33，共同 16。S7 使用 ShinyGO，本次为 clusterProfiler，历史背景和注释未完全核实，属于异方法部分一致。没有重跑 FASTQ 或论文的其他对比。
