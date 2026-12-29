# 同样的差异基因数量，名单相同吗？

本次从 GitHub 的 766fe87 全新克隆，另建 Python 环境，沿用本地 R 用户库与 TAIR10 BioMart 缓存。原代码没有关闭预过滤和包含 FDR 边界的选项，本次补上后完成分析。以下结果来自 Windows、R 4.6.0、DESeq2 1.54.2、clusterProfiler 4.22.1。

## 从 DOI 开始

按 README 完成安装，以下命令使用默认目录 runs/lesson。可把 --learn 改成 --guided。没有准备项目或下载文件也可以开始。

```sh
python -X utf8 scripts/teach.py --learn --paper 10.1186/s12870-025-06703-7
```

等待清单出现后，在 runs/lesson/draft/source 查看附件。来源问题需填写实际文件、表名或原文位置。输入 ? 暂停后可用以下命令重新回答，使用新输出目录，后续路径以终端显示为准。

```sh
python -X utf8 scripts/teach.py --learn --project runs/lesson/draft --annotation wizard --out runs/resumed
```

1. 在 [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268259) 选择 feature_counts.txt，按 [论文](https://doi.org/10.1186/s12870-025-06703-7) 附件 2 Table S3 选择已筛选表。GEO deseq2.xlsx 的 fc2 vs. wt_16h 是全量结果，另作交叉核对。候选编号以本次 inventory.json 为准。
2. 按 SOFT 标题和处理核实样本。分母 wt 选 wt_16h_rep_1.sorted.bam 至 wt_16h_rep_3.sorted.bam，分子 fc2 选 fc2_16h_rep_1.sorted.bam 至 fc2_16h_rep_3.sorted.bam。输入完整列名，英文逗号分隔。核对时去掉 .sorted.bam 并把 rep_1 等对应到 rep1 等。六个样本逐一匹配，按 independent，每组三个生物学重复。其余组填 none，因为 Methods 说明按条件两两比较，不纳入恒光或双突变体。
3. 按 DESeq2 默认 BH 校正，S3 第 3 行指定 padj <= 0.01、绝对 log2FC >= 1.5。Methods 使用严格不等号。本次运行前用户选定 S3，S3 无等于边界的记录。依据 GEO 默认 DESeq2，确认使用 sum:0 保留全部计数行，独立过滤 alpha 0.1。拟南芥 Arabidopsis thaliana，TAIR10，按 Ensembl Plants gene 做原样匹配，不改名。DESeq2 历史版本不详。
4. 核对样本清单时，可用 # 加序号减少抄写。例如确认 1–3 对应 wt 且 7–9 对应 fc2 的 16h 重复后，分别输入 `#1,2,3` 和 `#7,8,9`。始终检查最后显示的 ID。来源问题可引用 GSE268259 的 Sample_title、Sample_data_processing 和 Fig. 2B。软件版本未给出请如实记录。限制中注明历史 GO 背景未核实。
5. 富集库只选 GO。确认后在注释目录提示处输入 `wizard`。选附件 2 的 Table S7，填写来源 ShinyGO 0.80 Fig. 3，依次输入 `<=` 和 `0.01`。向导解析上下调分段中的 FDR 和 Pathway 列。核对是否为这次比较、是否分别读到 165 和 31 个显著条目。若不符请暂停检查文件，不要改变阈值。
6. 核对后依次输入 `athaliana_eg_gene`、`ath`、`fetch`。已有完整 BioMart、GO.db 和 KEGG 缓存时，最后一项改填缓存目录。下载可能需要数分钟，KEGG 仅缓存。若在此处中断，可用 `python scripts/teach.py --guided --project runs/lesson/analysis-project --annotation wizard --out runs/retry` 从审查后的项目继续。
7. 阅读每次确认的范围与警告。默认输出见 runs/lesson/analysis，原始材料保留在 draft。向导创建 analysis-ready/project/published_terms.tsv 和 analysis-ready/annotation/GO.json。保留整个目录，重放不再联网或重新做科学选择。

```sh
python -X utf8 scripts/teach.py --run --config runs/lesson/analysis/confirmed.json --out runs/replay-paper
```

此向导只支持单比较、仅 GO、上下调分段且含明确编号和 FDR 的工作表。缺失方向、未识别的格式、重复显著术语或混合 ID 请先停下核对，详见[自定义项目](custom-paper.md)。

## 实测结果

全部 33,602 个输入 ID 与 GEO 全量表一一匹配。按 S3 规则从 GEO 筛选，与 S3 名单相同。重算和 S3 都是 1,230 上调、302 下调。共同 1,531，并集 1,533，Jaccard 0.99869537。共同显著基因全部同向，log2FC Pearson r 为 0.99999970。全量表两侧均有数值的 25,045 对 log2FC 的 r 为 0.99932703。不能将这些指标当作整篇论文的成功率。

- 仅原文显著的 AT5G39190，GEO padj 0.00997442，重算 0.01018604，跨过固定边界。
- 仅重算显著的 AT1G24807，wt 计数全零，fc2 为 157、135、141。GEO log2FC 2.459、padj 缺失，重算 9.223、padj 约 2.26e-13。无法从现有证据确定原因，不将缺失值当作 1。

GO.db 3.24.0，按可检验且映射成功的 21,410 个基因作背景，条目大小 10–500，分方向 BH。原文与重算上调条目 165 和 136，共同 88。下调 31 和 33，共同 16。S7 使用 ShinyGO，本次为 clusterProfiler，历史背景和注释未完全核实，属于异方法部分一致。没有重跑 FASTQ 或论文的其他对比。
