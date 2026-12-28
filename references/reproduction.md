# 从 Standard 结果复现图表

Standard 的 fc_op 可指定 > 或 >=，旧方案缺省为 >=。单比较有完整且数量核实的作者名单时，UpSet 对照作者与重算集合。sets 项可指定 beginner 方案核对表摘要、方向和阈值。至少两对非零效应全部反号时暂停方向解释。该检查不能排除局部标签错误。

打开自己完成的 reproduction_report.html。内嵌 PNG 可以单独阅读，下载 PDF、SVG、PNG 时保留相邻的 figures 目录。报告中的相关性衡量共同显著基因的效应变化，名单是否相同还要看交集和并集。

## 本地运行

需要 Python 3.12 及以上和 requirements.txt。准备支持 Cairo 的 Rscript，安装 ggplot2、ggrepel、patchwork、svglite、jsonlite、digest、systemfonts、scales。可在个人电脑或 Linux 服务器执行，不需要联网服务。若系统没有 Arial，请先将样式 font 改为已安装字体或 sans。

```sh
python scripts/assessment.py --plan runs/first/assessment.json --style references/figure-defaults.json --out new-report
```

Rscript 未加入 PATH 时追加 --rscript 和可执行文件的完整路径。指定新目录，已有目录会被拒绝。运行不重新拟合 DESeq2，不上传数据。核验不通过时查看报告和终端，不使用未完成目录中的中间文件。以 sha256.tsv 为完成标记。

## 换用自己的论文

准备 assessment.json，文件路径相对于计划。不能沿用案例的参数、证据、ID 或作者数字。按以下顺序准备。

1. 记录 title、doi、species、id_system、contrast（分子、分母）、methods_source、paper_method、sample_note。reference 只保留 paper、analysis、source，分别填两边的确切版本及证据位置。没有版本时停止，包括旧工作簿快照。
2. 每个 sets 项填写唯一英文 key、Standard 完整目录 standard、原始 counts 和 metadata 路径。填写 analysis_species、analysis_id_system、analysis_contrast、evidence 记录分析侧独立核实的物种、ID、方向和证据。通用入口依赖人工核实声明，无法从字符前缀鉴定版本。只支持同一物种、同一参考、同方向、未剔除样本的真实 Standard 输出。提供 paper_ids 对象（样本 ID 映射到条件）、paper_samples、paper_genes、paper_retained、paper_tested，可缺省未知值。
3. author 为去重的作者显著表 TSV，列为 gene_id、log2fc、padj，缺数值填 NA。提供 paper_up、paper_down 或 paper_total。仅在完整原表已核实且数量吻合时设置 complete_significant_list 为 true。缺失 author 时省略该键，不能把示例或前十名当成全部。候选 ID 写入 candidates，注明 candidate_source。预先给定 lfc_tolerance 与 tolerance_basis，不能据结果修改。没有容差依据时用零并说明。基因表空值代表未知，未在显著表中出现不能解释为效应等于零。
4. 可选 enrichment 指向按 key/GO 和 key/KEGG 存放的审计目录。气泡图使用 up.tsv、down.tsv 和 audit.json。原文对照可在 sets 条目指定 published_terms 表，包含 database、direction、term_id。先核实方向、术语 ID 与范围，补充 paper_enrichment、term_scope。只对照已列出的同方向条目。跨集合总数由 cross_set_target 指定。

## 图形与审阅

编辑 [样式](figure-defaults.json) 中的 font、base_pt、colors、point_mm、width_mm、height_mm、dpi 或 sizes 单图宽高。默认 PNG 为 400 dpi，SVG 保留文字，PDF 使用 Cairo。热图按校正 P、绝对效应和 ID 排序后取 heatmap_genes 行。气泡图每个方向按校正 P 和 ID 取前 terms_per_direction 项。展示数量不影响检验或比较。无足够显著基因或富集项时不补点。检查 figures/index.tsv 的来源、数量、尺寸和 sessionInfo.txt。更换字体后复查长标签。

assessment.tsv 为逐项判定，*_genes.tsv 为显著并集和候选基因明细。候选行只对效应分类。统计量的共同名单、分母、缺失条件与六类判据见报告。不要把一个基因的差值、注释背景变化或历史软件缺失解读为论文错误。
