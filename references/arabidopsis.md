# 从 DOI 开始核对拟南芥论文 · Arabidopsis walkthrough

在仓库根目录完成 README 的安装。执行 README 的 `--guided --paper` 命令，看到候选表后先输入 `?` 暂停。以下示例假设输出为 `runs/paper`。不要把练习答案用于其他论文。

1. 打开[论文](https://doi.org/10.1371/journal.ppat.1011218) Fig 3B 和 [S3 表](https://doi.org/10.1371/journal.ppat.1011218.s009)。选 Mock 条件下成年叶对幼年叶。按名称找 tableS3A、tableS3B，输入此次清单对应的两个编号，以英文逗号分隔。不要填工作表行号。
2. 在 [GSE208657](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208657) 核对 10gbgene_count_matrix 和每组三个生物学重复。GEO 标题不能单独确定 RLH 编号。打开[补充脚本 PDF](https://doi.org/10.1371/journal.ppat.1011218.s013) 的 Treatment 表，逐行核对以下分组。找不到依据请暂停。
3. 用下列命令恢复审查。第一次要求的是计数表编号，其次才是差异表编号。来源栏填写实际文件名和位置。每一行样本 ID 作为一个回答。

```sh
python -X utf8 scripts/teach.py --guided --project runs/paper/draft --out runs/reviewed
```

|模型角色 / role|组名 / group|样本 / samples|
|---|---|---|
|分母 / control|Col_Juv_Mock|assembled_RLH2,assembled_RLH3,assembled_RLH4|
|分子 / treatment|Col_Adu_Mock|assembled_RLH17,assembled_RLH19,assembled_RLH20|
|额外组|r10_Juv_Mock|assembled_RLH9,assembled_RLH10,assembled_RLH11|
|额外组|r10_Juv_DC3000|assembled_RLH13,assembled_RLH14,assembled_RLH16|
|额外组|Col_Juv_DC3000|assembled_RLH6,assembled_RLH7,assembled_RLH8|
|额外组|Col_Adu_DC3000|assembled_RLH22,assembled_RLH23,assembled_RLH24|

额外组名一次填写 `r10_Juv_Mock,r10_Juv_DC3000,Col_Juv_DC3000,Col_Adu_DC3000`。采用 independent，保留全部 18 列。作者脚本只写 results(dds)，未明确指定比较。根据图表显式选择上述方向。正 log2FC 表示成年叶表达更高。

## 记录科学决策

- 依照 Methods 选择 BH（DESeq2 默认校正）、`<=`、`0.05`、`log2`、`>=`、`0.58`。Results 中写作严格小于，需记录差异。按脚本填 `sum:10`，独立过滤 alpha 使用默认值 0.1。它和最终显著性阈值不同。
- S3A/B 两表全部保留。物种为 Arabidopsis thaliana，组装为 TAIR10，方法为 DESeq2，精确软件和注释版本未核实。存在 MSTRG 等混合 ID。只有在接受按 BioMart 同名标准 ID 探索、禁用总体一致率时才填写 `Mixed (Ensembl Plants gene exact subset)` 并确认分开报告。请勿删除后缀、替换 MSTRG 或把全部计数标成 Ensembl Plants gene。
- 选择 `GO,KEGG`。按提示记录范围限制，确认后程序在等待注释时暂停，保留 `runs/reviewed-project`。下载需要访问 Ensembl Plants、Bioconductor 和 KEGG，网络较慢时可能持续数分钟。

```sh
python -X utf8 scripts/plant_annotation.py runs/cache runs/annotation runs/reviewed-project athaliana_eg_gene ath --exact-subset --fetch
python -X utf8 scripts/teach.py --guided --project runs/reviewed-project --annotation runs/annotation --out runs/analysis
```

先读 annotation/unmatched.tsv、dropped_go.tsv 和 id_crosswalk.tsv，再确认分析。下载失败换新缓存目录。已有完整缓存时去掉 --fetch，使用新的注释输出目录。标准流程只用可检验且可映射的背景，按方向分别检验，条目大小 10–500，BH < 0.05。原文使用全基因组和检测到的基因做 GO 背景。两种分析不可直接等同，KEGG 仅作扩展。

Check the Treatment table in the PDF before assigning samples. Keep all six groups, contrast adult over juvenile Mock, and use the Methods cutoffs above. The exact subset is exploratory. Missing IDs preclude an overall concordance estimate.

## 实测记录与读图边界

从 GitHub 的 98d94ec 全新克隆，在 Windows 11 使用 Python 3.14.7 虚拟环境、R 4.6.0 和新建的 R 用户库。沿用已安装的系统 R 和系统库。终端最初找不到 Rscript，补充会话路径后可用。等 pip 安装完成再启动，缺少 lxml 时无法导入。原构建器不接受混合体系，以下为加入显式子集模式后的执行结果。部分包使用更新的 R 补丁版本编译，运行有警告。

|检查项|本次结果|
|---|---|
|作者 S3A/B|上调 2,002，下调 2,320。19 行不满足 Methods 规则，仍保留|
|DESeq2 1.54.2|31,953 行，保留 21,562，有校正 P 值 20,294。上调 2,017，下调 2,346|
|同名核对|4,089 个作者 ID 未命中，233 个可配对的效应值中未见反号。两份显著表直接同名 161 项。不能推算总体 Jaccard 或成功率|
|clusterProfiler 4.22.1|GO 有效背景 2,138，上下调前景 105 和 102。KEGG 有效背景 315，上下调前景 16 和 18。四组均无显著条目|

BioMart TAIR10 精确命中 8,570 行。GO.db 3.24.0 与 KEGG 快照并非原文历史环境。未获可靠的组装 ID 对照，无法确定名单差异的具体成因。独立过滤、历史版本和比较方向的具体实现均需更多证据。零显著条目不能排除生物学效应。

在 runs/analysis 查看 status.json、standard/statistical_warnings.md 和 reproduction/reproduction_report.html。本次生成 PCA、样本相关性、分布、火山、MA 和差异热图。未画没有显著条目的气泡图，未对不完整集合画 UpSet 图。审查仍有待确认项，样本标签符合所填分组并不能独立证明原始身份。网上的注释可能更新，不要为复现这些数字改变条件。
