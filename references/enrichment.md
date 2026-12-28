# Standard · 植物 GO 和 KEGG 富集

只做单侧过度代表分析（ORA）。问题是某方向的差异基因中，属于一个功能集合的基因比例是否高于可入选背景。它不直接证明该功能被激活或抑制。

## 准备

在 R 中安装依赖，正式分析不用联网。

```r
install.packages(c("BiocManager","jsonlite","digest"))
BiocManager::install("clusterProfiler",ask=FALSE,update=FALSE)
```

输入一个成功的 Standard 目录，保留 analysis_parameters.json、differential_expression.tsv 和 significant_genes.tsv。程序核对统计状态、显著方向、样本比较和数量。缺全量表时不能用显著表推断背景。

每套本地注释各准备一份配置。配置名按库写为 GO.json 或 KEGG.json，另附 sources.json。使用其他植物时须替换物种、命名空间、参考版本、注释日期、来源、摘要和物种代码。不要沿用大豆映射。

- term2gene 是相对于配置的 UTF-8 TSV，列名及顺序固定为 term_id、gene_id、domain、term_name。GO 编号格式为 GO 加冒号和七位数字，分支用 BP、CC、MF。KEGG 使用目标物种 PATHWAY 编号及 PATHWAY 域，前缀与 organism_code 一致。BRITE、KO 功能分类不自动混入。
- species、id_type 需与命令行及原计数表一致。annotation_release 表示基因注释版本，version 表示功能库快照。source_manifest 指向按来源命名的 JSON 对象，每项含 url、sha256。配置中的 sha256 是本地映射表字节摘要，用 digest::digest(file="GO.tsv",algo="sha256",serialize=FALSE) 可计算。程序核验派生表摘要，原始来源由准备脚本核验。
- 不自动改大小写、去版本号、合并同源基因或替换废弃 GO 编号。基因可属于多个集合，完全重复的基因与条目对只计一次。非原生命名空间必须先做带来源的显式映射。无法解决的多对一或一对多基因身份关系应列出并排除；若无法核实身份则停止。旧版 Standard 元数据没有可靠的物种与版本字段，因此人需从原始来源确认，字符串一致无法证明注释生物学上正确。
- background 固定为 tested。只使用有有效 padj 和有限 log2FC 的受检基因，再与本库有注释的基因取交集。分母在按条目大小筛选之前确定。每个方向的有效前景为该方向显著基因与有效背景的交集。缺映射不等于无功能。先查看 mapping.tsv 和报告中的有效比例。
- min_size、max_size 是背景内集合大小的闭区间。按每次比较、数据库和方向分别进行 BH 校正，GO 三分支合并。只有大小合格且至少命中一个前景基因的集合进入本版本 clusterProfiler 检验族。alpha 是校正概率的严格上限，不能设成未核实的论文值。

## 从项目根目录运行

```sh
Rscript --vanilla scripts/enrichment.R runs/first/standard path/to/GO.json "Glycine max" "Ensembl Plants gene" leaf_go_01
```

最后一个参数必须是新目录。分别运行 GO 和 KEGG。R 脚本不会下载注释、上传用户数据、更改 DE 阈值或覆盖已有目录。安装的后端若对分母或检验族采用不同规则，独立校验会阻断，不可忽略。

## 输出与解释

- audit.json 记录输入摘要、版本、方向、集合范围、背景、检验数与复核状态；sessionInfo.txt 记录环境。blocked 时不要解释部分文件。partial_or_skipped 时逐方向检查 no_background、no_foreground、no_tests。completed 且 significant 为零才表示已检验但没有显著项。
- up.tsv、down.tsv 保存实际检验的全部条目和基因。k/n 为命中基因数与有效前景数，M/N 为集合背景数与有效背景数。fold 为两者比值。原始 P 通过 phyper(k−1, M, N−M, n, lower.tail=FALSE) 复核。enricher 的输出门槛设为 1 以取得完整检验结果；显著性严格按 padj < alpha 判断，不套第二个 qvalue 门槛。程序核对每个命中列表、分母、P 和 p.adjust。
- up_sets.tsv、down_sets.tsv 包括背景有覆盖的各集合，也列出因大小或无命中而不进入检验的集合。report.md 中文汇总结果。论文只有截取表时，表外项目状态只能记为未列出。

参考 [clusterProfiler 手册](https://bioconductor.org/packages/release/bioc/manuals/clusterProfiler/man/clusterProfiler.pdf)、[GO 注释说明](https://www.geneontology.org/page/go-annotation-policies)、[KEGG REST 使用说明](https://www.kegg.jp/kegg/rest/rest.html)。
