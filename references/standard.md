# Standard · 从基因计数到差异表达

在项目根目录操作。脚本只读本地 TSV 和 JSON，不下载样本、不上传数据、不自动安装依赖。先用随包的[合成示例](../examples/standard/plan.json)练习。使用真实研究时逐项替换条件和依据，不能照抄教学阈值。

## 1. 准备 R

在 R 控制台安装依赖，安装需要联网。已有合适的版本可直接使用。使用与 R 匹配的 [Bioconductor 发行版](https://bioconductor.org/about/release-announcements/)。

```r
install.packages(c("BiocManager", "jsonlite"))
BiocManager::install(c("BiocVersion", "DESeq2"), ask = FALSE, update = FALSE)
BiocManager::valid()
```

Windows 可用 R 安装目录 bin 下的 Rscript.exe。在 PowerShell 中以 & 和带引号的完整路径替换 Rscript。Linux 服务器无需图形界面，依赖须在当前 R 的库路径中。--vanilla 不加载项目启动文件。内存应能容纳原表、变换表和模型的多个副本。

## 2. 三个必要文件

1. counts.tsv 第一列必须叫 gene_id，后续每列对应一个样本。UTF-8 制表符文本，无引号、千位分隔符、空值或空白行。仅接受 0 到 2147483647 的十进制整数字面量。连 1.0 也会阻断，请核实原始导出，禁止四舍五入。ID 保持字符串并区分大小写。
2. metadata.tsv 必填 sample_id、condition、bio_unit、replicate_type。每一行一个样本，顺序可以不同。另支持 batch、pair、library_id。额外因素先审查，不能直接删除以绕开检查。文件必须与计数列一一对应。每行 replicate_type 须为 biological，bio_unit 为独立实验单位。多次测序不能增加生物重复数，技术重复或重复文库先停下核实，不自动合并。
3. plan.json 见[完整示例](../examples/standard/plan.json)。先冻结方案，确认原始计数来源、重复定义和论文阈值。在已做文献审查时引用具体页码、表格、文件及版本。每次修订用新目录，保留旧结果。

可另给 assignment.tsv，至少含 sample_id 与 condition，可附与样本表同名的其他列。应取自独立记录，例如作者样本清单。程序按编号逐项比对。提供时也要填 assignment_source，未提供时移除此字段。没有独立依据时仅能检查内部一致性，无法识别所有标签互换。

|方案键|如何填写|
|---|---|
|data_type、source|只接受 raw_counts 和明确出处。TPM、FPKM、CPM、标准化与对数矩阵均拒绝。不能从整数外观推断原始计数。文件名或出处含表达量标记会保守阻断|
|replicate_source|写明实验单位、技术重复及配对关系的依据。每组至少 2 个独立单位，低重复会提示风险|
|design|independent 对应 ~ condition，batch 对应 ~ batch + condition，paired 对应 ~ pair + condition。每对恰好包含两组各一条记录。不同独立单位的 ID 要全局唯一，同一单位跨处理只能出现在同一完整配对内|
|control、treatment|正值表示 treatment 相对 control 更高。处理组与对照组必须不同。分组名需与 metadata 完全相同|
|min_total|全样本计数总和至少达到此正整数，与逐样本规则二选一|
|min_count、min_samples|至少 min_samples 个样本的计数分别达到 min_count 时保留该基因。必须提供正整数|
|alpha、abs_log2fc、threshold_source|预先指定 BH 调整值上限、未收缩绝对效应下限及其出处。p_op 可选 < 或 <=，默认 <。fc_op 可选 > 或 >=，默认 >=。排除零效应。其他运算符、其他校正或以非零阈值为原假设的论文不能声称等效复现|
|fit_type、shrink|离散度拟合可选 parametric、local、mean。DESeq2 可能自动改用 local，查看 actual_fit_type。收缩选 none 或 normal，后者仅新增展示列，不影响显著性|
|synthetic|合成测试填 true，实际研究填 false。禁止将示例当作真实发现|

## 3. 先检查再运行

在终端执行下列命令。若没有独立对照文件，省略末尾的 assignment.tsv。预检只需要 R 与 jsonlite。

```sh
Rscript --vanilla scripts/standard.R counts.tsv metadata.tsv plan.json check01 assignment.tsv --check-only
Rscript --vanilla scripts/standard.R counts.tsv metadata.tsv plan.json run01 assignment.tsv
```

先检查 validated_metadata.tsv 的行序、design_matrix.tsv 的条件列和 balance.tsv 的交叉表。完全混杂时无法区分组别与批次，必须停止。部分不平衡会警告。程序检查设计矩阵满秩、残差自由度大于零，正式拟合后再次逐元素核验实际模型矩阵。额外组仅支持独立单因素模型，用 extra_groups 列出全部额外组名，不支持多个协变量、交互、重复时间点、配对叠加批次等复杂情况。

## 4. 怎样看结果

- 先看 analysis_parameters.json 的 status。preflight_only 仅通过输入检查，blocked 或 failed 不解读中间结果。completed 才表示完整执行。文件含输入 MD5、样本重排、模型公式、参数、实际版本与警告。另见 sessionInfo.txt、statistical_warnings.md 和 report.md。
- library_summary.tsv 为原始文库大小、检测基因、零比例和过滤后总量。filter.tsv 记录每个基因去向。excluded_samples.tsv 正常仅表头，本版不自动剔除样本。
- size_factors.tsv 与 normalized_counts.tsv 为保留基因的 DESeq2 ratio 归一化结果。没有所有样本均为正的基因时停止，不擅自切换方法。模型始终接收整数原始计数。
- vst.tsv 为 blind=FALSE 的方差稳定变换，用于探索，不会消除批次。sample_qc.pdf 顺序展示 PCA、聚类和相关性。图上数字对应样本表对齐后的数据行。PCA 取方差最高的至多 500 个基因，中心化、不按标准差缩放。pca.tsv、pca_features.tsv、pca_variance.tsv 给出坐标、基因与解释度。sample_correlation.tsv 为 Pearson 相关。clustering.tsv 和 cluster_order.tsv 为欧氏距离、完全连接的聚类结果。
- differential_expression.tsv 保留全部输入基因。low_count 表示未拟合，pvalue_unavailable 表示无检验值，independent_filter 表示有原始 P 值但未获得校正值。NA 不改成 1。significant_genes.tsv 是按计划筛选的子集，只有表头也可能是正确结果。默认 Cook 距离诊断保留，关闭自动计数替换。
- 依据 [DESeq2 官方教程](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) 的原始计数、对比、满秩设计、独立过滤、变换与收缩章节。使用双侧 Wald 检验、零效应原假设和 BH 校正。独立过滤用 results_alpha，未指定时使用 alpha；其自动选择的均值过滤点单独记录，与原始低计数过滤和固定显著性阈值分开。官方在线手册随发行版变化，具体运行以版本清单为准。
