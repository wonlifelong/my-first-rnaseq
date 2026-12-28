# 核实基因 ID 与注释版本

在 --guided 完成 Standard 后运行独立审查命令。它不改变计数、模型、阈值或原始差异表。项目需要包含由导入器生成的作者表、Beginner 方案及 assessment.json。

```sh
python -X utf8 scripts/id_audit.py --project PROJECT --standard STANDARD --reference REF.gff3.gz --species "SPECIES" --build BUILD --release RELEASE --source URL --annotation ANNOTATION --annotation-release "EXACT LABEL" --out NEW
```

- 从注释提供方核实参考物种、组装、注释发布版和来源。--annotation-release 填 GO.json 和 KEGG.json 的 annotation_release 全文。名称中的组装必须与研究一致。缺少文件头版本时依赖人工提供的来源，文件名本身不能证明物种和版本。
- 自动扫描项目 source 目录，可反复指定 --extra 目录。支持 GTF、GFF、GFF3、gzip 和一级 ZIP。GFF 按 GFF3 属性规范解析。导入器识别 GEO 系列、PLOS、PMC 公开附件中相应扩展名，仍受下载大小限制。不会以公共物种参考替代研究自己的组装文件。
- --compare-reference 指定另一个同组装快照。version_differences.tsv 记录输入与作者 ID 在两版之间缺失、基因或转录本父子关系变化。不同组装不得合并。可用独立新目录分别运行两版。
- mapping.tsv 中 exact 是基因目录精确命中。transcript_or_unresolved 不进入主分析。one_to_many、many_to_one 和 outside_reference 均拒绝。多个组装条目指向同一基因时不能复制效应、相加 log2FC 或挑最显著的一行。未找到映射时检查作者的合并组装、计数生成脚本和稳定 ID 对照表。
- --parent-sensitivity 只可经确认另开目录。只采用参考文件中逐字匹配且双向唯一的转录本父基因。该结果依赖额外的计数单位假设，不能替代主分析。
- 富集将标准注释关系反向投影到获准的一对一输入 ID。背景限定为 tested 且可注释的行，前景用同一映射，按库和方向校正。严格保留 < 与 <= 的区别。audit.json 是审查快照，results.json 才含运行结果，每个方向的 status 必须同时检查。

## 如何批准 MSTRG 对照

MSTRG 编号是组装局部标识。必须追溯到生成当前矩阵的同一次组装。只识别 ref_gene_id，或用 reference_id 查明确的参考转录本父基因。参考 [StringTie 属性说明](https://ccb.jhu.edu/software/stringtie/index.shtml?t=manual)。名称相似、数字后缀、坐标交叠、表达趋势和基因符号均不足以批准。

将原件放在独立目录并用 --extra 指定。对文件名追加 .json，例如 merged.gtf.gz.json。先核实来源，缺证据时不创建批准文件。以下字段均需填写。

|字段|核验要求|
|---|---|
|doi、species、build、annotation_release|与论文、参考组装和 --release 精确一致|
|file_sha256、counts_sha256|分别为组装原件和项目 counts.tsv 的 SHA-256|
|member|直接文件填 JSON null，ZIP 填已核实的完整成员名|
|evidence|给出作者说明位置、数据链接和同次组装的依据|
|same_assembly_reviewed|人工核实后才可填布尔 true|

未审批或冲突的文件保留在来源审计中，evidence.tsv 给出文件索引、行号和属性。审批声明依赖提供者的真实性，摘要只能证明文件未变。未经核实的组装不能进入统计结果。
