# Beginner · 从作者表格核对论文

每次针对同一物种、时间、处理、参照和基因层级。先用 review.py 审查文献，已生成 paper_metadata.json 可直接使用。审查模块的 --results 仅用于标准表头的初筛。特殊列名或 Excel 用下列方案直接映射，不要改动原表。

## 运行

从技能根目录运行。路径相对于当前目录，方案里的 file 相对于方案原文件所在目录。输出目录必须不存在。Rscript 不在 PATH 时加 --rscript 后跟可执行文件完整路径。

```sh
python scripts/review.py study/article.xml study/evidence.tsv --out review1
python scripts/beginner.py --metadata review1/paper_metadata.json --plan study/full.json --out all1
python scripts/beginner.py --metadata review1/paper_metadata.json --plan study/filtered.json --out lists1
python scripts/compare_lists.py --full all1 --filtered lists1 --out compare1
```

## 让 Agent 填写方案

在原件旁建立独立 JSON 方案。不得沿用示例的阈值、编号、方向或目标。每个判断须能追溯到具体表、图注或方法。方案为 UTF-8 JSON。

|字段|填写与检查|
|---|---|
|doi、unit|有核实的 DOI 就填写并与审查记录核对，否则省略。unit 固定 gene，转录本不自动合并|
|scope、scope_source|full 须有全量依据。filtered 代表仅作者选中的子集。无法判定填 unknown，写明疑点。不能按行数或显著比例自动认定范围|
|contrast|numerator 为分子，denominator 为分母，source 为出处。正 log2FC 表示分子表达较高。未知则省略整个对象，禁止翻转符号。审查已核实的组名须完全匹配|
|tables|每项含 file、source、columns。可用 sha256 固定原件，替换文件后须重新核对。CSV 用逗号，TSV 和 TXT 用制表符，均用 UTF-8。XLS 和 XLSX 必填 sheet。header 为从 1 开始的表头行号|
|columns|键为 gene_id、log2fc、pvalue、padj、label 中需要的项，值为原始列名。使用效应列时必须填 scale 为 log2。原始 P 与校正 P 不互换。基因 ID 保持文本，缺失、重复、列名歧义和非有限数字阻断运行|
|作者方向|按上下调拆分的已筛选文件分别填 direction 为 up 或 down。单表有标签时映射 label 列，另填 labels 字典，例如 {"上调":"up","下调":"down","未入选":"other"}。标签不能凭正负号猜测|
|rule|仅当原文规则可表达为概率条件与绝对 log2FC 条件同时满足时使用。prob 为 padj 或 pvalue，p_op 为 < 或 <=，fc_op 为 > 或 >=，p 和 abs_log2fc 推荐用十进制字符串，source 为原文位置。若审查中 significance 已核实，reviewed_text 逐字引用该记录。必须人工核对文字与运算符含义，脚本不理解自然语言中的全部限制|
|target|可省略。up、down、total 只填论文报告的非负整数。basis 为 rules 或 authors，same_scope 为布尔值。只有比较、时间和目标基因范围相同才填 true。source 写图号或段落。不据目标数字搜索参数|
|note|说明判读、例外和限制。comma_exponent 仅可在具体表中显式启用，用于逗号小数的科学计数文本|

无法确认阈值就删除 rule。全量表有概率和效应时可以画未分类的火山图，默认优先 padj，也可指定 plot_probability。仅有标签仍可统计作者方向。只有效应且无规则时可看排序，不将正负效应称作显著差异。缺失值留空或填 NA、N/A、点号，不填 1。没有样本表达矩阵，不生成样本热图、PCA 或新的 P 值。

## 核对输出

- 先看 audit.json 的 status，blocked 时停止解读。更正后另建目录，不覆写原件。plan.json 是冻结副本，重跑需保留原方案与附件的相对位置。
- report.md 提供中文解释。genes.tsv 保留原表序号、行号、原值的十进制表示、作者方向、按规则的状态和绘图坐标。other 为未过规则或其他作者标签，missing 为信息不全，unclassified 为未分类。零概率的绘图下限为最小正概率所在数量级再低一阶，无正概率时用 0.1。绘图坐标不参与统计。
- assessment.tsv 分开标明一致、有差异、不可比、证据不足。名单重筛不能代替原始全量重算。compare_lists.py 要求同一审查文件、同一方向、不同表格范围，输出 comparison.md 与 membership.tsv。Jaccard 只反映集合重叠，不能证明流程复现。
- 运行依赖 Python、Rscript、ggplot2、jsonlite。session.txt 为绘图环境。程序离线，单表限 64 MiB。表中公式或数值型 ID 请核对原始文本。复杂多层表头、多个比较混排需先制作有记录的单比较副本，禁止覆盖原件。

运行 compare_lists.py 前，两份方案须明确相同的 doi、species、id_system、reference 和 rule。筛选方案还需 complete_significant_list 为 true，scope_source 写明完整性证据。全量表未包含作者全部基因时停止。
