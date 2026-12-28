# 输入约定与排错

每次只审查一个研究范围。默认文件为论文侧，数据库侧用 --database，可重复。在线提供的 GEO 或 ENA 编号直接进入数据库侧。中文说明与报告采用 UTF-8。一般附件建议先另存为小型表格，保留原件。

- 样本表首行用 sample_id、accession、condition、bio_rep、tech_rep、run，制表符或逗号分隔。run 可空。每行一个来源记录，编号按文本保存。bio_rep 是组内生物重复编号，tech_rep 是技术重复编号。空值不要填 0。不同编号体系先取得有出处的对应表，GSM、BioSample 和 SRR 不能互换。数据库导出可用 ENA 的 run_accession 与 sample_accession 列。只有经原文明确确认的分组才写入表内。
- 论文证据表以制表符分隔，首行依次为 field、value、status、source。field 使用 paper_metadata.json 的 fields 键，value 填原文可支持的事实，source 填真实页码、表名或 URL 和定位，status 仅填 verified 或 inferred。没有 source 的行降为 inferred。数值型重复声明按各组统一重复数解释，复杂设计需拆分。标记 verified 表示明确来源的陈述，程序不能验证人工录入是否忠实。TXT/MD 单行“字段名: 值”视为结构化声明。
- Excel 仅读取缓存值，各工作表分别识别首行。无规则附件可先据原文整理为证据表。PDF 按页和文本行定位，无 OCR，跨行、双栏、脚注及复杂表格需人工确认。不得仅凭匹配词确认参数。扫描版请提供可检索文本。
- --results 接受作者差异表，--counts 接受用户已核实类型的原始计数表。均用 CSV/TSV，第一列 gene_id。差异列至少含 log2FC、log2FoldChange、pvalue 或 padj 中的一种。计数列须与论文侧 sample_id 集合一致。这一步只核对表头与是否有数据行，未做数值检查。
- 可行性是规划建议。冲突、缺少配对资料或混合研究优先人工确认。其后按有公开 RNA-Seq FASTQ 链接的完整记录、声明的计数表、声明的结果表依次判断。前两种还需已确认的学名、组别和生物重复等证据。仅有未核实的附件或编号需人工确认。无可用材料判数据不足。不得据此直接启动分析。
- sample_manifest.tsv 保留论文与数据库两侧的记录。status 表示行内冲突、必要列缺失或来源记录完整，不代表整项研究核对通过。JSON 的 checks 列出实际比较；空数组表示没有可执行的比较。表格中可能触发公式的字符串前置单引号，JSON 保留原值。
- 网络失败看 missing_information.md。DOI/PMID 通过 Europe PMC 精确检索，全文受开放条件限制。GSE/GSM 查询 GEO SOFT，SRA 与 BioProject 走 ENA read_run，部分提交号可能没有可用记录。网页优先解析 DOI、PMC 或 accession，其他只接受部分公开 HTTPS 域名、无查询参数、无跳转的 HTML/PDF。仅输入可信公开链接，不输入签名链接。遇到跳转或权限限制请改用 DOI 或合法本地材料。
- 单个响应或输入上限 12 MiB，工作簿展开上限 48 MiB，每个表最多 20000 行，样本记录总数上限 5000。超限或解析失败会记录原因，勿将部分记录当成完整结果。运行成功写出报告不代表信息完整。
