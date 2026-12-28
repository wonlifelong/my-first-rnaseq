# 自定义论文 · 一套材料，三种运行方式

在 my-first-rnaseq 目录运行。环境配置见[教学说明](teaching.md)。先按下表准备 study 目录，或使用[自动导入](import-paper.md)。项目目录不含 project.json 时，--project 只运行 Standard。离线导览使用 --learn --tour。

## 先找材料

```sh
python -X utf8 scripts/teach.py --discover PMC7465940 --out paper-records
```

--discover 主动联网查询记录。需要联网下载附件时请使用[交互导入](import-paper.md)。可输入 DOI、PMID、PMC、GEO、SRA、BioProject 或公开论文链接。仅查询小型公开文献和数据库记录，不能代替下载、鉴定和整理所有补充表。检查 records.json、review/paper_summary.md 及错误记录。没有可用全文时提供本地论文。把需要的 record 文件连同来源记录放入项目，按实际子目录修改路径。离线运行时不会更新这些快照。禁止提交未公开链接、令牌或私有标识。

## 项目输入

一个目录对应一个指定对比。文件名区分大小写，JSON 为 UTF-8，TSV 使用制表符。通用入口不会执行项目提供的脚本。论文专有的多表头、工作表或计数转换由项目准备阶段处理。保留原始材料及派生规则。

| 文件 | 内容 |
|---|---|
| project.json | schema 为 1。papers 列出本地论文 XML、PDF 或证据 TSV，database_records 可列出已保存的数据库表，assets 记录原件和转换清单。sample_source 说明编号与组别来源，limitations 写明未知项与允许的范围。databases 选 GO、KEGG 或两者。source_url 记录补充材料来源。 |
| evidence.tsv | 可选。field、value、status、source 四列。阈值、DOI、方向和参考版本都需可定位。 |
| counts.tsv、metadata.tsv、plan.json | 见 [Standard](standard.md)。每行独立样本有 sample_id、condition、bio_unit、replicate_type。只读证据确切的非负整数计数。计划须声明 synthetic 为 false。 |
| author.tsv、beginner.json | 单一已筛选作者名单，列 gene_id、log2fc、padj，建议保留 direction 和原文行号。用 [Beginner](beginner.md) 方案写明来源、列映射、作者数字、分子和分母、真实 SHA-256。阈值与 Standard 一致，padj 可用 < 或 <=，绝对 log2FC 可用 > 或 >=。 |
| assignment.tsv | 可选独立分组依据，与 plan.json 中的 assignment_source 成对使用。预检和实际拟合均核对，并纳入重放摘要。 |
| assessment.json | 提供论文与分析侧物种、ID、参考版本、contrast 及来源，sets 仅一个对象。完整名单需要明确 complete_significant_list 和计数证据。不完整时置 false，禁止推算重叠率。发现符号矛盾时填 direction_conflict 并说明依据。可指定 candidates 和 candidate_source。 |
| figures.json | [图形样式](figure-defaults.json)。选择已安装字体，可使用 sans。 |
| annotation/ | 各库 JSON、term2gene TSV、来源摘要。可用 --annotation 指定独立目录。见[富集说明](enrichment.md)。可选 project.json 的 published_terms 指向原论文已核实的显著术语 TSV，列 database、direction、term_id，方向使用 up 和 down。只按同库同向 ID 比较。 |

作者表摘要可用以下命令计算，确认出处和内容后写入 beginner.json。

```sh
python -c "import hashlib,pathlib; print(hashlib.sha256(pathlib.Path('study/author.tsv').read_bytes()).hexdigest())"
```

## 运行

下列示例假设配套本地注释目录与项目根目录相邻。不提供 --annotation 时读取自定义项目内的 annotation 目录。始终指定新的输出目录。

```sh
python -X utf8 scripts/teach.py --check --project study
python -X utf8 scripts/teach.py --learn --project study --annotation my-annotation --out my-lesson
python -X utf8 scripts/teach.py --guided --project study --annotation my-annotation --out my-review
python -X utf8 scripts/teach.py --run --project study --annotation my-annotation --config my-review/confirmed.json --out my-repeat
python -X utf8 scripts/lesson_html.py my-repeat
```

--learn 逐阶段说明并等待。--guided 在论文与名单、模型设计、注释与背景三处请求确认，输入 yes 继续。--run 重放既有配置，逐文件验证输入、关键分析脚本及注释摘要。摘要用于发现变动，不能证明签署人身份。软件环境另记在 environment.json，跨版本不能保证数字完全一致。confirmed.json 表示完成决策，检查 status.json 与 events.jsonl 才能判断执行是否成功。中断后保留现场并换新目录。

## 核查范围

- discovery.json 记录离线材料、数据库标识线索和来源摘要。review/ 保存审查与待确认清单。缺少独立分组键时不能声称核实真实身份。
- beginner/ 记录作者数字，preflight/ 检查设计，standard/ 保存模型与 QC。enrichment/ 保存每个数据库上调和下调的背景与映射。reproduction/ 保存 HTML、Markdown、图和逐基因表。
- 未核实参考版本、阈值不一致、方向声明相反、来源不明小数或统计设计无效时停止。声明一致但效应全部反号时保留原始值，方向结论标为无法评估。部分方向错误仍需人工核查。
- 当前完整入口针对单比较、已整理的作者筛选名单和本地 GO 或 KEGG。多比较请拆成独立目录。只有论文、缺原始计数、只有全量作者表或需要其他模型时先走独立模块，不能仅靠 DOI 执行整篇复现。
