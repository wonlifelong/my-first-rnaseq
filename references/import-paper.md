# 一个公开标识符开始，先审查再分析

在解压后的 my-first-rnaseq 目录运行。先按[环境说明](teaching.md)安装 Python 依赖。下载和审查不需要 R，统计执行需要 R、DESeq2 等。Windows 激活虚拟环境后使用 python，避免 py -3 选中另一个解释器。

## 交互启动

```sh
python -X utf8 scripts/teach.py --guided --paper 33582756 --out study
```

可换为 --learn 或换用 DOI、论文链接。先保存 study/draft，再询问科学决策。输入 ? 中断后用以下命令重新开始问答，已下载附件会保留，未提交的答案不会保存。

```sh
python -X utf8 scripts/teach.py --guided --project study/draft --out resumed
```

可在恢复时加 --answers 指定已核实的答案文件。首次启动或恢复时加 --annotation 指向匹配的本地注释目录，即可在审查通过后进入分析。需要富集但未提供注释时，程序保留 study/analysis-project（恢复示例为 resumed-project）并打印继续命令。--run 只接受已确认配置，禁止直接从 --paper 开始。

## 第一步，检索并保存草案（分步操作）

以下三条任选一条。每次使用新目录。

```sh
python -X utf8 scripts/teach.py --import-paper 10.1093/plcell/koaa019 --out draft
python -X utf8 scripts/teach.py --import-paper 33582756 --out draft-pmid
python -X utf8 scripts/teach.py --import-paper https://pmc.ncbi.nlm.nih.gov/articles/PMC8136906/ --out draft-link
```

PLOS 已支持期刊的 DOI 优先直接读取出版社 JATS 并核对 DOI，下载带同篇补充编号的表格与 PDF。其他入口或出版社全文失败时查找唯一的 PMC 全文，读取原文中的附件引用，访问 PMC 开放存档，按文中 GSE 编号查询 GEO 摘要。输入为普通出版商页面时优先从链接解析 DOI，部分出版商还可读 citation_doi。登录页面、重定向、无法唯一定位的链接和 PMC 未收录的附件可能无法自动取得。请改用 DOI、PMID 或[本地项目](custom-paper.md)。单独查文献时仍可以使用 --discover。

输出目录包含下列证据。

| 文件 | 怎么读 |
|---|---|
| sources.json、source/ | 论文和附件 URL、大小、SHA-256、跳过与失败记录、原始文件 |
| inventory.json | 文件、压缩包成员、工作表、表头行号、列名、候选类别和选择编号 |
| metadata_candidates.tsv | 每个候选样本列、前缀提示、GEO 标题、组织与编号。inferred 表示别名线索，不能单独用于分组 |
| sample_candidates.json | 检索过的系列、失败记录、BioSample、可能的同名或多重匹配 |
| evidence.json | 与比较和阈值有关的原文段落以及 XML 路径 |
| project.json | 状态 pending 的草案和必须核实的问题，不能用于分析 |

自动判断基于表头和前几行。优先识别带样本和条件列的 metadata、带基因 ID 和 log2FC 及校正概率的差异表、非负整数计数候选。混合列、标准化标记或小数不能直接分析。即使列里全是整数，也要回到原文确认原始计数来源。程序不会把所有样本名前缀当作真实组名。

发现阶段到待审状态时，命令主动返回非零，不代表已完成模型。不会自动下载 FASTQ、BAM、SRA；只访问公开材料，最多查询四个 GSE。GEO 读取系列 SOFT 明示的同一 GSE 的 suppl 目录，支持直接表格与单表 gzip，保留原件和解压件的 SHA-256。不会合并多个研究或依据编号顺序分组。仅有 GSM 附件、RAW.tar 或 SRA 的研究需要另行审查。Springer Nature 仅对全文明确给出的允许域名附件直链尝试补充下载。附件单个上限 80 MiB，合计 160 MiB。支持直接 CSV、TSV、TXT、XLS、XLSX 和 ZIP 内的表格。压缩包通过内存读取，不执行宏或自动运行附件脚本。不能解析全部嵌套包、复杂多表头、图片或 PDF 中的数值。没有合适表格时暂停，不能抄图补点。

## 第二步，回答科学问题

```sh
python -X utf8 scripts/teach.py --prepare draft --out study
```

按提示核对具体表格、样本、方向、阈值与证据。输入 ? 或留空可以停止。也可以复制 answers.template.json，填入有原文或数据库依据的答案后显式设置 confirmed 为 true。

```sh
python -X utf8 scripts/teach.py --prepare draft --answers reviewed.json --out study
```

不要照搬其他论文的表格编号。分子组 treatment、分母组 control；samples 为原始列名到组名的字典。仅选部分列必须用 subset_reason 说明原有的研究范围。缺少生物学独立性证据时停止。独立 metadata 表必须与已核实的分组逐样本吻合。手工确认的原文列名别名须写明 sample_source。单个对比可保留更多独立组。额外组名用英文逗号分隔，每组分别输入样本 ID。上下调分表时输入多个表号，用英文逗号分隔，必须属于同一比较且基因不重复。需要批次校正或配对时改用手工项目入口。

校正方法须明确为 BH，显著性边界按证据选 < 或 <=。若原文按全样本计数总和过滤，输入 sum:N 并分别核实 results 的独立过滤 alpha 与最终筛选阈值。fc_unit 填 fold 或 log2，fc_op 填 > 或 >=。例如原文要求倍数变化大于 2，填 fold、>、2，转换为绝对 log2FC 大于 1。不能将原文没有提供的阈值补成惯用值。完整已筛选名单填 complete=true，不完整名单填 false。未通过规则或找不到 ID 时暂停。经明确批准后可分开报告，保留全部作者行、输出 conflicts.tsv，停用整体集合一致率。全量表、含多对比列的复杂结果先用独立 Beginner 处理。

程序检查所有选中的计数单元、差异基因 ID 和筛选条件，生成 counts.tsv、metadata.tsv、author.tsv、plan.json、beginner.json、assessment.json、figures.json、evidence.tsv、可分析的 project.json 及来源快照。核对文件后再算。

## 第三步，准备注释并选择交互模式

发行目录不附数据库快照。每篇论文要先核实基因命名、参考版本和物种代码。可提供本地注释，或用以下命令显式联网构建。默认仅接受已核实的 Ensembl Plants gene 体系。混合 ID 必须先确认其中的标准 ID 来源，再显式选择 [分开报告与精确子集模式](arabidopsis.md)。未知或存在歧义时停止。这里的两个代码仅为实例，工具不会根据物种猜测版本。

```sh
python scripts/plant_annotation.py new-cache my-annotation study athaliana_eg_gene ath --fetch
```

该工具使用 Ensembl Plants、GO.db 3.24.0 与 KEGG，本地计算超几何富集时按可检验且可映射背景，GO 和 KEGG 分方向 BH < 0.05，条目大小 10–500。独立于论文差异表达筛选。须核对来源版本和映射比例。通用入口默认只比较已确认的作者基因名单，原文富集条目需单独核实后按[项目说明](custom-paper.md)提供。

```sh
python -X utf8 scripts/teach.py --learn --project study --annotation my-annotation --out lesson
python -X utf8 scripts/teach.py --guided --project study --annotation my-annotation --out first
python -X utf8 scripts/teach.py --run --project study --annotation my-annotation --config first/confirmed.json --out repeat
python -X utf8 scripts/lesson_html.py first
```

--run 要求此前的确认文件与当前输入和注释摘要一致。不接受待审目录。需要先完成自己的引导运行。

运行结果见 status.json、events.jsonl 与 reproduction/reproduction_report.html。确认文件仅证明决策已记录，计算完成另看状态和警告。
