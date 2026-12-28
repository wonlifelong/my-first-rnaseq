# 中文课堂与排错

从[中文安装说明](../README.zh-CN.md)进入。命令在项目根目录执行。每次分析请使用全新的输出目录，路径中有空格时加引号。

## 从零开始

```sh
python -X utf8 scripts/teach.py --learn --tour
python -X utf8 scripts/teach.py --check --project examples/standard
python -X utf8 scripts/teach.py --learn --project examples/standard --out runs/lesson
```

导览有八张教学卡，覆盖任务、原理、输入、格式、预期产物、检查、排错和结论范围。随包示例是 1,200 个合成基因、12 个合成样本的批次设计，脚本在 tests/standard_fixture.R。示例只做 Standard。按表头 ID 对齐后，treated 相对 control 的正 log2FC 表示前者更高。独立分组参照只验证合成例子的程序逻辑。

--guided 在科学决策处暂停。--run 仅重放已核实的配置，仍会重新计算。环境或软件版本变化时需比较 sessionInfo.txt。输入、脚本或注释摘要变化时重新审查，不要修改摘要绕过检查。

## 个人电脑与服务器

- Windows 在 PowerShell 运行。Rscript 不在 PATH 时给 teach.py 加 --rscript 和带引号的实际路径。执行策略不允许激活虚拟环境时直接使用环境内的 python.exe。
- Linux 和 macOS 在终端运行。服务器确认调度器分配的资源。内存与磁盘估算按矩阵规模给出，未计全部运行峰值，低配置优先采用公开 counts。安装 R 绘图库可能需要系统的字体、Cairo、XML 和编译工具。
- --check 的下载量针对离线执行。联网导入的实际大小以 sources.json 为准。不要提供带令牌的链接。公开材料下载失败时保留错误记录并使用合法取得的本地材料。

## 常见问题

- 分组核实不通过时检查 sample_id、condition、bio_unit、assignment.tsv 和重复类型，不能通过重新排列行强行匹配。
- 只有 TPM、FPKM 或已筛选图表时，改用作者结果表做 Beginner。不能推测原始计数。
- PCA 看不到分组时先核实样本、批次和测序规模。不得按图形效果删样本。
- 缺少 padj 时查看 status 与过滤记录；没有显著通路时检查有效前景和背景。未执行检验和执行后无显著项含义不同。
- 完整项目的重放记录在 events.jsonl。确认文件代表决策，成功还要检查 status.json。旧版论文演示与完整实测数据保存在单独归档中，不属于源代码包。
