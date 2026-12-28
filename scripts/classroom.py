"""Offline teaching cards and a dependency-free host probe."""
import ctypes,importlib.metadata,json,os,platform,shutil,subprocess,sys
from pathlib import Path

def available():
    try:
        if sys.platform=="win32":
            data=(ctypes.c_ulonglong*8)()
            data[0]=64
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(data)):
                return data[2]
        elif sys.platform=="darwin":
            lines=subprocess.check_output(["vm_stat"],text=True).splitlines()
            return int(lines[0].split("page size of ")[1].split()[0])*sum(
                int(v.split(":")[1].strip(" .")) for v in lines if v.startswith(("Pages free:","Pages inactive:")))
        else:
            for line in Path("/proc/meminfo").read_text().splitlines():
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1])*1024
    except (ValueError,OSError,IndexError,subprocess.SubprocessError):
        pass
    return None

def probe(out,exe,counts=None):
    disk=out.resolve()
    while not disk.exists():
        disk=disk.parent
    ram=available()
    free=shutil.disk_usage(disk).free
    # Planning heuristics, not guarantees. Six doubles alone are not a peak RAM model.
    g=n=None
    if counts and counts.is_file():
        with counts.open("rb") as f:
            n=next(f,b"").count(b"\t")
            g=sum(1 for line in f if line.strip())
    cells=(g or 0)*(n or 0)
    need=4+cells*256/2**30
    space=1+cells*160/2**30
    packages={}
    for name in ["requests","lxml","openpyxl","markdown-it-py","pdfplumber","xlrd"]:
        try:packages[name]=importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:packages[name]=None
    info=dict(os=platform.platform(),cpu=platform.processor() or platform.machine(),logical_cpu=os.cpu_count(),
        available_GiB=round(ram/2**30,2) if ram else None,free_disk_GiB=round(free/2**30,2),
        matrix=[g,n],planning_RAM_GiB=round(need,2),planning_disk_GiB=round(space,2),
        python=platform.python_version(),python_packages=packages,Rscript=shutil.which(exe),
        network="本地执行无需网络。缺失软件或资源须另行准备，安装包体积未知。",download_bytes=0)
    problems=[]
    if sys.version_info<(3,12):problems.append("完整流程需要 Python 3.12+")
    problems.extend("缺少 Python 包 "+k for k,v in packages.items() if not v)
    if free<space*2**30:problems.append("输出磁盘低于规划预算，请更换输出盘")
    if not info["Rscript"]:problems.append("未找到 Rscript，请通过 --rscript 指定路径")
    else:
        try:
            p=subprocess.run([exe,"--vanilla",str(Path(__file__).with_name("probe.R"))],capture_output=True,timeout=90)
            if p.returncode:raise ValueError(p.stderr.decode(errors="replace")[-300:])
            info["R"]=dict(row.split("\t",1) for row in p.stdout.decode().splitlines() if "\t" in row)
            if "version" not in info["R"]:raise ValueError("R 未返回版本")
            problems.extend("R 缺少 "+k for k,v in info["R"].items() if v=="missing")
        except (OSError,ValueError,subprocess.SubprocessError) as e:problems.append("无法运行 R 检查 "+str(e))
    info["recommendation"]=("可用内存不足或未知，优先使用 counts 计数矩阵，先读 Beginner。关闭大型应用或改用服务器。"
        if not ram or ram<need*2**30 else "建议从 counts 计数矩阵开始，不需 FASTQ。")
    info["problems"]=problems
    return info

# action, principle, input, shape, check, remedy, inference
cards=[
("检查电脑","R 负责统计，内存放矩阵，磁盘保存文件。","本地目录、Rscript","程序路径与可写输出位置","看 problems 和预算，空列表也不保证峰值内存。","先看离线导览，按系统说明安装缺包。","只能判断运行条件。"),
("审查论文和数据","FASTQ 逐条记录测序读段和质量。counts 是按基因汇总的原始读数，省去重新比对。","论文、补充表和样本说明","论文 XML 或 PDF、计数表、作者结果表","题名、物种、参考版本、处理和重复有出处。","遇到冲突保留原文并缩小复现范围。","确定可以核对哪项比较，不能证明样本真实身份。"),
("核对作者名单","log2FC 是两组表达比值的以 2 为底的对数，+1 表示两倍，−1 表示一半。padj 是多重检验校正后的 P 值。","作者差异表和 beginner.json","gene_id、log2fc、padj、direction","区分筛选名单与全量表，核对正负方向和边界符号。","检查小数、重复 ID 和原文阈值，不调参凑数。","能验证作者列出的数字，不能验证原模型。"),
("检查计数和实验设计","metadata 是样本说明书。生物学重复来自独立单位，重复测序不增加单位数。","counts.tsv、metadata.tsv、plan.json","首列 gene_id，余列为样本。样本表含 sample_id、condition、bio_unit、replicate_type。","ID 一一对应，原始非负整数，有独立重复和残差自由度。","检查拼写和批次混杂。禁止把 TPM、FPKM 或未知小数取整。","判断分组能否支持统计比较。"),
("拟合模型，先读 PCA","DESeq2 校正测序规模。PCA 用少数综合坐标概括样本差异，PC1 是变化最大的方向。","核验后的计数与设计","每行一个基因，每列一个样本","核对点数、标签、相关性和批次。分组不分开也可能合理。","先查原始记录和文库质量，不自动删除离群点。","描述整体变异，分离本身不能证明处理有效。"),
("解释差异表达","效应大小和统计证据是两个问题。BH 校正帮助控制多次检验中的假发现率。","differential_expression.tsv","gene_id、log2FoldChange、padj、status","核对分子和分母。NA 表示没有可用值，不能当成零。","查看 independent_filter 和统计警告，检查反号，不改阈值。","只能说在当前模型下表达有差异，不能证明调控关系。"),
("分别检查 GO 和 KEGG 富集","GO 描述功能，KEGG 收录通路。富集检验问某类基因在名单中是否比背景更常见。","差异表、版本明确的注释和背景","term_id、gene_id、domain、term_name","核对映射前后数量、背景、物种和上下调分别校正。","低覆盖时查 ID 和版本。跳过与零显著不同。","提示候选过程，不能证明通路激活或失活。"),
("读图并比较复现结果","Jaccard 是交集大小除以并集大小。名单重叠和方向一致是不同问题。","作者名单、重算结果、assessment.json 和绘图样式","同一基因 ID、参考版本和比较方向","查看点数、名单独有项和符号冲突，缺少完整名单不能算一致率。","回查样本对应、模型系数和注释。不能私自反转方向。","按指标陈述一致或无法判断，不能据差异断言论文有误。")]
