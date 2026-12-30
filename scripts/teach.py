"""Local teaching runner. A replay is deliberately distinct from a new fit."""
import argparse,json,sys
from pathlib import Path
if __package__:
    from .classroom import cards,probe
else:
    from classroom import cards,probe
scripts=Path(__file__).resolve().parent
def tour():
    print("离线导览，不联网、不拟合。完成后可用 examples/standard 练习。")
    for i,(action,why,files,shape,normal,fix,scope) in enumerate(cards,1):
        print(f"\n{i}. {action}\n为什么做 {why}\n文件 {files}\n格式 {shape}")
        print("预期产物",("环境清单","论文与来源记录","作者表核对报告","设计矩阵","PCA 与差异表","方向核对","富集表","复现报告")[i-1])
        print("如何检查",normal,"\n排错",fix,"\n能说什么",scope)
    return 0

def main():
    ap=argparse.ArgumentParser(description="论文复现课堂。--learn --tour 离线导览，执行需要新目录。")
    group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--import-paper',help="从 DOI、PMID 或论文链接发现公开补充材料，生成待审项目")
    group.add_argument('--prepare',type=Path,help="从待审目录和核实的答案生成新项目")
    ap.add_argument('--answers',type=Path,help="核实后的科学决策 JSON")
    ap.add_argument('--paper',help="用 DOI、PMID 或论文链接启动教学或引导审查")
    group.add_argument('--discover',nargs='+',help="显式联网保存公开文献和数据库元数据，指定 DOI、PMID、PMC 或公开 accession")
    for m in ('learn','guided','run','check'):group.add_argument('--'+m,action='store_true')
    ap.add_argument('--tour',action='store_true')
    ap.add_argument('--project',type=Path,help="含 project.json 的完整项目，或仅 Standard 的计数目录")
    ap.add_argument('--config',type=Path)
    ap.add_argument('--out',type=Path)
    ap.add_argument('--annotation',type=Path)
    ap.add_argument('--rscript',default='Rscript')
    ap.add_argument('--counts',type=Path,help="仅用于 --check 估算矩阵规模")
    a=ap.parse_args()
    if a.run and a.config and not (a.project or a.paper or a.annotation or a.counts):
        base=a.config.resolve().parent
        ready=base.with_name(base.name+'-ready')
        if (ready/'project/project.json').is_file():
            a.project=ready/'project'
            a.annotation=ready/'annotation'
    if a.tour:
        if not a.learn or any((a.project,a.paper,a.answers,a.config,a.counts,a.annotation,a.out)):
            ap.error('离线导览仅用 --learn --tour')
        return tour()
    if a.prepare or a.import_paper or a.discover:
        if any((a.project,a.annotation,a.config,a.counts)) or (a.answers and not a.prepare):
            ap.error('发现或建项不能混用分析参数，--answers 仅供待审项目使用')
    if a.paper is not None:
        if not a.out and (a.learn or a.guided):
            a.out=Path('runs/lesson')
            print('本次保存到 runs/lesson。如已存在请通过 --out 更换目录。')
        if a.learn:
            print('DOI 是论文编号。先下载公开附件，counts 是每个基因的原始读数，metadata 记录样本身份。')
            print('先查实验设计和比较方向，再按原文录入阈值。padj 是多重检验校正后的 P 值，无法确认请输入 ?。')
        if not (a.learn or a.guided) or not a.paper.strip() or not a.out or any((a.tour,a.project,a.config,a.answers,a.counts)):
            ap.error('--paper 需要 --learn 或 --guided 和 --out 新目录，首次审查不可预填答案')
        if __package__:from .intake import start
        else:from intake import start
        a.out.mkdir(parents=True,exist_ok=False)
        a.project=a.out/'draft'
        a.out=a.out/'analysis'
        if start(a.paper,a.project)!=2 or not (a.project/'project.json').is_file():
            raise ValueError('未生成待审项目，停止。')
    if a.prepare:
        if not a.out:ap.error('请提供 --out 新目录')
        if __package__:from .intake import finalize
        else:from intake import finalize
        return finalize(a.prepare,a.answers,a.out)
    if a.import_paper:
        if not a.out:ap.error('请指定 --out 新目录')
        if __package__:from .intake import start
        else:from intake import start
        return start(a.import_paper,a.out)
    if a.discover:
        if not a.out or a.project or a.config or a.tour or a.counts:ap.error('发现阶段仅需 --discover 公开编号和 --out 新目录')
        if __package__:from .discover import discover
        else:from discover import discover
        return discover(a.discover,a.out)
    if a.tour and not a.learn:ap.error('--tour 仅适用于 --learn')
    if a.counts and not a.check:ap.error('--counts 仅供环境检查，不用于替换论文数据')
    if a.config and not a.run:ap.error('--config 仅适用于 --run')
    if a.run and not a.config:ap.error('--run 必须提供已确认的 --config')
    if not (a.tour or a.check or a.out):ap.error('用 --out 指定新目录')
    if a.counts and not a.counts.is_file():ap.error("未找到计数矩阵")
    if a.project and (a.tour or a.counts):ap.error('--project 不能与 --tour 或 --counts 混用')
    full=a.project is not None and (a.project/"project.json").is_file()
    pending=full and json.loads((a.project/'project.json').read_text('utf-8-sig')).get('status')=='pending'
    if a.answers and not pending:ap.error('--answers 仅用于待审项目')
    if pending:
        if not (a.learn or a.guided):ap.error("分组、对比方向、阈值等还未核实，请先完成审查")
        if __package__:from .intake import finalize
        else:from intake import finalize
        mode='--learn' if a.learn else '--guided'
        target=a.out.with_name(a.out.name+'-project')
        if a.out.exists() or target.exists():raise FileExistsError()
        print(f'中断后可离线重新审查，运行 python scripts/teach.py {mode} --project "{a.project}" --out NEW_DIR')
        finalize(a.project,a.answers,target)
        a.project=target
        if not a.annotation and json.loads((target/'project.json').read_text('utf8'))['databases']:
            if a.paper:
                directory=input('仅 GO 可输入 wizard 自动整理富集表和准备注释，或输入已有注释目录，留空暂停 > ').strip()
                if directory and directory!='?':a.annotation=Path(directory)
        if not a.annotation and json.loads((target/'project.json').read_text('utf8'))['databases']:
            print(f'请核对物种和注释版本后继续，运行 python scripts/teach.py {mode} --project "{target}" --annotation ANNOTATION_DIR --out "{a.out}"')
            return 2
    if not a.project and not a.check:ap.error('请指定 --project 或 --paper，入门请用 --learn --tour')
    if a.annotation==Path('wizard'):
        if not full or not (a.learn or a.guided):ap.error('wizard 仅用于教学或引导中的完整论文项目')
        if __package__:from .go_wizard import prepare as setup_go
        else:from go_wizard import prepare as setup_go
        print(f'若暂停，请用 python scripts/teach.py {("--learn" if a.learn else "--guided")} --project "{a.project}" --annotation wizard --out NEW_DIR 继续')
        a.project,a.annotation=setup_go(a.project,a.out,a.learn)
    if a.annotation and not full:ap.error('注释目录仅用于完整论文项目')
    if not a.check:a.out.mkdir(parents=True,exist_ok=False)
    print("正在检查 Python、R 及依赖。首次加载可能需要一分钟，请等待检查结果。",file=sys.stderr,flush=True)
    info=probe(a.out or Path.cwd(),a.rscript,a.project/'counts.tsv' if a.project else a.counts)
    if a.project:
        if not (a.project/'counts.tsv').is_file():info['problems'].append("项目缺少 counts.tsv")
        if not full:info['problems']=[x for x in info['problems'] if not x.startswith("R 缺少 ") or x.split()[-1] in ("DESeq2","SummarizedExperiment","S4Vectors","jsonlite")]
    if a.check:
        print(json.dumps(info,ensure_ascii=False,indent=2))
        return int(bool(info['problems']))
    if full:
        if __package__:from .paper_flow import run
        else:from paper_flow import run
        if info['problems'] and (a.learn or a.guided):
            print('请等待依赖安装完成，确认 python scripts/teach.py --check 的 problems 为空。',file=sys.stderr)
            if a.annotation:
                mode='--learn' if a.learn else '--guided'
                print(f'无需重新下载。恢复命令为 python scripts/teach.py {mode} --project "{a.project}" --annotation "{a.annotation}" --out NEW_DIR',file=sys.stderr)
        return run(a,info)
    if a.project:
        if __package__:from .student_project import student
        else:from student_project import student
        if __package__:from .paper_flow import read,write,digest,rows
        else:from paper_flow import read,write,digest,rows
        return student(a,info,scripts,read,write,digest,lambda p:list(rows(p)))

if __name__=='__main__':
    try:sys.exit(main())
    except ModuleNotFoundError as exc:
        sys.exit(f"缺少模块 {exc.name}。请在源码目录确认虚拟环境已激活，运行 python -m pip install -r requirements.txt，安装完成后运行 python -m pip check。若仍失败，请检查源码是否完整。")
    except FileExistsError:sys.exit("输出目录已存在，请换一个新目录。")
    except (EOFError,KeyboardInterrupt):sys.exit("尚未完成确认，已停止。")
    except (ValueError,OSError,KeyError,TypeError,IndexError) as exc:sys.exit("已停止。"+str(exc))
