"""Local, opt-in GO setup for reviewed projects with directional enrichment tables."""
import json
import re
import shutil
import tempfile
import sqlite3
import tarfile
from pathlib import Path

if __package__:
    from .intake import read, tables, sha, require
    from .plant_annotation import build
else:
    from intake import read, tables, sha, require
    from plant_annotation import build


def save(path,data):
    path.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf8')


def extract(rows, op, alpha):
    require(op in ('<', '<=') and 0 < alpha < 1, '请核对 FDR 规则')
    direction = columns = None
    seen, terms = set(), []
    for n, row in enumerate(rows, 1):
        cells = [str(v).strip() if v is not None else '' for v in row]
        if not any(cells):
            continue
        label = re.fullmatch(r'(up|down)[ -]?regulated(?:\s+(?:DEGs?|genes?))?', cells[0], re.I)
        if label and not any(cells[1:]):
            direction = label[1].lower()
            require(direction not in seen, '方向段重复，可能含多个比较')
            seen.add(direction)
            columns = None
            continue
        if not direction:
            require(not any(cells[1:]) and not re.search(r'GO:\d+', cells[0]), '无法确定表头前的内容')
            continue
        if columns is None:
            h = [v.lower() for v in cells]
            f = [i for i,v in enumerate(h) if v in ('enrichment fdr','fdr','padj')]
            g = [i for i,v in enumerate(h) if v in ('pathway','go id','go_id','term_id')]
            require(len(f)==len(g)==1, '需要唯一的 FDR 和 GO 编号列')
            columns = f[0], g[0]
            continue
        i,j = columns
        require(len(cells)>max(i,j), f'第 {n} 行缺列')
        gene_set = re.match(r'^(GO:\d{7})(?:\s|$)',cells[j])
        require(gene_set and len(re.findall(r'GO:\d+',cells[j]))==1, f'第 {n} 行 GO 编号不明确')
        value = float(cells[i])
        require(0 <= value <= 1, f'第 {n} 行 FDR 无效')
        if value < alpha or (op=='<=' and value==alpha):
            terms.append(('GO',direction,gene_set[1]))
    require({r[1] for r in terms}=={'up','down'} and len(terms)==len(set(terms)),
            '需要两方向均有显著条目且各自无重复，否则请单独审查')
    return terms


def ask(message):
    value = input(message+' > ').strip()
    require(value not in ('','?'), '已暂停，保留原项目。用 --annotation wizard 和新输出目录重新开始。')
    return value


def prepare(root, out, learn):
    require((root/'inventory.json').is_file(), '向导需要 DOI 导入生成的工作表清单')
    require(not out.resolve().is_relative_to(root.resolve()),'输出目录须在项目之外')
    require(not any(p.is_symlink() or p.is_junction() for p in root.rglob('*')),'项目不支持链接目录')
    spec = read(root/'project.json')
    study = read(root/'assessment.json')
    require(spec['databases']==['GO'] and not spec.get('published_terms') and
            study['id_system']=='Ensembl Plants gene' and len(study['sets'])==1 and
            not study['sets'][0].get('separate'), '向导限单比较、已核实 Ensembl Plants gene、仅 GO 且未导入术语的项目')
    if learn:
        print('GO 把功能相近的基因归为一组。富集要比较显著基因与可检验且能映射的背景。FDR 控制多重检验，不能沿用差异分析阈值来猜。')
    print(study['species'], study['reference'], study['contrast'])
    choices = {}
    for item in read(root/'inventory.json'):
        if item.get('name','').lower().endswith(('.xlsx','.xls')) and not item.get('member'):
            choices[str(item['index'])] = item
            print(item['index'],item['name'],item['sheet'])
    s = choices.get(ask('选择同一比较的上下调 GO 工作表编号'))
    require(s and Path(s['file']).parts[:1]==('source',) and (root/s['file']).resolve().is_relative_to(root.resolve())
            and sha(root/s['file'])==s['sha256'], '请核对工作表编号和附件摘要')
    method = ask('论文富集方法及阈值出处')
    op = ask('富集 FDR 比较符 < 或 <=')
    alpha = float(ask('富集 FDR 阈值'))
    with tables(root,s) as book:
        terms = extract(book[s['sheet']],op,alpha)
    print('原文显著 GO', {k:sum(t[1]==k for t in terms) for k in ('up','down')})
    dataset = ask('核实 Ensembl Plants 数据集代码')
    code = ask('同物种 KEGG 代码（构建器同时缓存两库，仅检验 GO）')
    cache = ask('输入已有完整缓存目录，或输入 fetch 联网下载公开注释')
    dest = out.with_name(out.name+'-ready')
    require(not dest.exists() and not out.exists(), '请换新输出目录')
    print(method,op,alpha,dataset,code,'clusterProfiler，映射背景，BH 分方向，大小 10–500。方法不同仅比较同向编号。')
    require(ask('已核对方向、版本、规则及下载选择？输入 yes')=='yes','未确认')
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp)/'ready'
        stage.mkdir()
        ann = stage/'annotation'
        try:
            build(stage/'cache' if cache=='fetch' else Path(cache),ann,cache=='fetch',root,dataset,code)
        except (tarfile.TarError,sqlite3.Error,EOFError,StopIteration,KeyError) as exc:
            raise ValueError('注释文件不完整或格式不匹配。请用新目录重新下载，并检查 GO.db 版本。') from exc
        cfg = read(ann/'GO.json')
        cfg.update(alpha=alpha,fdr_op=op)
        save(ann/'GO.json',cfg)
        project = stage/'project'
        shutil.copytree(root,project)
        spec['published_terms']='published_terms.tsv'
        with (project/'published_terms.tsv').open('x',encoding='utf8',newline='') as f:
            f.write('database\tdirection\tterm_id\n')
            for row in terms:
                f.write('\t'.join(row)+'\n')
        study['paper_enrichment']=f"{s['name']} / {s['sheet']} {method} FDR {op} {alpha}"
        save(project/'assessment.json',study)
        save(project/'project.json',spec)
        stage.rename(dest)
    print(f'已准备 {dest}。完成后重算请用 --run --config "{out}/confirmed.json" --out NEW_DIR')
    return dest/'project',dest/'annotation'
