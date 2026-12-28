"""Offline, fail-closed audit of assembly-to-gene relationships."""
import argparse,csv,gzip,json,re,hashlib,subprocess,zipfile,io
from collections import defaultdict,Counter
from pathlib import Path
from urllib.parse import unquote
if __package__:from .public_record import sha,save,require,bounded
else:from public_record import sha,save,require,bounded

def read(p):return json.loads(p.read_text('utf-8-sig'))
def table(p):
    with p.open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f,delimiter='\t')
def keyed(p):
    d={}
    for r in table(p):
        k=r['gene_id']
        require(k and k not in d,'重复或空白 ID')
        d[k]=r
    return d
def emit(p,header,rows):
    with p.open('x',encoding='utf8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)

pattern=re.compile(r'\.(gtf|gff3?)(\.gz)?$',re.I)
def discover(folder):
    for p in sorted(folder.rglob('*')):
        if not p.is_file() or p.is_symlink() or not p.resolve().is_relative_to(folder.resolve()):continue
        if pattern.search(p.name):yield p,None
        elif p.suffix.lower()=='.zip':
            with zipfile.ZipFile(p) as z:
                for i in bounded(z):
                    if pattern.search(i.filename):yield p,i.filename

def lines(p,member):
    if member:
        with zipfile.ZipFile(p) as z:
            bounded(z)
            raw=io.BytesIO(z.read(member))
    else:raw=p.open('rb')
    with raw, (gzip.GzipFile(fileobj=raw) if (member or p.name).lower().endswith('.gz') else raw) as f:
        size=0
        for i in range(1,10000001):
            line=f.readline(2**20)
            if not line:return
            size+=len(line)
            require(len(line)<2**20 and size<=1024**3,'注释解压或行长度超限')
            yield i,line.decode('utf8').rstrip('\r\n')
        raise ValueError('注释行数超限')

def parse(path,member=None):
    genes=set()
    alias=defaultdict(set)
    parents=defaultdict(set)
    links=defaultdict(set)
    via=defaultdict(set)
    evidence=defaultdict(set)
    versions=defaultdict(set)
    gtf=pattern.search(member or path.name)[1].lower()=='gtf'
    for i,line in lines(path,member):
        if line.startswith('##FASTA'):break
        if not line:continue
        if line.startswith('#'):
            m=re.match(r'^#+!?(genome-version|genome-build|annotation-release|genome-build-accession)\s+(.+)',line)
            if m:versions[m[1]].add(m[2].strip())
            continue
        fields=line.split('\t')
        require(len(fields)==9,f'注释第 {i} 行列数异常')
        kind=fields[2].lower()
        if not gtf and kind in {'exon','cds','five_prime_utr','three_prime_utr'}:continue
        vals=defaultdict(set)
        if gtf:
            for k,v in re.findall(r'(\w+)\s+"([^"]+)"',fields[8]):vals[k].add(v)
        else:
            for pair in fields[8].split(';'):
                k,sep,v=pair.partition('=')
                if sep:vals[k].update(unquote(s) for s in v.split(',') if s)
        if kind.endswith('gene'):
            ids=vals['gene_id'] or vals['ID']
            genes.update(ids)
            for k in vals['ID']:alias[k].update(ids)
        elif kind=='transcript' or kind.endswith('rna') or vals['transcript_id']:
            if gtf:genes.update(vals['gene_id'])
            for tx in vals['transcript_id'] or vals['ID']:
                parents[tx].update(vals['gene_id']|vals['Parent'])
        else:continue
        for gene in vals['gene_id'] or (vals['ID'] if kind.endswith('gene') else vals['Parent']):
            for k in ('ref_gene_id','reference_id'):
                for val in vals[k]:
                    (links if k=='ref_gene_id' else via)[gene].add(val)
                    evidence[gene].add((i,k,val))
    resolved=defaultdict(set)
    for tx,ps in parents.items():
        for key in ps:resolved[tx].update(alias.get(key,{key}))
    return genes,resolved,links,via,evidence,{k:sorted(v) for k,v in versions.items()}

def trust(meta,path,member,project,study,release,versions):
    required=dict(doi=study['doi'],species=study['species'],build=study['reference']['analysis'],
        counts_sha256=sha(project/'counts.tsv'),file_sha256=sha(path),member=member,annotation_release=release)
    return (all(k in meta and meta[k]==v for k,v in required.items()) and
        meta.get('same_assembly_reviewed') is True and isinstance(meta.get('evidence'),str) and
        meta['evidence'].strip().lower() not in ('','unknown','?','na','待确认','未知') and
        versions.get('genome-version',[required['build']])==[required['build']] and
        versions.get('annotation-release',[release])==[release])

def resolve(ids,genes,parents,links,via,*,sensitivity=False):
    candidates=defaultdict(set)
    reverse=defaultdict(set)
    blocked=set()
    for k in ids:
        if k in genes:candidates[k].add(k)
        if k in parents:
            candidates[k].update(parents[k])
            if not sensitivity or k in genes:blocked.add(k)
        candidates[k].update(links.get(k,()))
        for t in via.get(k,()):
            if not parents.get(t):blocked.add(k)
            candidates[k].update(parents.get(t,()))
        for g in candidates[k]:reverse[g].add(k)
    for k in ids:
        targets=candidates[k]
        flags=[]
        if not targets:flags.append('missing')
        if len(targets)>1:flags.append('one_to_many')
        if any(len(reverse[g])>1 for g in targets):flags.append('many_to_one')
        if targets-genes:flags.append('outside_reference')
        if k in blocked:flags.append('transcript_or_unresolved')
        if re.fullmatch(r'MSTRG\.\d+',k) and not (links.get(k) or via.get(k)):flags.append('unverified_assembly')
        yield k,sorted(targets),','.join(flags) or ('exact' if k in genes else 'parent_sensitivity' if k in parents else 'verified_bridge')

def audit(a):
    p,s,o=a.project,a.standard,a.out
    o.mkdir(parents=True,exist_ok=False)
    study=read(p/'assessment.json')
    plan=read(p/'plan.json')
    log=read(s/'analysis_parameters.json')
    beginner=read(p/'beginner.json')
    require(log['status']=='completed' and log['plan']==plan and
        log['contrast']==['condition',*study['contrast']] and beginner['doi']==study['doi'] and
        study['contrast']==[beginner['contrast']['numerator'],beginner['contrast']['denominator']],
        '统计方案、论文、方向或状态冲突')
    for key in ('counts','metadata','plan'):
        path=p/(key+('.json' if key=='plan' else '.tsv'))
        require(hashlib.md5(path.read_bytes()).hexdigest()==log['md5'][key],'输入与统计运行不符')
    author=keyed(p/'author.tsv')
    require(sha(p/'author.tsv')==beginner['tables'][0]['sha256'],'作者表摘要不符')
    de=keyed(s/'differential_expression.tsv')
    require(set(de)=={r['gene_id'] for r in table(p/'counts.tsv')},'基因全集不匹配')
    genes,tx,_,_,_,versions=parse(a.reference)
    build=study['reference']['analysis']
    require(genes and build==study['reference']['paper']==a.build and versions.get('genome-version',[build])==[build]
            and all(build in item.split() for item in versions.get('genome-build',[]))
            and versions.get('annotation-release',[a.release])==[a.release],'参考版本冲突或无基因')
    require(a.species==study['species'] and a.release.strip() and a.release.lower()!='unknown','物种或注释版本冲突')
    links,via=defaultdict(set),defaultdict(set)
    evidence=[]
    sources=[]
    for folder in [p/'source',*a.extra]:
        require(folder.is_dir(),'找不到注释搜索目录')
        for f,m in discover(folder):
            if f.resolve()==a.reference.resolve():continue
            _,_,l,v,e,h=parse(f,m)
            meta=Path(str(f)+'.json')
            approved=meta.exists() and trust(read(meta),f,m,p,study,a.release,h)
            if any(h.get(k)!=versions[k] for k in h.keys() & versions.keys()):approved=False
            if any(build not in item.split() for item in h.get('genome-build',[])):approved=False
            sources.append(dict(file=f.name,member=m,sha256=sha(f),headers=h,approved=approved,
                review=read(meta) if meta.exists() else None))
            for k,rows in e.items():
                for i,attr,value in sorted(rows):evidence.append((len(sources),i,k,attr,value,approved))
            if approved:
                for k,vals in l.items():links[k].update(vals)
                for k,vals in v.items():via[k].update(vals)
    emit(o/'evidence.tsv','source_index line assembly_id attribute value approved',evidence)
    rows=list(resolve(de,genes,tx,links,via,sensitivity=a.parent_sensitivity))
    comparison=None
    if a.compare_reference:
        g2,t2,_,_,_,v2=parse(a.compare_reference)
        require(g2 and v2.get('genome-version')==[build] and
                versions.get('genome-build-accession')==v2.get('genome-build-accession'),'对照组装版本不匹配')
        def describe(k,g,t):
            return ('gene' if k in g else '')+('transcript:'+','.join(sorted(t[k])) if k in t else '') or 'missing'
        changes=[(k,describe(k,genes,tx),describe(k,g2,t2)) for k in sorted(de.keys()|author.keys())
                 if describe(k,genes,tx)!=describe(k,g2,t2)]
        emit(o/'version_differences.tsv','id primary alternate',changes)
        comparison=dict(file=a.compare_reference.name,sha256=sha(a.compare_reference),headers=v2,differences=len(changes))
    emit(o/'mapping.tsv','input_id candidates status',((k,','.join(v),flag) for k,v,flag in rows))
    good={v[0]:k for k,v,flag in rows if flag in ('exact','verified_bridge','parent_sensitivity')}
    common=sorted(good.keys()&author.keys())
    emit(o/'comparison.tsv','gene_id input_id paper_lfc standard_lfc standard_direction',
        ((g,good[g],author[g]['log2fc'],de[good[g]]['log2FoldChange'],de[good[g]]['direction']) for g in common))
    emit(o/'unmatched_author.tsv','gene_id',((g,) for g in sorted(author.keys()-good.keys())))
    summary=dict(doi=study['doi'],species=a.species,build=build,release=a.release,reference_sha256=sha(a.reference),
        headers=versions,sources=sources,statuses=Counter(r[2] for r in rows),author=len(author),matched=len(common),
        version_comparison=comparison,parent_sensitivity=a.parent_sensitivity,
        significant=sum(de[good[g]]['direction'] in ('up','down') for g in common),
        unresolved_author=len(author)-len(common),overall='not_assessed',reference_source=a.source,
        reference_scope='仅验证当前快照，不能推定原文使用相同注释',enrichment={})
    save(o/'audit.json',summary)
    for db in read(p/'project.json')['databases']:
        cfg=read(a.annotation/(db+'.json'))
        require(cfg['species']==a.species and cfg['id_type']==study['id_system'] and
                cfg['annotation_release']==a.annotation_release and build in a.annotation_release.split(),'富集物种、版本或 ID 体系冲突')
        original=a.annotation/cfg['term2gene']
        require(sha(original)==cfg['sha256'],'原注释摘要不符')
        dest=o/(db+'.tsv')
        emit(dest,'term_id gene_id domain term_name',((r['term_id'],good[r['gene_id']],r['domain'],r['term_name'])
            for r in table(original) if r['gene_id'] in good))
        manifest=read(a.annotation/cfg['source_manifest'])
        manifest['reference']=dict(url=a.source,sha256=sha(a.reference))
        manifest['mapping']=dict(url='file:mapping.tsv',sha256=sha(o/'mapping.tsv'))
        save(o/(db+'-sources.json'),manifest)
        cfg.update(source_manifest=db+'-sources.json',term2gene=dest.name,sha256=sha(dest))
        save(o/(db+'.json'),cfg)
        subprocess.run([a.rscript,'--vanilla',str(Path(__file__).with_name('enrichment.R')),str(s),str(o/(db+'.json')),
                        a.species,study['id_system'],str(o/db)],check=True)
        res=read(o/db/'audit.json')
        summary['enrichment'][db]={k:res[k] for k in ('up','down','status')}
    save(o/'results.json',summary)
    print(json.dumps(summary,ensure_ascii=False))
if __name__=='__main__':
    ap=argparse.ArgumentParser(description='核实组装与基因 ID，限定一对一后重新比较和富集')
    for name in ('project','standard','reference','annotation','out'):ap.add_argument('--'+name,type=Path,required=True)
    for name in ('species','build','release','source','annotation-release'):ap.add_argument('--'+name,required=True)
    ap.add_argument('--extra',type=Path,action='append',default=[])
    ap.add_argument('--compare-reference',type=Path)
    ap.add_argument('--parent-sensitivity',action='store_true',help='仅限单独的转录本父基因敏感性分析')
    ap.add_argument('--rscript',default='Rscript')
    audit(ap.parse_args())
