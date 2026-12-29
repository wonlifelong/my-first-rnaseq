"""Offline, manifest-driven single-contrast reproduction; never import project code."""
import csv,json,re,sys,subprocess,shutil,datetime,hashlib
from pathlib import Path
if __package__:
    from .classroom import cards
else:
    from classroom import cards
scripts=Path(__file__).resolve().parent

def check(x,msg):
    if not x:raise ValueError(msg)

def read(p):return json.loads(p.read_text("utf-8-sig"))
def write(p,obj):
    with p.open("x",encoding="utf8") as f:json.dump(obj,f,ensure_ascii=False,indent=2)
def digest(f):
    with f.open("rb") as h:return hashlib.file_digest(h,"sha256").hexdigest()
def rows(f):
    with f.open(encoding="utf-8-sig",newline="") as h:
        yield from csv.DictReader(h,delimiter="\t")
def local(root,name):
    path=(root/name).resolve()
    check(path.is_relative_to(root.resolve()) and path.is_file(),"文件缺失或越出项目目录 "+str(name))
    return path

def inputs(root,ann):
    spec=read(local(root,'project.json'))
    db=spec['databases']
    check(spec['schema']==1 and spec['papers'] and db and len(set(db))==len(db) and set(db)<={'GO','KEGG'},"请声明论文、schema=1 和 GO 或 KEGG")
    names=['project.json','counts.tsv','metadata.tsv','plan.json','beginner.json','author.tsv','assessment.json','figures.json',
           *spec['papers'],*spec.get('assets',[]),*spec.get('database_records',[])]
    p=read(local(root,'assessment.json'))
    check(len(p['sets'])==1 and not p['reference'].get('adapter'),"每个自定义项目支持一个明确版本的比较")
    s=p['sets'][0]
    if s.get('published_go'):names.append(s['published_go'])
    if spec.get('published_terms'):names.append(spec['published_terms'])
    files={k:local(root,k) for k in names}
    a=read(files['plan.json'])
    if a.get('assignment_source') or (root/'assignment.tsv').exists():
        check(bool(a.get('assignment_source')),'提供独立分组表时须声明 assignment_source')
        files['assignment.tsv']=local(root,'assignment.tsv')
    b=read(files['beginner.json'])
    check(re.fullmatch('[A-Za-z0-9_-]+',s['key']) and s['evidence'] and spec['sample_source'],"缺少样本证据或比较名无效")
    check(b['doi']==p['doi'] and len(b['tables'])==1 and b['tables'][0]['file']=='author.tsv'
          and digest(files['author.tsv'])==b['tables'][0]['sha256'],"作者表摘要、数量或 DOI 不符")
    check(b['scope']=='filtered' and b['tables'][0]['columns']['gene_id']=='gene_id' and b['tables'][0]['columns']['log2fc']=='log2fc'
          and b['tables'][0]['scale']=='log2',"请提供已筛选名单，按 gene_id、log2fc 统一列名")
    check([a['treatment'],a['control']]==p['contrast']==s['analysis_contrast']==[b['contrast']['numerator'],b['contrast']['denominator']],"比较方向不一致")
    r=b['rule']
    check((r['prob'],r['p_op'],float(r['p']),r['fc_op'],float(r['abs_log2fc']))==
          ('padj',a.get('p_op','<'),a['alpha'],a.get('fc_op','>='),a['abs_log2fc']),"Beginner 与 Standard 规则不同，禁止自动调整")
    check(a['data_type']=='raw_counts' and a['synthetic'] is False,"只接受已核实的真实计数")
    ref=p['reference']
    check(ref['source'] and ref['paper']==ref['analysis'] and str(ref['paper'] or '').strip().lower() not in ('','unknown','missing','na','未知','未明确'),"参考版本未核实")
    check(all(p[k] and p[k]==s['analysis_'+k] for k in ('species','id_system')),"物种或 ID 体系不符")
    meta=list(rows(files['metadata.tsv']))
    groups={x['sample_id']:x['condition'] for x in meta}
    check(len(meta)==len(groups) and set(groups.values())==set(p['contrast'])|set(a.get('extra_groups',[])),"样本 ID 重复或条件不符")
    if s.get('paper_ids'):check(groups==s['paper_ids'],"论文与实际样本分组不同，请先核对")
    annotation={}
    decisions={}
    for name in db:
        f=local(ann,name+'.json')
        q=read(f)
        check((q['species'],q['id_type'],q['database'])==(p['species'],p['id_system'],name),"注释物种、ID 或数据库不符")
        for item in [name+'.json',q['term2gene'],q['source_manifest']]:
            annotation[item]=local(ann,item)
        check(digest(annotation[q['term2gene']])==q['sha256'],"注释文件摘要不符")
        decisions[name]={k:q[k] for k in ('version','annotation_release','background','correction','alpha','min_size','max_size')}
        if 'fdr_op' in q:
            check(q['fdr_op'] in ('<','<='),'富集 FDR 比较符仅允许 < 或 <=')
            decisions[name]['fdr_op']=q['fdr_op']
    hashes={k:digest(v) for k,v in files.items()}
    hashes.update({'@annotation/'+k:digest(v) for k,v in annotation.items()})
    hashes.update({'@code/'+k:digest(scripts/k) for k in 'paper_flow.py review.py beginner.py beginner_plot.R standard.R standard_checks.R enrichment.R assessment.py figures.R'.split()})
    return spec,p,a,b,meta,decisions,hashes

def audit(root,spec,out):
    if __package__:from .review import Review
    else:from review import Review
    review=Review()
    for key,side in [('papers','paper'),('database_records','database')]:
        for name in spec.get(key,[]):
            f=local(root,name)
            check(f.stat().st_size<=12*1024**2,"单份审查材料最大 12 MiB")
            review.parse(f.read_bytes(),name,f.suffix[1:].lower(),side)
    for row in rows(root/'metadata.tsv'):
        review.row(dict(sample_id=row['sample_id'],condition=row['condition'],bio_rep=row['bio_unit']),'paper',spec['sample_source'])
    for kind,name in [('counts','counts.tsv'),('results','author.tsv')]:
        review.assets[kind].append(name+' SHA256 '+digest(root/name))
    review.write(out/'review')
    data=read(out/'review/paper_metadata.json')
    inventory=[]
    for name in dict.fromkeys([*spec['papers'],*spec.get('database_records',[]),*spec.get('assets',[]),'counts.tsv','metadata.tsv','author.tsv']):
        f=local(root,name)
        inventory.append(dict(file=name,bytes=f.stat().st_size,sha256=digest(f)))
    write(out/'discovery.json',dict(files=inventory,source_url=spec.get('source_url'),assets=data['assets'],
          identifiers=data['fields'].get('public_data'),scope='仅本地材料与已保存的数据库记录，未联网或下载 FASTQ'))
    return data

def run(args,env):
    root=args.project.resolve()
    out=args.out.resolve()
    ann=(args.annotation or root/'annotation').resolve()
    stage=0
    def event(state,detail):
        item=dict(stage=stage,title=cards[stage][0],status=state,detail=detail,time=datetime.datetime.now(datetime.timezone.utc).isoformat())
        with (out/'events.jsonl').open('a',encoding='utf8') as h:h.write(json.dumps(item,ensure_ascii=False)+'\n')
        print(state,detail,flush=True)
    def begin(i):
        nonlocal stage
        stage=i
        print(f'\n{i+1}/8 {cards[i][0]}',flush=True)
        if args.learn:
            for k,v in zip(('为什么','需要','文件示例'),cards[i][1:4]):print(k,v)
    def done(msg):
        event('completed',msg)
        if args.learn:
            for k,v in zip(('判断','排错','结论范围'),cards[stage][4:]):print(k,v)
            if stage<7 and input("回车继续，q 退出 > ").lower().strip()=='q':raise KeyboardInterrupt
    def decide(reason):
        if args.run:return
        if input(reason+'\n输入 yes 接受限定范围，其他输入停止 > ').strip().lower()!='yes':raise KeyboardInterrupt
        event('accepted',reason)
    def call(*cmd):
        log=out/f'stage-{stage}.log'
        with log.open('ab') as h:r=subprocess.run(cmd,stdout=h,stderr=h)
        check(r.returncode==0,log.name+' 末尾 '+log.read_text('utf8',errors='replace')[-550:])
    py=[sys.executable,'-B','-X','utf8']
    R=[args.rscript,'--vanilla']
    try:
        begin(0)
        write(out/'environment.json',env)
        check(not env['problems'],'，'.join(env['problems']))
        spec,p,a,b,meta,db,hashes=inputs(root,ann)
        s=p['sets'][0]
        lock=dict(scope='paper-v1',files=hashes)
        if args.run:check(read(args.config)==dict(approval='confirmed',plan=lock),"配置未确认或来源、参数、注释、代码有变化")
        done(env['recommendation']+' 详见 environment.json')
        begin(1)
        data=audit(root,spec,out)
        check(any(v['value'].lower()==p['doi'].lower() and v['status']=='verified' for v in data['fields']['doi']['evidence']),"论文 DOI 未核实")
        done(f"{p['doi']}，{data['feasibility']}，{len(meta)} 个样本。查看 discovery.json 和 review/missing_information.md")
        limits=spec.get('limitations','')
        if data['feasibility']=='需要人工确认':check(limits,"审查尚有待确认项。请在 project.json 明确 limitations 和允许继续的分析范围")
        decide(f"{p['species']}，{p['id_system']}，{p['reference']}。{limits}。核对筛选表 {b['scope_source']} 和规则 {b['rule']}，仅按声明方向 {p['contrast']} 继续？")
        begin(2)
        call(*py,scripts/'beginner.py','--plan',root/'beginner.json','--metadata',out/'review/paper_metadata.json','--out',out/'beginner','--rscript',args.rscript)
        done('作者表 '+str(sum(1 for _ in rows(root/'author.tsv')))+' 行。'+str([(x['metric'],x['observed']) for x in rows(out/'beginner/assessment.tsv') if x['basis']=='authors'])+' 见 beginner/report.md')
        begin(3)
        std=[*R,scripts/'standard.R',root/'counts.tsv',root/'metadata.tsv',root/'plan.json']
        assignment=[root/'assignment.tsv'] if a.get('assignment_source') else []
        call(*std,out/'preflight',*assignment,'--check-only')
        m=read(out/'preflight/analysis_parameters.json')
        done(f"{m['formula']}，秩 {m['design_rank']}，残差自由度 {m['residual_df']}，{m['filter']}。{m['warnings']}")
        decide(f"样本及重复见 metadata.tsv，按 {a['source']}，{a['replicate_source']}，{p['contrast']}，{m['formula']}，{m['independent_units_per_condition']}，BH {a.get('p_op','<')} {a['alpha']}，|log2FC| {a.get('fc_op','>=')} {a['abs_log2fc']}。{limits}")
        begin(4)
        call(*std,out/'standard',*assignment)
        model=read(out/'standard/analysis_parameters.json')
        check(model['status']=='completed',"模型未完成")
        done(str(list(rows(out/'standard/pca_variance.tsv'))[:2])+' 见 standard/sample_qc.pdf')
        begin(5)
        de={x['gene_id']:x for x in rows(out/'standard/differential_expression.tsv')}
        signed=[]
        for x in rows(root/'author.tsv'):
            if x['gene_id'] not in de and s.get('separate') and s.get('complete_significant_list') is False:continue
            check(x['gene_id'] in de,"作者基因缺失于输入基因全集，请核对版本")
            y=de[x['gene_id']]['log2FoldChange']
            if y not in ('NA','') and x['log2fc'] not in ('NA',''):
                product=float(x['log2fc'])*float(y)
                if product:signed.append(product<0)
        conflict=bool(s.get('direction_conflict')) or len(signed)>=2 and all(signed)
        done(f"{model['summary']}，原表非零配对反号 {sum(signed)}/{len(signed)}。"+("方向冲突，停止生物学方向判定。" if conflict else "仍须核对符号定义。"))
        decide(f"仅限已声明标签，按以下注释和背景检验，不能用富集解释未核实方向。{db}")
        if not args.run:write(out/'confirmed.json',dict(approval='confirmed',plan=lock))
        else:write(out/'confirmed.json',read(args.config))
        begin(6)
        summaries=[]
        for name in db:
            dest=out/'enrichment'/s['key']/name
            call(*R,scripts/'enrichment.R',out/'standard',ann/(name+'.json'),p['species'],p['id_system'],dest)
            audit_data=read(dest/'audit.json')
            check(audit_data['status']=='completed',name+' 富集不完整，请查看 audit.json')
            summaries.append(name+' '+str({k:audit_data[k] for k in ('up','down')}))
        done(' '.join(summaries))
        begin(7)
        for name in ('counts.tsv','metadata.tsv','beginner.json','author.tsv','figures.json','plan.json'):
            shutil.copyfile(root/name,out/name)
        s.update(standard='standard',counts='counts.tsv',metadata='metadata.tsv',beginner='beginner.json',author='author.tsv')
        if s.get('published_go'):
            shutil.copyfile(root/s['published_go'],out/'published_go.tsv')
            s['published_go']='published_go.tsv'
        if spec.get('published_terms'):
            shutil.copyfile(root/spec['published_terms'],out/'published_terms.tsv')
            s['published_terms']='published_terms.tsv'
        else:s.pop('published_terms',None)
        p['enrichment']='enrichment'
        p['methods_source']+=' '+limits
        write(out/'assessment.json',p)
        check(inputs(root,ann)[-1]==hashes,"运行期间输入变化，拒绝评估")
        call(*py,scripts/'assessment.py','--plan',out/'assessment.json','--style',out/'figures.json','--out',out/'reproduction','--rscript',args.rscript)
        done('reproduction/reproduction_report.html · '+' '.join(x['basis'] for x in rows(out/'reproduction/assessment.tsv') if x['metric'] in ('显著集合','方向冲突','交集、Jaccard、相关与方向')))
        write(out/'status.json',dict(execution='completed',direction='unresolved' if conflict else 'as_declared',limitations=limits))
        return 0
    except (KeyboardInterrupt,EOFError):
        event('stopped','未获继续确认，保留已有记录')
        return 2
    except Exception as e:
        event('failed',str(e)+' '+cards[stage][5])
        raise ValueError('阶段失败，请查看 events.jsonl。'+str(e)) from e
