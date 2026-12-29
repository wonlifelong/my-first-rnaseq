"""Separate untrusted supplement previews from explicitly reviewed decisions."""
from pathlib import Path
import csv,json,re,shutil,itertools,sys,math
if __package__:
    from .public_record import download,scan,xml,save,sha,tables,require,integer
else:
    from public_record import download,scan,xml,save,sha,tables,require,integer

def read(f):return json.loads(f.read_text('utf8'))
def geo(root,tree,entry):
    """Only look up public GSE identifiers explicitly cited by the paper."""
    if __package__:from .review import fetch
    else:from review import fetch
    if __package__:from .providers import geo_tables
    else:from providers import geo_tables
    acc=list(dict.fromkeys(re.findall(r'\bGSE\d{3,10}\b',' '.join(tree.itertext())+' '+' '.join(tree.xpath('//@*[local-name()="href"]')))))
    records=[]
    samples=[]
    for key in acc[:4]:
        url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+key+'&targ=all&form=text&view=brief'
        try:
            data=fetch(url)
            require(('^SERIES = '+key) in data.decode('utf8','replace'),'GEO 记录编号不符')
            path=root/'source'/(key+'.soft')
            with path.open('xb') as f:f.write(data)
            records.append(dict(url=url,file='source/'+path.name,sha256=sha(path)))
            geo_tables(root,entry,key,data.decode('utf8','replace'))
            row=None
            for line in data.decode('utf8','replace').splitlines():
                if line.startswith('^SAMPLE = GSM'):
                    row={'series':key,'accession':line.split(' = ')[1]}
                    samples.append(row)
                elif row is not None and line.startswith('!Sample_') and ' = ' in line:
                    k,v=line.split(' = ',1)
                    if k in ('!Sample_title','!Sample_source_name_ch1','!Sample_characteristics_ch1'):
                        row.setdefault(k,[]).append(v)
                    if k=='!Sample_relation' and 'BioSample:' in v:row['biosample']=v.split('/')[-1]
        except Exception as exc:records.append(dict(url=url,error=str(exc)))
    save(root/'sources.json',entry)
    items=scan(root,entry)
    candidates=[]
    for t in items:
        for name in t.get('samples',[]):
            exact=[x for x in samples if name in x.get('!Sample_title',[])]
            tag=re.search(r'[-_.](S\d+)$',name,re.I)
            possible=exact or ([x for x in samples if any(v.endswith('-'+tag[1]) for v in x.get('!Sample_title',[]))] if tag else [])
            candidates.append(dict(table=t['index'],sample=name,match='exact' if exact else 'inferred' if possible else 'missing',records=possible))
    save(root/'sample_candidates.json',dict(series=acc,records=records,candidates=candidates))
    emit(root/'metadata_candidates.tsv',['table','sample_id','hint','GEO','title','tissue','match'],
         ([x['table'],x['sample'],items[x['table']]['inferred_groups'][items[x['table']]['samples'].index(x['sample'])],
           record.get('accession',''),'; '.join(record.get('!Sample_title',[])),
           '; '.join(record.get('!Sample_source_name_ch1',[])),x['match']]
          for x in candidates for record in (x['records'] or [{}])))
    return items
def start(value,out):
    out.mkdir(parents=True,exist_ok=False)
    print(f'正在查询论文和下载公开附件，保存至 {out}。请等待样本及表格清单。',flush=True)
    entry=download(value,out)
    tree=xml((out/entry['paper']['file']).read_bytes())
    findings=geo(out,tree,entry)
    save(out/'inventory.json',findings)
    excerpts=[]
    for node in tree.xpath('//body//p|//supplementary-material'):
        text=' '.join(''.join(node.itertext()).split())
        if re.search(r'Wald|adjusted|FDR|padj|fold.change|biological replicat|read counts|DESeq|reference genome|replicates|Benjamini|differentially expressed',text,re.I):
            excerpts.append(dict(location=node.getroottree().getpath(node),text=text))
    save(out/'evidence.json',excerpts)
    prompts=[
        '哪个编号是本次比较的基因原始计数表？依据是什么？',
        '哪个编号是同一比较的已筛选差异表？名单是否完整？',
        '请核实独立重复和样本组别，并分别列出实验组与对照组样本 ID。仅凭名称不能断定生物学分组。',
        '原文比较的分子组与分母组是什么？请给出方向出处。',
        '请核实校正方法、阈值、倍数单位、严格或含等号的边界及原文位置。',
        '请确认物种、基因 ID、参考版本、设计、低表达过滤及可用注释。']
    save(out/'project.json',dict(schema=1,status='pending',identifier=value,papers=[entry['paper']['file']],
        candidates={kind:[x['index'] for x in findings if x['kind']==kind] for kind in ('counts_candidate','metadata','differential')},
        sample_candidates='metadata_candidates.tsv',evidence='evidence.json',
        assets=[x['file'] for x in entry['attachments']],doi=entry['ids']['doi'],questions=prompts))
    save(out/'answers.template.json',dict(counts=None,results=None,metadata=None,counts_source='',sample_source='',contrast_source='',
        treatment='',control='',samples={},subset_reason='',replicates_source='',design='',threshold_source='',alpha=None,p_op='',correction='',fc_unit='',fc_op='',fc_value=None,
        species='',id_system='',reference='',reference_source='',paper_method='',min_count=None,min_samples=None,filter_source='',
        complete=None,databases=[],limitations='',confirmed=False))
    print(entry['title'],entry['ids'],flush=True)
    for x in findings:
        if x['kind'] in ('counts_candidate','metadata','differential'):
            print(x['index'],x['kind'],x['member'] or x['name'],x['sheet'],str(x.get('samples',''))[:230])
    print('已暂停。请核对 inventory.json、metadata_candidates.tsv 和 evidence.json。用 --prepare 交互确认，或将答案填入 answers.template.json 的副本。')
    for q in prompts:print(q)
    if not findings:print('没有可读表格，请查看 sources.json 的 skipped 并手动核实公开附件。')
    return 2

def choose(index,items,kind):
    require(type(index)==int and 0<=index<len(items) and items[index]['kind']==kind,'请明确选择 '+kind+' 表编号')
    return items[index]

def validate(a,items,*,preview=False):
    for k in ('counts_source','sample_source','contrast_source','treatment','control','replicates_source','threshold_source',
              'species','id_system','reference','reference_source','paper_method','filter_source'):
        require(isinstance(a.get(k),str) and a[k].strip().lower() not in ('','unknown','na','待确认','未知','missing','?'),f'{k} 依据缺失，请确认')
    require((preview or a.get('confirmed') is True) and type(a.get('complete')) is bool,'请明确名单范围和证据是否已核实')
    require(all(isinstance(a[k],str) and a[k]==a[k].strip() and not re.search(r'[\r\n\t]',a[k]) for k in ('treatment','control')),'组名不合法')
    require(a.get('design')=='independent','自动建项仅支持已核实的独立重复，配对或批次请用完整项目入口')
    require(a.get('correction')=='BH' and a.get('p_op') in ('<','<=') and type(a.get('alpha')) in (int,float) and 0<a['alpha']<1,'请核实 BH 校正、比较符和显著性阈值')
    require(a.get('fc_unit') in ('fold','log2') and type(a.get('fc_value')) in (float,int)
            and math.isfinite(a['fc_value']) and a['fc_value']>=(1 if a['fc_unit']=='fold' else 0)
            and a.get('fc_op') in ('>','>='),'请核实倍数单位、边界和阈值')
    if 'results_alpha' in a:require(type(a['results_alpha']) in (float,int) and 0<a['results_alpha']<1,'非法独立过滤 alpha')
    if 'min_total' in a:require(type(a['min_total'])==int and a['min_total']>=0 and not ('min_samples' in a or 'min_count' in a),'总计数阈值错误')
    else:require(all(type(a.get(k))==int and a[k]>0 for k in ('min_count','min_samples')),'请说明预过滤')
    require(isinstance(a.get('databases'),list) and a['databases'] and set(a['databases'])<={'GO','KEGG'} and len(set(a['databases']))==len(a['databases']),'请选择不重复的注释库')
    c=choose(a.get('counts'),items,'counts_candidate')
    choose(a.get('results'),items,'differential')
    group=a.get('samples')
    require(isinstance(group,dict) and group and set(group)<=set(c['samples']) and len(c['samples'])==len(set(c['samples'])),'样本编号或表头不匹配')
    require(a['treatment']!=a['control'] and set(group.values())=={a['treatment'],a['control']}|set(a.get('extra_groups',[]))
            and min(list(group.values()).count(k) for k in group.values())>=2,'请确认方向、组别和每组至少两个独立重复')
    require(set(c['samples'])==set(group) or str(a.get('subset_reason') or '').strip(),'未选全部列，请说明比较范围，不允许按表现剔除样本')
    if a.get('metadata') is not None:choose(a['metadata'],items,'metadata')
    return math.log2(a['fc_value']) if a['fc_unit']=='fold' else a['fc_value']

def records(root,s):
    with tables(root,s) as book:
        stream=book[s['sheet']]
        for _ in range(s['header']):next(stream)
        for i,row in enumerate(stream,s['header']+1):
            if any(x not in ('',None) for x in row):yield i,row

def emit(file,header,body):
    with file.open('x',encoding='utf8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header)
        w.writerows(body)

def finalize(root,answers,out):
    import shutil
    a=read(answers) if answers else interview(root)
    spec=read(root/'project.json')
    require(spec.get('status')=='pending','请选择待审目录')
    entry=read(root/'sources.json')
    files=[entry['paper'],*entry['attachments']]
    if (root/'sample_candidates.json').exists():
        files.extend(v for v in read(root/'sample_candidates.json')['records'] if v.get('file'))
    for f in files:
        p=(root/f['file']).resolve()
        require(p.is_relative_to(root.resolve()) and p.parent==root.resolve()/'source' and sha(p)==f['sha256'],'附件或论文摘要不符')
    items=read(root/'inventory.json')
    lfc=validate(a,items)
    c=items[a['counts']]
    de=items[a['results']]
    sheets=[de]+[choose(i,items,'differential') for i in a.get('more_results',[])]
    for x in [c]+sheets+([items[a['metadata']]] if a.get('metadata') is not None else []):
        require(any(all(x[k]==f[k] for k in ('file','sha256')) for f in entry['attachments']),'工作表来源不符')
    groups=a['samples']
    if a.get('metadata') is not None:
        m=items[a['metadata']]
        lookup={}
        for i,row in records(root,m):
            key=str(row[m['sample']])
            require(key not in lookup,'metadata ID 重复')
            lookup[key]=str(row[m['group']])
        require(all(lookup.get(g)==v for g,v in groups.items()),'metadata 与分组冲突，请核对')
    selected=[(col,k) for col,k in zip(c['use'],c['samples'],strict=True) if k in groups]
    genes=set()
    def counts():
        for i,row in records(root,c):
            g=row[c['gene']]
            require(isinstance(g,str) and g and g.strip()==g and g not in genes,f'计数表第 {i} 行 ID 异常')
            genes.add(g)
            require(all(integer(row[col]) for col,k in selected),f'第 {i} 行非原始整数，停止，禁止取整')
            yield [g,*[int(str(row[col]).split('.')[0]) for col,k in selected]]
    out.mkdir(parents=True,exist_ok=False)
    emit(out/'counts.tsv',['gene_id',*[k for col,k in selected]],counts())
    emit(out/'metadata.tsv',['sample_id','condition','bio_unit','replicate_type'],([k,v,k,'biological'] for k,v in groups.items()))
    hits={}
    conflicts=[]
    separate=a.get('separate') is True
    if a['id_system']=='Mixed (Ensembl Plants gene exact subset)':
        require(separate,'混合 ID 须确认分开报告，禁止总体一致率。')
    for de in sheets:
      for i,row in records(root,de):
        g=row[de['gene']]
        require(isinstance(g,str) and g.strip() and (separate or g in genes) and g not in hits,f'差异表第 {i} 行基因 ID 重复或不在计数表')
        x,q=float(row[de['fc']]),float(row[de['adj']])
        require(math.isfinite(x) and 0<=q<=1 and x!=0,f'差异表第 {i} 行效应或概率无效')
        passed=(q<a['alpha'] if a['p_op']=='<' else q<=a['alpha']) and (abs(x)>lfc if a['fc_op']=='>' else abs(x)>=lfc)
        if g not in genes or not passed:conflicts.append([g,de['index'],i,g in genes,passed])
        require(passed or separate,f'第 {i} 行不满足声明的已筛选条件，请确认表格范围或边界，不自动过滤')
        if len(sheets)>1:i=f"{de['index']}:{i}"
        hits[g]=[x,q,'up' if x>0 else 'down',i]
    require(genes and hits,'无有效数据')
    emit(out/'author.tsv','gene_id log2fc padj direction source_row'.split(),([k,*v] for k,v in hits.items()))
    for name in ('inventory.json','sources.json','evidence.json','sample_candidates.json'):
        if not (root/name).exists():continue
        shutil.copyfile(root/name,out/name)
    (out/'source').mkdir()
    for f in files:shutil.copyfile(root/f['file'],out/f['file'])
    save(out/'answers.json',a)
    desc=lambda s:f"{s['name']} / {s.get('member') or ''} / {s['sheet']} R{s['header']}"
    src=' + '.join(map(desc,sheets))
    if separate:
        emit(out/'conflicts.tsv',['gene_id','table','row','in_counts','passes_rule'],conflicts)
        print('作者表冲突',len(conflicts),'保留原行，不计算总体一致率。')
    doi=entry['ids']['doi']
    threshold=f"BH {a['p_op']} {a['alpha']} and abs(log2FC) {a['fc_op']} {lfc}"
    emit(out/'evidence.tsv','field value status source'.split(),[(k,v,'verified',ref) for k,v,ref in [
        ('scientific_name',a['species'],a['reference_source']),('genome',a['reference'],a['reference_source']),
        ('control',a['control'],a['contrast_source']),('experimental',a['treatment'],a['contrast_source']),
        ('significance',threshold,a['threshold_source']),('public_data',desc(c),a['counts_source']),('supplements',src,a['sample_source'])]])
    save(out/'plan.json',dict(data_type='raw_counts',source=a['counts_source']+' '+desc(c),design=a['design'],control=a['control'],treatment=a['treatment'],
        replicate_source=a['replicates_source'],**{k:a[k] for k in ('min_count','min_samples','min_total','extra_groups','p_op','results_alpha') if k in a},alpha=a['alpha'],abs_log2fc=lfc,fc_op=a['fc_op'],
        threshold_source=a['threshold_source']+' '+a['filter_source'],shrink='none',fit_type='parametric',synthetic=False))
    up=sum(v[0]>0 for v in hits.values())
    contrast=[a['treatment'],a['control']]
    beginner=dict(doi=doi,unit='gene',scope='filtered',scope_source=src,contrast=dict(numerator=contrast[0],denominator=contrast[1],source=a['contrast_source']),
        rule=dict(prob='padj',p_op=a['p_op'],p=str(a['alpha']),fc_op=a['fc_op'],abs_log2fc=str(lfc),source=a['threshold_source'],reviewed_text=threshold),
        tables=[dict(file='author.tsv',source=src,sha256=sha(out/'author.tsv'),scale='log2',columns=dict(gene_id='gene_id',log2fc='log2fc',padj='padj',label='direction'),labels={'up':'up','down':'down'})])
    beginner.update(species=a['species'],reference=a['reference'],id_system=a['id_system'],
                    complete_significant_list=a['complete'] and not separate)
    if a.get('reported_up') is not None:
        require(type(a['reported_up'])==int and a['reported_up']>=0 and a.get('reported_source'),'原文数量需要出处')
        beginner['target']=dict(up=a['reported_up'],basis='authors',same_scope=True,source=a['reported_source'])
    save(out/'beginner.json',beginner)
    s=dict(key='Comparison',analysis_species=a['species'],analysis_id_system=a['id_system'],analysis_contrast=contrast,evidence=a['contrast_source'],
           paper_ids=groups,paper_samples=len(groups),paper_genes=len(genes),complete_significant_list=a['complete'])
    if separate:s.update(complete_significant_list=False,separate=True,paper_genes=None)
    if a['complete'] and not separate:s.update(paper_up=up,paper_down=len(hits)-up)
    limits=a.get('limitations','')+' '+a.get('subset_reason','')
    if separate:limits+=' 作者表和计数分开报告。仅同名 ID 可描述，禁止推测映射与整体一致率。'
    save(out/'assessment.json',dict(title=entry['title'],doi=doi,species=a['species'],id_system=a['id_system'],contrast=contrast,
        reference=dict(paper=a['reference'],analysis=a['reference'],source=a['reference_source']),methods_source=a['threshold_source']+' '+src,
        paper_method=a['paper_method'],sample_note=a['sample_source'],paper_enrichment=a.get('paper_enrichment','未核实'),
        term_scope='仅按实际提供的术语证据比较。未导入原文术语表时仅作探索。',lfc_tolerance=0,tolerance_basis='未指定非零容差，按精确数值核对。',sets=[s]))
    shutil.copyfile(Path(__file__).resolve().parents[1]/'references/figure-defaults.json',out/'figures.json')
    save(out/'project.json',dict(schema=1,papers=[entry['paper']['file'],'evidence.tsv'],assets=(['conflicts.tsv'] if separate else [])+[f['file'] for f in files[1:]]+['answers.json','inventory.json','sources.json','evidence.json']+(['sample_candidates.json'] if (out/'sample_candidates.json').exists() else []),
        databases=a['databases'],sample_source=a['sample_source'],limitations=limits,source_url=entry['paper']['url']))
    print(f'已建项 {len(genes)} 个基因、{len(groups)} 个样本、{len(hits)} 个作者差异基因。下一步请运行 --guided --project {out}')

def selected_ids(value, samples):
    if value.startswith('#') and value not in samples:
        tokens=value[1:].split(',')
        require(all(t.strip().isdigit() and 1<=int(t)<=len(samples) for t in tokens),'样本序号无效，请核对显示的清单')
        return [samples[int(t)-1] for t in tokens]
    return value.split(',')


def interview(root):
    """All prompts fail closed. No implied default yes, sample labels or alpha."""
    items=read(root/'inventory.json')
    a=read(root/'answers.template.json')
    def ask(field,text,convert=str):
        value=input(text+' > ').strip()
        require(value and value!='?',f'{field} 尚未确认，停止。请核实原始资料。')
        a[field]=convert(value)
        return a[field]
    def answer(field,text):
        reply=ask(field,text+'（yes/no）')
        require(reply in ('yes','no'),'必须明确输入 yes 或 no')
        a[field]=reply=='yes'
    print('仅录入有出处的判断。输入 ? 或留空退出。请先核对 evidence.json 和 sample_candidates.json。')
    for x in items:
        if x['kind'] in ('counts_candidate','differential','metadata'):
            print(x['index'],x['kind'],x.get('member') or x['name'],x['sheet'])
    c=choose(ask('counts','原始计数表编号？',int),items,'counts_candidate')
    ids=ask('results','同一比较的已筛选差异表编号？上下调分表可用逗号分隔',lambda v:list(map(int,v.split(','))))
    for index in ids:choose(index,items,'differential')
    a['results']=ids[0]
    if len(ids)>1:a['more_results']=ids[1:]
    if any(v['kind']=='metadata' for v in items):
        value=ask('metadata','样本表编号？如仅依据正文和表头请写 header')
        a['metadata']=None if value=='header' else int(value)
    ask('counts_source','原始整数 counts 的出处？')
    print('核对样本 ID 后可用 #1,2,3 选择本次清单中的序号。请核对最终 ID，不能根据顺序猜测分组。')
    for i,name in enumerate(c['samples'],1):print(i,name)
    print('比较方向为分子 / 分母。log2FC 为正表示分子组表达更高。请按论文和样本表核实，不按列顺序猜测。')
    ask('control','分母组名称（对照）？')
    ask('treatment','分子组名称（实验）？')
    ask('contrast_source','比较方向的原文证据？')
    for k in ('control','treatment'):
        ids=selected_ids(input(a[k]+' 的样本 ID，以英文逗号分隔 > ').strip(),c['samples'])
        for name in map(str.strip,ids):
            require(name in c['samples'] and name not in a['samples'],'样本缺失、重复或两组重叠')
            a['samples'][name]=a[k]
    if set(a['samples'])!=set(c['samples']):
        labels=ask('extra_groups','同一独立单因素模型还保留哪些组？英文逗号分隔，无则填 none')
        a['extra_groups']=[] if labels=='none' else labels.split(',')
        for k in a['extra_groups']:
            require(k.strip() and k not in a['samples'].values(),'组名无效')
            for name in input(k+' 样本 ID > ').split(','):
                require(name in c['samples'] and name not in a['samples'],'样本冲突')
                a['samples'][name]=k
    if set(a['samples'])!=set(c['samples']):ask('subset_reason','其余列属于什么比较，为什么不纳入？')
    ask('sample_source','分组证据与样本表位置？')
    ask('design','已核实独立重复请写 independent。配对和批次请走自定义项目')
    ask('replicates_source','生物学重复的证据？')
    ask('correction','校正方法？仅支持 BH')
    ask('p_op','校正 P 比较符？支持 < 或 <=')
    ask('alpha','原文校正 P 阈值？',float)
    ask('fc_unit','倍数单位？fold 或 log2')
    ask('fc_op','倍数比较符？> 或 >=')
    ask('fc_value','原文绝对效应阈值？',float)
    ask('threshold_source','原文检验和阈值的具体位置？')
    answer('complete','是否为完整显著名单？')
    for k,label in [('species','物种学名'),('id_system','基因 ID 类型（混合体系请先看 references/import-paper.md）'),('reference','参考组装版本'),('reference_source','参考版本证据'),('paper_method','论文方法和版本')]:
        ask(k,label+'？')
    filt=ask('min_count','预过滤最小计数，若为全样本总和请填 sum:N，不做预过滤填 sum:0')
    if filt.startswith('sum:'):
        a.pop('min_count')
        a.pop('min_samples')
        a['min_total']=int(filt[4:])
        ask('results_alpha','DESeq2 独立过滤 alpha？',float)
    else:
        a['min_count']=int(filt)
        ask('min_samples','至少几个样本满足最小计数？',int)
    ask('filter_source','预过滤依据及与原文的差异？')
    ask('databases','富集库 GO 或 KEGG，可用英文逗号分隔',lambda s:[v.strip() for v in s.split(',')])
    ask('limitations','分析范围与尚未解决的限制？')
    limit=validate(a,items,preview=True)
    genes={r[c['gene']] for _,r in records(root,c)}
    missing=outside=0
    for index in [a['results'],*a.get('more_results',[])]:
        sheet=items[index]
        for _,r in records(root,sheet):
            missing+=r[sheet['gene']] not in genes
            q,x=float(r[sheet['adj']]),abs(float(r[sheet['fc']]))
            outside+=not ((q<a['alpha'] if a['p_op']=='<' else q<=a['alpha']) and
                          (x>limit if a['fc_op']=='>' else x>=limit))
    if missing or outside or a['id_system']=='Mixed (Ensembl Plants gene exact subset)':
        print(f'作者表中 {missing} 行 ID 未命中计数矩阵，{outside} 行不符合阈值。两类可能重叠。')
        answer('separate','确认存在 ID 或阈值冲突，保留原表并禁止总体一致率，仅作探索？')
        require(a['separate'],'未批准分开报告，停止。')
    print(json.dumps(a,ensure_ascii=False,indent=2))
    answer('confirmed','确认上述决策符合证据？')
    return a
