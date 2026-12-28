"""Local Beginner audit. Decisions use decimal values, never plotted coordinates."""
import argparse, csv, hashlib, io, json, math, operator, os, platform, shutil, subprocess, sys, zipfile
from collections import Counter
from decimal import Decimal, InvalidOperation
from pathlib import Path

D = Decimal
STATES = ('up','down','other','missing','unclassified')
OPS = {'<':operator.lt,'<=':operator.le,'>':operator.gt,'>=':operator.ge}

def require(ok, reason):
    if not ok:
        raise ValueError(reason)

def digest(b):
    return hashlib.sha256(b).hexdigest()

def save(path,obj):
    path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf8')

def tsv(path,cols,rows):
    def safe(v):
        if isinstance(v,str) and v.startswith(('=','+','-','@')):
            return "'"+v
        return v
    with path.open('x',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(cols)
        for row in rows:
            w.writerow([safe(v) for v in row])

def text(v):
    return '' if v is None else str(v).strip()

def number(v,where,prob=False,comma=False):
    import re
    s=text(v)
    if s.upper() in ('','NA','N/A','.'): return None
    if comma and re.fullmatch(r'[+-]?\d+,\d+[eE][+-]?\d+',s):
        s=s.replace(',','.')
    try: x=D(s)
    except InvalidOperation: raise ValueError(f'{where} 无法识别数值 {s[:45]}')
    require(x.is_finite() and '_' not in s,where+' 非有限或非法数值')
    if prob: require(0<=x<=1,where+' 概率必须在 [0,1]')
    else: require(abs(x)<=100000,where+' log2FC 超出可绘制范围，请检查列')
    return x

def read_table(path,b,spec):
    ext=path.suffix.lower()
    if ext in ('.csv','.tsv','.txt'):
        yield from csv.reader(io.StringIO(b.decode('utf-8-sig')),delimiter=',' if ext=='.csv' else '\t',strict=True)
    elif ext=='.xls':
        import xlrd
        book=xlrd.open_workbook(file_contents=b,on_demand=True)
        try:
            sh=book.sheet_by_name(spec['sheet'])
            for i in range(sh.nrows):
                yield [v if t in (0,1,2,6) else '#Excel类型错误' for v,t in zip(sh.row_values(i),sh.row_types(i))]
        finally: book.release_resources()
    elif ext=='.xlsx':
        import openpyxl
        require(sum(x.file_size for x in zipfile.ZipFile(io.BytesIO(b)).infolist())<150*1024**2,'工作簿过大')
        book=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=False,keep_links=False)
        try: yield from book[spec['sheet']].values
        finally: book.close()
    else: raise ValueError('仅接受 TSV、CSV、TXT、XLS 或 XLSX 差异表')

def validate(p,meta):
    require(p['scope'] in ('full','filtered','unknown'),'请明确全量、已筛选或未知')
    require(p['unit']=='gene','仅统计基因，不能把转录本当成基因')
    require(p.get('tables') and p.get('scope_source'),'缺表格或范围出处')
    require(all(t.get('source') for t in p['tables']),'须明确每张表的出处')
    require(p['scope']!='full' or len(p['tables'])==1,'全量表一次只核对一个比较')
    require('fields' in meta and 'sources' in meta,'需要审查模块生成的 paper_metadata.json')
    fields=meta['fields']
    doi=fields.get('doi',{})
    if p.get('doi'):
        require(doi.get('status')=='verified' and any(
            e['status']=='verified' and e['value'].lower()==p['doi'].lower() for e in doi['evidence']),
            '论文 DOI 未核实或不匹配')
    contrast=p.get('contrast')
    if contrast:
        require(contrast.get('source') and contrast.get('numerator') and contrast.get('denominator')
                and contrast['numerator']!=contrast['denominator'],'比较方向或出处无效')
        for k,role in [('experimental','numerator'),('control','denominator')]:
            f=fields.get(k,{})
            require(f.get('status')!='conflicting',k+' 审查存在冲突')
            if f.get('status')=='verified':
                require(any(e['status']=='verified' and e['value']==contrast[role] for e in f['evidence']),k+' 与审查不符')
    target=p.get('target')
    if target:
        require(type(target.get('same_scope')) is bool,'须明确目标和输入范围是否相同')
        require(target.get('source') and target.get('basis') in ('rules','authors'),'需注明论文目标出处和核对口径')
        for k in ('up','down','total'):
            if k in target: require(type(target[k]) is int and target[k]>=0,'论文数量必须为非负整数')
    rule=p.get('rule')
    if rule is not None:
        require(set(rule)<=set(('source','reviewed_text','prob','p_op','p','fc_op','abs_log2fc')),'存在不支持的附加规则，不能忽略')
        require(isinstance(rule,dict) and rule.get('source') and rule.get('prob') in ('pvalue','padj'),'缺少概率类型或规则出处')
        require(rule['p_op'] in ('<','<=') and rule['fc_op'] in ('>','>='),'不支持的比较运算符')
        require(number(rule['p'],'概率阈值',True) is not None and number(rule['abs_log2fc'],'倍数阈值')>=0,'阈值无效')
        sf=fields.get('significance',{})
        require(sf.get('status')!='conflicting','审查中的显著性条件冲突')
        if sf.get('status')=='verified':
            require(any(e['value']==rule.get('reviewed_text') and e['status']=='verified' for e in sf['evidence']),
                    '需逐字引用已核实的显著性条件 reviewed_text')
    return bool(contrast)

def load_rows(p,base,manifest):
    rows=[]
    seen={}
    rule=p.get('rule')
    for n,spec in enumerate(p['tables'],1):
        path=base/spec['file']
        require(path.is_file() and path.stat().st_size<=64*1024**2,'文件不存在或超过 64 MiB')
        b=path.read_bytes()
        h=digest(b)
        if spec.get('sha256'): require(h==spec['sha256'],'原件摘要变化，请重新审查')
        manifest.append({'file':spec['file'],'sha256':h,'source':spec['source']})
        data=read_table(path,b,spec)
        start=spec.get('header',1)
        require(type(start) is int and 1<=start<=1000,'无效表头行')
        for _ in range(start): head=[text(v) for v in next(data,[])]
        cols=spec['columns']
        require('gene_id' in cols and set(cols)<=set(('gene_id','log2fc','padj','pvalue','label')),'列映射错误')
        require(len(set(cols.values()))==len(cols),'列映射重复')
        require(all(c and head.count(c)==1 for c in cols.values()),'缺少指定列或表头重名，请核对列映射')
        require('log2fc' not in cols or spec.get('scale')=='log2','需确认效应列是 log2 倍数变化')
        require(not rule or ('log2fc' in cols and rule['prob'] in cols),'缺少指定的概率或效应列，禁止替代')
        require(not spec.get('direction') or (p['scope']=='filtered' and spec['direction'] in ('up','down') and 'label' not in cols),'作者分表方向不合法')
        require('log2fc' in cols or 'label' in cols or spec.get('direction'),'缺少效应或作者方向')
        idx={k:head.index(v) for k,v in cols.items()}
        before=len(rows)
        for line,vals in enumerate(data,start+1):
            where=f'{path.name} 第 {line} 行'
            if not any(text(v) for v in vals): continue
            require(len(vals)==len(head),where+' 列数不一致')
            rec={k:vals[j] for k,j in idx.items()}
            gene=rec['gene_id']
            require(isinstance(gene,str) and text(gene) and not gene.strip().startswith(('=','#Excel类型错误')) and gene.strip().upper() not in ('NA','N/A'),where+' 基因编号为空或非文本')
            gene=gene.strip()
            require(not any(c in gene for c in '\n\t\r"'),where+' 基因编号含特殊字符，请核实')
            require(gene not in seen,f'{where} 重复基因 {gene}，首次见 {seen.get(gene)}。不自动合并')
            seen[gene]=where
            nums={}
            for k in ('log2fc','padj','pvalue'):
                v=rec.get(k)
                nums[k]=number(v,where+' '+k,k!='log2fc',spec.get('comma_exponent',False))
            a=spec.get('direction')
            if 'label' in cols:
                a=spec['labels'].get(text(rec['label']))
                require(a in ('up','down','other','missing'),where+' 作者标签未映射')
            x=nums['log2fc']
            if not p.get('contrast'): a=None
            if a in ('up','down') and x is not None:
                require((x>0 if a=='up' else x<0),where+' 作者方向与 log2FC 矛盾')
            state='unclassified'
            if rule and p.get('contrast'):
                q=nums[rule['prob']]
                if x is None or q is None: state='missing'
                elif x!=0 and OPS[rule['p_op']](q,D(str(rule['p']))) and OPS[rule['fc_op']](x.copy_abs(),D(str(rule['abs_log2fc']))):
                    state='up' if x>0 else 'down'
                else: state='other'
            rows.append(dict(table=n,line=line,gene_id=gene,**nums,authors=a or 'unclassified',rules=state))
        require(len(rows)>before,'表格无数据行')
    return rows

def assess(p,rows):
    counts={k:{s:0 for s in STATES} for k in ('authors','rules')}
    for r in rows:
        for k in counts: counts[k][r[k]]+=1
    result=[]
    target=p.get('target') or {}
    for basis,c in counts.items():
        if c['unclassified']==len(rows): continue
        for k in ('up','down','total'):
            val=c[k] if k!='total' else c['up']+c['down']
            expected=target.get(k)
            status='证据不足'
            delta=None
            if expected is not None:
                if p['scope']=='unknown' or not target.get('same_scope') or (p['scope']=='filtered' and basis=='rules') or basis!=target['basis']:
                    status='不可比'
                elif not c['unclassified'] and not c['missing']:
                    delta=val-expected
                    status='一致' if not delta else '有差异'
            result.append([basis,k,val,expected,delta,status,target.get('source','')])
    return counts,result

def coordinates(p,rows,out):
    rule=p.get('rule')
    ycol=rule['prob'] if rule else p.get('plot_probability','padj' if 'padj' in p['tables'][0]['columns'] else 'pvalue')
    require(ycol in ('padj','pvalue'),'绘图概率列错误')
    valid=[r for r in rows if r['log2fc'] is not None and r[ycol] is not None]
    volcano=p['scope']=='full' and bool(valid)
    if volcano:
        pos=[r[ycol] for r in valid if r[ycol]>0]
        floor=D('1e'+str(min([v.adjusted() for v in pos]+[0])-1))
        for r in valid:
            r['y']=float(-(r[ycol] or floor).log10())
            r['zero']=int(r[ycol]==0)
    cols=['table','line','gene_id','log2fc','padj','pvalue','authors','rules','y','zero']
    tsv(out/'genes.tsv',cols,([r.get(c) for c in cols] for r in rows))
    return dict(volcano=volcano,ranked=not volcano and any(r['log2fc'] is not None for r in rows),probability=ycol,plotted=len(valid) if volcano else 0,
                zero_floor=str(floor) if volcano else None,zero_count=sum(r.get('zero',0) for r in rows))

def report(p,rows,stats,checks,plot,out,meta):
    contrast=p.get('contrast')
    caption=(contrast['numerator']+' 相对 '+contrast['denominator']) if contrast else '方向未知，不判上下调'
    scope={'full':'全量结果表（按来源声明）','filtered':'已筛选结果表','unknown':'范围未知'}[p['scope']]
    lines=['# Beginner · 论文图表核对','',caption+' · '+scope,'',
           f'读取 {len(rows):,} 条记录，{len(rows):,} 个唯一基因。正 log2FC 表示分子组表达更高。这里只核对作者结果，未重新运行差异检验。','',
           '## 读表与统计依据','',p['scope_source'],'']
    if meta.get('issues') or meta.get('feasibility')=='需要人工确认': lines+=['前置审查仍有待确认项，见原审查清单。这里只按已核对的图表和比较做局部练习。','']
    if contrast: lines+=['方向依据为 '+contrast['source'],'']
    lines.extend([f"- 表 {i} · {t['file']} · {t['source']}" for i,t in enumerate(p['tables'],1)])
    lines.append('')
    if p.get('note'): lines+=[p['note'],'']
    r=p.get('rule')
    if r:
        lines+=[f"固定规则为 {r['prob']} {r['p_op']} {r['p']} 且 |log2FC| {r['fc_op']} {r['abs_log2fc']}。零效应不计方向。出处见 {r['source']}。",'']
    else: lines+=['未提供可核实阈值，不推定显著性。','']
    if p['scope']!='full': lines+=['未入选基因不可见，不能恢复全量分布。筛选表内重筛数字仅描述现有行，不能外推到全部基因。','']
    lines+=['|口径|上调|下调|合计|其他|缺失|无法分类|','|---|---:|---:|---:|---:|---:|---:|']
    for key,name in [('authors','作者名单或标签'),('rules','固定阈值')]:
        c=stats[key]
        if c['unclassified']==len(rows): continue
        lines.append(f"|{name}|{c['up']}|{c['down']}|{c['up']+c['down']}|{c['other']}|{c['missing']}|{c['unclassified']}|")
    if not checks: lines+=['','证据不足，无法统计显著上调和下调数量。']
    if checks and stats['authors']['unclassified']==0 and stats['rules']['unclassified']==0:
        n=sum(r['authors'] in ('up','down') and r['rules']=='other' for r in rows)
        lines+=['',f'作者标记上调或下调的行中，有 {n} 行没有通过指定阈值。详见 genes.tsv 的 authors 与 rules 列。']
    lines+=['','## 对照原文','', (p.get('target') or {}).get('source','没有可用的原文数字。'),'',
            '|口径|目标|本表|论文|本表减论文|判定|','|---|---|---:|---:|---:|---|']
    for basis,k,val,expected,delta,status,_ in checks:
        lines.append('|'+ '|'.join(str(x) if x is not None else '—' for x in
            ['作者名单' if basis=='authors' else '固定阈值',dict(up='上调',down='下调',total='合计')[k],val,expected,delta,status])+'|')
    if any(c[5]=='有差异' for c in checks):
        lines+=['','请先核对附件版本、基因范围、方向、精度及筛选条件。差异的原因尚未确定，保留原阈值。']
    lines+=['','## 怎样读图','']
    if plot['volcano']:
        lines+=[f"横轴为 log2FC，纵轴为 −log10({plot['probability']})，越高表示该概率越小。有效点 {plot['plotted']} 个，未绘制 {len(rows)-plot['plotted']} 个。{plot['zero_count']} 个零概率仅在绘图时以 {plot['zero_floor']} 显示为三角形。纵轴采用平方根间距，标签保留原刻度。",'','![火山图](volcano.png)','']
    if checks: lines+=['蓝色为下调，橙色为上调。请先确认每一行的计数依据。','','![方向统计](counts.png)','']
    if plot['ranked']:
        lines+=['效应排序图按 log2FC 从小到大排列。只显示有数值的行，正负号本身不能证明显著。','','![效应排序](ranked.png)','']
    if not checks and not plot['volcano'] and not plot['ranked']: lines+=['没有足够依据绘制方向图或火山图，请补充表格范围、方向或作者标签。']
    lines+=['','逐行依据见 genes.tsv，table 和 line 对应方案中的文件序号和原始记录行。缺失值不替换为 1。数字相同不能证明基因名单相同。']
    (out/'report.md').write_text('\n'.join(lines)+'\n',encoding='utf8')

def run(plan_path,metadata,out,rscript=None):
    out.mkdir(parents=True,exist_ok=False)
    audit={'stage':'Beginner','status':'blocked','files':[],'python':platform.python_version(),
           'script_sha256':digest(Path(__file__).read_bytes())}
    try:
        pb=plan_path.read_bytes()
        mb=metadata.read_bytes()
        p=json.loads(pb.decode('utf-8-sig'))
        if p.get('rule'):
            raw=json.loads(pb.decode('utf-8-sig'),parse_float=str)
            for key in ('p','abs_log2fc'): p['rule'][key]=raw['rule'][key]
        meta=json.loads(mb.decode('utf-8-sig'))
        audit.update(plan_sha256=digest(pb),metadata_sha256=digest(mb))
        (out/'plan.json').write_bytes(pb)
        validate(p,meta)
        rows=load_rows(p,plan_path.parent,audit['files'])
        prior={s.get('sha256') for s in meta['sources'] if s.get('side')=='results'}
        if prior: require(all(s['sha256'] in prior for s in audit['files']),'结果表与审查记录摘要不同')
        counts,checks=assess(p,rows)
        plot=coordinates(p,rows,out)
        audit['genes_sha256']=digest((out/'genes.tsv').read_bytes())
        tsv(out/'assessment.tsv',['basis','metric','observed','published','difference','status','source'],checks)
        audit.update(counts=counts,plot=plot,unique_genes=len(rows))
        report(p,rows,counts,checks,plot,out,meta)
        if checks or plot['volcano'] or plot['ranked']:
            exe=rscript or os.getenv('RSCRIPT') or shutil.which('Rscript')
            require(exe,'未找到 Rscript，已保留表格。安装 R 和 ggplot2、jsonlite 后指定 --rscript 重跑')
            script=Path(__file__).with_name('beginner_plot.R').resolve()
            save(out/'plot.json',dict(plot=plot,counts=counts,n=len(rows)))
            audit['plot_script_sha256']=digest(script.read_bytes())
            env=os.environ.copy()
            if os.name=='nt' and env.get('LC_ALL')=='C.UTF-8':
                for key in ('LC_ALL','LC_CTYPE','LANG'): env.pop(key,None)
            subprocess.run([exe,'--vanilla',str(script)],cwd=out,check=True,env=env)
            for name,needed in [('volcano',plot['volcano']),('ranked',plot['ranked']),('counts',checks)]:
                if needed: require((out/(name+'.png')).stat().st_size>0,'绘图产物缺失')
        audit['status']='completed'
    except Exception as exc:
        audit['error']=str(exc)
        raise
    finally: save(out/'audit.json',audit)
    return audit

if __name__=='__main__':
    parser=argparse.ArgumentParser(description='从作者差异表核对论文数字')
    for k in ('plan','metadata','out'): parser.add_argument('--'+k,type=Path,required=True)
    parser.add_argument('--rscript')
    args=parser.parse_args()
    try:
        run(args.plan,args.metadata,args.out,args.rscript)
        print('核对完成',args.out/'report.md')
    except Exception as exc:
        sys.exit('已停止，请使用新的输出目录并检查输入：'+str(exc))
