"""Evidence-first paper review. No expression or read downloads."""
import argparse, csv, hashlib, io, json, re, sys, zipfile
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlparse, urlencode, unquote
from lxml import etree, html
import requests

KEYS = dict(zip(
    "title doi year species scientific_name tissue stage treatment control experimental biological_replicates technical_replicates sample_count sample_ids platform library layout genome annotation software differential_method filtering significance correction enrichment_database background public_data supplements figures library_count".split(),
    "标题 DOI 年份 物种 学名 组织 发育阶段 处理 对照组 实验组 生物学重复 技术重复 样本数 样本编号 平台 文库类型 读段布局 参考基因组 注释版本 软件及版本 差异分析方法 过滤条件 显著性阈值 校正方法 富集数据库 背景基因集 公开数据 补充材料 候选图表 文库数".split()))
ALIASES = {v:k for k,v in KEYS.items()}
MULTI = set("software public_data supplements figures sample_ids".split())
ACC = r"\b(?:GS[EM]|PRJ(?:NA|EB|DB)|[SED]R[APRSX])\d+\b"
DOI = r"10\.\d{4,9}/[-._;()/:\w]+"
LIMIT = 12*1024**2
RULES = {
 'library_count':r'\b\d+ (?:[\w-]+ ){0,3}libraries\b|\d+个文库',
 'scientific_name':r'\b(?:Arabidopsis thaliana|Oryza sativa|Zea mays|Glycine max|Triticum aestivum|Solanum lycopersicum|Nicotiana tabacum)\b',
 'species':r'\b(?:maize|rice|wheat|soybean|Arabidopsis|tomato|cotton)\b|拟南芥|玉米|水稻',
 'tissue':r'\b(?:roots?|leaves|leaf|stem|pollen|seedlings?|seeds?|flowers?|anthers?)\b|根系|叶片|花粉',
 'stage':r'\b(?:\d+[- ](?:days?|weeks?)[- ]old|developmental stages?|bicellular|tricellular|uninucleate|microspore)\b|发育阶段',
 'treatment':r'treat(?:ed|ment)|exposed to|胁迫|处理组',
 'control':r'\b(?:controls?|mock|wild.type)\b|对照组',
 'experimental':r'\b(?:mutant|treated|experimental group)\b|实验组',
 'biological_replicates':r'(?:\d+|two|three|four|five|six)\s+(?:independent )?biological replicates?|\d+\s*个?生物学重复',
 'technical_replicates':r'(?:\d+|two|three|four|five|six)\s+technical replicates?|\d+\s*个?技术重复',
 'sample_count':r'(?:\d+|six|nine|twelve|eight)\s+(?:RNA[- ]seq )?samples?|\d+\s*个样本',
 'sample_ids':r'\b(?:GSM|SAM[NED][A-Z]?)\d+\b',
 'platform':r'(?:Illumina |NovaSeq|HiSeq|NextSeq|MGISEQ)[\w -]{0,25}',
 'library':r'library (?:construction|preparation)|poly\(A\)|strand.specific|建库',
 'layout':r'(?:single|paired)[ -]end|单端测序|双端测序',
 'genome':r'reference genome|TAIR\d+|IRGSP[-\d.]+|参考基因组',
 'annotation':r'annotation (?:release|version|file)|Araport\d+|注释版本',
 'software':r'\b(?:fastp|DESeq2?|edgeR|STAR|HISAT2|Salmon|limma|featureCounts|StringTie|TopHat2?|clusterProfiler|Trimmomatic|FastQC|Bowtie2)(?:\s*[, (]*\s*(?:version|v\.?)?\s*\d+(?:\.\d+)+)?\b',
 'differential_method':r'DESeq2?|edgeR|limma|differential expression analysis|差异表达分析',
 'filtering':r'filter(?:ing|ed out)|low.expression|low.count|过滤',
 'significance':r'FDR|adjusted p|p[- ]?value|fold.change|log2FC|显著性阈值',
 'correction':r'Benjamini.{1,5}Hochberg|Bonferroni|multiple testing|多重校正',
 'enrichment_database':r'Gene Ontology|KEGG|GO enrichment|MapMan',
 'background':r'background (?:set|gene|list)|gene universe|背景基因',
 'public_data':ACC, 'supplements':r'supplement(?:ary|al) (?:material|file|table|data)|补充表',
 'figures':r'^(?:Fig(?:ure)?\.?|Table|图|表)\s*S?\d+'
}
SHORT = set("species scientific_name software layout sample_ids public_data biological_replicates technical_replicates sample_count tissue".split())
COLS = "sample_id accession condition bio_rep tech_rep run".split()
EXTRA = "scientific_name library_layout instrument_model library_strategy sample_title".split()
def clean(x):
    return ' '.join(str('' if x is None else x).split())

def norm(x):
    return clean(x).casefold()

class Review:
    def __init__(self):
        self.ev = defaultdict(list)
        self.rows, self.issues, self.inputs, self.checks = [], [], [], []
        self.assets = defaultdict(list)
        self.bad = set()

    def add(self,k,v,loc,status='verified'):
        v=clean(v)
        if k not in KEYS or norm(v) in ('','na','n/a','null','unknown','未知'): return
        rec=dict(value=v,source=loc,status=status)
        if k in ('sample_ids','public_data') or rec not in self.ev[k]: self.ev[k].append(rec)

    def scan(self,s,loc):
        s=clean(s)
        if not s: return
        if re.search(r'published|copyright|发表年份|出版年|©',s,re.I):
            for year in re.findall(r'\b(?:19|20)\d{2}\b',s):
                self.add('year',year,loc,'inferred')
        pair=re.fullmatch(r'([^:：]{1,40})[:：]\s*(.+)',s)
        if pair:
            k=ALIASES.get(pair[1],norm(pair[1]).replace(' ','_'))
            if k in KEYS:
                self.add(k,pair[2],loc,'inferred' if ' p.' in loc or '/article/' in loc else 'verified')
                return
        for m in re.finditer(DOI,s,re.I):
            if any(e['status']=='verified' for e in self.ev['doi']): break
            self.add('doi',m[0].rstrip('.,;)'),loc,'inferred')
        for k,pat in RULES.items():
            for m in re.finditer(pat,s,re.I):
                if len(self.ev[k])>=50: break
                val=m[0] if k in SHORT else s[max(0,m.start()-70):m.end()+95]
                if not any(e['value']==val for e in self.ev[k]):
                    self.add(k,val,loc,'inferred')
                if k not in SHORT: break

    def row(self,d,side,loc):
        row={k:clean(d.get(k)) for k in COLS}
        if not any(row.values()): return
        row.update({k:clean(d.get(k)) for k in EXTRA})
        row.update(side=side,source=loc)
        if len(self.rows)>=5000: raise ValueError('样本表超过 5000 条，请先拆分')
        self.rows.append(row)
        self.add('sample_ids',row['sample_id'] or row['accession'],loc)
        if row['sample_id']: self.add('sample_ids',row['accession'],loc)

    def table(self,rows,loc,side):
        head=[norm(x) for x in next(rows,[])]
        if not head: return
        if len(head)!=len(set(head)): raise ValueError('重复表头')
        for i,vals in enumerate(rows,2):
            if i>20001: raise ValueError('超过元数据行数上限')
            d=dict(zip(head,map(clean,vals)))
            src=loc+f' row {i}'
            if 'field' in d and 'value' in d:
                k=ALIASES.get(d['field'],d['field'])
                state=d.get('status') or 'inferred'
                if state not in ('verified','inferred') or k not in KEYS: raise ValueError('未知字段或证据类型')
                self.add(k,d['value'],src+' '+d.get('source',''),state if d.get('source') else 'inferred')
            elif 'sample_accession' in d and 'run_accession' in d:
                self.ena(d,src)
            elif 'sample_id' in d:
                self.row(d,side,src)
            else:
                for key,v in d.items():
                    if key in KEYS: self.add(key,v,src)
                    elif v: self.scan(v,src+' '+key)

    def ena(self,d,src):
        self.row(dict(sample_id=d.get('sample_alias') or d.get('sample_title'),
                      accession=d['sample_accession'],run=d['run_accession'],
                      condition=d.get('condition'),bio_rep=d.get('bio_rep'),tech_rep=d.get('tech_rep'),
                      **{k:d.get(k) for k in EXTRA}),'database',src)
        for k,c in [('scientific_name','scientific_name'),('layout','library_layout'),
                    ('platform','instrument_model'),('library','library_strategy')]:
            self.add(k,d.get(c),src)
        if d.get('fastq_ftp') and norm(d.get('library_strategy'))=='rna-seq':
            self.assets['raw'].append(src)
        self.add('public_data',d['run_accession'],src)

    def parse(self,b,loc,ext,side='paper'):
        self.inputs.append(dict(source=loc,sha256=hashlib.sha256(b).hexdigest(),size=len(b),side=side))
        if ext in ('tsv','csv'):
            self.table(csv.reader(io.StringIO(b.decode('utf-8-sig')),delimiter='\t' if ext=='tsv' else ','),loc,side)
        elif ext=='xlsx':
            import openpyxl
            if sum(x.file_size for x in zipfile.ZipFile(io.BytesIO(b)).infolist())>4*LIMIT:
                raise ValueError('工作簿解压后过大')
            book=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True,keep_links=False)
            for sheet in book:
                if (sheet.max_column or 0)>500: raise ValueError('列数超过限制')
                self.table(sheet.values,loc+' '+sheet.title,side)
            book.close()
        elif ext=='pdf':
            import pdfplumber
            with pdfplumber.open(io.BytesIO(b)) as pdf:
                for i,p in enumerate(pdf.pages,1):
                    s=p.extract_text() or ''
                    if not s: self.issues.append(f'{loc} p.{i} 无文本层，请人工核对或提供 OCR')
                    for j,line in enumerate(s.splitlines(),1):
                        if i==1 and j==1: self.add('title',line,loc+' p.1 L1','inferred')
                        self.scan(line,f'{loc} p.{i} L{j}')
        elif ext in ('xml','html','htm'):
            xml=ext=='xml'
            t=etree.fromstring(b,etree.XMLParser(resolve_entities=False,no_network=True)) if xml else html.fromstring(b)
            paths={'title':'//article-meta/title-group/article-title','doi':'//article-meta/article-id[@pub-id-type="doi"]','year':'//article-meta/pub-date/year'}
            for k,path in paths.items():
                if xml:
                    for x in t.xpath(path): self.add(k,''.join(x.itertext()),loc+' '+path)
                else:
                    tag='citation_'+('publication_date' if k=='year' else k)
                    for v in t.xpath('//meta[@name="'+tag+'"]/@content'):
                        self.add(k,v[:4] if k=='year' else v,loc+' '+tag)
            for x in t.xpath('//ref-list|//script|//style|//nav|//footer'):
                x.getparent().remove(x)
            for x in t.xpath('//supplementary-material//media'):
                self.add('supplements',x.get('{http://www.w3.org/1999/xlink}href'),loc+' '+t.getroottree().getpath(x))
            for x in t.xpath('//fig|//table-wrap|//supplementary-material|//figure'):
                k='supplements' if x.tag=='supplementary-material' else 'figures'
                label=clean(' '.join(x.itertext()))[:220]
                self.add(k,label,loc+' '+t.getroottree().getpath(x),'inferred')
            for x in t.xpath('//body//p|//abstract//p|//back//p|//sec/title'):
                self.scan(' '.join(x.itertext()),loc+' '+t.getroottree().getpath(x))
        elif ext=='soft':
            self.geo(b.decode('utf-8-sig'),loc)
        elif ext in ('txt','md'):
            for i,line in enumerate(b.decode('utf-8-sig').splitlines(),1):
                self.scan(line,loc+f' L{i}')
        else: raise ValueError('不支持的材料格式')

    def geo(self,s,loc):
        d={}
        for i,line in enumerate(s.splitlines()+['^END'],1):
            if line.startswith('^'):
                if d: self.row(d,'database',src)
                d={}
                if line.startswith('^SAMPLE'):
                    d={'accession':line.split('=')[-1].strip()}
                    src=f"{loc} L{i} {d['accession']}"
            key,_,v=line.partition(' = ')
            pos=f'{loc} L{i}'
            if key=='!Series_sample_id': self.add('sample_ids',v,pos)
            if key=='!Sample_title': d['sample_id']=v
            if key=='!Sample_characteristics_ch1':
                a,_,val=v.partition(': ')
                col={'group':'condition','treatment':'condition','condition':'condition','biological replicate':'bio_rep','technical replicate':'tech_rep'}.get(norm(a))
                if col: d[col]=val
            if key in ('!Series_supplementary_file','!Sample_supplementary_file'):
                self.add('supplements',v,pos)
            if key.endswith('_relation'): self.add('public_data',v,pos)
            if key=='!Sample_organism_ch1':
                d['scientific_name']=v
                self.add('scientific_name',v,pos)
            if key=='!Sample_library_strategy':
                d['library_strategy']=v
                self.add('library',v,pos)
            if key in ('!Series_summary','!Series_overall_design','!Sample_data_processing'): self.scan(v,pos)
        if not self.ev['sample_ids']: self.issues.append('GEO 未返回样本，请核对记录权限或提供 SOFT 文件')

    def remote(self,item):
        item=item.strip()
        base='https://www.ebi.ac.uk/europepmc/webservices/rest/'
        if item.startswith(('https://','http://')):
            u=urlparse(item)
            p=unquote(u.path)
            if u.hostname=='pubmed.ncbi.nlm.nih.gov': item=p.strip('/')
            elif re.search(DOI,p): item=re.search(DOI,p)[0].removesuffix('/full').rstrip('/')
            elif re.search(ACC,item,re.I): item=re.search(ACC,item,re.I)[0]
            elif re.search('PMC[0-9]+',p): item=re.search('PMC[0-9]+',p)[0]
            else:
                if u.scheme!='https' or u.query or u.username or u.port or not re.search(r'\.(org|com|edu|ac\.uk|gov)$',u.hostname or ''):
                    raise ValueError('请提供公开 HTTPS 论文链接、DOI 或本地文件')
                import socket,ipaddress
                if any(not ipaddress.ip_address(x[4][0]).is_global for x in socket.getaddrinfo(u.hostname,443)):
                    raise ValueError('拒绝非公开地址')
                b=fetch(item,True)
                self.parse(b,item,'pdf' if b.startswith(b'%PDF') else 'html')
                return
        item=re.sub(r'^(?:doi|pmid):\s*','',item,flags=re.I)
        if re.fullmatch(ACC,item,re.I):
            a=item.upper()
            self.add('public_data',a,'用户提供的检索编号','inferred')
            if a.startswith('G'):
                url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+a+'&targ=all&form=text&view=brief'
                self.parse(fetch(url),url,'soft','database')
            else:
                url='https://www.ebi.ac.uk/ena/portal/api/filereport?accession='+a+'&result=read_run&format=tsv&fields=run_accession,sample_accession,sample_alias,sample_title,scientific_name,library_strategy,library_layout,instrument_model,fastq_ftp'
                n=len(self.rows)
                self.parse(fetch(url),url,'tsv','database')
                if len(self.rows)==n: self.issues.append(a+' 无可核对的运行记录')
                else: self.add('public_data',a,url)
            return
        if re.fullmatch(r'PMC\d+',item):
            url=base+item+'/fullTextXML'
            self.parse(fetch(url),url,'xml')
            return
        if item.isdigit(): q=f'EXT_ID:{item} AND SRC:MED'
        elif re.fullmatch(DOI,item): q=f'DOI:"{item}"'
        else: raise ValueError('无法识别公开编号')
        url=base+'search?'+urlencode(dict(query=q,format='json',resultType='core'))
        b=fetch(url)
        self.inputs.append(dict(source=url,sha256=hashlib.sha256(b).hexdigest(),size=len(b)))
        hits=json.loads(b)['resultList']['result']
        hits=[x for x in hits if (x.get('pmid')==item if item.isdigit() else norm(x.get('doi'))==norm(item))]
        if len(hits)!=1: raise ValueError('文献匹配不唯一或无结果')
        rec=hits[0]
        for k,key in [('title','title'),('year','pubYear'),('doi','doi')]:
            self.add(k,re.sub('<[^>]+>','',rec.get(key,'') or ''),url+' '+key)
        if rec.get('pmcid'): self.remote(rec['pmcid'])
        else:
            self.scan(rec.get('abstractText','') or '',url+' abstract')
            self.issues.append('无开放全文，请提供论文原文')

    def audit(self):
        paper,db=([r for r in self.rows if r['side']==side] for side in ('paper','database'))
        def compare(k,a,b,src):
            if not a or not b: return
            ok=norm(a)==norm(b)
            self.checks.append(dict(field=k,left=a,right=b,source=src,match=ok))
            if not ok:
                self.bad.add(k)
                self.issues.append(f'{k} 不一致 {a} / {b}，见 {src}')
        for side in (paper,db):
            seen={}
            for r in side:
                for key in ('accession','sample_id','run'):
                    if not r[key]: continue
                    old=seen.setdefault((key,r[key]),r)
                    if old is r: continue
                    for col in ('sample_id','accession','condition','bio_rep')+ (('tech_rep',) if key=='run' else ()):
                        compare(col,old[col],r[col],old['source']+' vs '+r['source'])
        ids={r['accession'] for r in db if r['accession']}
        if (paper or db) and (not paper or not db):
            self.issues.append('缺少论文样本表或数据库样本表，无法逐样本交叉核对')
        if db:
            self.add('sample_count',len(ids) if ids else None,'数据库唯一 accession 数，见 sample_manifest.tsv','inferred')
            if any(r['run'] for r in db) and len(ids)<len(db):
                self.issues.append('同一 accession 对应多条记录，请核对文库、运行与生物学重复')
        for g in ('control','experimental'):
            groups={norm(x['condition']) for x in db if x['condition']}
            for e in self.ev[g]:
                if groups and e['status']=='verified' and norm(e['value']) not in groups:
                    compare(g,e['value'],' / '.join(sorted(groups)),e['source']+' vs 数据库组别')
        if paper and db:
            names={r['sample_id'] for r in paper if r['sample_id']}
            compare('sample_count',str(len(names)) if names else '',str(len(ids)) if ids else '','论文唯一名称 vs 数据库唯一 accession，需确认统计单位')
            for r in paper:
                matches=[x for x in db if any(r[k] and r[k]==x[k] for k in ('sample_id','accession'))]
                if r['run']:
                    if not any(x['run']==r['run'] for x in matches):
                        self.issues.append('运行编号未匹配 '+r['run']+' '+r['source'])
                        self.bad.add('run')
                    matches=[x for x in matches if x['run']==r['run']]
                if not matches: self.issues.append('未匹配 '+r['source'])
                for x in matches:
                    for k in COLS[:-1]:
                        compare(k,r[k],x[k],r['source']+' vs '+x['source'])
            for x in db:
                if not any(any(r[k] and r[k]==x[k] for k in ('sample_id','accession')) for r in paper):
                    self.issues.append('数据库额外记录 '+x['source'])
            for k in COLS[:-1]:
                if any(not x[k] for x in self.rows): self.issues.append(k+' 缺值，不能完整核对')
        for e in self.ev['sample_count'][:]:
            if e['status']=='inferred' and ids and re.match(r'^\d+\s*(?:个样本|samples?)',e['value'],re.I):
                n=re.match(r'\d+',e['value'])[0]
                if n!=str(len(ids)): self.issues.append('正文候选样本数 '+n+' 与数据库编号数不同，须核实范围 '+e['source'])
            if e['status']=='verified' and e['value'].isdigit() and ids:
                compare('sample_count',e['value'],str(len(ids)),e['source']+' vs 数据库唯一 accession，需核实单位')
        for k,col in [('biological_replicates','bio_rep'),('technical_replicates','tech_rep')]:
            for e in self.ev[k]:
                if e['status']=='verified' and e['value'].isdigit():
                    for g in {r['condition'] for r in db if r['condition']}:
                        reps={r[col] for r in db if r['condition']==g}
                        if '' not in reps: compare(k,e['value'],str(len(reps)),e['source']+' vs '+g+' 组编号数')
        for c in self.checks:
            if not c['match'] and c['field'] in KEYS:
                self.add(c['field'],c['right'],c['source'],'inferred')
        self.stats=dict(paper_rows=len(paper),database_rows=len(db),unique_accessions=len(ids),
                        unique_runs=len({r['run'] for r in db if r['run']}))
        mapping={'sample_id':'sample_ids','accession':'sample_ids','condition':'treatment','bio_rep':'biological_replicates','tech_rep':'technical_replicates','run':'public_data'}
        for key in list(self.bad):
            if key in mapping:
                target=mapping[key]
                self.bad.add(target)
                for r in self.rows: self.add(target,r[key],r['source'])
        self.fields={}
        for k in KEYS:
            ev=self.ev[k]
            vals={norm(x['value']).rstrip('.') if k=='title' else norm(x['value']) for x in ev if x['status']=='verified'}
            if k in ('scientific_name','layout','platform') and len(vals)>1 and all(
                    ' row ' in x['source'] for x in ev if x['status']=='verified'):
                self.issues.append(KEYS[k]+' 有多个取值，请按子实验拆分：'+' / '.join(sorted(vals)))
                vals={'multiple'}
            if len(vals)>1 and k not in MULTI: self.bad.add(k)
            status='conflicting' if k in self.bad else 'verified' if vals else 'inferred' if ev else 'missing'
            self.fields[k]=dict(status=status,evidence=ev,search_scope=[] if ev else [x['source'] for x in self.inputs])
        if self.bad or (self.issues and (self.rows or self.assets or self.inputs)) or (self.assets and not self.ready()):
            self.level='需要人工确认'
        elif self.assets.get('raw'): self.level='可以从原始数据开始复现'
        elif self.assets.get('counts'): self.level='可以从计数矩阵开始复现'
        elif self.assets.get('results'): self.level='仅能进行部分结果复现'
        elif self.ev['public_data'] or self.ev['supplements']: self.level='需要人工确认'
        else: self.level='数据不足'

    def ready(self):
        if not self.assets.get('raw') and not self.assets.get('counts'): return True
        if self.assets.get('raw') and len(self.assets['raw'])!=self.stats['database_rows']: return False
        return all(self.fields[k]['status']=='verified' for k in ('control','experimental','biological_replicates','scientific_name')) and bool(self.rows)

    def write(self,out):
        self.audit()
        out.mkdir(parents=True,exist_ok=False)
        def save(name,s): (out/name).write_text(s+'\n',encoding='utf-8')
        save('paper_metadata.json',json.dumps(dict(schema_version=1,created=datetime.now(timezone.utc).isoformat(),
            sources=self.inputs,fields=self.fields,summary=self.stats,checks=self.checks,issues=self.issues,
            feasibility=self.level,assets=self.assets,samples=self.rows),ensure_ascii=False,indent=2))
        with (out/'sample_manifest.tsv').open('x',encoding='utf-8-sig',newline='') as stream:
            writer=csv.writer(stream,delimiter='\t')
            keys=['side']+COLS+EXTRA+['source']
            writer.writerow(keys+['status'])
            for row in self.rows:
                conflict=any(not c['match'] and row['source'] in c['source'].split(' vs ') for c in self.checks)
                status='conflicting' if conflict else 'missing' if any(not row[k] for k in COLS[:-1]) else 'verified'
                writer.writerow([safe(row[k]) for k in keys]+[status])
        summary=['# 论文复现前审查','',self.level,'','verified 表示来源明确记载，仍需核实研究范围。inferred 仅为线索。conflicting 也可能来自不同子实验。','',
                 '论文样本行 {paper_rows}，数据库记录 {database_rows}，不同样本 accession {unique_accessions}，不同运行 {unique_runs}。'.format(**self.stats)]
        todo=['# 待确认清单','','先核对统计单位及样本对应，再确认比较方向和方法。','']
        todo.extend('- '+md(x) for x in self.issues)
        for k,f in self.fields.items():
            state=f['status']
            summary+=['',f"## {KEYS[k]} · {state}",'']
            if state!='verified': todo.append(f"- {KEYS[k]} ({state})，请查原文方法、图注或样本记录。")
            ev=sorted(f['evidence'],key=lambda e:e['status']!='verified')
            preview=list({x['value']:x for x in reversed(ev)}.values())[::-1]
            for x in preview[:4]:
                summary.append(f"- {x['status']} · {md(x['value'])} — {md(x['source'])}")
            if not ev: summary.append('当前来源未找到记录。')
            if len(ev)>len(preview[:4]): summary.append(f'共 {len(ev)} 条记录，详见 JSON 的 {k}。')
        plan=['# 复现规划','',self.level,'','本次仅审查证据，未执行分析。','',
              '1. 对照样本清单两侧的编号、组别及重复，先排除混合物种与多次测序。','2. 锁定目标图、实验组相对对照组的方向、软件和原文阈值。不能为追求吻合而调整阈值。']
        for k,txt in [('raw','Advanced 仅规划。检查参考版本、读段布局、资源及每个样本的公开文件。'),
                      ('counts','Standard 候选。确认原始整数计数与样本列、实验设计后再进入质控。'),
                      ('results','Beginner 候选。检查作者表范围与列义后重绘，无法证明统计流程已复现。')]:
            if self.assets.get(k): plan.append('- '+txt+' 来源见 JSON assets.'+k)
        if not any(self.assets.values()): plan.append('请补充能核实类型的公开数据记录或作者表。')
        if self.ev['library_count']:
            plan.append('文库数量线索见 paper_summary.md。文库、样本编号与测序运行是不同单位，不能直接比较数量。')
        if self.issues: plan.extend(['','## 优先解决']+['- '+md(x) for x in self.issues[:6]])
        plan+=['','## 待核对的图表','','以下仅为定位线索，逐项确认底层数据和绘图参数。']
        for e in self.ev['figures']:
            s=e['value']
            if re.search('differential|volcano|DEGs|差异',s,re.I): hint='核对差异表与比较方向，热图另需表达矩阵'
            elif re.search('PCA|cluster|heatmap|express|RNA.seq|表达',s,re.I): hint='核对表达矩阵、样本分组与变换'
            elif re.search('enrichment|ontology|KEGG|富集',s,re.I): hint='核对基因列表、背景及注释版本'
            else: hint='先核实是否属于转录组结果，不保证可重绘'
            plan.append('- '+hint+' · '+md(s)+' — '+md(e['source']))
        if not self.ev['figures']: plan.append('未识别到图表，请提供图号与图注。')
        for name,lines in [('paper_summary',summary),('missing_information',todo),('reproduction_plan',plan)]:
            save(name+'.md','\n'.join(lines))

def safe(v):
    return "'"+v if v.startswith(('=','+','-','@')) else v

def md(v):
    return clean(v).replace('<','&lt;').replace('!','\\!').replace('[','\\[')

def fetch(url,article=False):
    for attempt in range(2):
        try: return fetch_once(url,article)
        except (requests.Timeout,requests.ConnectionError):
            if attempt: raise

def fetch_once(url,article=False):
    if re.search(r'\.(?:gz|zip|bam|cram|sra|fastq|fq|tar)(?:$|[?#])',url,re.I):
        raise ValueError('拒绝测序文件或压缩包')
    with requests.get(url,stream=True,timeout=(8,40),allow_redirects=False) as r:
        if r.status_code!=200: raise ValueError('HTTP '+str(r.status_code))
        if article and not re.match('text/html|application/pdf',r.headers.get('Content-Type','')):
            raise ValueError('只接受 HTML/PDF 文献')
        if int(r.headers.get('Content-Length',0))>LIMIT: raise ValueError('超过元数据大小限制')
        buf=bytearray()
        for chunk in r.iter_content(32768):
            buf.extend(chunk)
            if len(buf)>LIMIT: raise ValueError('响应超过上限')
        return bytes(buf)

def main():
    p=argparse.ArgumentParser(description='论文复现前审查，不进行表达分析')
    p.add_argument('inputs',nargs='*')
    p.add_argument('--database',action='append',default=[])
    p.add_argument('--online',action='store_true')
    p.add_argument('--out',required=True,type=Path)
    for name in ['counts','results']:
        p.add_argument('--'+name,action='append',default=[])
    a=p.parse_args()
    if a.out.exists() or a.out.is_symlink(): p.error('请使用不存在的新输出目录')
    if not (a.inputs or a.database or a.counts or a.results): p.error('请提供材料')
    review=Review()
    for side,items in [('paper',a.inputs),('database',a.database),('counts',a.counts),('results',a.results)]:
        for item in items:
            try:
                path=Path(item)
                if not item.startswith('http') and path.is_file():
                    if path.stat().st_size>LIMIT: raise ValueError('文件超过 12 MiB 限制')
                    ext=path.suffix.lower()[1:]
                    if side in ('counts','results'):
                        if ext not in ('csv','tsv'): raise ValueError('请提供 CSV/TSV')
                        with path.open(encoding='utf-8-sig',newline='') as f:
                            rows=csv.reader(f,delimiter=',' if ext=='csv' else '\t')
                            h=next(rows)
                            if not next(rows,None) or len(h)<2 or h[0]!='gene_id': raise ValueError('缺少 gene_id 或数据行')
                            if side=='results' and not set(h)&{'log2FC','log2FoldChange','padj','pvalue'}: raise ValueError('缺少可识别的差异列')
                            if side=='counts' and (len(set(h))!=len(h) or set(h[1:])!={x['sample_id'] for x in review.rows if x['side']=='paper'}):
                                raise ValueError('计数列与样本不匹配')
                        review.inputs.append(dict(source=item,side=side,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
                        review.assets[side].append(item+' 用户声明类型，已检查表头，未验证数值')
                        review.add('supplements',path.name,item+' header')
                    else: review.parse(path.read_bytes(),item,ext,side)
                elif a.online and side=='paper': review.remote(item)
                else: raise ValueError('文件不存在，或公开检索未启用 --online')
            except Exception as e:
                review.issues.append(clean(item)+' '+type(e).__name__+' '+clean(e)[:180])
    review.write(a.out)
    print(review.level)
    print(a.out)

if __name__=='__main__':
    main()
