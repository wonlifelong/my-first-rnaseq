"""Public OA record and supplementary tables. No arbitrary publisher URL fetches."""
import hashlib,json,re,zipfile,csv,io,contextlib,itertools
from urllib.parse import urlsplit,unquote,quote,urlencode,parse_qs
from pathlib import Path
from lxml import etree
import requests
MiB=1024**2
S3='https://pmc-oa-opendata.s3.amazonaws.com/'
EPMC='https://www.ebi.ac.uk/europepmc/webservices/rest/'
TYPES={'.csv','.tsv','.txt','.xls','.xlsx'}
ANNOTATIONS={'.gtf','.gff','.gff3'}
def require(ok,reason):
    if not ok:raise ValueError(reason)
def sha(p):
    with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def save(f,data):
    with f.open('x',encoding='utf8') as h:json.dump(data,h,ensure_ascii=False,indent=2)
def parse_id(value):
    value=value.strip()
    if value.startswith(('https://','http://')):
        u=urlsplit(value)
        path=unquote(u.path)
        if u.hostname=='pubmed.ncbi.nlm.nih.gov':value=path.strip('/')
        elif u.hostname in ('pmc.ncbi.nlm.nih.gov','www.ncbi.nlm.nih.gov','europepmc.org') and re.search(r'PMC\d+',path,re.I):
            value=re.search(r'PMC\d+',path,re.I)[0]
        elif u.hostname=='europepmc.org' and re.fullmatch('/article/MED/[0-9]+/?',path):value=path.strip('/').split('/')[-1]
        elif re.search(r'10\.\d{4,9}/',path):
            value=re.sub(r'/(full|abstract|pdf|fulltext)/?$','',path[re.search(r'10\.\d{4,9}/',path).start():].rstrip('/'))
        elif parse_qs(u.query).get('id',[''])[0].startswith('10.'):
            value=parse_qs(u.query)['id'][0]
        elif u.scheme=='https' and u.hostname in {'academic.oup.com','www.mdpi.com','www.nature.com','www.sciencedirect.com','link.springer.com','onlinelibrary.wiley.com'}:
            require(not u.username and not u.password and not u.port and not u.query,'仅支持无凭据的公开论文链接')
            from lxml import html
            with requests.get(value,timeout=(8,25),stream=True,allow_redirects=False) as r:
                require(r.status_code==200,'出版商页面不可读，请使用 DOI 或 PMID')
                data=bytearray()
                for c in r.iter_content(32768):
                    data.extend(c)
                    if len(data)>=2*MiB:break
            matches=set(html.fromstring(bytes(data)).xpath('//meta[@name="citation_doi" or @name="dc.identifier"]/@content'))
            hits={x for x in matches if x.startswith('10.')}
            require(len(hits)==1,'出版页未给出唯一 DOI，请直接提供编号')
            value=hits.pop()
        else:
            # Resolve canonical links via Europe PMC's indexed external identifiers.
            raise ValueError("链接中未找到公开编号。请提供 DOI、PMID 或 PMC 链接")
    value=re.sub(r'^(?:doi|pmid):\s*','',value,flags=re.I)
    if re.fullmatch(r'PMC\d+(?:\.\d+)?',value,re.I):return 'pmc',value.upper()
    if re.fullmatch('[0-9]{1,10}',value):return 'pmid',value
    require(re.fullmatch(r'10\.\d{4,9}/[^\s"<>?#]+',value),'无法识别 DOI、PMID 或 PMC')
    return 'doi',value.lower()

def fetch(url,limit):
    require(url.startswith((EPMC,S3)),'仅允许 Europe PMC 与 PMC OA')
    with requests.get(url,stream=True,allow_redirects=False,timeout=(10,50)) as r:
        r.raise_for_status()
        require(r.status_code==200 and int(r.headers.get("Content-Length",0))<=limit,'重定向、超限或无权访问')
        b=bytearray()
        for c in r.iter_content(65536):
            require(len(b)+len(c)<=limit,'公开文件超过大小限制')
            b.extend(c)
        return bytes(b)

def resolve(value):
    kind,item=parse_id(value)
    if kind=='pmc':return item,None
    query='DOI:"'+item+'"' if kind=='doi' else 'EXT_ID:'+item+' AND SRC:MED'
    url=EPMC+'search?'+urlencode(dict(query=query,format='json'))
    records=json.loads(fetch(url,2*MiB))['resultList']['result']
    hits={x['pmcid'] for x in records if str(x.get(kind,'')).lower()==item and x.get('pmcid')}
    require(len(hits)==1,'未取得唯一 PMC 开放全文。请补充 PMC 链接或使用本地材料')
    return hits.pop(),url

def xml(b):
    return etree.fromstring(b,etree.XMLParser(resolve_entities=False,no_network=True,load_dtd=False))
def store(folder,name,b):
    with (folder/name).open('xb') as h:h.write(b)
    return dict(file='source/'+name,sha256=sha(folder/name),size=len(b))

def download(value,out):
    src=out/'source'
    src.mkdir()
    if __package__:from .providers import plos,publisher_links
    else:from providers import plos,publisher_links
    warning=None
    try:
        direct=plos(value,out)
        if direct:return direct
    except (ValueError,requests.RequestException,etree.XMLSyntaxError) as e:
        warning='PLOS '+type(e).__name__
    pmc,lookup=resolve(value)
    require(re.fullmatch(r'PMC\d+(\.\d+)?',pmc),'PMC 返回编号不合法')
    base=pmc.split('.')[0]
    version=pmc if '.' in pmc else base+'.1'
    locations=[S3+version+'/'+version+'.xml',EPMC+base+'/fullTextXML']
    errors=[warning] if warning else []
    for url in locations:
        try:
            b=fetch(url,12*MiB)
            root=xml(b)
            ids={i.get('pub-id-type'):i.text for i in root.xpath('./front/article-meta/article-id')}
            kind,key=parse_id(value)
            require(base in (ids.get('pmcid'), 'PMC'+str(ids.get('pmc'))) and ids.get('doi'),'全文编号不符或 DOI 缺失')
            require(kind=='pmc' or str(ids.get(kind,'')).lower()==key,'输入编号与全文不符')
            version=ids.get('pmcid-ver',version)
            require(re.fullmatch(re.escape(base)+r'\.\d+',version),'版本号不符')
            break
        except (requests.RequestException,ValueError,etree.XMLSyntaxError) as exc:errors.append(str(exc))
    else:raise ValueError('无法取得原文 '+' '.join(errors))
    entry=dict(input=value,lookup=lookup,ids=ids,title=''.join(root.find('.//article-title').itertext()),
               paper=dict(store(src,'article.xml',b),url=url),attachments=[],skipped=errors)
    links=root.xpath('//supplementary-material//@*[local-name()="href"] | //media/@*[local-name()="href"] | //ext-link/@*[local-name()="href"]')
    budget=160*MiB
    for href in dict.fromkeys(links):
        name=unquote(urlsplit(href).path.split('/')[-1])
        ext=Path(name).suffix.lower()
        if ext not in TYPES|ANNOTATIONS|{'.zip','.pdf','.docx'} and not (ext=='.gz' and Path(name[:-3]).suffix.lower() in ANNOTATIONS):continue
        if not name or '/' in name or '\\' in name or re.search(r'fastq|\.fq\b|\.bam\b|\.sra\b|\.cram\b',name,re.I):
            errors.append('跳过读段或异常文件名 '+name)
            continue
        if len(entry['attachments'])+len(errors)>=48 or budget<=0:
            errors.append('达到附件数量或总量上限')
            break
        u=S3+version+'/'+quote(name,safe='')
        try:
            content=fetch(u,min(budget,80*MiB))
            require(content and not content.lstrip().lower().startswith((b'<html',b'<!doctype html')),'意外 HTML 响应')
            budget-=len(content)
            entry['attachments'].append(dict(store(src,f"attachment-{len(entry['attachments'])+1}"+ext,content),url=u,name=name))
        except (requests.RequestException,ValueError) as exc:errors.append(name+' '+str(exc))
    publisher_links(out,entry,root)
    return entry

def bounded(z):
    info=z.infolist()
    require(len(info)<=1500 and sum(i.file_size for i in info)<=384*MiB,'压缩文件解压总量超过限制')
    require(len({i.filename for i in info})==len(info),'压缩包内重名')
    for i in info:
        if i.is_dir():continue
        require(not i.flag_bits&1 and i.file_size<=192*MiB and '..' not in i.filename.replace('\\','/').split('/') and not i.filename.startswith(('/','\\')),'压缩包成员越界或加密')
    return info

@contextlib.contextmanager
def tables(root,spec):
    file=root/spec['file']
    require(file.resolve().is_relative_to((root/'source').resolve()) and sha(file)==spec['sha256'],'来源摘要不符')
    with contextlib.ExitStack() as stack:
        raw=file
        if spec.get('member'):
            archive=stack.enter_context(zipfile.ZipFile(file))
            bounded(archive)
            raw=io.BytesIO(archive.read(spec['member']))
        ext=Path(spec.get('member') or spec['file']).suffix.lower()
        if ext=='.xlsx':
            import openpyxl
            with zipfile.ZipFile(raw) as z:bounded(z)
            book=openpyxl.load_workbook(raw,read_only=True,data_only=True,keep_links=False)
            stack.callback(book.close)
            yield {s.title:s.iter_rows(values_only=True) for s in book if (s.max_column or 0)<=1500}
        elif ext=='.xls':
            import xlrd
            book=xlrd.open_workbook(file_contents=raw.read_bytes() if isinstance(raw,Path) else raw.getvalue(),on_demand=True)
            stack.callback(book.release_resources)
            def vals(s):
                for i in range(s.nrows):yield s.row_values(i)
            yield {s.name:vals(s) for s in book.sheets() if s.ncols<=1500}
        else:
            require(ext in TYPES,'不支持的表格类型')
            data=stack.enter_context(raw.open('rb')) if isinstance(raw,Path) else raw
            h=stack.enter_context(io.TextIOWrapper(data,encoding='utf-8-sig',newline=''))
            yield {'text':csv.reader(h,delimiter=',' if ext=='.csv' else '\t')}

def norm(x):return re.sub(r'[\s_.()/-]','',str(x or '').lower())
def integer(x):return bool(re.fullmatch(r'\d+(?:\.0+)?',str(x)))
def classify(rows,source):
    for j,r in enumerate(rows[:30]):
        names=[norm(v) for v in r]
        def col(keys):return next((i for i,v in enumerate(names) if v in keys),None)
        gene=col({'gene','geneid','ensemblid','locus','ensemblgeneid','geneidentifier','id','基因id','基因编号','agicode','locusid'})
        sample=col({'sample','sampleid','libraryid','samplename','sampleaccession','样本编号','样本id'})
        group=col({'condition','group','treatment','phenotype','libraryname','分组','处理'})
        fc=col({'logfc','log2fc','log2foldchange','log2ratio','lfc'})
        adj=col({'padj','fdr','adjpval','adjustedpvalue','qvalue','adjustedp','qval'})
        fields=dict(header=j+1,columns=[str(x or '') for x in r])
        if sample!=None and group!=None:return dict(fields,kind='metadata',sample=sample,group=group)
        if gene is None and names and not names[0]:gene=0
        if gene is None:continue
        if fc!=None and adj!=None:return dict(fields,kind='differential',gene=gene,fc=fc,adj=adj)
        if fc!=None or adj!=None:continue
        data=[x for x in rows[j+1:] if x and any(v is not None and v!='' for v in x)][:12]
        if len(data)<2:continue
        use=[i for i,v in enumerate(names) if i!=gene and v and v not in {'start','end','length','strand','chr','chromosome','genelength','description','symbol'}]
        if len(use)<2:continue
        series=source+' '+' '.join(str(r[i]) for i in use)
        bad=re.search(r'\b(?:tpm|fpkm|rpkm|cpm|vst|rlog|log2|normali[sz]ed)\b',series.replace('_',' '),re.I)
        if bad or not all(i<len(x) and integer(x[i]) for i in use for x in data):
            return dict(fields,kind='other_expression',reason='标准化标记、非整数或混合列，不能自动按 counts 使用')
        samples=[str(r[i]) for i in use]
        return dict(fields,kind='counts_candidate',gene=gene,use=use,samples=samples,
            inferred_groups=[re.sub(r'(?i)[._ -](?:s|r|rep)?\d+$','',v) for v in samples])
    return dict(kind='unclassified')

def scan(root,entry):
    findings=[]
    for a in entry['attachments']:
        try:
            ext=Path(a['name']).suffix.lower()
            if ext=='.zip':
                with zipfile.ZipFile(root/a['file']) as z:
                    parts=[i.filename for i in bounded(z) if Path(i.filename).suffix.lower() in TYPES and not i.filename.startswith('__MACOSX') and not Path(i.filename).name.startswith('._')]
            else:parts=[None] if ext in TYPES else []
            for member in parts[:80]:
                spec=dict(a,member=member)
                try:
                    with tables(root,spec) as book:
                        for name,rows in book.items():
                            info=classify(list(itertools.islice(rows,45)),str(member or a['name'])+' '+name)
                            findings.append(dict(spec,sheet=name,**info))
                except Exception as e:findings.append(dict(spec,kind='unreadable',reason=str(e)))
        except Exception as e:findings.append(dict(a,kind='unreadable',reason=str(e)))
    for i,x in enumerate(findings):x['index']=i
    return findings
