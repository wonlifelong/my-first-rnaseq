"""Public tabular supplements, bounded transport and archive expansion."""
import io,gzip,re,requests
from urllib.parse import urlsplit,urljoin,quote,unquote
from pathlib import Path
if __package__:from . import public_record as pr
else:import public_record as pr

PLOS={'pone':'plosone','pgen':'plosgenetics','pbio':'plosbiology','ppat':'plospathogens',
      'pmed':'plosmedicine','pntd':'plosntds','pcbi':'ploscompbiol','pclm':'climate','pstr':'sustainabilitytransformation'}
HOSTS={'journals.plos.org','ftp.ncbi.nlm.nih.gov','static-content.springer-cdn.net','media.springernature.com'}
def get(url,limit):
    initial=urlsplit(url).hostname
    for hop in range(4):
        u=urlsplit(url)
        require=pr.require
        require(u.scheme=='https' and not u.username and not u.password and not u.port and
                (u.hostname in HOSTS or (hop and initial=='journals.plos.org' and u.hostname and u.hostname.endswith('.r2.cloudflarestorage.com'))),'不允许的附件来源或跳转')
        with requests.get(url,timeout=(10,45),stream=True,allow_redirects=False) as r:
            if r.is_redirect:
                url=urljoin(url,r.headers['Location'])
                continue
            require(r.status_code==200 and int(r.headers.get('Content-Length',0))<=limit,f'HTTP {r.status_code} 或文件超限')
            data=bytearray()
            for chunk in r.iter_content(65536):
                require(len(data)+len(chunk)<=limit,'超过下载限制')
                data.extend(chunk)
            require(data and not data.lstrip().lower().startswith((b'<!doctype html',b'<html')),'无数据或 HTML 响应')
            return bytes(data)
    raise ValueError('跳转次数超限')

def attach(out,entry,url,name,provider):
    if any(x['url']==url for x in entry['attachments']):return
    ext=Path(name).suffix.lower()
    if ext not in pr.TYPES|pr.ANNOTATIONS|{'.zip','.gz','.pdf'} or re.search(r'fastq|\.fq\b|\.bam\b|\.sra\b|\.cram\b',name,re.I):return
    if ext=='.gz' and Path(name[:-3]).suffix.lower() not in pr.TYPES|pr.ANNOTATIONS:return
    try:
        total=entry['attachments']
        remaining=160*pr.MiB-sum(x['size'] for x in total)
        pr.require(len(total)+len(entry['skipped'])<48 and remaining>0,'附件数量或容量超限')
        data=get(url,min(80*pr.MiB,remaining))
        file=pr.store(out/'source',f'attachment-{len(total)+1}'+ext,data)
        total.append(dict(file,url=url,name=name,provider=provider))
        if ext=='.gz' and Path(name[:-3]).suffix.lower() not in pr.ANNOTATIONS:
            with gzip.GzipFile(fileobj=io.BytesIO(data)) as z:
                plain=z.read(min(96*pr.MiB,remaining-len(data))+1)
                pr.require(len(plain)<=min(96*pr.MiB,remaining-len(data)),'解压超限')
            derived=pr.store(out/'source',f'attachment-{len(total)+1}'+Path(name[:-3]).suffix.lower(),plain)
            total.append(dict(derived,url=url,name=name[:-3],provider=provider,derived_from=file['sha256']))
    except (ValueError,requests.RequestException,OSError,EOFError) as e:
        entry['skipped'].append(name+' '+(str(e) if isinstance(e,ValueError) else type(e).__name__))

def plos(value,out):
    kind,doi=pr.parse_id(value)
    m=re.fullmatch(r'10\.1371/journal\.([a-z]+)\.\d+',doi)
    if kind!='doi' or not m or m[1] not in PLOS:return
    base='https://journals.plos.org/'+PLOS[m[1]]+'/article/'
    url=base+'file?id='+doi+'&type=manuscript'
    b=get(url,12*pr.MiB)
    root=pr.xml(b)
    ids={i.get('pub-id-type'):i.text for i in root.xpath('./front/article-meta/article-id')}
    pr.require(str(ids.get('doi')).lower()==doi,'出版社 DOI 不匹配')
    entry=dict(input=value,lookup=url,ids=ids,title=''.join(root.find('.//article-title').itertext()),
               paper=dict(pr.store(out/'source','article.xml',b),url=url),attachments=[],skipped=[])
    for node in root.xpath('//supplementary-material'):
        sid=node.get('{http://www.w3.org/1999/xlink}href','').removeprefix('info:doi/')
        if not re.fullmatch(re.escape(doi)+r'\.s\d+',sid):continue
        ext=re.search(r'\((xlsx|xls|csv|tsv|txt|zip|pdf|(?:gtf|gff3?)(?:\.gz)?)\)', ''.join(node.itertext()),re.I)
        if ext:attach(out,entry,base+'file?type=supplementary&id='+sid,sid.split('/')[-1]+'.'+ext[1].lower(),'PLOS')
    return entry

def geo_tables(out,entry,key,data):
    pr.require(re.fullmatch(r'GSE\d{3,10}',key),'GSE 格式无效')
    prefix='/geo/series/'+key[:-3]+'nnn/'+key+'/suppl/'
    for link in re.findall(r'^!Series_supplementary_file(?:_\d+)? = (\S+)',data,re.M)[:32]:
        u=urlsplit(link)
        name=unquote(u.path.split('/')[-1])
        if (u.netloc=='ftp.ncbi.nlm.nih.gov' and u.scheme in ('ftp','https') and
            unquote(u.path)==prefix+name and re.fullmatch(r'[\w. +()-]+',name)):
            attach(out,entry,'https://ftp.ncbi.nlm.nih.gov'+prefix+quote(name),name,key)

def publisher_links(out,entry,root):
    """Only publisher-hosted links explicitly marked as supplements in JATS."""
    for link in root.xpath('//supplementary-material//@*[local-name()="href"]')[:48]:
        u=urlsplit(link)
        if u.scheme!='https' or u.netloc not in {'static-content.springer-cdn.net','media.springernature.com'} or u.query:continue
        name=unquote(u.path).split('/')[-1]
        if not any(a['name']==name for a in entry['attachments']):
            attach(out,entry,link,name,'Springer Nature')
