"""Plant BioMart/KEGG adapter. No network unless --fetch is explicitly requested."""
import argparse,csv,datetime,functools,hashlib,json,pathlib,re,sqlite3,tarfile,time,urllib.parse
from collections import defaultdict,Counter
from pathlib import Path

def check(c,s):
    if not c: raise ValueError(s)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def write(f,cols,rows):
    with f.open('x',encoding='utf8',newline='') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n')
        w.writerow(cols)
        w.writerows(rows)
def save(f,d): f.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')
def mart(dataset,fields):
    x='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="plants_mart" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6"><Dataset name="'+dataset+'" interface="default">'+''.join('<Attribute name="'+f+'" />' for f in ['ensembl_gene_id']+fields)+'</Dataset></Query>'
    return 'https://plants.ensembl.org/biomart/martservice?query='+urllib.parse.quote(x)
def build(cache,dest,fetch,project,dataset,code):
    study=json.loads((project/'assessment.json').read_text('utf8'))
    check(study.get('id_system')=='Ensembl Plants gene','BioMart 构建器仅输出 Ensembl Plants gene，不可将其他 ID 直接改名。')
    species=study['species']
    genome=study['reference']['analysis']
    check(re.fullmatch('[a-z0-9_]+',dataset) and re.fullmatch('[a-z]{3,5}',code),'invalid organism')
    urls={'martgo':mart(dataset,['go_id','namespace_1003','name_1006']),'martid':mart(dataset,['entrezgene_id']),'martds':'https://plants.ensembl.org/biomart/martservice?type=datasets&mart=plants_mart',
          'go.tar.gz':'https://bioconductor.org/packages/3.24/data/annotation/src/contrib/GO.db_3.24.0.tar.gz'}
    for k,route in [('info','info/'+code+''),('release','info/pathway'),('path','link/pathway/'+code+''),('names','list/pathway/'+code+''),('geneid','conv/ncbi-geneid/'+code+'')]:
        urls[k]='https://rest.kegg.jp/'+route
    if fetch:
        import requests
        cache.mkdir(parents=True,exist_ok=False)
        for key,url in urls.items():
            r=requests.get(url,timeout=150)
            r.raise_for_status()
            (cache/key).write_bytes(r.content)
            time.sleep(.6)
    dest.mkdir(parents=True,exist_ok=False)
    provenance={k:dict(url=u,sha256=sha(cache/k),local_timestamp_utc=datetime.datetime.fromtimestamp(
        (cache/k).stat().st_mtime,datetime.timezone.utc).isoformat()) for k,u in urls.items()}
    ref=project/'annotation/sources.json'
    if ref.exists():
        expected=json.loads(ref.read_text('utf8'))
        for k,v in provenance.items():
            check(v['sha256']==expected[k]['sha256'],f'快照已变化 {k}。请另建明确版本的案例，禁止沿用旧标签')
    save(dest/'sources.json',provenance)
    release,=[line.split('\t') for line in (cache/'martds').read_text('utf8').splitlines() if '\t'+dataset+'\t' in line]
    check(release[4]==genome and species in release[2] and species in (cache/'info').read_text('utf8'),'wrong organism or assembly')
    def lines(key):
        with (cache/key).open(encoding='utf8') as f:
            yield from csv.reader(f,delimiter='\t',quoting=csv.QUOTE_NONE)
    raw={r[0] for r in csv.reader((project/'counts.tsv').open(),delimiter='\t') if r[0]!='gene_id'}
    with tarfile.open(cache/'go.tar.gz') as z:
        (dest/'go.sqlite').write_bytes(z.extractfile('GO.db/inst/extdata/GO.sqlite').read())
    db=sqlite3.connect(dest/'go.sqlite')
    meta=dict(db.execute('select name,value from metadata'))
    by={i:(go,name,branch) for i,go,name,branch in db.execute('select _id,go_id,term,ontology from go_term')}
    idx={v[0]:k for k,v in by.items()}
    edges=defaultdict(set)
    for branch in ('bp','cc','mf'):
        for i,j,rel in db.execute('select * from go_'+branch+'_parents'):
            if rel in ('is_a','part of'):edges[i].add(j)
    db.close()
    @functools.lru_cache(None)
    def ancestors(i):
        return {i}.union(*(ancestors(x) for x in edges[i]))
    go=defaultdict(set)
    unknown=Counter()
    rows=lines('martgo');next(rows)
    for gene,key,cat,name in rows:
        if key and key not in idx:unknown[key]+=1
        if key in idx:go[gene].update(ancestors(idx[key]))
        else:go[gene]
    extra=set(go)-raw
    missing=raw-set(go)
    check(raw & set(go),"no matching IDs")
    write(dest/'unmatched.tsv',['gene_id','only_in'],[(g,"counts") for g in sorted(missing)]+[(g,"BioMart") for g in sorted(extra)])
    print("Unmatched input / BioMart",len(missing),len(extra))
    roots={'GO:0008150','GO:0003674','GO:0005575'}
    write(dest/'dropped_go.tsv',['id','links'],sorted(unknown.items()))
    header=['term_id','gene_id','domain','term_name']
    write(dest/'GO.tsv',header,((by[i][0],g,by[i][2],by[i][1]) for g in sorted(go) for i in sorted(go[g])
          if by[i][0] not in roots and by[i][2] in ('BP','MF','CC')))
    ids=defaultdict(set)
    rev=defaultdict(set)
    rows=lines('martid');next(rows)
    for g,n in rows:
        ids[g]
        if n:ids[g].add(n);rev[n].add(g)
    check(set(ids)==set(go),'BioMart snapshots differ')
    conv=defaultdict(set);back=defaultdict(set)
    for item,n in lines('geneid'):
        n=n.removeprefix('ncbi-geneid:')
        conv[n].add(item);back[item].add(n)
    names=dict(lines('names'))
    paths=defaultdict(set)
    for item,k in lines('path'):
        k=k.removeprefix('path:')
        check(k in names and k.startswith(code),'unknown KEGG path')
        paths[item].add(k)
    keep={}
    mapping=[]
    for g,nums in sorted(ids.items()):
        n=next(iter(nums)) if len(nums)==1 else None
        kk=conv[n] if n else set()
        item=next(iter(kk)) if len(kk)==1 else None
        if not nums:reason='no_ncbi'
        elif not n or len(rev[n])>1:reason='ambiguous_ncbi'
        elif not kk:reason='no_kegg'
        elif not item or len(back[item])>1:reason='ambiguous_kegg'
        elif not paths[item]:reason='no_pathway'
        else:reason='mapped';keep[g]=item
        mapping.append((g,';'.join(sorted(nums)),';'.join(sorted(kk)),reason))
    write(dest/'id_crosswalk.tsv',['gene_id','ncbi','kegg','status'],mapping)
    write(dest/'KEGG.tsv',header,((k,g,'PATHWAY',names[k]) for g,item in keep.items() for k in sorted(paths[item])))
    print('GO',meta['GOSOURCEDATE'],len(unknown),'unresolved term IDs; KEGG',Counter(r[-1] for r in mapping))
    shared=dict(species=species,id_type=study['id_system'],annotation_release=dataset+' '+genome+' BioMart '+release[-1],
                min_size=10,max_size=500,alpha=0.05,correction='BH',background='tested',source_manifest='sources.json')
    for kind in ['GO','KEGG']:
        file=kind+'.tsv'
        version=('GO.db 3.24.0 '+meta['GOSOURCEDATE']+' is_a+part of; no roots' if kind=='GO' else
            'KEGG '+code+' PATHWAY snapshot '+(cache/'release').read_text('utf8').splitlines()[2].strip()+'; 1:1 NCBI conversion only')
        save(dest/(kind+'.json'),dict(shared,database=kind,version=version,term2gene=file,sha256=sha(dest/file),
                                     **({'organism_code':code} if kind=='KEGG' else {})))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('cache',type=Path);p.add_argument('out',type=Path);p.add_argument('--fetch',action='store_true')
    p.add_argument("project",type=Path);p.add_argument("dataset");p.add_argument("code")
    a=p.parse_args()
    build(a.cache,a.out,a.fetch,a.project,a.dataset,a.code)
