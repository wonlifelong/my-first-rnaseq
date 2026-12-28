"""Exact gene-ID comparison between completed full and author-list Beginner runs."""
import argparse,csv,json
from pathlib import Path
from decimal import Decimal
if __package__:from .beginner import require,tsv,digest,save
else:from beginner import require,tsv,digest,save

def check_scope(p,q):
    for key in ('doi','species','reference','id_system'):
        value=p.get(key)
        require(isinstance(value,str) and value.strip().lower() not in
                ('','?','na','unknown','missing','未知','待确认') and value==q.get(key),
                f'{key} 未核实或不一致')
    require(q.get('complete_significant_list') is True and q.get('scope_source'),
            '作者名单完整性未核实，不计算一致率')
    require(all(p.get('rule',{}).get(k) is not None and p['rule'][k]==q.get('rule',{}).get(k)
                for k in ('prob','p_op','p','fc_op','abs_log2fc')),'名单筛选规则不一致或缺失')

def read(folder,scope):
    audit=json.loads((folder/'audit.json').read_text('utf8'))
    require(audit['status']=='completed','只接受成功完成的运行')
    pb=(folder/'plan.json').read_bytes()
    require(digest(pb)==audit['plan_sha256'] and digest((folder/'genes.tsv').read_bytes())==audit['genes_sha256'],'运行后文件已变化')
    p=json.loads(pb.decode('utf-8-sig'))
    require(p['scope']==scope and p.get('contrast'),'请确认范围与比较方向')
    with (folder/'genes.tsv').open(encoding='utf-8-sig',newline='') as f:
        rows={r['gene_id']:r for r in csv.DictReader(f,delimiter='\t')}
    return p,rows,audit

def compare(full,filtered,out):
    p,a,x=read(full,'full')
    q,b,y=read(filtered,'filtered')
    check_scope(p,q)
    require(b.keys()<=a.keys(),'作者基因超出全量表范围，先核对 ID 和注释版本')
    require(x['metadata_sha256']==y['metadata_sha256'] and p.get('doi')==q.get('doi'),'不是同一审查记录')
    require(all(p['contrast'][k]==q['contrast'][k] for k in ('numerator','denominator')),'比较方向不一致')
    require(p.get('rule') and all(r['authors'] in ('up','down','other') for r in b.values()),'需要全量规则和明确的作者名单')
    out.mkdir(parents=True,exist_ok=False)
    lines=['# 基因名单逐项核对','','按原始基因 ID 精确匹配，不删除后缀。比较全量表按规则选出的集合和作者名单。','',
           '|方向|共同|仅全量表入选|仅作者名单|Jaccard|','|---|---:|---:|---:|---:|']
    result={}
    for k,title in [('up','上调'),('down','下调'),('both','合并')]:
        states={'up','down'} if k=='both' else {k}
        u={i for i in a if a[i]['rules'] in states}
        v={i for i in b if b[i]['authors'] in states}
        score=len(u&v)/len(u|v) if u|v else None
        result[k]=dict(shared=len(u&v),only_full=len(u-v),only_author=len(v-u),jaccard=score)
        lines.append(f'|{title}|{len(u&v)}|{len(u-v)}|{len(v-u)}|'+('未定义' if score is None else f'{score:.4f}')+'|')
    common=[i for i in a.keys() & b.keys() if a[i]['log2fc'] and b[i]['log2fc'] and Decimal(a[i]['log2fc']) and Decimal(b[i]['log2fc'])]
    same=sum((Decimal(a[i]['log2fc'])>0)==(Decimal(b[i]['log2fc'])>0) for i in common)
    absent=len(b.keys()-a.keys())
    result.update(absent=absent,same_sign=same,direction_denominator=len(common))
    lines+=['',f'两张表都有非零效应的 {len(common)} 个基因中，同号 {same} 个。Jaccard 是交集数除以并集数。', '',
            f'作者筛选表中有 {absent} 个基因编号在全量表原始行中不存在。']
    if absent: lines+=['基因范围不完全一致。数量差只能描述现有表格，不能据此认定原分析有误。']
    if p.get('rule')==q.get('rule'):
        fail=sum(r['rules']=='other' and r['authors'] in ('up','down') for r in b.values())
        result['failed_rule']=fail
        lines+=['',f'作者名单中 {fail} 行按该行自身数值未通过固定规则。缺失值不计入此数。']
    keys=sorted(u|v)
    def row(i):
        aa,bb=a.get(i,{}),b.get(i,{})
        membership='shared' if i in u&v else 'only_full' if i in u else 'only_author'
        return [i,membership,aa.get('rules','absent'),bb.get('authors','absent'),bb.get('rules','absent')]+[
            r.get(k,'') for r in (aa,bb) for k in ('table','line','log2fc','padj','pvalue')]
    tsv(out/'membership.tsv',['gene_id','membership','full_rule','author_label','list_rule']+
        [side+'_'+k for side in ('full','list') for k in ('table','line','log2fc','padj','pvalue')],map(row,keys))
    save(out/'comparison.json',result)
    (out/'comparison.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for key in ['full','filtered','out']: ap.add_argument('--'+key,type=Path,required=True)
    compare(**vars(ap.parse_args()))
