"""Produce an offline teaching page from the run journal."""
import base64,html,json,sys
from pathlib import Path
from classroom import cards

def build(root):
    read=lambda name:json.loads((root/name).read_text('utf8'))
    check=read('status.json')
    if check['execution']!='completed':raise ValueError('仅可从已完成的流程生成课程')
    if not (root/'discovery.json').exists() and check.get('stages')==8:
        raise ValueError('旧版演示记录请使用配套的归档版本')
    events={r['stage']:r['detail'] for r in map(json.loads,(root/'events.jsonl').read_text('utf8').splitlines()) if r['status']=='completed'}
    p=read('assessment.json')
    esc=html.escape
    parts=['''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>我的复现课堂</title><style>body{margin:auto;max-width:850px;padding:4vw;background:#eef4f1;font:17px/1.7 system-ui;color:#183646;overflow-wrap:anywhere}
section{background:white;border-radius:18px;padding:4%;margin:2em 0}summary{cursor:pointer}a,h2,summary{color:#14675f}
aside{padding:16px;background:#fff2d9}img{max-width:100%}b{color:#14675f}</style><body>MY FIRST RNA-SEQ · 复现课堂''',
        '<h1>'+esc(p['title'])+'</h1>',esc(p['doi']+' · '+p['species']+' · '+' / '.join(p['contrast'])),
        '<aside>'+esc(p['methods_source'])+'</aside>']
    for i,(title,why,files,shape,normal,fix,scope) in enumerate(cards):
        parts.extend([f'<section><h2>{i+1}　{title}</h2>',f'<p>{why}</p><b>输入</b> {files}<br><b>格式</b> {shape}',
                      '<p><b>本次观察</b> '+esc(events[i])+'</p>'])
        name={4:'PCA',5:'volcano',6:'GO',7:'upset'}.get(i)
        if name:
            for img in (root/'reproduction/figures').glob('*_'+name+'.png'):
                parts.append('<img alt="'+name+'" src="data:image/png;base64,'+base64.b64encode(img.read_bytes()).decode()+'">')
        parts.append(f'<details><summary>如何判断，遇到异常怎么办？</summary>{normal} {fix}</details><p><b>能说什么？</b> {scope}</p></section>')
    parts.append('<a href="reproduction/reproduction_report.html">阅读逐项判定与完整图集</a></body></html>')
    with (root/'lesson.html').open('x',encoding='utf8') as f:f.write('\n'.join(parts))
if __name__=='__main__':build(Path(sys.argv[1]))
