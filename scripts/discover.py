"""Opt-in capture of small public records before offline review and locking."""
import json,hashlib
from pathlib import Path
if __package__:from .review import Review
else:from review import Review

def discover(items,out):
    out.mkdir(parents=True,exist_ok=False)
    files={"papers":[],"database_records":[]}
    evidence=[]
    class Capture(Review):
        def parse(self,b,loc,ext,side='paper'):
            if ext not in ('xml','pdf','html','soft','tsv','csv','txt'):raise ValueError('未支持的元数据格式')
            name=f'record-{len(evidence)+1}.{ext}'
            super().parse(b,loc,ext,side)
            (out/name).write_bytes(b)
            files['papers' if side=='paper' else 'database_records'].append(name)
            evidence.append(dict(file=name,url=loc,sha256=hashlib.sha256(b).hexdigest()))
    r=Capture()
    errors=[]
    for item in items:
        try:r.remote(item)
        except Exception as e:errors.append(str(e))
    r.write(out/'review')
    (out/'records.json').write_text(json.dumps(dict(**files,sources=evidence,errors=errors),indent=2,ensure_ascii=False),'utf8')
    print(f"已保存 {len(evidence)} 份公开记录。核对 records.json 后再加入项目，未下载测序读段。")
    for e in errors:print("发现失败",e)
    return int(bool(errors) or not evidence)
