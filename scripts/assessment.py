"""Evidence-gated Standard comparisons. Python >=3.12."""
import argparse, base64, csv, hashlib, json, math, re, statistics, subprocess
from pathlib import Path
from decimal import Decimal
from markdown_it import MarkdownIt

EX, TOL, TREND, PART, DIFF, NA = "数值一致 在预定义容差内一致 主要趋势一致 部分一致 存在明显差异 无法评估".split()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path, algorithm="sha256"):
    with path.open("rb") as f:
        return hashlib.file_digest(f, algorithm).hexdigest()


def read(path):
    return json.loads(path.read_text("utf-8-sig"))


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def keyed(path, key="gene_id"):
    data = {}
    for row in rows(path):
        k = row[key]
        check(k and k.strip() == k and k not in data, f"{path} 重复或无效 ID {k}")
        data[k] = row
    return data


def export(path, header, data):
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(data)


def opposite(a,de):
    pairs = [(x,num(de[g]["log2FoldChange"])) for g,x in a.items() if g in de and x]
    signed = [(x,y) for x,y in pairs if y]
    return len(signed),sum(x*y<0 for x,y in signed)


def gate(p, s, log, snapshot):
    r = p["reference"]
    check(all(p[x] for x in ("species","id_system","methods_source")), "缺少来源")
    if not snapshot:
        for key in ("species","id_system","contrast"):
            check(s["analysis_"+key] == p[key] and s["evidence"], "物种、ID 或方向未核实")
    check(len(set(p["contrast"])) == 2 and log["contrast"] == ["condition", *p["contrast"]]
          and [log["plan"]["treatment"],log["plan"]["control"]] == p["contrast"], "contrast 方向不符")
    check(r["source"] and r["paper"] == r["analysis"] and str(r["paper"] or "").strip().lower()
              not in ("","unknown","na","未明确","未知","missing","?","待确认"), "参考版本不符或缺失")


def overlap(a,b):
    return NA if not a|b else EX if a==b else PART if a&b else DIFF


def effect(a,b,tol):
    if a is None or b is None:
        return NA
    if a == b:
        return EX
    if a*b <= 0:
        return DIFF
    if abs(Decimal(str(a))-Decimal(str(b))) <= Decimal(str(tol)):
        return TOL
    return TREND


def num(value):
    if value in (None,"NA",""):
        return None
    x = float(value)
    check(math.isfinite(x), "非有限效应值")
    return x


def compare(a,b,complete,tol,add):
    if not complete:
        add("交集、Jaccard、相关与方向",None,None,NA,"缺少完整且核实的显著名单，不计算比率")
        return
    common = sorted(a.keys() & b.keys())
    union = a.keys() | b.keys()
    add("显著集合",len(a),len(b),overlap(set(a),set(b)),
        f"共同 {len(common)}，仅原文 {len(a)-len(common)}，仅重算 {len(b)-len(common)}，并集 {len(union)}，Jaccard " +
        (f"{len(common)/len(union):.8f}" if union else "无定义"))
    pairs = [(a[g],b[g]) for g in common]
    if not pairs or any(None in pair for pair in pairs):
        add("方向与相关",None,None,NA,"没有共同基因或缺失效应值")
        return
    x,y = zip(*pairs)
    states = [effect(i,j,tol) for i,j in pairs]
    n = len(pairs)
    same = sum(i*j>0 for i,j in pairs)
    state = EX if all(i==j for i,j in pairs) else TOL if set(states)<={EX,TOL} else TREND if same==n else PART if same else DIFF
    add("共同显著基因 log2FC",n,n,state,
        f"完全相等 {states.count(EX)}，含容差 {states.count(EX)+states.count(TOL)}，最大绝对差 {max(abs(i-j) for i,j in pairs):.6g}")
    zero = sum(i*j==0 for i,j in pairs)
    add("变化方向",n,n,NA if zero else EX if same==n else PART if same else DIFF,
        f"含 {zero} 个零效应，未计算" if zero else f"同号 {same}/{n}（{same/n:.4%}）")
    if n<2 or len(set(x))<2 or len(set(y))<2:
        add("相关性",n,n,NA,"不足两个点或方差为零")
    else:
        add("相关性与效应趋势",n,n,state,
            f"Pearson r = {statistics.correlation(x,y):.8f}，Spearman ρ = {statistics.correlation(x,y,method='ranked'):.8f}。分类沿用逐对效应标准")


def pathways(base,p,s,log,add,conflict=False):
    if not p.get("enrichment"):
        add("富集",None,None,NA,"没有可核对的富集结果")
        return
    root = base/p["enrichment"]
    k = s["key"]
    terms = [t for t in rows(root/"terms.tsv") if t["tissue"]==k] if (root/"terms.tsv").exists() else []
    for db in ("GO","KEGG"):
        folder = root/k/db
        if not (folder/"audit.json").exists():
            add(db,None,None,NA,"缺少审计记录")
            continue
        audit = read(folder/"audit.json")
        q = audit["parameters"]
        if conflict and db=="GO" and s.get("published_go"):
            old_ids = {t["term_id"] for t in rows(base/s["published_go"])}
            new_ids = {t["term_id"] for dr in ("up","down") for t in rows(folder/(dr+".tsv")) if t["significant"]=="TRUE"}
            add("GO 去方向并集",len(old_ids),len(new_ids),overlap(old_ids,new_ids),
                f"仅比较实际列出的 GO ID，共同 {len(old_ids&new_ids)}，不判定同向复现")
        check(audit["status"]=="completed" and audit["contrast"]==log["contrast"] and
              (q["database"],q["species"],q["id_type"])==(db,p["species"],p["id_system"]), "富集 ID 或方向不符")
        for f in ("analysis_parameters.json","differential_expression.tsv","significant_genes.tsv"):
            check(digest(base/s["standard"]/f)==audit["input_sha256"][f], "富集来源不符")
        add(db+" 版本及参数",p.get("paper_"+db,p.get("paper_enrichment")),
            f"{audit['method']} {audit['backend_version']}，{q['annotation_release']}，{q['version']}，{q['correction']} {q.get('fdr_op','<')} {q['alpha']}，大小 {q['min_size']}–{q['max_size']}",
            NA,"未核实历史注释快照及完整检验族")
        for dr in ("up","down"):
            new = {t["term_id"] for t in rows(folder/(dr+".tsv")) if t["significant"]=="TRUE"}
            if conflict:
                add(db+" "+dr,None,len(new),NA,"方向冲突，仅列重算结果。映射背景 "+str(audit[dr]["effective_background"]))
                continue
            if s.get('published_terms'):
                old={v['term_id'] for v in rows(base/s['published_terms']) if v['database']==db and v['direction']==dr}
                add(db+" "+dr,len(old) if old else None,len(new),overlap(old,new) if old else NA,
                    f"已列同方向共同 ID {len(old&new)}，不外推未公开条目" if old else "原文未提供对应条目")
                continue
            sub = [t for t in terms if t["database"]==db and t["direction"]==dr and t["status"]!="BRITE_outside_scope"]
            old = {t["term"] for t in sub if t["status"]!="not_listed_in_paper"}
            if not old:
                add(db+" "+dr,None,len(new),NA,"无可核实的原文条目")
                continue
            check(new=={t["term"] for t in sub if t["status"] in ("shared","not_listed_in_paper")}, "富集名单不符")
            z, = [v for v in rows(root/"summary.tsv") if (v["tissue"],v["database"],v["direction"])==(k,db,dr)]
            check([len(old),len(new),len(old&new)]==[int(z[i]) for i in ("in_scope","significant","shared")],"富集汇总冲突")
            add(db+" "+dr,len(old),len(new),overlap(old,new),
                f"同方向共同 ID {len(old&new)}，仅原表 {len(old-new)}，仅重算 {len(new-old)}。注释背景 {z['paper_N']} → {z['mapped_N']}")

def assess(base,p,out):
    records, sets, paper_sets = [], [], []
    tol = p["lfc_tolerance"]
    check(0 <= tol < math.inf and p["tolerance_basis"], "容差或依据缺失")
    snap = p["reference"].get("adapter")=="paired_workbooks"
    keys = [s["key"] for s in p["sets"]]
    check(keys and len(keys)==len(set(keys)) and all(re.fullmatch(r"[A-Za-z0-9_-]+",k) for k in keys),"比较名不合法")
    if snap:
        if __package__:
            from .workbook_snapshot import verify
        else:
            from workbook_snapshot import verify
        verify(base,p,check,digest,keyed)
    for s in p["sets"]:
        k = s["key"]
        def add(metric,old,new,grade,why):
            records.append([k,metric,old,new,grade,why])
        folder = base/s["standard"]
        log = read(folder/"analysis_parameters.json")
        gate(p,s,log,snap)
        check(log["plan"].get("fc_op",">=") in (">",">="),"未知效应比较符")
        q = log["plan"]
        check(q.get("p_op","<") in ("<","<="),"未知概率比较符")
        check(log["status"]=="completed" and q["synthetic"] is False, "必须使用真实完成的分析")
        for key in ("counts","metadata"):
            check(digest(base/s[key],"md5")==log["md5"][key], "输入摘要冲突")
        if snap or s.get("beginner"):
            b = read(base/s["beginner"] if s.get("beginner") else folder.parent/"beginner.json")
            check(float(b["rule"]["p"])==q["alpha"] and float(b["rule"]["abs_log2fc"])==q["abs_log2fc"]
                  and b["rule"]["fc_op"]==q.get("fc_op",">=") and b["rule"]["p_op"]==q.get("p_op","<") and b["rule"]["prob"]=="padj","Beginner 与 Standard 阈值不一致")
            check(b["doi"]==p["doi"] and [b["contrast"][i] for i in ("numerator","denominator")]==p["contrast"]
                  and b["tables"][0]["sha256"]==digest(base/s["author"]), "Beginner 证据不符")
        def count(label,old,new,note="",shared=None):
            if shared is not None:
                note += f" 共同 ID {shared}"
            add(label,old,new,NA if old is None else EX if old==new else PART if shared else DIFF,
                ("原文未报告同口径值" if old is None else f"重算减原文 {new-old:+d}")+" "+note)
        samples = {g:t["condition"] for g,t in keyed(folder/"validated_metadata.tsv","sample_id").items()}
        source = {g:t["condition"] for g,t in keyed(base/s["metadata"],"sample_id").items()}
        check(samples==source and not list(rows(folder/"excluded_samples.tsv")), "存在未核实的样本排除或组别变动")
        old = s.get("paper_ids")
        count("纳入样本数",s.get("paper_samples"),len(samples))
        fmt = lambda d: " ".join(f"{a}({b})" for a,b in sorted(d.items()))
        add("样本 ID 与组别",fmt(old) if old else None,fmt(samples),
            overlap(set(old.items()),set(samples.items())) if old else NA,p["sample_note"])
        de = keyed(folder/"differential_expression.tsv")
        check(de.keys()==keyed(base/s["counts"]).keys() and len(de)==log["filter"]["input"],"基因全集不符")
        count("输入基因",s.get("paper_genes"),len(de))
        count("预过滤后",s.get("paper_retained"),log["filter"]["retained"],f"总计数 ≥ {q['min_total']}" if "min_total" in q else f"至少 {q['min_samples']} 个样本计数 ≥ {q['min_count']}")
        count("有校正 P 值",s.get("paper_tested"),log["summary"]["tested"])
        new = {}
        for g,t in de.items():
            x,y = num(t["log2FoldChange"]),num(t["padj"])
            if y is not None:
                check(0<=y<=1 and x is not None,"无效 DE")
            if y is not None and (y<=q["alpha"] if q.get("p_op")=="<=" else y<q["alpha"]) and (abs(x)>q["abs_log2fc"] if q.get("fc_op")==">" else abs(x)>=q["abs_log2fc"]) and x:
                new[g]=x
                check(t["direction"]==("up" if x>0 else "down"),"方向标记冲突")
            else:
                check(t["direction"] not in ("up","down"),"显著性标记冲突")
        check(new.keys()==keyed(folder/"significant_genes.tsv").keys(),"显著名单不符")
        sets.append(set(new))
        author = keyed(base/s["author"]) if s.get("author") else {}
        a = {g:num(t["log2fc"]) for g,t in author.items()}
        up,down = s.get("paper_up"),s.get("paper_down")
        total = up+down if None not in (up,down) else s.get("paper_total")
        complete = (s.get("complete_significant_list") is True and bool(s.get("author")) and
                    len(a)==total and a.keys()<=de.keys() and
                    (up is None or sum(x is not None and x>0 for x in a.values())==up) and
                    (down is None or sum(x is not None and x<0 for x in a.values())==down))
        n,rev = opposite(a,de)
        conflict = bool(s.get("direction_conflict")) or (n>=2 and rev==n)
        if conflict:
            add("方向冲突"," / ".join(p["contrast"])," / ".join(p["contrast"]),NA,
                f"按声明方向核对原表与全部可用重算效应，{n} 个非零配对中 {rev} 个反号。下方相关及方向仅作符号诊断，不翻转或判定生物学方向。")
        if complete:
            paper_sets.append(set(a))
        count("差异基因",total,len(new),shared=len(a.keys()&new.keys()) if complete else None)
        for label,target,sign in [("上调",up,1),("下调",down,-1)]:
            ids = {g for g,x in new.items() if sign*x>0}
            matched = sum(a[g] is not None and sign*a[g]>0 for g in ids&a.keys()) if complete else None
            if conflict:
                add(label,target,len(ids),NA,"保留声明标签，不据数量判断方向")
            else:
                count(label,target,len(ids),shared=matched)
        def diagnostic(metric,left,right,grade,why):
            if conflict and metric!="显著集合":
                add(metric,left,right,NA,"符号诊断，"+why)
            else:
                add(metric,left,right,grade,why)
        compare(a,new,complete,tol,diagnostic)
        def detail(g):
            x,y = a.get(g),num(de.get(g,{}).get("log2FoldChange"))
            return [g,True if g in a else False if complete else None,g in new if g in de else None,
                    x,y,None if x is None or y is None else y-x,author.get(g,{}).get("padj"),de.get(g,{}).get("padj"),NA if conflict else effect(x,y,tol)]
        for gene in s.get("candidates",[]):
            _,_,sig,x,y,delta,pa,pb,state = detail(gene)
            add(gene,x,y,state,("缺少可核对效应" if delta is None else f"Δ {delta:+.6g}，校正 P {pa} → {pb}，重算显著 {sig}"))
        export(out/(k+"_genes.tsv"),"gene_id paper_DE computed_DE paper_LFC computed_LFC delta paper_padj computed_padj LFC_class",
               (detail(g) for g in sorted(a.keys()|new.keys()|set(s.get("candidates",[])))))
        add("软件与模型",p.get("paper_method"),f"{log['R']}，DESeq2 {log['versions']['DESeq2']}，{log['formula']}，{log['settings']['test']}，BH P {q.get('p_op','<')} {q['alpha']}，绝对 log2FC {q.get('fc_op','>=')} {q['abs_log2fc']}",
            NA,"历史软件、模型与过滤细节需独立核实")
        pathways(base,p,s,log,add,conflict)
    if len(sets)>1:
        k = "all"
        cross = set.intersection(*sets)
        cited = set.intersection(*paper_sets) if len(paper_sets)==len(sets) else None
        count("跨比较共同显著基因",p.get("cross_set_target"),len(cross),"不区分方向",
              len(cross&cited) if cited is not None and len(cited)==p.get("cross_set_target") else None)
    return records


def report(out,p,records,figs,blocked=None):
    r = p["reference"]
    lines = ["# 复现核对报告 · "+p["title"], f"{p['species']} · {p['doi']} · "+" / ".join(p["contrast"]),
             "## 可比范围"]
    if blocked:
        lines += ["**无法评估**　"+blocked+"。已停止比较及绘图。"]
    else:
        lines += [f"采用 {p['id_system']}，精确匹配 ID。分子在前，正值表示处理组表达较高。"+r["source"],
          ("**参考发行版无法评估。** 已逐项核对同一 S1 计数快照与 S2 效应表，仅评估从公开计数开始的结果。不能验证原始比对。"
           if r["paper"] is None else "已核对参考版本 "+r["paper"]),
          p["methods_source"],p.get("candidate_source",""),p.get("term_scope",""),
          "## 判定规则",
          f"绝对 log2FC 容差 {p['lfc_tolerance']}。"+p["tolerance_basis"],
          "数值一致表示该项计数、数值或集合完全相等，数量相同不代表成员相同。在预定义容差内一致要求所有效应同号且差值不超限。主要趋势一致指效应全部同号但有超限。部分一致指集合或方向仅部分重合，也包括计数有差且能证实存在共同成员。存在明显差异指集合无交集、方向相反或无共同成员证据的严格计数不等。计数容差为零。无法评估表示证据不足或指标无定义。",
          "仅在完整显著名单上用交集除以并集计算 Jaccard。相关性只比较共同显著基因，不能外推至所有基因。候选行显示 log2FC，Δ 为重算减原文。版本与参数并排列出，缺少历史记录时不判等。",
          "名单差异可逐基因查看校正 P 和效应是否跨界。独立过滤、注释时间和背景变化都可能改变结果。现有证据不能分离各因素贡献，也不能据此判定原论文有误。"]
        for k in dict.fromkeys(row[0] for row in records):
            lines += ["## "+k, table([row[1:] for row in records if row[0]==k])]
        lines += ["## 图集","PCA 和相关图使用方差稳定变换结果。分布图每条曲线对应一个样本。火山图只显示有效坐标，零校正 P 用三角标在最小正值再低一个数量级处。MA 图保留有有效效应且均值为正的点。热图按校正 P 选取显著基因并逐行标准化。UpSet 表示互斥组合。气泡大小为命中数，横轴为注释前景中的命中比例。缺少数据的图跳过，详见 index.tsv。"]
        titles=dict(PCA="主成分",correlation="样本相关性",distribution="表达量分布",volcano="火山图",MA="MA 图",heatmap="差异基因热图",upset="UpSet",GO="GO 富集",KEGG="KEGG 富集")
        for f in figs:
            name = "figures/"+f["id"]
            lines += ["### "+f["comparison"]+" · "+titles[f["type"]],
                      f"![{f['id']}]({name}.png)",
                      f"{f['items']} 项 · {f['source']} · [PDF]({name}.pdf) · [SVG]({name}.svg) · [PNG]({name}.png)"]
    md = "\n\n".join(lines)+"\n"
    (out/"reproduction_report.md").write_text(md,"utf8")
    body = MarkdownIt("commonmark",{"html":False}).enable("table").render(md)
    for f in figs:
        name = "figures/"+f["id"]+".png"
        data = base64.b64encode((out/name).read_bytes()).decode()
        body = body.replace(f'src="{name}"',f'src="data:image/png;base64,{data}"')
    css = """body{max-width:1080px;margin:auto;padding:4%;font:16px/1.65 system-ui;color:#183449}
    h1,h2{border-bottom:3px solid #257586;padding-bottom:.35em}h2{margin-top:2em}
    table{border-collapse:collapse;width:100%;font-size:14px}th,td{padding:10px;text-align:left;vertical-align:top;overflow-wrap:anywhere}
    th{background:#19465c;color:white}tr:nth-child(even){background:#edf5f5}td:nth-child(4){min-width:7em;font-weight:bold;color:#146560}
    img{width:100%;max-width:910px}a{color:#17618b}h3{break-before:page}tr,img{break-inside:avoid}
    @media(max-width:760px){table{display:block;overflow:auto}td{min-width:8em}}"""
    (out/"reproduction_report.html").write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>复现核对报告</title><style>'+css+'</style><body>'+body+'</body></html>',"utf8")


def table(data):
    def cell(x):
        return "—" if x is None else str(x).replace("|",r"\|").replace("\n"," ")
    return "指标 | 原文 | 重算 | 判定 | 依据\n---|---|---|---|---\n"+"\n".join(" | ".join(map(cell,row)) for row in data)


def main():
    ap = argparse.ArgumentParser()
    for key in ("plan","style","out"):
        ap.add_argument("--"+key,type=Path,required=True)
    ap.add_argument("--rscript",default="Rscript")
    args = ap.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    p = read(args.plan)
    for src,name in [(args.plan,"assessment.json"),(args.style,"figures.json")]:
        (out/name).write_bytes(src.read_bytes())
    try:
        records = assess(args.plan.resolve().parent,p,out)
    except (KeyError,ValueError,OSError,StopIteration,TypeError) as exc:
        report(out,p,[],[],str(exc) or "来源核验失败")
        raise SystemExit("无法评估 "+str(exc))
    export(out/"assessment.tsv","comparison metric paper analysis classification basis",records)
    subprocess.run([args.rscript,"--vanilla",str(Path(__file__).with_name("figures.R").resolve()),
                    str(args.plan.resolve()),str(args.style.resolve()),str(out/"figures")],check=True)
    report(out,p,records,list(rows(out/"figures/index.tsv")))
    files = sorted(f for f in out.rglob("*") if f.is_file())
    export(out/"sha256.tsv","sha256 file",((digest(f),f.relative_to(out).as_posix()) for f in files))


if __name__=="__main__":
    main()
