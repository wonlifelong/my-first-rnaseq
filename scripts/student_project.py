"""Interactive Standard-only entry for the learner's own local files."""
import json,shutil,subprocess
if __package__:
    from .classroom import cards
else:
    from classroom import cards

def student(args,env,scripts,read,save,sha,rows):
    out=args.out
    root=args.project
    inputs=[root/k for k in ("counts.tsv","metadata.tsv","plan.json")]
    assignment=root/"assignment.tsv"
    if assignment.is_file():inputs.append(assignment)
    def stamp():
        return {p.name:sha(p) for p in inputs+[scripts/"standard.R",scripts/"standard_checks.R"]}
    lock={"scope":"Standard","sha256":stamp()}
    if args.run and read(args.config)!={**lock,"approval":"guided"}:
        raise ValueError("确认记录与当前文件不符，请先使用 --guided 核实项目")
    p=read(inputs[2])
    save(out/"environment.json",env)
    print(env["recommendation"])
    if env["problems"]:raise ValueError("，".join(env["problems"]))
    def note(status,msg):
        with (out/"events.jsonl").open("a",encoding="utf8") as f:
            f.write(json.dumps(dict(status=status,message=msg),ensure_ascii=False)+"\n")
        print(msg)
    def show(i):
        title,why,files,shape,normal,fix,scope=cards[i]
        print(title)
        if args.learn:print("原理",why,"\n输入",files,"\n格式",shape,"\n检查",normal,"\n排错",fix,"\n结论范围",scope)
    def confirm(msg):
        print(msg)
        if not args.run:
            try:ok=input("输入 yes 确认，其他输入停止 > ").strip().lower()=="yes"
            except (EOFError,KeyboardInterrupt):ok=False
            if not ok:
                note("stopped","未确认，不执行下一步。")
                return False
            note("accepted",msg)
        return True
    show(0)
    print(json.dumps(env,ensure_ascii=False))
    show(3)
    for f in inputs[:2]:
        with f.open(encoding="utf-8-sig") as h:print(f.name,h.readline().strip()[:160],h.readline().strip()[:160])
    def fit(check):
        name="preflight" if check else "standard"
        if stamp()!=lock["sha256"]:raise ValueError("输入在确认后被修改")
        log=out/(name+".log")
        with log.open("xb") as h:
            r=subprocess.run([args.rscript,"--vanilla",scripts/"standard.R",*inputs[:3],out/name,*inputs[3:],*(["--check-only"] if check else [])],stdout=h,stderr=h)
        if r.returncode:
            note("failed",log.read_text("utf8",errors="replace")[-750:])
            raise ValueError("查看 "+str(log)+"。"+cards[3 if check else 4][5])
        return read(out/name/"analysis_parameters.json")
    if not confirm(f"确认来自 {p['source']} 的基因原始整数计数，独立单位依据为 {p['replicate_source']}？"):return 2
    m=fit(True)
    note("preflight",f"{m['formula']}，每组独立单位 {m['independent_units_per_condition']}，残差自由度 {m['residual_df']}。警告 {m['warnings']}")
    print([(r['sample_id'],r['condition']) for r in rows(inputs[1])])
    filtering=(f"总计数 ≥ {p['min_total']}" if 'min_total' in p else
               f"至少 {p['min_samples']} 个样本计数 ≥ {p['min_count']}")
    if not confirm(f"确认 {p['treatment']} / {p['control']}，{m['formula']}，{filtering}，独立过滤 alpha {p.get('results_alpha',p['alpha'])}，BH {p.get('p_op','<')} {p['alpha']}，|log2FC| {p.get('fc_op','>=')} {p['abs_log2fc']}，依据 {p['threshold_source']}？"):return 2
    save(out/"confirmed.json",{**lock,"approval":"guided"})
    show(4)
    result=fit(False)
    note("PCA",str(rows(out/"standard/pca_variance.tsv")[:2])+" 见 standard/sample_qc.pdf")
    show(5)
    note("completed",str(result["summary"])+" 见 standard/report.md。未执行论文名单比较与富集。")
    return 0
