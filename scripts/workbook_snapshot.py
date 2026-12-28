import re

def verify(base,p,check,digest,keyed):
    """Rebuild the comparison anchors from S1 and S2, independently of DE output."""
    import openpyxl
    r = p["reference"]
    check(r['identity']==[p[k] for k in ('species','id_system','contrast','doi')],"工作簿来源不符")
    def sheet(name):
        f = base/"source"/r["author_file" if name=="author" else name]
        check(digest(f) == r[name+"_sha256"], "补充表摘要不符")
        book = openpyxl.load_workbook(f, read_only=True)
        try:
            yield from book.worksheets[0].iter_rows(min_row=3, values_only=True)
        finally:
            book.close()
    source = sheet("snapshot")
    head = next(source)
    matrix = {}
    for row in source:
        if any(row):
            check(row[0] not in matrix and isinstance(row[0], str) and row[0], "S1 ID")
            matrix[row[0]] = row
    results = {item["key"]:{} for item in p["sets"]}
    source = sheet("author")
    check(next(source)[:8] == tuple(r["header"]), "S2 表头")
    for row in source:
        check(row[0] in matrix and results[row[7]].setdefault(row[0],row[:8]) == row[:8], "S2 重复冲突或 ID 未匹配")
    for s in p["sets"]:
        k = s["key"]
        ids = s["paper_ids"]
        counts = keyed(base/s["counts"])
        check(counts.keys() == matrix.keys() and set(head) >= ids.keys(), "S1 基因或样本不符")
        for name in ids:
            col = head.index(name)
            check(all(counts[g][name] == str(v[col]) for g,v in matrix.items()), "S1 计数不符")
        table = keyed(base/s["author"])
        check(table.keys() == results[k].keys(), "S2 名单不符")
        for g,v in results[k].items():
            check(table[g]["part"] == k and all(float(table[g][f]) == x for f,x in
                  zip(r["numeric_columns"],v[1:7])), "S2 数值不符")
        s.update(paper_ids=ids, paper_genes=len(matrix))
