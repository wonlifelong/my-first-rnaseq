import io,json,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import review as m

# Synthetic only. No real accessions or findings.
TEXT="""title: SIMULATED training only
year: 2020
scientific_name: Simulated plant
control: A
experimental: B
biological_replicates: 2
technical_replicates: 1
sample_count: 4
Figure 2 Differential expression
DESeq2 v1.2.3 was used."""
HEADER='sample_id\taccession\tcondition\tbio_rep\ttech_rep\n'
ROWS='s1\tmock1\tA\t1\t1\ns2\tmock2\tA\t2\t1\ns3\tmock3\tB\t1\t1\ns4\tmock4\tB\t2\t1\n'

def fixture(db=ROWS):
    r=m.Review()
    r.parse(TEXT.encode(),'simulation.txt','txt')
    for side,s in [('paper',ROWS),('database',db)]:
        r.parse((HEADER+s).encode(),side+'.tsv','tsv',side)
    return r

class Tests(unittest.TestCase):
    def test_routes(self):
        for query,part in [('GSE0','geo/query'),('SRR0','accession=SRR0'),
                           ('PRJNA0','accession=PRJNA0'),('https://doi.org/10.0000/mock','europepmc')]:
            with patch.object(m,'fetch',side_effect=TimeoutError) as get:
                with self.assertRaises(TimeoutError): m.Review().remote(query)
                self.assertIn(part,get.call_args.args[0])

    def test_counts_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            for name,data in [('paper.txt',TEXT),('a.tsv',HEADER+ROWS),('b.tsv',HEADER+ROWS),
                              ('counts.tsv','gene_id\ts1\ts2\ts3\ts4\nmock\t1\t2\t3\t4\n')]:
                (p/name).write_text(data,encoding='utf8')
            with patch.object(sys,'argv',['test',str(p/'paper.txt'),str(p/'a.tsv'),'--database',
                    str(p/'b.tsv'),'--counts',str(p/'counts.tsv'),'--out',str(p/'out')]):
                m.main()
            self.assertIn('可以从计数矩阵开始复现',(p/'out/paper_summary.md').read_text('utf8'))

    def test_conflicts(self):
        for before,after,k in [('s1','oops','sample_ids'),('mock1','other','sample_ids'),
                               ('A\t1','B\t1','treatment'),('B\t2','B\t1','biological_replicates'),
                               ('1\t1','1\t2','technical_replicates')]:
            with self.subTest(k=k):
                r=fixture(ROWS.replace(before,after))
                r.audit()
                self.assertEqual(r.fields[k]['status'],'conflicting')
                self.assertEqual(r.level,'需要人工确认')
        r=fixture(ROWS.split('s4')[0])
        r.audit()
        self.assertIn('sample_count',r.bad)

    def test_reports(self):
        r=fixture()
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'run'
            r.write(out)
            self.assertEqual(len(list(out.iterdir())),5)
            doc=json.loads((out/'paper_metadata.json').read_text('utf8'))
            f=doc['fields']
            for k,state in [('title','verified'),('software','inferred'),('doi','missing')]:
                self.assertEqual(f[k]['status'],state)
            self.assertTrue(all(e['source'] for x in f.values() for e in x['evidence']))
            self.assertTrue(all(c['match'] for c in doc['checks']))
            with self.assertRaises(FileExistsError): fixture().write(out)

    def test_levels(self):
        for asset,level in [('counts','可以从计数矩阵开始复现'),('results','仅能进行部分结果复现'),
                            ('raw','可以从原始数据开始复现'),(None,'数据不足')]:
            r=fixture()
            if asset: r.assets[asset]=['mock']*4
            r.audit()
            self.assertEqual(r.level,level)

    def test_offline(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(m.requests,'get',side_effect=AssertionError) as net:
            p=Path(tmp)
            (p/'mock.tsv').write_text('gene_id\tlog2FC\nmock\t0\n')
            with patch.object(sys,'argv',['test','--results',str(p/'mock.tsv'),'--out',str(p/'run')]):
                m.main()
            net.assert_not_called()
            self.assertIn('仅能进行部分结果复现',(p/'run/paper_summary.md').read_text('utf8'))

    def test_geo(self):
        r=m.Review()
        r.geo('^SAMPLE = mock\n!Sample_title = simulated\n!Sample_characteristics_ch1 = treatment: A\n!Sample_organism_ch1 = test','mock.soft')
        self.assertEqual(r.rows[0]['condition'],'A')
        self.assertEqual(r.rows[0]['accession'],'mock')

    def test_pmid(self):
        r=m.Review()
        with patch.object(m,'fetch',return_value=json.dumps({'resultList':{'result':[{'pmid':'0','title':'mock'}]}}).encode()):
            r.remote('PMID:0')
        self.assertEqual(r.ev['title'][0]['value'],'mock')

    def test_no_reads(self):
        with patch.object(m.requests,'get') as net:
            with self.assertRaises(ValueError): m.fetch('https://example.org/test.fastq.gz')
            net.assert_not_called()

    def test_xlsx(self):
        import openpyxl
        book=openpyxl.Workbook()
        book.active.append(['sample_id','condition'])
        book.active.append(['sim','A'])
        b=io.BytesIO()
        book.save(b)
        r=m.Review()
        r.parse(b.getvalue(),'mock.xlsx','xlsx')
        self.assertIn('Sheet row 2',r.rows[0]['source'])

    def test_local_pdf(self):
        # Minimal PDF generated solely for testing text extraction.
        stream=b'BT /F1 12 Tf 10 100 Td (title: SIMULATION) Tj ET'
        objs=[b'<</Type/Catalog/Pages 2 0 R>>',b'<</Type/Pages/Kids[3 0 R]/Count 1>>',
              b'<</Type/Page/Parent 2 0 R/MediaBox[0 0 300 200]/Resources<</Font<</F1 4 0 R>>>>/Contents 5 0 R>>',
              b'<</Type/Font/Subtype/Type1/BaseFont/Helvetica>>',
              b'<</Length %d>>\nstream\n'%len(stream)+stream+b'\nendstream']
        b=b'%PDF-1.4\n'
        offsets=[]
        for i,obj in enumerate(objs,1):
            offsets.append(len(b))
            b+=b'%d 0 obj\n'%i+obj+b'\nendobj\n'
        start=len(b)
        b+=b'xref\n0 6\n0000000000 65535 f \n'+b''.join(b'%010d 00000 n \n'%x for x in offsets)
        b+=b'trailer <</Root 1 0 R/Size 6>>\nstartxref\n%d\n%%%%EOF'%start
        r=m.Review()
        r.parse(b,'mock.pdf','pdf')
        self.assertEqual(r.ev['title'][-1]['value'],'SIMULATION')
        self.assertIn('p.1 L1',r.ev['title'][-1]['source'])

if __name__=='__main__': unittest.main()
