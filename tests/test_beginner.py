"""Synthetic records only, no real study results."""
import copy,json,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import beginner as b
from review import Review

class Beginner(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d=Path(tmp.name)
        self.spec=dict(file='mock.tsv',source='simulation',scale='log2',
                       columns=dict(gene_id='id',log2fc='x',padj='q'))
        self.p=dict(tables=[self.spec],unit='gene',scope='full',scope_source='simulation',
            contrast=dict(numerator='X',denominator='Y',source='mock'),
            target=dict(up=9,down=1,total=10,basis='rules',same_scope=True,source='mock'),
            rule=dict(prob='padj',p='0.05',abs_log2fc='1',p_op='<',fc_op='>=',source='mock'))
        self.meta=dict(fields={},sources=[])
        self.body='id\tx\tq\nA\t1\t0\nB\t-1\t0.049\nC\t2\t0.05\nD\t-0.9\t0.01\nE\t0\t0.001\n'

    def rows(self):
        (self.d/'mock.tsv').write_text(self.body,encoding='utf8')
        b.validate(self.p,self.meta)
        return b.load_rows(self.p,self.d,[])

    def test_no_tuning_and_boundaries(self):
        frozen=copy.deepcopy(self.p)
        c,checks=b.assess(self.p,self.rows())
        self.assertEqual((c['rules']['up'],c['rules']['down']),(1,1))
        self.assertEqual(checks[0][4:6],[-8,'有差异'])
        self.assertEqual(self.p,frozen)
        self.p['rule'].update(p_op='<=',fc_op='>')
        self.assertEqual([x['rules'] for x in self.rows()],['other','other','up','other','other'])

    def test_zero_and_missing(self):
        self.body+='F\t2\tNA\nG\tNA\t0.01\n'
        rows=self.rows()
        plot=b.coordinates(self.p,rows,self.d)
        self.assertEqual((plot['zero_count'],plot['plotted']),(1,5))
        self.assertEqual(rows[0]['padj'],0)
        self.assertGreater(rows[0]['y'],rows[1]['y'])
        c,checks=b.assess(self.p,rows)
        self.assertEqual(c['rules']['missing'],2)
        self.assertEqual(checks[0][5],'证据不足')

    def test_invalid_inputs(self):
        base=self.body
        for extra in ['A\t2\t0.01','E2\tInf\t0','\t0\t0','F\t0\t-1','F\t0\t1.1','F\t0\tNaN','F\t0']:
            self.body=base+extra+'\n'
            with self.subTest(extra=extra),self.assertRaises(ValueError): self.rows()

    def test_mapping(self):
        self.body=self.body.replace('id\tx\tq','id\tx\tP')
        with self.assertRaises(ValueError): self.rows()
        self.spec['columns']=dict(gene_id='id',log2fc='x',pvalue='P')
        with self.assertRaises(ValueError): self.rows()
        self.p.pop('rule')
        rows=self.rows()
        self.assertEqual(b.assess(self.p,rows)[1],[])
        self.assertEqual(b.coordinates(self.p,rows,self.d)['probability'],'pvalue')

    def test_scope(self):
        for scope in ('unknown','filtered'):
            self.p.update(scope=scope)
            rows=self.rows()
            d=self.d/scope
            d.mkdir()
            self.assertFalse(b.coordinates(self.p,rows,d)['volcano'])
            self.assertEqual(b.assess(self.p,rows)[1][0][5],'不可比')

    def test_no_direction(self):
        del self.p['contrast']
        self.assertEqual(b.assess(self.p,self.rows())[1],[])

    def test_labels_only(self):
        self.p.pop('rule')
        self.p.update(scope='filtered')
        self.spec.update(columns=dict(gene_id='id',label='call'),labels={'U':'up','D':'down'})
        self.body='id\tcall\n001\tU\n002\tD\n'
        rows=self.rows()
        self.assertEqual(rows[0]['gene_id'],'001')
        self.assertEqual(b.assess(self.p,rows)[0]['authors']['up'],1)
        self.body+='003\tunknown\n'
        with self.assertRaises(ValueError): self.rows()

    def test_evidence_conflict(self):
        self.meta['fields']['control']=dict(status='verified',evidence=[dict(value='X',status='verified')])
        with self.assertRaises(ValueError): self.rows()
        self.meta['fields']=dict(significance=dict(status='conflicting'))
        with self.assertRaises(ValueError): self.rows()

    def test_bad_scale_or_duplicate_header(self):
        self.spec.update(scale='linear')
        with self.assertRaises(ValueError): self.rows()
        self.spec.update(scale='log2')
        self.body='id\tx\tq\tq\nA\t1\t0\t0\n'
        with self.assertRaises(ValueError): self.rows()

    def test_excel_and_tiny_p(self):
        import openpyxl
        w=openpyxl.Workbook()
        w.active.append(['id','x','q'])
        w.active.append(['tiny',2,'1,32e-410'])
        w.save(self.d/'tiny.xlsx')
        self.spec.update(sheet='Sheet',file='tiny.xlsx',comma_exponent=True)
        self.assertEqual(self.rows()[0]['padj'],b.D('1.32e-410'))

    def test_blocked_and_no_overwrite(self):
        self.rows()
        t=self.d/'mock.tsv'
        original=t.read_bytes()
        self.spec.update(sha256='bad')
        p=self.d/'p.json'
        p.write_text(json.dumps(self.p))
        meta=self.d/'m.json'
        meta.write_text(json.dumps(self.meta))
        out=self.d/'attempt'
        with self.assertRaises(ValueError): b.run(p,meta,out)
        self.assertEqual(json.loads((out/'audit.json').read_text('utf8'))['status'],'blocked')
        with self.assertRaises(FileExistsError): b.run(p,meta,out)
        self.assertEqual(original,t.read_bytes())

    def test_review_bridge(self):
        r=Review()
        r.parse(b'control: Y\nexperimental: X','synthetic.txt','txt')
        r.write(self.d/'review')
        self.rows()
        p=self.d/'p.json'
        p.write_text(json.dumps(self.p))
        with patch('subprocess.run') as proc:
            def stub(*args,cwd,**kwargs):
                for name in ('counts.png','volcano.png'): (cwd/name).write_bytes(b'mock')
            proc.side_effect=stub
            audit=b.run(p,self.d/'review/paper_metadata.json',self.d/'run','Rscript')
            proc.assert_called_once()
        self.assertEqual(audit['counts']['rules']['up'],1)
        self.assertEqual((self.d/'run/plan.json').read_bytes(),p.read_bytes())

if __name__=='__main__': unittest.main()
