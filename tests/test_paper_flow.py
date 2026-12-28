"""Synthetic validation tests, no biological inference."""
import tempfile,unittest,json
from pathlib import Path
from unittest.mock import patch
from scripts import paper_flow as flow
from scripts import discover
from scripts import teach

class Project(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.ann=self.root/'annotation'
        self.ann.mkdir()
        self.f('metadata.tsv','sample_id\tcondition\none\tx\ntwo\ty\n')
        for n in ['counts.tsv','author.tsv','paper.txt','annotation/map.tsv']:self.f(n,'fixture')
        self.f('figures.json',{})
        self.f('annotation/source.json',{})
        self.f('annotation/GO.json',dict(species='test',id_type='X',database='GO',term2gene='map.tsv',source_manifest='source.json',
            sha256=flow.digest(self.ann/'map.tsv'),version='v0',annotation_release='r',background='tested',correction='BH',alpha=.05,min_size=1,max_size=10))
        self.f('project.json',dict(schema=1,papers=['paper.txt'],databases=['GO'],sample_source='table'))
        self.f('plan.json',dict(treatment='x',control='y',alpha=.05,abs_log2fc=1,data_type='raw_counts',synthetic=False))
        self.f('beginner.json',dict(scope='filtered',doi='test',contrast=dict(numerator='x',denominator='y'),
            rule=dict(prob='padj',p_op='<',p=.05,fc_op='>=',abs_log2fc=1),
            tables=[dict(file='author.tsv',scale='log2',columns=dict(gene_id='gene_id',log2fc='log2fc'),sha256=flow.digest(self.root/'author.tsv'))]))
        self.f('assessment.json',dict(doi='test',contrast=['x','y'],species='test',id_system='X',
            reference=dict(paper='v',analysis='v',source='paper'),sets=[dict(key='B',evidence='table',analysis_species='test',analysis_id_system='X',analysis_contrast=['x','y'])]))
    def f(self,n,x):
        (self.root/n).write_text(x if isinstance(x,str) else json.dumps(x),'utf8')
    def inputs(self):return flow.inputs(self.root,self.ann)[-1]
    def test_non_case(self):
        hashes=self.inputs()
        self.f('paper.txt','updated')
        self.assertNotEqual(hashes,self.inputs())
    def test_wrong_direction(self):
        b=flow.read(self.root/'beginner.json')
        b['contrast']['numerator']='y'
        self.f('beginner.json',b)
        with self.assertRaisesRegex(ValueError,'方向'):self.inputs()
    def test_threshold(self):
        a=flow.read(self.root/'plan.json')
        self.f('plan.json',dict(a,fc_op='>'))
        with self.assertRaisesRegex(ValueError,'规则'):self.inputs()
    def test_changed_annotation(self):
        self.f('annotation/map.tsv','changed')
        with self.assertRaisesRegex(ValueError,'注释文件'):self.inputs()
    def test_no_escape(self):
        with self.assertRaises(ValueError):flow.local(self.root,'../outside')
    def test_lock_blocks_before_execution(self):
        lock=dict(approval='confirmed',plan=dict(scope='paper-v1',files=self.inputs()))
        self.f('lock.json',lock)
        self.f('counts.tsv','new')
        with patch.object(teach,'probe',return_value={'problems':[]}),patch.object(flow.subprocess,'run') as cmd,patch('sys.argv',['teach','--run','--project',str(self.root),'--config',str(self.root/'lock.json'),'--out',str(self.root/'results')]):
            with self.assertRaisesRegex(ValueError,'配置'):teach.main()
            cmd.assert_not_called()
    def test_discovery_mock(self):
        with patch('scripts.review.fetch',return_value=b'<article><front><article-meta><article-id pub-id-type="doi">10.9999/demo</article-id></article-meta></front></article>'):
            self.assertEqual(discover.discover(['PMC12345'],self.root/'records'),0)
        self.assertTrue((self.root/'records/record-1.xml').exists())
