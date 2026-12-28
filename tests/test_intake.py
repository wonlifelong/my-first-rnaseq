import unittest,io,zipfile,tempfile,json
from pathlib import Path
from unittest.mock import patch
from scripts import public_record as pr,intake,teach

class Intake(unittest.TestCase):
    def test_public_identifiers(self):
        for v in ('doi:10.1234/a','https://doi.org/10.1234/a','https://x.test/journal/10.1234/a/full','https://journals.plos.org/article?id=10.1234%2Fa'):
            self.assertEqual(pr.parse_id(v),('doi','10.1234/a'))
        self.assertEqual(pr.parse_id('https://pubmed.ncbi.nlm.nih.gov/123/'),('pmid','123'))
        self.assertEqual(pr.parse_id('https://pmc.ncbi.nlm.nih.gov/articles/PMC123/'),('pmc','PMC123'))
        with self.assertRaises(ValueError):pr.parse_id('http://localhost/file.pdf')

    def test_header(self):
        a=[['comment'],['gene_id','a_1','b_2'],['x',1,3],['y',4,0]]
        self.assertEqual(pr.classify(a,'raw')['inferred_groups'],['a','b'])
        self.assertEqual(pr.classify(a,'TPM')['kind'],'other_expression')
        a[2][1]=1.2
        self.assertEqual(pr.classify(a,'raw')['kind'],'other_expression')
        self.assertEqual(pr.classify([['sample_id','condition']],'metadata')['kind'],'metadata')
        self.assertEqual(pr.classify([['Gene ID','logFC','FDR']],'other')['kind'],'differential')

    def test_traversal(self):
        data=io.BytesIO()
        with zipfile.ZipFile(data,'w') as z:z.writestr('../bad.csv','a')
        with zipfile.ZipFile(data) as z,self.assertRaises(ValueError):pr.bounded(z)

    def test_mock_import(self):
        doc=b'<article xmlns:xlink="http://www.w3.org/1999/xlink"><front><article-meta><article-id pub-id-type="pmcid">PMC321</article-id><article-id pub-id-type="doi">10.1234/demo</article-id><title-group><article-title>fixture</article-title></title-group></article-meta></front><body><supplementary-material><media xlink:href="table.zip"/><media xlink:href="r.fastq.gz"/></supplementary-material></body></article>'
        data=io.BytesIO()
        with zipfile.ZipFile(data,'w') as z:
            z.writestr('c.tsv','gene_id\ta1\ta2\tb1\tb2\nx\t1\t2\t3\t4\ny\t2\t2\t1\t1\n')
            z.writestr('d.csv','gene_id,logFC,FDR\nx,2.5,0.001\n')
            z.writestr('m.csv','sample_id,condition\na1,A\na2,A\nb1,B\nb2,B\n')
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp)/'draft'
            guided=Path(tmp)/'interactive'
            replies=['0','1','2','counts source','B','A','direction','b1,b2','a1,a2',
                     'sample evidence','independent','replicates','BH','<','0.05','fold','>','2',
                     'threshold evidence','yes','species','gene_id','ref','reference source',
                     'method','1','1','filter','GO','fixture','yes','']
            with patch.object(pr,'fetch',side_effect=[doc,data.getvalue()]),patch('sys.argv',['teach','--guided','--paper','PMC321','--out',str(guided)]),patch('builtins.input',side_effect=replies):
                self.assertEqual(teach.main(),2)
                self.assertEqual(intake.read(guided/'analysis-project/plan.json')['abs_log2fc'],1)
            for mode in ('--learn','--guided'):
                folder=Path(tmp)/mode
                with patch.object(pr,'fetch',side_effect=[doc,data.getvalue()]),patch('sys.argv',['teach',mode,'--paper','PMC321','--out',str(folder)]),patch('builtins.input',side_effect=EOFError),self.assertRaises(EOFError):
                    teach.main()
                self.assertEqual(intake.read(folder/'draft/project.json')['status'],'pending')
                self.assertFalse((folder/'analysis').exists())
            with patch.object(pr,'fetch',side_effect=[doc,data.getvalue()]) as mock:
                self.assertEqual(intake.start('PMC321',base),2)
                self.assertEqual(mock.call_count,2)
            with patch('sys.argv',['teach','--run','--project',str(base),'--config','absent','--out',str(base/'x')]),self.assertRaises(SystemExit):
                teach.main()
            a=intake.read(base/'answers.template.json')
            a.update(counts=0,results=1,metadata=2,treatment='A',control='B',samples=dict(a1='A',a2='A',b1='B',b2='B'),
                correction='BH',p_op='<',alpha=.05,fc_unit='fold',fc_op='>',fc_value=2,
                min_count=1,min_samples=1,complete=True,confirmed=True,design='independent',databases=['GO'])
            for k,v in a.items():
                if v=='':a[k]='fixture'
            decisions=Path(tmp)/'a.json'
            project=Path(tmp)/'project'
            for name,value in [('alpha',None),('control','A'),('threshold_source',''),('samples',{}),('confirmed',False),('fc_op','')]:
                decisions.write_text(json.dumps({**a,name:value}))
                with self.assertRaises(ValueError):intake.finalize(base,decisions,project)
                self.assertFalse(project.exists())
            decisions.write_text(json.dumps(a))
            with patch('sys.argv',['teach','--learn','--project',str(base),'--answers',str(decisions),'--out',str(base.parent/'resume')]),patch.object(pr,'fetch',side_effect=AssertionError):
                self.assertEqual(teach.main(),2)
                self.assertTrue((base.parent/'resume-project/counts.tsv').exists())
                self.assertFalse((base.parent/'resume').exists())
            intake.finalize(base,decisions,project)
            self.assertEqual(intake.read(project/'plan.json')['abs_log2fc'],1)
            self.assertTrue((project/'metadata.tsv').exists())
