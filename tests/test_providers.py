import gzip,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from scripts import providers as p
from scripts import public_record as pr

class Providers(unittest.TestCase):
    def test_geo(self):
        with tempfile.TemporaryDirectory() as t:
            out=Path(t)
            (out/'source').mkdir()
            e=dict(attachments=[],skipped=[])
            line='!Series_supplementary_file = ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE1nnn/GSE1234/suppl/'
            links='\n'.join(line+x for x in ['a.csv.gz','a.csv.gz','a.fastq.gz','RAW.tar','%2e%2e%2fdata.csv','x.bam.zip'])
            data=b'gene_id,a,b\nx,0,2\ny,3,4\n'
            with patch.object(p,'get',return_value=gzip.compress(data)) as get:
                p.geo_tables(out,e,'GSE1234',links)
                p.geo_tables(out,e,'GSE1235',links)
                get.assert_called_once()
            self.assertEqual(len(e['attachments']),2)
            self.assertEqual(e['attachments'][1]['derived_from'],e['attachments'][0]['sha256'])
            self.assertEqual(pr.scan(out,e)[0]['kind'],'counts_candidate')
    def test_plos(self):
        article=b'<article xmlns:xlink="http://www.w3.org/1999/xlink"><front><article-meta><article-id pub-id-type="doi">10.1371/journal.pone.0000001</article-id><article-title>Mock</article-title></article-meta></front><supplementary-material xlink:href="info:doi/10.1371/journal.pone.0000001.s001">(CSV)</supplementary-material></article>'
        with tempfile.TemporaryDirectory() as t,patch.object(p,'get',side_effect=[article,b'a,b\n',article]):
            e=pr.download('10.1371/journal.pone.0000001',Path(t))
            self.assertEqual(e['attachments'][0]['provider'],'PLOS')
            with self.assertRaises(ValueError):p.plos('10.1371/journal.pone.0000002',Path(t))
    def test_foreign(self):
        with self.assertRaises(ValueError):p.get('https://example.org/a.csv',100)
    def test_explicit_publisher_link(self):
        root=pr.xml(b'<article><supplementary-material href="https://media.springernature.com/table.xlsx"/><supplementary-material href="https://example.org/table.xlsx"/></article>')
        with patch.object(p,'attach') as attach:
            p.publisher_links(None,dict(attachments=[]),root)
            attach.assert_called_once()
            self.assertEqual(attach.call_args.args[-1],'Springer Nature')
