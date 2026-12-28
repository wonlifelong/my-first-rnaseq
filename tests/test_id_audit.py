import gzip,tempfile,unittest,zipfile
from pathlib import Path
from scripts.id_audit import parse,discover,resolve,trust,sha

class Ids(unittest.TestCase):
    def test_gtf(self):
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/'merge.gtf.gz'
            with gzip.open(f,'wt') as w:
                w.write('#!genome-version V1\n1\tX\ttranscript\t1\t9\t.\t+\t.\tgene_id "MSTRG.1"; transcript_id "T"; ref_gene_id "G"; reference_id "R"; ref_gene_name "not_ID";\n')
            _,_,direct,via,ev,h=parse(f)
            self.assertEqual(direct['MSTRG.1'],{'G'})
            self.assertEqual(via['MSTRG.1'],{'R'})
            self.assertEqual(len(ev['MSTRG.1']),2)
            self.assertEqual(list(resolve(['MSTRG.1'],{'G'},{'R':{'G'}},direct,via))[0][-1],'verified_bridge')
            self.assertIn('one_to_many',list(resolve(['MSTRG.1'],{'G','H'},{'R':{'H'}},direct,via))[0][-1])
            c=Path(d)/'counts.tsv'
            c.write_text('mock')
            study=dict(doi='synthetic',species='mock',reference=dict(analysis='V1'))
            meta=dict(doi='synthetic',species='mock',build='V1',counts_sha256=sha(c),file_sha256=sha(f),member=None,annotation_release='v',same_assembly_reviewed=True,evidence='mock')
            self.assertTrue(trust(meta,f,None,Path(d),study,'v',h))
            for k,v in [('species','other'),('counts_sha256','x'),('annotation_release','v2'),('same_assembly_reviewed',False)]:
                self.assertFalse(trust({**meta,k:v},f,None,Path(d),study,'v',h))
    def test_gff(self):
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/'a.zip'
            with zipfile.ZipFile(f,'w') as z:
                z.writestr('a.gff3','1\tX\tgene\t1\t9\t.\t+\t.\tID=gene:g;gene_id=g\n1\tX\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=gene:g\n')
            g,t,*_=parse(*next(discover(Path(d))))
            self.assertEqual(t['t'],{'g'})
            self.assertEqual(list(resolve(['t'],g,t,{},{}))[0][-1],'transcript_or_unresolved')
            self.assertEqual(list(resolve(['t'],g,t,{}, {},sensitivity=True))[0][-1],'parent_sensitivity')
    def test_conflict(self):
        rows=list(resolve(['g','m','n','MSTRG.4'],{'g','h'}, {},{'m':{'g','h'},'n':{'h'}},{}))
        self.assertEqual([r[-1] for r in rows],['many_to_one','one_to_many,many_to_one','many_to_one','missing,unverified_assembly'])
    def test_no_strip(self):
        self.assertEqual(list(resolve(['g.1'],{'g'},{},{},{}))[0][-1],'missing')
