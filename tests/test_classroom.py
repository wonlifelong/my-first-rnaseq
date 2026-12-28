import contextlib,io,tempfile,unittest,json
from pathlib import Path
from unittest.mock import patch
from scripts import teach as cli
from scripts.classroom import probe
from scripts.compare_lists import check_scope
from scripts.assessment import opposite

class Classroom(unittest.TestCase):
    def call(self,*args):
        with patch("sys.argv",["teach",*map(str,args)]):
            return cli.main()

    def test_tour(self):
        buf=io.StringIO()
        with patch.object(cli,"probe",side_effect=AssertionError),contextlib.redirect_stdout(buf):
            self.assertEqual(self.call("--learn","--tour"),0)
        self.assertEqual(buf.getvalue().count("能说什么"),8)

    def test_no_default(self):
        with self.assertRaises(SystemExit):
            self.call("--guided","--out","unused")

    def test_resource(self):
        with patch("scripts.classroom.available",return_value=1024):
            r=probe(Path.cwd(),"not_a_real_Rscript",Path("examples/standard/counts.tsv"))
        self.assertTrue(r["problems"])
        self.assertIn("counts",r["recommendation"])
        self.assertEqual(r["matrix"],[1200,12])
        self.assertEqual(r["download_bytes"],0)

    def test_decline(self):
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)/"out"
            with patch.object(cli,"probe",return_value={"recommendation":"test","problems":[]}),patch("subprocess.run",side_effect=AssertionError),patch("builtins.input",return_value="no"):
                self.assertEqual(self.call("--guided","--project","examples/standard","--out",d),2)
            self.assertFalse((d/"confirmed.json").exists())

    def test_scope(self):
        p=dict(species='mock',id_system='gene',reference='v1',doi='fixture',
               scope_source='table',complete_significant_list=True,
               rule=dict(prob='padj',p_op='<=',p=.05,fc_op='>',abs_log2fc=1))
        check_scope(p,p)
        for k,v in [('complete_significant_list',False),('id_system','other'),('reference','v2'),
                    ('rule',dict(p['rule'],p_op='<'))]:
            with self.assertRaises(ValueError):check_scope(p,{**p,k:v})
        self.assertEqual(opposite({"a":1,"b":-1},{"a":{"log2FoldChange":"-1"},"b":{"log2FoldChange":"NA"}}),(1,1))
