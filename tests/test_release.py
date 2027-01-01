"""Checks against the Git candidate set, also usable from a source archive."""
import re, subprocess, unittest, shutil
from PIL import Image
from pathlib import Path
from scripts import assessment, classroom
from scripts.student_project import student
from unittest.mock import patch
import tempfile,json
from types import SimpleNamespace

ROOT=Path(__file__).resolve().parents[1]

def candidates():
    if (ROOT/'.git').exists() and shutil.which('git'):
        data=subprocess.check_output(['git','ls-files','-z','--cached','--others','--exclude-standard'],cwd=ROOT)
        return [ROOT/name.decode('utf8') for name in data.split(b'\0') if name]
    return [p for d in ('scripts','references','examples','tests','.github','docs') for p in (ROOT/d).rglob('*')
            if p.is_file() and '__pycache__' not in p.parts]+[p for p in ROOT.iterdir() if p.is_file() and not p.name.startswith('.')]

class Release(unittest.TestCase):
    def test_ignore_local_studies(self):
        if not (ROOT/'.git').exists() or not shutil.which('git'):
            self.skipTest('Git working tree only')
        for name in ('unpublished/counts.tsv','raw.fastq.gz','sample.bam','private.pem','.env','runs/first/confirmed.json'):
            self.assertEqual(subprocess.run(['git','check-ignore','-q','--',name],cwd=ROOT).returncode,0,name)

    def test_biomart_does_not_relabel(self):
        from scripts.plant_annotation import build
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            (p/'assessment.json').write_text(json.dumps(dict(species='fixture',id_system='mixed')))
            with self.assertRaisesRegex(ValueError,'BioMart'):
                build(p/'cache',p/'out',False,p,'test_gene','abc')
            self.assertFalse((p/'out').exists())

    def test_payload(self):
        files=candidates()
        self.assertIn(ROOT/'LICENSE',files)
        for p in files:
            with self.subTest(file=p):
                self.assertFalse(p.is_symlink())
                self.assertLess(p.stat().st_size,1024**2)
                raw=p.read_bytes()
                if p.parent==ROOT/'docs/previews' and p.suffix=='.png':
                    with Image.open(p) as preview:
                        self.assertEqual(preview.format,'PNG')
                        preview.verify()
                    with Image.open(p) as preview:
                        preview.load()
                        metadata=repr(preview.info)
                    data=raw.decode('latin1')+'\n'+metadata
                else:
                    data=p.read_text('utf8')
                    self.assertNotIn('\0',data)
                self.assertFalse(re.search(r'(?i)(?:[a-z]:[\\/]+(?:users|program files)[\\/]+|(?<![\w.])/(?:home|Users)/[^/\s]+/|-----BEGIN [A-Z ]*PRIVATE KEY-----|gh[pousr]_[a-zA-Z0-9]{30,})',data))
                if p.suffix=='.md':
                    for link in re.findall(r'\]\(([^)\s]+)\)',data):
                        if link.startswith(('https://','http://','#')):continue
                        target=(p.parent/link.split('#')[0]).resolve()
                        self.assertTrue(target.is_relative_to(ROOT) and target.exists(),link)

    def test_skill(self):
        header=(ROOT/'SKILL.md').read_text('utf8').split('---',2)[1]
        self.assertRegex(header,r'(?m)^name: my-first-rnaseq$')
        desc=re.search(r'(?m)^description: (.+)$',header)[1]
        self.assertLessEqual(len(desc),1024)
        self.assertEqual(len(classroom.cards),8)

    def test_unverified_snapshot(self):
        p=dict(contrast=['a','b'],species='s',id_system='x',methods_source='mock',
               reference=dict(paper=None,analysis=None,source='mock'))
        with self.assertRaisesRegex(ValueError,'参考版本'):
            assessment.gate(p,{},dict(contrast=['condition','a','b'],plan=dict(treatment='a',control='b')),True)

    def test_learner_threshold_prompt(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t)
            out=root/'out'
            out.mkdir()
            for name in ['counts.tsv','metadata.tsv','assignment.tsv']:
                shutil.copy(ROOT/'examples/standard'/name,root/name)
            p=json.loads((ROOT/'examples/standard/plan.json').read_text())
            del p['min_count'],p['min_samples']
            p.update(min_total=10,p_op='<=',results_alpha=.1)
            (root/'plan.json').write_text(json.dumps(p))
            args=SimpleNamespace(out=out,project=root,run=False,learn=False,rscript='unused')
            def fake(cmd,**kw):
                self.assertIn(root/'assignment.tsv',cmd)
                self.assertIn('--check-only',cmd)
                (out/'preflight').mkdir()
                assessment_info=dict(formula='~batch+condition',independent_units_per_condition={},residual_df=9,warnings=[])
                (out/'preflight/analysis_parameters.json').write_text(json.dumps(assessment_info))
                return SimpleNamespace(returncode=0)
            from scripts.paper_flow import read,write,digest,rows
            with patch('subprocess.run',side_effect=fake),patch('builtins.input',side_effect=['yes','no']),patch('builtins.print') as output:
                self.assertEqual(student(args,dict(problems=[],recommendation='ok'),ROOT/'scripts',read,write,digest,rows),2)
                self.assertIn('BH <= 0.05',str(output.call_args_list))
                self.assertIn('总计数 ≥ 10',str(output.call_args_list))
            self.assertFalse((out/'confirmed.json').exists())
