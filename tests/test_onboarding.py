import subprocess
import sys
import unittest
from pathlib import Path

from scripts.plant_annotation import check_scope


class Onboarding(unittest.TestCase):
    def test_subset_requires_separation(self):
        study = dict(id_system="Mixed (Ensembl Plants gene exact subset)", sets=[])
        with self.assertRaises(ValueError):
            check_scope(study, True)
        study["sets"].append(dict(separate=True, complete_significant_list=False))
        check_scope(study, True)
        with self.assertRaises(ValueError):
            check_scope(study, False)
        for key, value in [("separate", False), ("complete_significant_list", True)]:
            bad = dict(study["sets"][0], **{key: value})
            with self.assertRaises(ValueError):
                check_scope(dict(study, sets=study["sets"] + [bad]), True)

    def test_without_site_packages(self):
        cli = Path(__file__).resolve().parents[1] / "scripts" / "teach.py"
        p = subprocess.run([sys.executable, "-E", "-S", "-X", "utf8", str(cli),
                            "--guided", "--paper", "invalid", "--out", "."],
                           capture_output=True, encoding="utf8")
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("pip install -r requirements.txt", p.stderr)
        self.assertNotIn("Traceback", p.stderr)
