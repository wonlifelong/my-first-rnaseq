import unittest

from scripts.go_wizard import extract
from scripts.intake import selected_ids


class Teaching(unittest.TestCase):
    def setUp(self):
        self.rows = []
        for i, direction in enumerate(("Down", "Up")):
            self.rows.extend([(direction+"-regulated DEGs",), ("Pathway","Enrichment FDR"),
                              ("GO:000000"+str(i+1)+" term",.01),
                              ("GO:000000"+str(i+3)+" term",.001)])

    def test_direction_and_boundary(self):
        terms = extract(self.rows,"<=",.01)
        self.assertEqual(len(terms),4)
        self.assertEqual(terms[0],("GO","down","GO:0000001"))
        self.assertEqual(len(extract(self.rows,"<",.01)),2)

    def test_ambiguous(self):
        for rows in [self.rows[:4],self.rows+self.rows,self.rows+[("GO:0000002",.01)],
                     self.rows+[("bad",0)],self.rows+[("GO:0000007","NaN")]]:
            with self.assertRaises(ValueError):
                extract(rows,"<=",.01)

    def test_sample_selection(self):
        self.assertEqual(selected_ids("#2,1",["a","b"]),["b","a"])
        self.assertEqual(selected_ids("1,2",["2","1"]),["1","2"])
        with self.assertRaises(ValueError):
            selected_ids("#0",["a"])
