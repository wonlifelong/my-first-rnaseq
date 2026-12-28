import unittest
from scripts.assessment import compare, gate, effect, overlap, EX,TOL,TREND,PART,DIFF,NA


class Assessment(unittest.TestCase):
    def test_gate(self):
        p = dict(species="plant", id_system="gene", methods_source="table",
                 contrast=["A","B"], reference=dict(paper="v1",analysis="v1",source="methods"))
        s = dict(analysis_species="plant",analysis_id_system="gene",analysis_contrast=["A","B"],evidence="manifest")
        log = dict(contrast=["condition","A","B"],plan=dict(treatment="A",control="B"))
        gate(p,s,log,False)
        for target,key,value in [(p["reference"],"analysis","v2"),(p["reference"],"paper",None),
                                  (s,"analysis_id_system","transcript"),(log,"contrast",["condition","B","A"])]:
            before = target[key]
            target[key] = value
            with self.assertRaises(ValueError):
                gate(p,s,log,False)
            target[key] = before

    def test_effect(self):
        self.assertEqual([effect(1,x,.0005) for x in [1,1.0005,1.0006,-1,None]], [EX,TOL,TREND,DIFF,NA])
        self.assertEqual(overlap({1,2},{2,3}),PART)
        self.assertEqual(overlap(set(),set()),NA)

    def test_incomplete(self):
        data = []
        compare({"a":1},{"a":1},False,.0005,lambda *r:data.append(r))
        self.assertEqual(len(data),1)
        self.assertEqual(data[0][3],NA)
        self.assertNotIn("%",data[0][-1])

    def test_constant(self):
        data = []
        compare({"a":1,"b":1},{"b":-1,"a":2},True,.0005,lambda *r:data.append(r))
        self.assertEqual(data[-1][3],NA)
        self.assertEqual(data[-2][3],PART)

    def test_exact_id_join(self):
        data = []
        compare({"a":1,"b":2,"c":3},{"b":2,"a":1,"d":3},True,.0005,lambda *r:data.append(r))
        self.assertIn("0.50000000",data[0][-1])
        self.assertIn("r = 1.00000000",data[-1][-1])
