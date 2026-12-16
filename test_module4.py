import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
import random
from run_real_data import calculate, ROOT, read_fasta
from tm_detection import find_tm_regions as find, analyze_protein, evaluate, overlaps

class Tests(unittest.TestCase):
    def test_examples(self):
        self.assertEqual(calculate().to_csv(index=False).splitlines(), (ROOT/'tm_results.csv').read_text().splitlines())
    def test_threshold(self):
        self.assertEqual(find([1.6,1.599,float('nan')]),[])
        self.assertEqual(find([1.60001]),[(1,19)])
    def test_adjacent(self):
        self.assertEqual(find([2,2], centers=[10,29]),[(1,19),(20,38)])
    def test_shared(self):
        self.assertEqual(find([2,2], centers=[10,28]),[(1,37)])
    def test_order(self):
        self.assertEqual(find([2,2],centers=[35,10]),[(1,19),(26,44)])
    def test_clip(self):
        self.assertEqual(find([2,2],centers=[1,40],seq_len=40),[(1,10),(31,40)])
    def test_empty(self):
        self.assertEqual(find([]),[])
        self.assertIsNone(analyze_protein('short',[1],[],[])['max_window_mean'])
    def test_bad_inputs(self):
        for args in [dict(window=4),dict(window=0),dict(window=-1),dict(centers=[]),
                     dict(centers=[1.5]),dict(centers=[0]),dict(centers=[70],seq_len=30),
                     dict(seq_len=50),dict(threshold=float('nan'))]:
            with self.subTest(args=args):
                with self.assertRaises(ValueError): find([2],**args)
        for h,H,k in [([],[],[]),([1]*19,[float('nan')],[]),([1]*19,[2],[(5,2)]),([1]*19,[2],[(0,2)])]:
            with self.assertRaises(ValueError): analyze_protein('x',h,H,k)
    def test_reference(self):
        self.assertTrue(overlaps((2,3),(3,6)))
        self.assertFalse(overlaps((2,3),(4,6)))
        self.assertEqual(evaluate([],[(1,3)])['sensitivity'],0)
        self.assertIsNone(evaluate([],[])['sensitivity'])
        self.assertEqual(evaluate([(1,3)],[])['false_positives'],1)
        self.assertEqual(evaluate([(1,20)],[(1,3),(15,18)])['n_detected'],2)
        self.assertEqual(evaluate([(1,3),(5,6)],[(1,20)])['n_detected'],1)
    def test_fasta(self):
        with TemporaryDirectory() as d:
            p=Path(d)/'a.fa'
            for bad in ['','>x','>x\nAXB','>x\nAA\n>x\nAA','AA']:
                p.write_text(bad)
                with self.assertRaises(ValueError):read_fasta(p)
            p.write_text('>x\n  a v\n r')
            self.assertEqual(read_fasta(p),{'x':'AVR'})
    def test_random(self):
        rng=random.Random(42)
        for _ in range(1000):
            n=rng.randint(1,120)
            w=rng.choice([1,3,5,19])
            H=[rng.choice([1.5,1.6,1.7,2.0]) for i in range(max(0,n-w+1))]
            groups=[]
            for i,v in enumerate(H,1):
                if v<=1.6:continue
                residues=set(range(i,i+w))
                if groups and groups[-1]&residues: groups[-1]|=residues
                else: groups.append(residues)
            self.assertEqual(find(H,window=w,seq_len=n),[(min(g),max(g)) for g in groups])

if __name__=='__main__':
    unittest.main(verbosity=2)
