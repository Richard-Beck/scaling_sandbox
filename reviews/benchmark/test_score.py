"""Small fixtures independent of the microscopy files."""
import json
import unittest
import numpy as np
from extract import reduce_pair
from score import score, match


def frame(*ids):
    return [{i: [8, {str(j): 8} if j else {}] for i,j in ids},
            {str(j): 8 for _,j in ids if j}]


def trial(src, dst, children, edges):
    a, b = frame(*src.items()), frame(*dst.items())
    r = dict(src=dict.fromkeys(src,'H'), dst=dict.fromkeys(dst,'H'),
             focal='A', group='challenge', children=children)
    return score(r,[a,b,edges])


class Scoring(unittest.TestCase):
    def test_swap(self):
        s = trial(dict(A=1,B=2),dict(A=9,B=8),dict(A=['A'], B=['B']),[(1,8),(2,9)])
        self.assertEqual((s['event_ok'],s['exact'],s['wrong_dest'],s['fp'],s['fn']), (2,0,2,2,2))

    def test_other_parent(self):
        s = trial(dict(A=1),dict(A=9),dict(A=['A']),[(1,9),(3,9),(7,8)])
        self.assertEqual((s['tp'],s['fp'],s['exact'],s['merges'],s['merge_src']), (1,1,0,1,1))

    def test_fork(self):
        for links, expected in [([(1,8),(1,9)],(1,0,0)), ([(1,8)],(0,0,1)),
                                ([(1,9),(1,7)],(0,1,1)), ([(1,8),(1,9),(1,7)],(0,1,0))]:
            s=trial(dict(A=1),dict(A1=8,A2=9),dict(A=['A1','A2']),links)
            self.assertEqual((s['div_exact'],s['fp'],s['fn']),expected)

    def test_terminal(self):
        for label, links, ok in [(1,[],1),(1,[(1,7)],0),(0,[],0)]:
            s=trial(dict(A=label),{},dict(A=[]),links)
            self.assertEqual((s['end_exact'],s['n']),(ok,1))

    def test_no_destination_mask(self):
        s=trial(dict(A=5),dict(A=0),dict(A=['A']),[(5,6)])
        self.assertEqual((s['missing_target'],s['link_mask'],s['link_assoc'],s['fp']), (1,1,0,1))

    def test_unmatched_source(self):
        s=trial(dict(A=0),dict(A=9),dict(A=['A']),[(3,9)])
        self.assertEqual((s['missed_src'],s['exact'],s['fp'],s['fn']), (1,0,1,1))

    def test_one_to_one(self):
        p=[{'A':[8,{'1':8}], 'B':[8,{'1':8}]},{'1':16}]
        self.assertEqual(len(match(p,.50)),1)
        self.assertEqual(len(match(p,.51)),0)

    def test_external_merger(self):
        src=np.zeros((1040,1408),np.uint16)
        dst=src.copy()
        src[0,:2]=1
        src[0,4:6]=3
        dst[0,8:10]=9
        data=reduce_pair(src,dst,[(1,9),(3,9)],[{'A':np.arange(2)},{}])
        r=dict(src={'A':'H'}, dst={}, children={'A':[]}, focal='A', group='random')
        s=score(r,json.loads(json.dumps(data)))
        self.assertEqual((s['merges'],s['fp'],s['end_exact']),(1,1,0))

    def test_mixed_fork(self):
        r=dict(src={'A':'H'}, dst={'A1':'H','A2':'L'}, children={'A':['A1','A2']},
               focal='A',group='random')
        s=score(r,[frame(('A',1)),frame(('A1',2),('A2',3)),[(1,2),(1,3)]])
        self.assertEqual((s['exact'],s['hi_n'],s['hi_links'],s['hi_tp']),(1,0,1,1))

    def test_uncropped(self):
        src=np.zeros((1040,1408),np.uint16)
        src[0,:5]=5
        masks=[{'A':np.arange(2)},{}]
        record=json.loads(json.dumps(reduce_pair(src,src,[(5,5)],masks)))
        self.assertFalse(match(record[0],.5))
        self.assertEqual(match(record[0],.4),{'A':5})


if __name__ == '__main__':
    unittest.main()
