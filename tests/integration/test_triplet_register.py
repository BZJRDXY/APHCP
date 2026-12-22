"""Controls for full-register and local observation consistency."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts"))
from triplet_register import (anchors, check_local, coord_state, count_shared, FLAGS,
                              mapped, optimal, resolve, runs, unpack_register)
from triplet_chain_lookup import positions
from triplet_chain_map import residue_state
from triplet_register_summary import author_agreement


class RegisterTests(unittest.TestCase):
    def test_shared_author_numbers_require_actual_overlap(self):
        self.assertEqual(author_agreement({1:"2A"},{3:"2A"}),(0,0))
        self.assertEqual(author_agreement({1:"2A",2:"3"},{1:"2a",2:"3"}),(2,1))

    def test_equal_sequence_not_number_matching(self):
        v=resolve(["MET","MSE","GLY"],["MET","MSE","GLY"],())
        self.assertEqual(v,("identical",1,3,3,0,0,[[1,1,3]]))

    def test_gapped_index(self):
        a=["A","B","C","D","E"]
        b=["A","B","X","C","D","E"]
        v=resolve(a,b,())
        self.assertEqual(v[-1],[[1,1,2],[3,4,3]])
        self.assertEqual(runs(mapped(v[-1]).items()),v[-1])

    def test_ends_with_reversed_role(self):
        a=list("ABCDE")
        b=list("FFABCDEQQ")
        self.assertEqual(resolve(a,b,())[-1],[[1,3,5]])
        self.assertEqual(resolve(b,a,())[-1],[[3,1,5]])

    def test_tie_keeps_only_consensus(self):
        v=resolve(list("MAAAKK"),list("MAAKK"),())
        self.assertEqual(v[0],"tied")
        self.assertEqual(v[1],3)
        self.assertEqual(v[-1],[[1,1,1],[5,4,2]])

    def test_tie_resolution_only_by_shared_reference(self):
        h=list("MAAAKK")
        a=list("MAAKK")
        ref=anchors([("S",3,6,12,15)],[("S",2,5,12,15)])
        resolved=resolve(h,a,ref)
        self.assertEqual(resolved[0],"resolved_by_register")
        self.assertEqual(resolved[-1],[[1,1,1],[3,2,4]])
        self.assertFalse(anchors([("T",3,6,12,15)],[("S",2,5,12,15)]))

    def test_budget_never_accepts_first_of_too_many(self):
        v=resolve(list("P"+"A"*260+"R"),list("P"+"A"*259+"R"),())
        self.assertEqual(v[0],"tie_limit")
        self.assertEqual(v[-1],[])

    def test_above_first_round_enumeration_cap(self):
        v=resolve(list("P"+"A"*88+"R"),list("P"+"A"*87+"R"),())
        self.assertEqual(v[0:2],("tied",88))
        self.assertEqual(v[-1],[[1,1,1],[90,89,1]])

    def test_ref_conflict_observable(self):
        x=list("MAPP")
        v=resolve(x,x,[(2,1,3)])
        self.assertEqual(v[5],3)
        self.assertEqual(v[-1],[[1,1,4]])

    def test_altloc_missing_ca(self):
        from types import SimpleNamespace
        ra=[SimpleNamespace(name="N",occ=1.,altloc="\0"),
            SimpleNamespace(name="CA",occ=0.,altloc="A")]
        class R(list):
            seqid="3A"
            name="GLY"
        self.assertEqual(residue_state(R(ra)),["3A","GLY",1])
        ra.append(SimpleNamespace(name="CA",occ=.2,altloc="B"))
        self.assertEqual(residue_state(R(ra)),["3A","GLY",11])

    def test_observability_identity_and_insertions(self):
        h=["LEU","GLY","HIS"]
        a=["LEU","GLY","GLN"]
        left=coord_state([[1,"11A","LEU",7],[2,"12","GLY",1],[3,"13","HIS",7]],h)
        right=coord_state([[1,"11B","LEU",7],[2,"12","GLY",7],[3,"13","GLN",7]],a)
        spans,w=unpack_register("unique",3,2,0,[[1,1,3]],h,a)
        self.assertEqual(count_shared(left,right,spans),(2,1,2))
        self.assertEqual(w,FLAGS["construct_difference"])
        self.assertEqual(check_local(left,right,"11A","11B","LEU","LEU",1,1,spans),0)
        self.assertTrue(check_local(left,right,"11a","11B","LEU","LEU",1,1,spans)&16)
        self.assertTrue(check_local(left,right,"12","12","GLY","GLY",2,2,spans)&32)
        self.assertTrue(check_local(left,right,"13","12","HIS","GLY",3,2,spans)&4)
        self.assertTrue(check_local(left,right,"13","13","HIS","GLN",3,3,[])&8)

    def test_microheterogeneity_not_silently_chosen(self):
        entry=coord_state([[1,None,None,16]],["GLY,ALA"])
        self.assertTrue(entry[5]&64)
        self.assertEqual(entry[1],0)

    def test_mask_insertion_boundary(self):
        left=coord_state([[1,"1","A",7],[2,"2","B",7],[4,"4","D",7]],list("ABCD"))
        right=coord_state([[1,"1","A",7],[3,"3","B",7],[4,"4","C",7],[5,"5","D",7]],list("AXBCD"))
        self.assertEqual(count_shared(left,right,[(1,1,1,1),(2,3,3,7)]),(3,3,3))

    def test_order_and_bounds(self):
        s=dict(deposited=["GLY","GLU"],observations={1:["1","GLY",7]})
        a=list(positions(s,s,[[1,1,2]]))
        self.assertTrue(a[0][-1])
        self.assertFalse(a[1][-1])
        for wrong in ([[2,1,1],[1,2,1]],[[1,1,3]],[[1,1,1],[2,1,1]]):
            with self.assertRaises(ValueError):
                list(positions(s,s,wrong))


if __name__=="__main__":
    unittest.main()
