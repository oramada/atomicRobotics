"""File and interface checks only; no optimizer, physical step or scientific task."""
import unittest
import json, tempfile, io
from contextlib import redirect_stdout
from pathlib import Path
import numpy as np
from atomlab.io import Body,Panel,disjoint,check_new,ledger,save,config
from atomlab.boundary import groups_ok
from atomlab.__main__ import main

class Contracts(unittest.TestCase):
    def setUp(self):
        d=tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.root=Path(d.name)
        self.p=config("protocol.json")
    def test_labels_blocked(self):
        p=self.root/"data.npz"
        np.savez(p,xyz=np.eye(3),properties=np.ones((3,4)),parts=np.ones(3))
        with self.assertRaises(ValueError):Body.read(p,self.p["analysis"])
    def test_unknown_order(self):
        with self.assertRaises(ValueError):groups_ok([[0,1],[1,2]],4)
    def test_overwrite(self):
        dst=self.root/"a.json";save(dst,{})
        with self.assertRaises(FileExistsError):save(dst,{})
    def panel(self,ids,ctx):
        return Panel(np.array(ids),np.array(ctx),None,None,None)
    def test_context_leak(self):
        a=self.panel([1,2],[1,2]);b=self.panel([3,4],[2,3])
        with self.assertRaises(ValueError):disjoint(a,b)
    def test_source_leak(self):
        a=self.panel([1,2],[10,20]);b=self.panel([3,4],[30,40]);c=self.panel([5,1],[50,60])
        with self.assertRaises(ValueError):check_new(c,{"fit":ledger(a),"select":ledger(b)})
    def test_preflight(self):
        s=io.StringIO()
        with redirect_stdout(s):main(["preflight"])
        r=json.loads(s.getvalue())
        self.assertEqual(r["launches"],0)
        self.assertFalse(r["official_mission_runner"])
    def test_malformed(self):
        dst=self.root/"q.npz"
        np.savez(dst,source=np.array([1,1]),context=np.array([3,4]),
                 pose=np.zeros((2,3,3)),drive=np.zeros((2,3)),response=np.zeros((2,3)))
        with self.assertRaises(ValueError):Panel.read(dst,3)

class RejectInvalidResults(unittest.TestCase):
    def test_mission_ledger_missing_arms(self):
        from atomlab.inference import missions
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/"bad.npz"
            np.savez(f,source=np.arange(3),stratum=np.arange(3))
            with self.assertRaises(ValueError):missions(f,config("protocol.json"))
    def test_triples_require_all_subsets(self):
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/"bad.npz";out=Path(d)/"out.json"
            np.savez(f,source=np.arange(4096),response=np.zeros((4096,7,4)))
            with self.assertRaises(ValueError):main(["triples","--results",str(f),"--out",str(out)])
            self.assertFalse(out.exists())
    def test_extra_columns(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"bad.npz"
            np.savez(p,source=np.arange(2),context=np.arange(2),pose=np.zeros((2,3,3)),
                drive=np.zeros((2,3)),response=np.zeros((2,3)),labels=np.ones(2))
            with self.assertRaises(ValueError):Panel.read(p,3)
    def test_no_repeated_source_in_missions(self):
        from atomlab.inference import missions
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/"bad.npz"
            n=65536
            np.savez(f,source=np.zeros(n,dtype=int),stratum=np.repeat(np.arange(16),4096),
                **{k:np.zeros((n,2,2),np.uint8) for k in ('E','P','H','C','U','F')})
            with self.assertRaises(ValueError):missions(f,config("protocol.json"))
if __name__=="__main__":unittest.main()
