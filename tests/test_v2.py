"""Administrative and rejection paths only. No generated treatment, fit, forecast or physical call."""
import io,json,tempfile,unittest
from contextlib import redirect_stdout
from pathlib import Path
import numpy as np
from atomlab import blind
from atomlab.io import config
from atomlab.__main__ import main
from atomlab.search import schedule
from atomlab.inference import missions,panel

class VersionTwo(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path=Path(tmp.name)/"bad.npz"
        self.p=config("protocol.json")
    def test_ledger(self):
        self.assertEqual(sum(self.p['slots'].values()),128)
        self.assertEqual(self.p['slots']['H2']+self.p['slots']['H3'],14)
    def test_design_dimensions(self):
        self.assertEqual(len(self.p["substrates"]),5)
        self.assertEqual(set(self.p["arms"]),{"E","P","H","N0"})
        self.assertEqual(self.p["panels"]["transfer"],16384)
    def test_schedule_metadata(self):
        v=list(schedule())
        self.assertEqual(len(v),32)
        self.assertTrue(all(row['fresh']+row['parents']==48 for row in v))
    def test_old_config_rejected(self):
        f=self.path.with_suffix(".json")
        self.p["family"]=64
        f.write_text(json.dumps(self.p))
        with self.assertRaises(ValueError):config(f)
    def test_blind_coordinates_blocked(self):
        np.savez(self.path,source=[1],context=[2],drive=[3],motion=[4],xyz=[0])
        with self.assertRaises(ValueError):blind.read(self.path,512)
    def test_blind_no_future_column(self):
        np.savez(self.path,source=[1],context=[2],drive=[3],motion=[4],future=[0])
        with self.assertRaises(ValueError):blind.read(self.path,512)
    def test_legacy_mission_columns_rejected(self):
        np.savez(self.path,source=[1],stratum=[2],whole=[0],replace=[0],sham=[0],compose=[0],reuse=[0],fresh=[0])
        with self.assertRaises(ValueError):missions(self.path,self.p)
    def test_no_merged_replacement(self):
        np.savez(self.path,source=[1],stratum=[0],W=[1],R=[1],B=[1],E=[1])
        with self.assertRaises(ValueError):panel(self.path,"WRB",8,512)
    def test_preflight_never_launches(self):
        f=io.StringIO()
        with redirect_stdout(f):main(["preflight"])
        x=json.loads(f.getvalue())
        self.assertEqual(x["per_matched_set"]["solver_grid_executions"],1622016)
        self.assertEqual(x["launches"],0)
