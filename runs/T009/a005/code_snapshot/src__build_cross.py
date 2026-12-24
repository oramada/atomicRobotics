"""T009 a005: build cross control S1F2 (mu=0.325 and initial w=0) from frozen a004 params."""
import sys
sys.dont_write_bytecode = True
import copy, hashlib, json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[4]
SRC = REPO / "runs" / "T009" / "a004" / "params" / "p3_params.json"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    src_sha = sha256(SRC)
    pj = json.loads(SRC.read_text(encoding="ascii"))
    if src_sha != "a91b19eeccde35e9081d6f536654131f3acfe65e861c7ce835d5ea4f3f31dfff":
        raise RuntimeError("unexpected a004 params hash " + src_sha)
    f0 = copy.deepcopy(pj["controls"]["F0"])
    cross = copy.deepcopy(pj["controls"]["F2"])
    case = cross["case"]
    case["case_id"] = "p3_S1F2"
    for i in range(3):
        case["initial_state"]["w"][i] = [0.0, 0.0, 0.0]
    phys = copy.deepcopy(cross["physics"])
    phys["mu"] = 0.5 * float(pj["controls"]["F0"]["physics"]["mu"])
    controls = {"F0": f0,
                "S1F2": dict(case=case, physics=phys,
                             description="S1F2 cross diagnostic control: mu=0.325 and initial w=0",
                             diagnostic_control=True, construction=None)}
    out = dict(task="T009", attempt="a005",
               part="Part 3 cross control S1F2 (friction-spin interaction)",
               source=dict(a004_params="runs/T009/a004/params/p3_params.json",
                           a004_params_sha256=src_sha),
               physics=pj["physics"], solver=pj["solver"], common_solver=pj["common_solver"],
               grids=pj["grids"], tolerances=pj["tolerances"], floors=pj["floors"],
               rule=pj["rule"], control_order=["F0", "S1F2"],
               diagnostic_controls=["S1F2"], controls=controls,
               notes=["F0 read-only from a002; only S1F2 runs g3-g7 with unchanged scheme C, gates, Newton 1e-12",
                      "S1F2 overrides mu=0.325 and initial w=0 only"])
    dst = ROOT / "params" / "p3_params.json"
    dst.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="ascii")
    print("WROTE", dst)
    print("A005_PARAMS_SHA256", sha256(dst))
    print("S1F2 mu", phys["mu"], "w0", case["initial_state"]["w"])


if __name__ == "__main__":
    main()
