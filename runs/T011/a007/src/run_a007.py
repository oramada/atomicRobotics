"""T011 a007 R1/R2 constant-drive completion and Section 8 staged horizons from exact rest.

Original scheme C unchanged; engineN_ext used only for pwl u(t) (already verified in a006).
Every fresh solver slot runs in its own child OS process with a hard wall cap and
taskkill /F /T on timeout. Frozen parameters and tolerances are never relaxed. Pure ASCII.
"""
import sys
sys.dont_write_bytecode = True

import csv
import hashlib
import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = ROOT.parents[2]
sys.path.insert(0, str(ROOT / "src"))

import engineN_ext as eN  # noqa: E402
import wall_runner as wr  # noqa: E402

A006_DIR = REPO / "runs" / "T011" / "a006"


def sha256_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def verify_code_hashes():
    ch = json.loads((ROOT / "data" / "code_hashes.json").read_text(encoding="ascii"))
    mismatches = []
    for rel, h in ch.items():
        p = ROOT / rel
        if not p.is_file() or sha256_file(p) != h:
            mismatches.append(rel)
    if mismatches:
        raise RuntimeError("frozen code hash mismatch: %r" % mismatches)
    return len(ch)


def main():
    t_start_all = time.perf_counter()
    P4 = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    P = json.loads((ROOT / "params" / "a007_params.json").read_text(encoding="ascii"))
    R6 = json.loads((A006_DIR / "params" / "r12_params.json").read_text(encoding="ascii"))

    # 1. Verify frozen params consistency with a006 and verified extension hashes
    (ROOT / "pre_registration.md").read_bytes().decode("ascii")
    if sha256_file(ROOT / "src" / "engineN_ext.py") != P["expected_engine_ext_sha256"]:
        raise RuntimeError("engineN_ext sha256 differs from verified a006 version")
    a6_manifest_text = (A006_DIR / "SHA256SUMS.txt").read_text(encoding="ascii")
    a6_manifest = {}
    for line in a6_manifest_text.splitlines():
        if line.strip():
            d, rel = line.strip().split(None, 1)
            a6_manifest[rel.lstrip("*").replace("\\", "/")] = d
    for rel in ("src/engineN.py", "src/physicsN.py"):
        if sha256_file(ROOT / rel) != a6_manifest[rel]:
            raise RuntimeError("%s differs from sealed a006 author-scheme file" % rel)
    if P["grids"] != R6["grids"] or P["X0"] != R6["X0"]:
        raise RuntimeError("grid or X0 mismatch vs a006")
    if P["signals"]["pos_const"] != R6["signals"]["pos_const"]:
        raise RuntimeError("pos_const signal mismatch vs a006")
    if P["signals"]["neg_const"] != R6["signals"]["neg_const"]:
        raise RuntimeError("neg_const signal mismatch vs a006")

    n_hashed = verify_code_hashes()
    X0 = P["X0"]
    grids = P["grids"]
    S = P["signals"]
    caps = P["wall_caps"]
    B_cap = float(P["B_cap"])

    def kinks_for(sig_name, T):
        return [float(p[0]) for p in S[sig_name]["points"][1:] if 1e-15 < float(p[0]) < T - 1e-15] if S[sig_name]["type"] == "pwl" else []

    def make_slot(group, stage, rid, comp, sig_name, gnum, T, wall_cap, role):
        gr = grids["G%d" % gnum]
        return dict(
            group=group, stage=stage, run_id=rid, comp=comp, signal=sig_name,
            geometry="X0", role=role, grid=gnum, grid_row=gr, T=float(T),
            off_run_id="b0_%s_off_g%d" % (comp, gnum) if stage == "A" else ("%s_%s_off_g%d" % ("h2" if stage == "H02" else "h12", comp, gnum)),
            u_spec=S[sig_name], u_kinks=kinks_for(sig_name, float(T)),
            c=P["comps"][comp], X=X0, wall_cap_s=float(wall_cap),
        )

    # Build full ordered fresh slot plan
    fresh = []
    # Group 1: T = 0.05 s R1/R2 completion (2S2D off, pos, neg on G1-G3; 4S neg on G2-G3; 4S neg G1 already FAILED in a006)
    for gnum in (1, 2, 3):
        fresh.append(make_slot("G1_const_005", "A", "b0_2S2D_off_g%d" % gnum, "2S2D", "off", gnum, 0.05,
                               caps["off_by_grid"][str(gnum)], "R2_2S2D_const"))
    for gnum in (1, 2, 3):
        fresh.append(make_slot("G1_const_005", "A", "b0_2S2D_pos_const_g%d" % gnum, "2S2D", "pos_const", gnum, 0.05,
                               caps["pos_const_005_by_grid"][str(gnum)], "R2_2S2D_const"))
    for gnum in (1, 2, 3):
        fresh.append(make_slot("G1_const_005", "A", "b0_2S2D_neg_const_g%d" % gnum, "2S2D", "neg_const", gnum, 0.05,
                               caps["neg_const_005"], "R1_2S2D_neg_bounded"))
    for gnum in (2, 3):
        fresh.append(make_slot("G1_const_005", "A", "b0_4S_neg_const_g%d" % gnum, "4S", "neg_const", gnum, 0.05,
                               caps["neg_const_005"], "R1_4S_neg_bounded"))

    # Group 2: H02 staged horizon T = 0.2 s (~t_cross = 0.191157 s; 0.1667 tau_S, 0.6667 tau_D) on G1, G2
    for comp in ("4S", "2S2D"):
        for gnum in (1, 2):
            fresh.append(make_slot("G2_H02_020s", "H02", "h2_%s_off_g%d" % (comp, gnum), comp, "off", gnum, 0.2,
                                   caps["h02_off_by_grid"][str(gnum)], "sec8_staged_0p2s"))
            fresh.append(make_slot("G2_H02_020s", "H02", "h2_%s_pos_const_g%d" % (comp, gnum), comp, "pos_const", gnum, 0.2,
                                   caps["h02_pos_by_grid"][str(gnum)], "sec8_staged_0p2s"))

    # Group 3: H12 staged long horizon T = 1.2 s (= tau_S, = 4 tau_D) on G1 only (exploratory single-grid)
    for comp in ("4S", "2S2D"):
        fresh.append(make_slot("G3_H12_1p2s", "H12", "h12_%s_off_g1" % comp, comp, "off", 1, 1.2,
                               caps["h12_off_g1"], "sec8_staged_1p2s_G1_exploratory"))
        fresh.append(make_slot("G3_H12_1p2s", "H12", "h12_%s_pos_const_g1" % comp, comp, "pos_const", 1, 1.2,
                               caps["h12_pos_g1"], "sec8_staged_1p2s_G1_exploratory"))

    # Validate all slot specs and u_fn bounds before any simulation
    sum_reserves = 0.0
    u_samples_checked = 0
    for sp in fresh:
        wr.validate_slot_spec(sp)
        case_j = wr.make_case_j(P4, sp)
        uf = eN.make_u_fn(case_j["u_spec"])
        T = case_j["T"]
        max_abs_u = 0.0
        for j in range(1001):
            tq = T * j / 1000.0
            uq = float(uf(tq))
            max_abs_u = max(max_abs_u, abs(uq))
            u_samples_checked += 1
        if max_abs_u > 1.0 + 1e-12:
            raise RuntimeError("u bound violated in %s: max|u|=%r" % (sp["run_id"], max_abs_u))
        sum_reserves += float(sp["wall_cap_s"]) + wr.OVERHEAD_S

    # Section 8 horizon planning written BEFORE any solver slot runs
    nominal_cells = {g: {"A": 0.05 / grids["G%d" % g]["k_max"], "H02": 0.2 / grids["G%d" % g]["k_max"],
                         "H12": 1.2 / grids["G%d" % g]["k_max"]} for g in (1, 2, 3)}
    horizon_plan = dict(
        tau_S_s=1.2, tau_D_s=0.3, isolated_t_cross_s=0.19115742524083512,
        windows_ms=[5.0, 20.0, 50.0],
        note="Expected substeps formula est_subs = nominal_cells + transient_extra_005*(T/0.05) using a006 Stage A transient extras (4S G1 1026-160=866, G2 1237-320=917, G3 1709-640=1069); planning estimate ONLY, OS wall caps are the hard bounds. Horizons 0.2 s and 1.2 s are exact multiples of k_cell on used grids and multiples of 0.01 s tick.",
        stages=[
            dict(stage="A", T=0.05, grids=[1, 2, 3], T_over_tau_S=0.05 / 1.2, T_over_tau_D=0.05 / 0.3,
                 nominal_cells={str(g): int(nominal_cells[g]["A"]) for g in (1, 2, 3)}),
            dict(stage="H02", T=0.2, grids=[1, 2], T_over_tau_S=0.2 / 1.2, T_over_tau_D=0.2 / 0.3,
                 nominal_cells={str(g): int(nominal_cells[g]["H02"]) for g in (1, 2)}),
            dict(stage="H12", T=1.2, grids=[1], T_over_tau_S=1.0, T_over_tau_D=4.0,
                 nominal_cells={"1": int(nominal_cells[1]["H12"])},
                 credibility_scope="Single-grid G1 only: 3-grid net credibility NOT established."),
        ],
        slots=[dict(run_id=sp["run_id"], T=sp["T"], grid=sp["grid"],
                    nominal_cells=int(round(sp["T"] / sp["grid_row"]["k_max"])),
                    wall_cap_s=sp["wall_cap_s"], reserve_s=sp["wall_cap_s"] + wr.OVERHEAD_S)
               for sp in fresh],
    )
    (ROOT / "data" / "section8_horizon_plan.json").write_text(
        json.dumps(horizon_plan, indent=2) + "\n", encoding="ascii", newline="\n")

    preflight = dict(
        n_frozen_files_hash_verified=n_hashed,
        engine_ext_sha256=sha256_file(ROOT / "src" / "engineN_ext.py"),
        u_samples_checked=u_samples_checked,
        n_fresh_slots=len(fresh), n_copied_slots_planned=6,
        sum_hard_reserves_fresh_s=sum_reserves, B_cap=B_cap,
        all_fresh_slots_guaranteed_to_launch=(sum_reserves <= B_cap),
    )
    if not preflight["all_fresh_slots_guaranteed_to_launch"]:
        raise RuntimeError("hard reserve sum exceeds B_cap; fix pre-registration before freeze")
    (ROOT / "data" / "preflight_checks.json").write_text(
        json.dumps(preflight, indent=2) + "\n", encoding="ascii", newline="\n")

    # Context for wall_runner
    idx_name = "a007_runs_index.csv"
    src_idx_rows = {r["run_id"]: r for r in csv.DictReader(open(A006_DIR / "data" / "r12_runs_index.csv", newline="", encoding="ascii"))}
    ctx = dict(ROOT=ROOT, index_name=idx_name, rows=[], w_cum=0.0, budget_stopped=False,
               B_cap=B_cap, pr=dict(physics=P4["physics"], solver=P4["solver"], common_solver=P4["common_solver"]),
               label="a007_r12_horizons", source_index_lookup=src_idx_rows)

    # Group 0: copy verified 4S off and pos_const (6 runs) from sealed a006
    copied_ids = ["b0_4S_off_g1", "b0_4S_off_g2", "b0_4S_off_g3",
                  "b0_4S_pos_const_g1", "b0_4S_pos_const_g2", "b0_4S_pos_const_g3"]
    wr.copy_verified_from_sealed(
        ctx, "a006", A006_DIR / "data" / "runs", A006_DIR / "SHA256SUMS.txt",
        P["a006_manifest_sha256"], copied_ids, "G0_copied_4S_base", "A",
        lambda r: "b0_%s_off_g%d" % (r["comp"], int(r["grid"])))

    # Execute fresh slots in frozen priority order
    for sp in fresh:
        case_j = wr.make_case_j(P4, sp)
        row_meta = dict(group=sp["group"], stage=sp["stage"], run_id=sp["run_id"], comp=sp["comp"],
                        signal=sp["signal"], geometry=sp["geometry"], role=sp["role"],
                        grid=sp["grid"], grid_row=sp["grid_row"], T=sp["T"], off_run_id=sp["off_run_id"])
        wr.execute_slot(ctx, row_meta, case_j, sp["wall_cap_s"])

    rows = ctx["rows"]
    counts = {}
    for r in rows:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    done = dict(
        n_index_rows=len(rows), status_counts=counts, w_cum_harness_s=ctx["w_cum"],
        budget_stopped=ctx["budget_stopped"], B_cap=B_cap,
        wall_total_s=time.perf_counter() - t_start_all,
    )
    (ROOT / "data" / "run_summary.json").write_text(json.dumps(done, indent=2) + "\n", encoding="ascii", newline="\n")
    print("A007_RUN_DONE %s" % json.dumps(done))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
