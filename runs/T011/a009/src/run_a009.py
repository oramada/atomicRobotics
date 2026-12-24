"""T011 a009 frozen harness: waveforms, R3 symmetry, R4 five-composition sweep.

Uses wall_runner child-process hard OS wall caps (byte-identical to smoke-tested a008
wall_runner.py). Original scheme C and physicsN unchanged; engineN_ext pwl/sine signals
validated before launch. Pure ASCII.
"""
import sys
sys.dont_write_bytecode = True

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
    t_all0 = time.perf_counter()
    P4 = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    P = json.loads((ROOT / "params" / "a009_params.json").read_text(encoding="ascii"))
    (ROOT / "pre_registration.md").read_bytes().decode("ascii")

    a6_manifest = {}
    for line in (A006_DIR / "SHA256SUMS.txt").read_text(encoding="ascii").splitlines():
        if line.strip():
            d, rel = line.strip().split(None, 1)
            a6_manifest[rel.lstrip("*").replace("\\", "/")] = d
    for rel in ("src/engineN.py", "src/physicsN.py"):
        if sha256_file(ROOT / rel) != a6_manifest[rel]:
            raise RuntimeError("%s differs from sealed a006 author scheme" % rel)
    if sha256_file(ROOT / "src" / "engineN_ext.py") != "20a64c1ec1ebf09b9d634be24405a99c220ab752a806bab1dc599f799a3dd499":
        raise RuntimeError("engineN_ext sha mismatch vs verified a006 extension")
    if sha256_file(ROOT / "src" / "wall_runner.py") != "f1120a2e6d1e3f27dbce1bf74398d69b19367b5428a224473b3aba93270f4787":
        raise RuntimeError("wall_runner sha mismatch vs smoke-tested version")
    n_hashed = verify_code_hashes()

    S = P["signals"]
    grids = P["grids"]
    caps = P["wall_caps"]
    B_cap = float(P["B_cap"])
    geoms = P["geometries"]

    def kinks_for(sig_name, T):
        us = S[sig_name]
        if us["type"] == "pwl":
            return [float(p[0]) for p in us["points"][1:] if 1e-15 < float(p[0]) < float(T) - 1e-15]
        return []

    def make_slot(group, stage, prefix, comp, sig_name, geom_key, gnum, T, cap, role):
        gr = grids["G%d" % gnum]
        return dict(
            group=group, stage=stage,
            run_id="%s_%s_%s_g%d" % (prefix, comp, sig_name, gnum),
            comp=comp, signal=sig_name, geometry=geom_key, role=role,
            grid=gnum, grid_row=gr, T=float(T),
            off_run_id="%s_%s_off_g%d" % (prefix, comp, gnum),
            u_spec=S[sig_name], u_kinks=kinks_for(sig_name, float(T)),
            c=P["comps"][comp], X=geoms[geom_key], wall_cap_s=float(cap),
        )

    groups_slots = []  # list of (group_label, slots_list, guaranteed_bool)

    # Group 1 R4: 5 compositions, off and pos_const, G1-G3, T=0.05 s
    s1 = []
    for comp in P["comp_order_r4"]:
        role = "R4+R3_canonical" if comp == "3S1D" else "R4"
        for sig in ("off", "pos_const"):
            for g in (1, 2, 3):
                cap = caps["off_005"][str(g)] if sig == "off" else caps["pos_005"][str(g)]
                s1.append(make_slot("G1_R4_comps_005", "R4", "r4", comp, sig, "X0", g, 0.05, cap, role))
    groups_slots.append(("G1_R4_comps_005", s1, True))

    # Group 2 R3sym: 3S1D on Xrot (G1-G3) and Xperm_pos (G1-G2)
    s2 = []
    for sig in ("off", "pos_const"):
        for g in (1, 2, 3):
            cap = caps["off_005"][str(g)] if sig == "off" else caps["pos_005"][str(g)]
            s2.append(make_slot("G2_R3_symmetry", "R3S", "r3rot", "3S1D", sig, "Xrot", g, 0.05, cap, "R3_rotated_D_at_vertex1"))
    for sig in ("off", "pos_const"):
        for g in (1, 2):
            cap = caps["off_005"][str(g)] if sig == "off" else caps["pos_005"][str(g)]
            s2.append(make_slot("G2_R3_symmetry", "R3S", "r3perm", "3S1D", sig, "Xperm_pos", g, 0.05, cap, "R3_label_perm_swap_0_2"))
    groups_slots.append(("G2_R3_symmetry", s2, True))

    # Group 3 Wpulse_04: pulse_pos T=0.4 s, 4S on G1-G3, 2S2D on G1-G2
    s3 = []
    for comp, gs in (("4S", (1, 2, 3)), ("2S2D", (1, 2))):
        for g in gs:
            for sig in ("off", "pulse_pos"):
                cap = caps["off_wp04"][str(g)] if sig == "off" else caps["pulse_wp04"][str(g)]
                s3.append(make_slot("G3_Wpulse_T04", "WP04", "w04", comp, sig, "X0", g, 0.4, cap, "waveform_pulse_recovery_0p4s"))
    groups_slots.append(("G3_Wpulse_T04", s3, True))

    # Group 4 Wsine: periodic_sine T=0.6 s (3 cycles of 0.2 s), 4S G1,G2 and 2S2D G1
    s4 = []
    for comp, g in (("4S", 1), ("4S", 2), ("2S2D", 1)):
        for sig in ("off", "periodic_sine"):
            cap = caps["off_sine"][str(g)] if sig == "off" else caps["sine_ws06"][str(g)]
            s4.append(make_slot("G4_Wsine_T06", "WS06", "s06", comp, sig, "X0", g, 0.6, cap, "waveform_periodic_3_cycles"))
    groups_slots.append(("G4_Wsine_T06", s4, True))

    # Group 5 Wpulse_long: stretch single-grid long recovery T=1.2 s on G1 for 4S (conditional on remaining B_cap)
    s5 = []
    for sig in ("off", "pulse_pos"):
        cap = caps["off_wp12_g1"] if sig == "off" else caps["pulse_wp12_g1"]
        s5.append(make_slot("G5_Wpulse_long_T12", "WP12", "w12", "4S", sig, "X0", 1, 1.2, cap, "waveform_long_recovery_G1_conditional"))
    groups_slots.append(("G5_Wpulse_long_T12", s5, False))

    all_slots = [sp for _, lst, _ in groups_slots for sp in lst]
    sum_guaranteed_reserves = 0.0
    group_reserves = {}
    u_samples = 0
    for gname, slist, guaranteed in groups_slots:
        gres = sum(float(sp["wall_cap_s"]) + wr.OVERHEAD_S for sp in slist)
        group_reserves[gname] = dict(reserve_sum_s=gres, n_slots=len(slist), guaranteed_launch=guaranteed)
        if guaranteed:
            sum_guaranteed_reserves += gres
    for sp in all_slots:
        wr.validate_slot_spec(sp)
        case_j = wr.make_case_j(P4, sp)
        uf = eN.make_u_fn(case_j["u_spec"])
        T = case_j["T"]
        for j in range(501):
            uq = float(uf(T * j / 500.0))
            u_samples += 1
            if abs(uq) > 1.0 + 1e-12:
                raise RuntimeError("u bound violated in %s: %r" % (sp["run_id"], uq))

    assert sum_guaranteed_reserves <= B_cap, (sum_guaranteed_reserves, B_cap)
    all_reserve_sum = sum(g["reserve_sum_s"] for g in group_reserves.values())

    # Expected substeps and walls BEFORE computing (prior planning estimates, never used as caps)
    prior_005_wall = {1: 61.36, 2: 77.63, 3: 92.26}
    plan_rows = []
    for sp in all_slots:
        n_nom = int(round(sp["T"] / sp["grid_row"]["k_max"]))
        sig = sp["signal"]
        if sig == "off":
            est_subs = n_nom
        elif sp["T"] <= 0.05:
            est_subs = int(round(n_nom + (1026 - 160) * (sp["T"] / 0.05)))
        else:
            est_subs = int(round(n_nom + 866 * min(1.0, (sp["T"] / 0.05)) * 1.2))
        est_wall = est_subs * prior_005_wall[sp["grid"]] / 1026.0
        plan_rows.append(dict(
            run_id=sp["run_id"], group=sp["group"], stage=sp["stage"], comp=sp["comp"],
            signal=sig, geometry=sp["geometry"], grid=sp["grid"], T=sp["T"],
            nominal_cells=n_nom, expected_substeps_prior=est_subs,
            expected_wall_prior_s=round(est_wall, 2), hard_wall_cap_s=sp["wall_cap_s"],
            hard_reserve_s=sp["wall_cap_s"] + wr.OVERHEAD_S))
    slot_plan = dict(
        tau_S_s=1.2, tau_D_s=0.3, pulse_t_off_complete=0.20,
        pulse_kinks=kinks_for("pulse_pos", 0.4),
        note="Prior expected walls use linear substep scaling from a006 4S pos_const 0.05 s measurement and are ONLY planning estimates; OS wall caps and hard reserves bound actual execution. Groups 1-4 sum of hard reserves (11870 s) <= B_cap (12000 s) so Groups 1-4 are all guaranteed to launch. Group 5 launches iff cumulative measured w_cum plus its hard reserve <= B_cap (strict stop-all budget_stopped rule thereafter).",
        group_reserves=group_reserves,
        sum_guaranteed_reserves_G1_to_G4_s=sum_guaranteed_reserves,
        sum_all_fresh_reserves_s=all_reserve_sum,
        B_cap=B_cap,
        slots=plan_rows,
    )
    (ROOT / "data" / "a009_slot_plan.json").write_text(json.dumps(slot_plan, indent=2) + "\n", encoding="ascii", newline="\n")

    preflight = dict(
        n_frozen_files_hash_verified=n_hashed, u_samples_checked=u_samples,
        n_total_fresh_slots=len(all_slots),
        sum_guaranteed_reserves_G1_to_G4_s=sum_guaranteed_reserves,
        sum_all_fresh_reserves_s=all_reserve_sum, B_cap=B_cap,
        groups_1_to_4_all_guaranteed=(sum_guaranteed_reserves <= B_cap),
        geometry_checks=dict(
            Xrot_x0_to_x1_err=P["r3_meta"]["x0_moved_to_x1_err"],
            R_det=P["r3_meta"]["det_R"], R_ortho_err=P["r3_meta"]["ortho_err"]),
    )
    (ROOT / "data" / "preflight_checks.json").write_bytes(
        (json.dumps(preflight, indent=2) + "\n").encode("ascii"))

    idx_name = "a009_runs_index.csv"
    ctx = dict(ROOT=ROOT, index_name=idx_name, rows=[], w_cum=0.0, budget_stopped=False,
               B_cap=B_cap, pr=dict(physics=P4["physics"], solver=P4["solver"], common_solver=P4["common_solver"]),
               label="a009_waveforms_r3_r4", source_index_lookup={})

    for sp in all_slots:
        case_j = wr.make_case_j(P4, sp)
        row_meta = dict(group=sp["group"], stage=sp["stage"], run_id=sp["run_id"], comp=sp["comp"],
                        signal=sp["signal"], geometry=sp["geometry"], role=sp["role"],
                        grid=sp["grid"], grid_row=sp["grid_row"], T=sp["T"], off_run_id=sp["off_run_id"])
        wr.execute_slot(ctx, row_meta, case_j, sp["wall_cap_s"])

    rows = ctx["rows"]
    counts = {}
    for r in rows:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    done = dict(n_index_rows=len(rows), status_counts=counts, w_cum_harness_s=ctx["w_cum"],
                budget_stopped=ctx["budget_stopped"], B_cap=B_cap,
                wall_total_s=time.perf_counter() - t_all0)
    (ROOT / "data" / "run_summary.json").write_text(json.dumps(done, indent=2) + "\n", encoding="ascii", newline="\n")
    print("A009_RUN_DONE %s" % json.dumps(done))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
