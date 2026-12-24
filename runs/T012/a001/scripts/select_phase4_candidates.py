"""Deterministically apply FROZEN Phase 4 selection criteria.

Refuses to run if SHA256 of frozen criteria .json or .md differs from the hashes recorded
in ledger CORRECTION E000532 (superseding placeholder-containing E000530).
Writes experiments/phase4_selection.json and experiments/phase4_selection.md.
"""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CRIT_JSON = ROOT / "experiments" / "phase4_selection_criteria.json"
CRIT_MD = ROOT / "experiments" / "phase4_selection_criteria.md"
EXPECTED_JSON_SHA = "9af0b67f7b54469690070c1caebf6ece9728f9a7380a742393ffeb2288770191"
EXPECTED_MD_SHA = "a5c510361f223f6be9ab7993f0376ca31f72275ddd75b43bcbe04effc4bc5b4d"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    hj, hm = sha(CRIT_JSON), sha(CRIT_MD)
    if hj != EXPECTED_JSON_SHA or hm != EXPECTED_MD_SHA:
        raise SystemExit(f"FATAL: frozen criteria hash mismatch json={hj} md={hm}")

    cfg = json.loads(CRIT_JSON.read_text(encoding="utf-8"))
    mat_doc = json.loads((ROOT / "survey" / "phase3_matrix.json").read_text(encoding="utf-8"))
    mat = mat_doc["matrix"]
    closures = json.loads((ROOT / "evidence" / "official_dep_closures_py312.json").read_text(encoding="utf-8"))
    lf_all = json.loads((ROOT / "experiments" / "phase4_local_facts.json").read_text(encoding="utf-8"))["tools"]
    go = cfg["grade_order"]
    core_rows = cfg["core_physics_rows"]
    h5_rows = cfg["H5_rows"]
    h5_ok = set(cfg["H5_allowed_grades"])

    # Verify declared track pools partition all 18 external matrix tools
    tracks = cfg["tracks"]
    flat = sum(tracks.values(), [])
    ext_tools = sorted(t for t in mat_doc["tools"] if t != "SelfDev")
    assert len(flat) == len(set(flat)) and sorted(flat) == ext_tools, "Track pools must disjointly cover all 18 external tools"

    # Exact order of tuple keys per frozen spec (verified against JSON key names)
    expected_keys = {
        "Track_I_scene_multibody_host": ["I1_core_physics_C_count", "I2_integrator_grades", "I3_official_download_mb"],
        "Track_II_particle_DEM_MD_plugin": ["II1_integrator_grade", "II2_core_physics_C_count", "II3_official_download_mb"],
        "Track_III_programmable_kernel_MD": ["T31_local_parallel_grade", "T32_official_dep_closure_cost", "T33_integrator_and_physics_tiebreak"],
    }
    for tname, key_list in expected_keys.items():
        actual = [x["key"] for x in cfg["track_ranking"][tname]]
        assert actual == key_list, f"Frozen rank keys mismatch for {tname}: {actual}"

    def download_mb(tool, lf):
        ck = lf.get("closure_key")
        if ck:
            return float(closures[ck]["total_download_mb"])
        return float(lf.get("install_download_mb", 0.0))

    def rank_tuple(tname, tool, lf):
        t = mat[tool]
        cnt_c = sum(1 for r in core_rows if t[r] == "C")
        cnt_a = sum(1 for r in core_rows if t[r] == "A")
        mb = download_mb(tool, lf)
        if tname == "Track_I_scene_multibody_host":
            return [cnt_c, [go[t["R20"]], go[t["R21"]]], round(mb, 4)]
        if tname == "Track_II_particle_DEM_MD_plugin":
            return [go[t["R20"]], cnt_c, round(mb, 4)]
        if tname == "Track_III_programmable_kernel_MD":
            ck = lf.get("closure_key")
            c = closures[ck]
            n_sdist = len(c["sdist_only_packages"])
            n_dist = c["n_distributions"]
            return [go[t["R24"]], [n_sdist, round(mb, 4), n_dist], [go[t["R20"]], cnt_c, -cnt_a]]
        raise KeyError(tname)

    evaluations = {}
    for tname, members in tracks.items():
        for tool in members:
            lf = lf_all[tool]
            m = mat[tool]
            gates = {}
            reasons = {}

            h1_ok = bool(lf["native_windows_isolated"])
            gates["H1"] = h1_ok
            reasons["H1"] = lf["gate_notes"]["H1"]

            h2_ok = bool(lf["reachable_dist_and_toolchain"])
            gates["H2"] = h2_ok
            reasons["H2"] = lf["gate_notes"]["H2"]

            h3_ok = bool(lf["runs_without_cuda_for_custom_model"]) and m["R24"] != "E"
            gates["H3"] = h3_ok
            h3_extra = f" Matrix R24={m['R24']} (H3 requires != E and non-CUDA custom-model execution)."
            reasons["H3"] = lf["gate_notes"]["H3"] + ("" if h3_ok else " FAILED H3.") + (h3_extra if "matrix R24" not in lf["gate_notes"]["H3"] and m["R24"] == "E" else "")

            h4_ok = bool(lf["size_within_budget"])
            gates["H4"] = h4_ok
            reasons["H4"] = lf["gate_notes"]["H4"]

            h5_bad = {r: m[r] for r in h5_rows if m[r] not in h5_ok}
            h5_ok_flag = len(h5_bad) == 0
            gates["H5"] = h5_ok_flag
            if h5_ok_flag:
                reasons["H5"] = f"All H5 core rows in A/B/C: " + ", ".join(f"{r}={m[r]}" for r in h5_rows) + "."
            else:
                reasons["H5"] = f"FAIL H5 (core custom physics / smooth friction / spin / integrator grades must be A, B or C, got D/E/U): " + ", ".join(f"{rk}={h5_bad[rk]}" for rk in sorted(h5_bad)) + "."

            failed = [g for g in ("H1", "H2", "H3", "H4", "H5") if not gates[g]]
            evaluations[tool] = {
                "track": tname,
                "matrix_grades_used": {r: m[r] for r in sorted(set(core_rows + h5_rows + ["R21", "R24"]))},
                "gates": gates,
                "gate_reasons": reasons,
                "failed_gates": failed,
                "survives_hard_gates": len(failed) == 0,
                "closure_key": lf.get("closure_key"),
            }

    track_results = {}
    winners = {}
    non_winners = []
    for tname in tracks:
        surv = [t for t, e in evaluations.items() if e["track"] == tname and e["survives_hard_gates"]]
        ranked = []
        for t in sorted(surv):
            rt = rank_tuple(tname, t, lf_all[t])
            evaluations[t]["rank_tuple"] = rt
            ranked.append((rt, t))
        ranked.sort(key=lambda pair: (pair[0], pair[1]))  # ascending tuple, then alphabetical tiebreak
        order_names = [t for _, t in ranked]
        alphabetical_tie = False
        if len(ranked) >= 2 and ranked[0][0] == ranked[1][0]:
            alphabetical_tie = True
        track_results[tname] = {
            "survivors_ranked": order_names,
            "alphabetical_tiebreak_used": alphabetical_tie,
            "survivors_detail": [
                {"tool": t, "rank_tuple": evaluations[t]["rank_tuple"], "grades": evaluations[t]["matrix_grades_used"]}
                for t in order_names
            ],
        }
        if order_names:
            w = order_names[0]
            winners[tname] = w
            for loser in order_names[1:]:
                non_winners.append((tname, w, loser, evaluations[w]["rank_tuple"], evaluations[loser]["rank_tuple"]))

    selected = sorted(winners.values())
    if not (2 <= len(selected) <= 3):
        raise SystemExit(f"FATAL: selected count {len(selected)} outside required 2-3 range: {selected}")

    for tool, e in evaluations.items():
        if e["survives_hard_gates"] and tool not in selected:
            tname = e["track"]
            w = winners[tname]
            e["nonselection_status"] = "SURVIVED_GATES_BUT_RANKED_BELOW_TRACK_WINNER"
            e["nonselection_detail"] = {
                "track_winner": w,
                "own_rank_tuple": e["rank_tuple"],
                "winner_rank_tuple": evaluations[w]["rank_tuple"],
            }
        elif not e["survives_hard_gates"]:
            e["nonselection_status"] = "ELIMINATED_BY_HARD_GATES"
        else:
            e["nonselection_status"] = "SELECTED"

    out = {
        "criteria_version": cfg["criteria_version"],
        "criteria_json_sha256": hj,
        "criteria_md_sha256": hm,
        "criteria_ledger_freeze_receipt": "CORRECTION E000532 (supersedes placeholder-token PROPOSAL E000530; criteria files byte-identical to hashes above)",
        "selection_date_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(),
        "target_python": cfg["python_target"],
        "selected_candidates": selected,
        "track_winners": winners,
        "all_18_tool_evaluations": evaluations,
        "track_rankings": track_results,
        "run_verification_status": "ALL 18 external tools still NOT TESTED (selection is pre-experiment; no install or run has occurred).",
    }
    (ROOT / "experiments" / "phase4_selection.json").write_text(json.dumps(out, indent=2, sort_keys=True), encoding="utf-8")

    # Build Markdown report
    L = []
    L.append("# T012 Phase 4 — Candidate Selection Result (Mechanical Application of Frozen Criteria)")
    L.append("")
    L.append(f"- Frozen criteria: `experiments/phase4_selection_criteria.json` (sha256 `{hj}`) and `.md` (sha256 `{hm}`).")
    L.append("- Ledger freeze: `CORRECTION E000532` recording exact hashes (explicitly superseding placeholder-token `PROPOSAL E000530`; criteria bytes unchanged). Both hashes re-verified by `scripts/select_phase4_candidates.py` immediately before selection; script aborts on any mismatch.")
    L.append("- No simulator package has been installed and no simulator has been run. Every external tool remains `run_verified = NOT TESTED` below.")
    L.append("")
    L.append("## 1. Selected external candidates (one winner per architecture track, max 3)")
    L.append("")
    L.append("| Track | Selected candidate | Why it won (frozen rule) | Proposed install target (isolated Python 3.12.10 venv) |")
    L.append("|---|---|---|---|")
    props = {
        "MuJoCo": "`pip install` exact pins from `mujoco-core==4.2.0` official closure (21.12 MB total: `mujoco-core==4.2.0` 9.03 MB + `numpy` 12.58 MB -> exact pins in JSON). Custom forces via official `mjcb_passive` callback or external force + controlled stepping; plugin/API fit verified at runtime.",
        "LAMMPS": "`lammps==2025.7.22.4.0` wheel (67.6 MB) + single-file C++ `Pair`/`Fix` plugin `.dll` compiled locally with existing MSVC 2022 BuildTools + CMake against wheel-bundled `lammps.lib` and tag-matched `lammpsplugin.h` (already downloaded). Preflight checks `PLUGIN` package and ABI.",
        "Quadrants": "`quadrants==1.6.0` exact official closure pins (16 dists, 47.32 MB download, 0 source builds). Custom D-law forces and custom integrators written in Quadrants `@kernel` loops (CPU LLVM backend; optional Vulkan Intel Arc probe only as labeled bonus).",
    }
    sofa_c_rows = [r for r in core_rows if mat["SOFA"][r] == "C"]
    sofa_c_list = "/".join(sofa_c_rows)
    why = {
        "MuJoCo": f"Track I winner: I1 core-physics C-count = {evaluations['MuJoCo']['rank_tuple'][0]} (all core rows A/B, R07=A) vs runner-up SOFA C-count = {evaluations['SOFA']['rank_tuple'][0]} ({sofa_c_list}=C). Wins on first lexicographic criterion I1 without needing tie-breaks.",
        "LAMMPS": "Track II winner and sole Track II survivor of H1-H5 (B on R04/R06/R07/R08/R12/R13/R14 via official Pair/Fix plugin interface, C on R20 custom loop).",
        "Quadrants": "Track III winner: T31 local R24=B ties with Taichi and beats JAX-MD (R24=C). T32 tuple (n_sdist, download_MB, n_dist) = (0, 47.32, 16) beats Taichi (0, 97.72, 8) on total official download MB (which frozen T32 checks before package count).",
    }
    for tname in sorted(winners):
        w = winners[tname]
        L.append(f"| {tname} | **{w}** | {why[w]} | {props[w]} |")
    L.append("")
    L.append("## 2. Every external tool: hard-gate outcomes and explicit elimination / non-selection reasons")
    L.append("")
    L.append("| Tool | Track | H1 | H2 | H3 | H4 | H5 | Status | Reason(s) |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for tool in sorted(evaluations):
        e = evaluations[tool]
        g = e["gates"]
        mark = lambda b: "PASS" if b else "**FAIL**"
        st = e["nonselection_status"]
        if st == "ELIMINATED_BY_HARD_GATES":
            reason = " ".join(f"**{k}**: {e['gate_reasons'][k]}" for k in e["failed_gates"])
        elif st == "SURVIVED_GATES_BUT_RANKED_BELOW_TRACK_WINNER":
            nd = e["nonselection_detail"]
            reason = f"Survived H1–H5, but ranked below track winner **{nd['track_winner']}**. Own rank tuple `{nd['own_rank_tuple']}` vs winner `{nd['winner_rank_tuple']}` under frozen track lexicographic order. Still valuable for other routes/hosts (see Phase 7); not run locally in Phase 4."
        else:
            reason = why[tool]
        L.append(f"| `{tool}` | Track {e['track'].split('_')[1]} | {mark(g['H1'])} | {mark(g['H2'])} | {mark(g['H3'])} | {mark(g['H4'])} | {mark(g['H5'])} | {st} | {reason} |")
    L.append("")
    L.append("## 3. Survivor rankings per track (all rank tuples explicit)")
    L.append("")
    for tname, tr in track_results.items():
        L.append(f"### {tname}")
        if not tr["survivors_ranked"]:
            L.append("- **No survivor of H1–H5.** No candidate selected from this track.")
        for idx, d in enumerate(tr["survivors_detail"], 1):
            L.append(f"{idx}. `{d['tool']}` — rank tuple `{d['rank_tuple']}`")
        L.append(f"- Alphabetical tie-break used: `{tr['alphabetical_tiebreak_used']}`")
        L.append("")

    # Detailed full gate notes for tools that survived but lost (transparency)
    L.append("## 4. Notes on close runner-ups (important trade-offs, not hidden by rules)")
    L.append("")
    L.append(f"- **SOFA** (Track I runner-up) actually holds `R20=B` vs MuJoCo `R20=C` (so SOFA would have won criterion I2 if reached). Frozen criterion I1 (core custom-physics C-count on R04–R14, where SOFA has {sofa_c_list} = `C` -> {len(sofa_c_rows)} C's vs MuJoCo 0 C's) was placed first and decided the track before I2 was consulted. We preserve this predeclared outcome without post-hoc reordering, and note in Phase 7 route analysis that SOFA remains a plausible alternative host if I1 priority were changed in a future independent protocol revision.")
    L.append("- **Taichi** (Track III runner-up) has fewer distributions (8 vs 16) than Quadrants, but frozen T32 compares `(n_sdist, total_download_mb, n_dist)` in that exact order: Quadrants 47.32 MB beats Taichi 97.72 MB on download MB before package count is consulted.")
    L.append("- **JAX-MD** survived all hard gates with official full closure `203.56 MB` / `71` distributions (0 sdist-only under greedy resolution). It placed third in Track III on T31 local parallel grade (`R24=C` vs Quadrants/Taichi `B`). Its official closure pulls `pymatgen`, `flax`, `optax`, `e3nn-jax` etc. for small pair tests. A hypothetical `--no-deps` minimal subset (jax, jaxlib, absl, jraph) was deliberately NOT used as the standard-install comparison basis, as frozen in T32.")
    L.append("- **PhysX** passed H1–H4 and was eliminated ONLY by H5 (`R20=D`, engine `simulate()` stepper not replaceable for custom midpoint/DG integrators).")
    L.append("- **Warp** and **Newton** failed H3 on local `R24=E` (no local CUDA GPU; Warp CPU documented serial, Newton CPU degrades to MuJoCo wrapper). This is strictly a statement about local testing on this Intel Arc host, not about CUDA GPU clusters.")
    L.append("- **SelfDev** was not an external candidate and is never used inside candidate step loops, as ground truth, or to supply trajectories/neighbor lists/contact modes (Phase 5 fairness rules).")

    (ROOT / "experiments" / "phase4_selection.md").write_text("\n".join(L) + "\n", encoding="utf-8")

    # Sanity assertions
    assert len(out["all_18_tool_evaluations"]) == 18
    print("SELECTED:", selected)
    print("TRACK WINNERS:", winners)
    for tname, tr in track_results.items():
        print(tname, [(d["tool"], d["rank_tuple"]) for d in tr["survivors_detail"]])


if __name__ == "__main__":
    main()
