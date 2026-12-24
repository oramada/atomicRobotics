"""Build T011 single-file interactive replay from real completed trajectories. Pure ASCII.

Usage (post-freeze final run, strict seal verification ON):
  <locked python> -B src/build_replay.py
Pre-freeze development test (disclosed in pre_registration.md):
  <locked python> -B src/build_replay.py --dev-nosseal
"""
import sys
sys.dont_write_bytecode = True

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPO = ROOT.parents[2]
sys.path.insert(0, str(ROOT / "src"))
from struct_metrics import geom_metrics, kabsch_rms, align_to_ref, PAIRS  # noqa: E402
from replay_template import HTML_TEMPLATE  # noqa: E402

MS = [0.5, 0.8, 1.2, 1.0]
MD = [0.5, 0.5, 0.6, 2.0]
C_MS = "#2b78c5"
C_MD = "#e8862b"
PNAMES = ("01", "02", "03", "12", "13", "23")


def read_cols(path, keys):
    with open(path, newline="", encoding="ascii") as fh:
        rd = csv.reader(fh)
        header = next(rd)
        idx = [header.index(k) for k in keys]
        cols = [[] for _ in keys]
        for row in rd:
            for j, ii in enumerate(idx):
                cols[j].append(float(row[ii]))
    return {k: np.array(v, float) for k, v in zip(keys, cols)}


def load_nom(path):
    keys = (["t"] + ["x%d_%d" % (i, k) for i in range(4) for k in range(3)]
            + ["z%d" % i for i in range(4)])
    c = read_cols(path, keys)
    x = np.stack([np.stack([c["x%d_%d" % (i, k)] for k in range(3)], axis=1) for i in range(4)], axis=1)
    z = np.stack([c["z%d" % i] for i in range(4)], axis=1)
    return dict(t=c["t"], x=x, z=z)


def cumsum_at(t_end, vals, t_nom):
    cs = np.concatenate([[0.0], np.cumsum(vals)])
    pos = np.searchsorted(t_end, t_nom + 1e-12, side="right")
    return cs[pos]


def sample_indices(n, cap):
    if n <= cap:
        return list(range(n))
    out = sorted(set(np.linspace(0, n - 1, cap).round().astype(int).tolist()))
    if out[0] != 0:
        out[0] = 0
    if out[-1] != n - 1:
        out[-1] = n - 1
    return out


def sha256_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def manifest_lookup(attempt_rel, entry_rel):
    mf_path = REPO / attempt_rel / "SHA256SUMS.txt"
    if not mf_path.exists():
        return None
    target = entry_rel.replace("\\", "/").lstrip("./")
    for line in mf_path.read_text(encoding="ascii").splitlines():
        parts = line.split()
        if len(parts) < 2:
            continue
        h, pth = parts[0], parts[-1].lstrip("*").replace("\\", "/").lstrip("./")
        full_rel = attempt_rel.replace("\\", "/") + "/" + pth
        if pth == target or full_rel.endswith("/" + target) or target.endswith("/" + pth):
            return h
    return None


def verify_file(rel_under_repo, attempt_rel, entry_rel, strict):
    p = REPO / rel_under_repo
    if not p.exists():
        raise FileNotFoundError(str(p))
    got = sha256_file(p)
    want = manifest_lookup(attempt_rel, entry_rel)
    if want is not None and got != want:
        raise RuntimeError("sealed hash mismatch for " + rel_under_repo)
    if strict and want is None:
        raise RuntimeError("strict seal check failed: no manifest entry for " + rel_under_repo)
    return got, (want is not None)


def mat_label_rows(c_rows):
    names, cols = [], []
    for r in c_rows:
        is_d = max(abs(a - b) for a, b in zip(r, MD)) < 1e-12
        is_s = max(abs(a - b) for a, b in zip(r, MS)) < 1e-12
        if is_d and not is_s:
            names.append("D")
            cols.append(C_MD)
        elif is_s and not is_d:
            names.append("S")
            cols.append(C_MS)
        else:
            raise RuntimeError("unknown material row " + repr(r))
    return names, cols


def make_u_val(spec, t):
    typ = spec["type"]
    if typ == "const":
        return float(spec["value"])
    if typ == "pwl":
        pts = spec["points"]
        if t <= pts[0][0]:
            return float(pts[0][1])
        if t >= pts[-1][0]:
            return float(pts[-1][1])
        for k in range(1, len(pts)):
            if t <= pts[k][0]:
                t0, u0 = pts[k - 1]
                t1, u1 = pts[k]
                return float(u0 + (u1 - u0) * (t - t0) / (t1 - t0))
        return float(pts[-1][1])
    if typ == "sine":
        return float(spec["A"] * math.sin(2.0 * math.pi * spec["f"] * t + spec.get("phi", 0.0)))
    raise ValueError("unsupported u_spec type " + str(typ))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dev-nosseal", action="store_true",
                    help="pre-freeze development test only: skip SHA256SUMS.txt requirement")
    args = ap.parse_args()
    strict = not args.dev_nosseal
    cfg = json.loads((ROOT / "params" / "replay_figure_config.json").read_text(encoding="ascii"))

    p4_rel = "runs/T011/a005/params/params4p.json"
    stab_rel = "runs/T011/a005/params/stab_params.json"
    verify_file(p4_rel, "runs/T011/a005", "params/params4p.json", strict)
    verify_file(stab_rel, "runs/T011/a005", "params/stab_params.json", strict)
    P4 = json.loads((REPO / p4_rel).read_text(encoding="ascii"))
    p = P4["physics"]
    h = float(p["h"])
    lam = float(p["lambda"])
    assert abs(h - float(cfg["h_m"])) < 1e-15 and abs(lam - float(cfg["lam"])) < 1e-15
    X0 = np.array(json.loads((REPO / stab_rel).read_text(encoding="ascii"))["X0"], float).reshape(4, 3)
    X_init = np.array(P4["cases"]["Q4_S0"]["initial_state"]["x"], float).reshape(4, 3)

    a9p_rel = "runs/T011/a009/params/a009_params.json"
    verify_file(a9p_rel, "runs/T011/a009", "params/a009_params.json", strict)
    P9 = json.loads((REPO / a9p_rel).read_text(encoding="ascii"))
    COMPS9 = P9["comps"]
    SIGS9 = P9["signals"]
    X0_from9 = np.array(P9["X0"], float).reshape(4, 3)
    assert float(np.max(np.abs(X0_from9 - X0))) == 0.0

    r12p_rel = "runs/T011/a006/params/r12_params.json"
    verify_file(r12p_rel, "runs/T011/a006", "params/r12_params.json", strict)
    PR12 = json.loads((REPO / r12p_rel).read_text(encoding="ascii"))

    # Discover runs from a006, a008, a009 indices: COMPLETED in runs, non-completed with real
    # partial nominal CSVs in partial_runs (labelled PARTIAL, never treated as completed).
    runs = []
    partial_runs = []
    status_counts = {}
    index_hashes = {}
    index_specs = [("a006", "data/r12_runs_index.csv"), ("a008", "data/a008_runs_index.csv"),
                   ("a009", "data/a009_runs_index.csv")]
    for att, idx_rel in index_specs:
        rel_repo = "runs/T011/%s/%s" % (att, idx_rel)
        idx_path = REPO / rel_repo
        if not idx_path.exists():
            status_counts[att] = {"INDEX_MISSING": 1}
            continue
        index_hashes[att + "/" + idx_rel] = sha256_file(idx_path)
        att_counts = status_counts.setdefault(att, {})
        for r in csv.DictReader(open(idx_path, newline="", encoding="ascii")):
            st = r.get("status", "?")
            att_counts[st] = att_counts.get(st, 0) + 1
            rid = r["run_id"]
            base_rel = "data/runs/" + rid
            nom_rel = base_rel + "_nominal_states.csv"
            sc_rel = base_rel + "_summary_core.json"
            sub_rel = base_rel + "_substeps.csv"
            nom_path = REPO / "runs/T011" / att / nom_rel
            sc_path = REPO / "runs/T011" / att / sc_rel
            sub_path = REPO / "runs/T011" / att / sub_rel
            geometry = r.get("geometry") or "X0"
            comp = r["comp"]
            sig = r["signal"]
            if st == "COMPLETED":
                if not (nom_path.exists() and sc_path.exists()):
                    status_counts[att]["COMPLETED_INDEX_BUT_MISSING_FILES"] = \
                        status_counts[att].get("COMPLETED_INDEX_BUT_MISSING_FILES", 0) + 1
                    continue
                sc = json.loads(sc_path.read_text(encoding="ascii"))
                if sc.get("status") != "COMPLETED":
                    continue
            else:
                # partial trajectory candidate: must have real nominal CSV and substeps CSV on disk
                if not (nom_path.exists() and sub_path.exists()):
                    continue
                sc = json.loads(sc_path.read_text(encoding="ascii")) if sc_path.exists() else {}
            for rel_one in (nom_rel, sub_rel):
                verify_file("runs/T011/%s/%s" % (att, rel_one), "runs/T011/" + att, rel_one, strict)
            if sc_path.exists():
                verify_file("runs/T011/%s/%s" % (att, sc_rel), "runs/T011/" + att, sc_rel, strict)
            sp_path = REPO / "runs/T011" / att / "data" / "slot_specs" / (rid + ".json")
            if sp_path.exists():
                spec_j = json.loads(sp_path.read_text(encoding="ascii"))
                u_spec = spec_j["case_j"]["u_spec"]
                c_rows = spec_j["case_j"]["c"]
                assert u_spec == SIGS9.get(sig) or u_spec == PR12["signals"].get(sig), (rid, u_spec)
            else:
                u_spec = PR12["signals"][sig]
                c_rows = PR12["comps"][comp]
            c_ref = COMPS9[comp]
            assert all(max(abs(a - b) for a, b in zip(ra, rb)) < 1e-12 for ra, rb in zip(c_rows, c_ref)), rid
            ent = dict(
                run_id=rid, attempt=att, group=r.get("group", "A006"), stage=r.get("stage", "A"),
                comp=comp, signal=sig, geometry=geometry, grid=int(r["grid"]), T=float(r["T"]),
                status=st, failure_reason=r.get("failure_reason", ""),
                u_spec=u_spec, c_rows=c_rows,
                nom_path=str(nom_path), sub_path=str(sub_path), sc=sc)
            if st == "COMPLETED":
                runs.append(ent)
            else:
                dtmp = load_nom(str(nom_path))
                if len(dtmp["t"]) >= 2:
                    ent["t_last_obs"] = float(dtmp["t"][-1])
                    partial_runs.append(ent)

    by_key = {}
    for e in runs:
        by_key.setdefault((e["attempt"], e["run_id"]), e)
    cache = {}
    work_check_max_err = 0.0
    work_check_completed_max_err = 0.0
    work_check_partial_tail_max = 0.0

    def get_data(entry):
        nonlocal work_check_max_err, work_check_completed_max_err, work_check_partial_tail_max
        ck = (entry["attempt"], entry["run_id"])
        if ck not in cache:
            d = load_nom(entry["nom_path"])
            g = geom_metrics(d["x"], d["z"], None, None, p)
            sub = read_cols(entry["sub_path"], ["t_end", "W_drive", "D_resp"])
            w_cum = cumsum_at(sub["t_end"], sub["W_drive"], d["t"])
            d_cum = cumsum_at(sub["t_end"], sub["D_resp"], d["t"])
            lt = entry["sc"].get("ledger_totals", {})
            for key, arr in (("W_drive", w_cum), ("D_resp", d_cum)):
                if key in lt and lt[key] is not None:
                    if entry.get("status", "COMPLETED") == "COMPLETED":
                        err = abs(float(arr[-1]) - float(lt[key]))
                        work_check_max_err = max(work_check_max_err, err)
                        work_check_completed_max_err = max(work_check_completed_max_err, err)
                        assert err <= max(1e-18, 1e-9 * abs(float(lt[key]))), (entry["run_id"], key, err)
                    else:
                        # Partial FAILED runs: ledger_totals sums ALL substeps through t_last,
                        # which includes tail substeps after the last nominal output node d["t"][-1].
                        # Assert full-substep sum equals ledger_totals, and record the expected
                        # post-last-nominal tail amount separately (no nominal cutoff mismatch assert).
                        sub_col = sub["W_drive"] if key == "W_drive" else sub["D_resp"]
                        full_last = float(np.concatenate([[0.0], np.cumsum(sub_col)])[-1])
                        err_full = abs(full_last - float(lt[key]))
                        work_check_max_err = max(work_check_max_err, err_full)
                        assert err_full <= max(1e-15, 1e-9 * abs(float(lt[key]))), (entry["run_id"], key, err_full)
                        tail_amt = abs(float(arr[-1]) - float(lt[key]))
                        work_check_partial_tail_max = max(work_check_partial_tail_max, tail_amt)
            n = len(d["t"])
            me = g["mean_edge"]
            me0 = float(me[0])
            X0n = (d["x"][0] - d["x"][0].mean(axis=0)) / me0
            sdev = np.array([kabsch_rms((d["x"][i] - d["x"][i].mean(axis=0)) / me[i], X0n)
                             for i in range(n)])
            met = dict(g)
            met["W_drive_cum"] = w_cum
            met["D_resp_cum"] = d_cum
            met["shape_dev_norm"] = sdev
            met["shape_dev_um"] = sdev * me0 * 1e6
            cache[ck] = (d, met)
        return cache[ck]

    # Preload Section 10 credibility CSVs (for verbatim table and recovery notes)
    cred_rows_sel = []
    cred_lookup_full = {}
    cred_csv_info = {}
    for att, fn in (("a008", "a008_net_credibility.csv"), ("a009", "a009_net_credibility.csv")):
        rel = "runs/T011/%s/data/%s" % (att, fn)
        cp = REPO / rel
        if not cp.exists():
            continue
        if strict:
            verify_file(rel, "runs/T011/" + att, "data/" + fn, True)
        cred_csv_info[att] = dict(path=rel, sha256=sha256_file(cp))
        for r in csv.DictReader(open(cp, newline="", encoding="ascii")):
            key = (r["group"], r["comp"], r["signal"], r["metric"], r["window"], r["stat"])
            cred_lookup_full.setdefault(key, []).append(r)
            if (r["metric"] in cfg["cred_table_metrics"] and r["stat"] == cfg["cred_table_stat"]):
                row_out = {"attempt": att}
                for c in ("group", "comp", "signal", "metric", "window", "stat"):
                    row_out[c] = r[c]
                for c in ("net_g1", "net_g2", "net_g3", "U_num"):
                    row_out[c] = float(r[c]) if r.get(c) not in ("", None) else ""
                row_out["verdict"] = r["verdict"]
                cred_rows_sel.append(row_out)

    def find_off(entry):
        cands = [r for r in runs if r["attempt"] == entry["attempt"] and r["comp"] == entry["comp"]
                 and r["geometry"] == entry["geometry"] and r["grid"] == entry["grid"]
                 and r["signal"] == "off" and abs(r["T"] - entry["T"]) < 1e-12]
        if not cands:
            return None
        return cands[0]

    def find_off_covering(entry, t_min_req):
        cands = [r for r in runs if r["attempt"] == entry["attempt"] and r["comp"] == entry["comp"]
                 and r["geometry"] == entry["geometry"] and r["grid"] == entry["grid"]
                 and r["signal"] == "off" and r["T"] >= t_min_req - 1e-12]
        if not cands:
            return None
        cands.sort(key=lambda r: r["T"])
        return cands[0]

    def build_scenario(entry, tag_note=""):
        off_e = find_off(entry)
        if off_e is None:
            return None
        d_on, m_on = get_data(entry)
        d_of, m_of = get_data(off_e)
        n = min(len(d_on["t"]), len(d_of["t"]))
        if n < 2:
            return None
        terr = float(np.max(np.abs(d_on["t"][:n] - d_of["t"][:n])))
        assert terr <= 1e-12, (entry["run_id"], off_e["run_id"], terr)
        t_full = d_on["t"][:n]
        idxs = sample_indices(n, int(cfg["sample_cap_scenario"]))
        tt = t_full[idxs]
        pos_on = d_on["x"][:n][idxs]
        pos_of = d_of["x"][:n][idxs]
        pos_on_al = np.zeros_like(pos_on)
        pos_of_al = np.zeros_like(pos_of)
        for k in range(len(idxs)):
            ao, bo = align_to_ref(pos_on[k], pos_of[k])
            pos_on_al[k] = ao
            pos_of_al[k] = bo
        r_on = h * np.exp(lam * d_on["z"][:n])
        r_of = h * np.exp(lam * d_of["z"][:n])
        me_on, me_of = m_on["mean_edge"][:n], m_of["mean_edge"][:n]
        net_cdisp = np.linalg.norm(d_on["x"][:n] - d_of["x"][:n], axis=2).mean(axis=1) * 1e6
        nshape = np.array([kabsch_rms(d_on["x"][i] / me_on[i], d_of["x"][i] / me_of[i]) * me_of[0] * 1e6
                           for i in range(n)])

        def s(arr):
            return [float(v) for v in np.asarray(arr)[idxs]]

        mat_names, mat_cols = mat_label_rows(entry["c_rows"])
        u_vals = [make_u_val(entry["u_spec"], float(x)) for x in tt]
        # window-matched Section 10 credibility context (explicitly labelled triplet-level)
        wmap = {0.05: "w50ms", 0.2: "w200ms"}
        cred_note = ""
        wname = wmap.get(round(entry["T"], 6), "")
        if wname:
            for grp_try in (entry["group"], "G1_const_005"):
                rows_c = cred_lookup_full.get((grp_try, entry["comp"], entry["signal"],
                                               "mean_edge", wname, "end"), [])
                if rows_c:
                    rc = rows_c[0]
                    cred_note = ("triplet mean_edge end %s [%s]: verdict=%s, U_num=%s m" %
                                 (wname, rc["group"], rc["verdict"], rc["U_num"]))
                    break
        is_part = entry.get("status", "COMPLETED") != "COMPLETED"
        label = "%s %s G%d t_end=%.4gs %s (%s)%s%s" % (
            entry["comp"], entry["signal"], entry["grid"], float(t_full[-1]), entry["geometry"],
            entry["attempt"], (" PARTIAL_" + entry["status"] if is_part else ""),
            (" " + tag_note if tag_note else ""))
        return dict(
            id="%s_%s" % (entry["attempt"], entry["run_id"]),
            label=label, attempt=entry["attempt"], run_id=entry["run_id"], off_run_id=off_e["run_id"],
            comp=entry["comp"], signal=entry["signal"], geometry=entry["geometry"],
            grid=entry["grid"], T=entry["T"], t_last_common=float(t_full[-1]),
            status=entry.get("status", "COMPLETED"), is_partial=is_part, stage=entry["stage"],
            source_note=("runs/T011/%s/data/runs/%s_nominal_states.csv and %s (on status=%s, off matched on same "
                         "attempt/grid at identical physical times; curve stops at last common node t=%.6f s, "
                         "never extrapolated; common nodes %d, sampled %d, max time diff %.1e s)" %
                         (entry["attempt"], entry["run_id"], off_e["run_id"], entry.get("status", "COMPLETED"),
                          float(t_full[-1]), n, len(idxs), terr)),
            cred_note=cred_note,
            matColors=mat_cols, matNames=mat_names,
            times=s(t_full), pos_on=pos_on.tolist(), pos_off=pos_of.tolist(),
            pos_on_al=pos_on_al.tolist(), pos_off_al=pos_of_al.tolist(),
            r_on=r_on[idxs].tolist(), r_off=r_of[idxs].tolist(),
            z_on=d_on["z"][:n][idxs].tolist(), z_off=d_of["z"][:n][idxs].tolist(),
            u_on=u_vals,
            curves=dict(
                mean_r_delta_um=s(m_on["mean_r_delta"][:n] * 1e6),
                net_mean_r_delta_um=s((m_on["mean_r_delta"][:n] - m_of["mean_r_delta"][:n]) * 1e6),
                mean_edge_delta_um=s((me_on - me_on[0]) * 1e6),
                net_mean_edge_um=s((me_on - me_of) * 1e6),
                net_center_disp_um=s(net_cdisp),
                shape_dev_um=s(m_on["shape_dev_um"][:n]),
                net_shape_dev_um=s(nshape),
                W_drive=s(m_on["W_drive_cum"][:n]),
                D_resp=s(m_on["D_resp_cum"][:n]),
                net_e01_e23_um=s(((m_on["e01"][:n] - m_on["e23"][:n]) -
                                  (m_of["e01"][:n] - m_of["e23"][:n])) * 1e6),
                net_V_um3=s((m_on["V"][:n] - m_of["V"][:n]) * 1e18),
                net_V_abs_um3=s((np.abs(m_on["V"][:n]) - np.abs(m_of["V"][:n])) * 1e18),
                net_H_um=s((m_on["H"][:n] - m_of["H"][:n]) * 1e6)))


    # Curated diverse scenario list (each item a selector predicate returning candidates)
    prefs = []

    def add_sel(desc, pred, sortkey=lambda e: -e["grid"]):
        cands = [e for e in runs if pred(e)]
        cands.sort(key=sortkey)
        for e in cands:
            prefs.append((desc, e))

    # Stage A 4S and 2S2D pos_const on ALL completed grids for direct cross-grid visual comparison
    add_sel("Stage A 4S pos_const all grids", lambda e: e["stage"] == "A" and e["comp"] == "4S"
            and e["signal"] == "pos_const" and e["geometry"] == "X0" and abs(e["T"] - 0.05) < 1e-12,
            sortkey=lambda e: (-e["grid"], 0 if e["attempt"] == "a006" else 1))
    add_sel("Stage A 2S2D pos_const all grids", lambda e: e["stage"] == "A" and e["comp"] == "2S2D"
            and e["signal"] == "pos_const" and e["geometry"] == "X0" and abs(e["T"] - 0.05) < 1e-12,
            sortkey=lambda e: (-e["grid"], 0 if e["attempt"] == "a008" else 1))
    for comp in ("4S", "2S2D"):
        add_sel("neg_const finest completed " + comp, lambda e, c=comp: e["comp"] == c
                and e["signal"] == "neg_const" and e["geometry"] == "X0" and e["stage"] == "A")
    for stg in ("H02", "H12"):
        for comp in ("4S", "2S2D"):
            add_sel("%s %s pos_const finest" % (stg, comp), lambda e, s_=stg, c=comp: e["stage"] == s_
                    and e["comp"] == c and e["signal"] == "pos_const")
    for comp in ("3S1D", "1S3D", "4D"):
        add_sel("R4 %s pos_const finest" % comp, lambda e, c=comp: e["stage"] == "R4"
                and e["comp"] == c and e["signal"] == "pos_const" and e["geometry"] == "X0")
    for geom in ("Xrot", "Xperm_pos"):
        add_sel("R3 3S1D pos_const " + geom, lambda e, g_=geom: e["comp"] == "3S1D"
                and e["signal"] == "pos_const" and e["geometry"] == g_)
    add_sel("WP04 4S pulse_pos finest", lambda e: e["signal"] == "pulse_pos" and e["comp"] == "4S"
            and abs(e["T"] - 0.4) < 1e-12, sortkey=lambda e: (-e["grid"], -e["T"]))
    add_sel("WP04 2S2D pulse_pos finest", lambda e: e["signal"] == "pulse_pos" and e["comp"] == "2S2D"
            and abs(e["T"] - 0.4) < 1e-12, sortkey=lambda e: (-e["grid"], -e["T"]))
    add_sel("WP12 4S pulse_pos T1.2", lambda e: e["signal"] == "pulse_pos" and e["comp"] == "4S"
            and abs(e["T"] - 1.2) < 1e-12)
    for comp in ("4S", "2S2D"):
        add_sel("WS06 periodic_sine " + comp, lambda e, c=comp: e["signal"] == "periodic_sine"
                and e["comp"] == c, sortkey=lambda e: (-e["grid"], -e["T"]))
    # Add up to 4 real partial pulse scenarios that reached post-switch-off relaxation (t_last_obs > 0.20 s)
    # or longest partial pulse trajectories (explicitly labelled PARTIAL in label and source_note).
    part_pulse = [e for e in partial_runs if e["signal"] == "pulse_pos" and e["t_last_obs"] >= 0.05]
    part_pulse.sort(key=lambda e: (0 if e["t_last_obs"] > float(cfg["pulse_switch_off_complete_s"]) + 0.005 else 1,
                                  -e["t_last_obs"], -e["grid"]))
    part_added = 0
    part_seen = set()
    for pe in part_pulse:
        if pe["run_id"] in part_seen or part_added >= 4:
            continue
        prefs.append(("partial pulse replay", pe))
        part_seen.add(pe["run_id"])
        part_added += 1

    scenarios = []
    used = set()
    coverage_notes = []
    for desc, entry in prefs:
        key = (entry["attempt"], entry["run_id"])
        if key in used:
            continue
        sc = build_scenario(entry)
        if sc is not None:
            scenarios.append(sc)
            used.add(key)
    for comp in ("4S", "2S2D"):
        neg = [e for e in runs if e["comp"] == comp and e["signal"] == "neg_const"]
        if not neg:
            coverage_notes.append("neg_const %s: NO COMPLETED run in a006/a008/a009 (all attempted runs "
                                  "FAILED or WALL_TIMEOUT_ABORT; net negative-drive response UNOBSERVED "
                                  "at completion, never extrapolated)." % comp)
        else:
            grids_neg = sorted(set(e["grid"] for e in neg))
            coverage_notes.append("neg_const %s: COMPLETED on grids %s (partial grid coverage, not a "
                                  "3-grid triplet unless all G1-G3 present)." % (comp, grids_neg))

    coverage_notes.append("Partial (non-COMPLETED) pulse scenarios included in replay are explicitly "
                          "tagged PARTIAL_<status> in their label and stop at the last common observed node "
                          "(solver cutoff), never extrapolated. Item 7 recovery prefers a COMPLETED "
                          "full-horizon pair and otherwise plots real PARTIAL post-switch-off relaxation.")
    coverage_notes.append("Index status counts by attempt (all rows, including non-completed): "
                          + json.dumps(status_counts, sort_keys=True))
    coverage_notes.append("All bundled trajectory CSVs and analyzer CSVs verified against sealed "
                          "SHA256SUMS.txt (strict=%s). u_spec taken verbatim from each run's frozen "
                          "slot spec (or a006 r12_params.json for a006 runs). Work cumsums cross-checked "
                          "against summary_core.json ledger_totals (max abs check diff %.3e J; "
                          "partial FAILED runs verified on full substep sums, with expected tail "
                          "after last nominal node recorded separately)." % (strict, work_check_max_err))
    coverage_notes.append("Where off control starts from exact rest X0, off position and edge lengths "
                          "stay at X0 (checked per run in live tables); hence on-minus-t0 change and "
                          "net on-minus-off change coincide whenever off drift is zero.")

    # Same vs mixed comparison (Item 4) on comparable Stage A T=0.05 X0 pair at finest common grid
    sm_series = []
    sm_note = ""
    for gnum in (3, 2, 1):
        def pick_sm(comp, sig):
            c = [e for e in runs if e["comp"] == comp and e["signal"] == sig
                 and e["grid"] == gnum and e["stage"] == "A" and e["geometry"] == "X0"
                 and abs(e["T"] - 0.05) < 1e-12]
            c.sort(key=lambda e: 0 if e["attempt"] == "a008" else 1)
            return c[0] if c else None
        s4, s2 = pick_sm("4S", "pos_const"), pick_sm("2S2D", "pos_const")
        o4, o2 = pick_sm("4S", "off"), pick_sm("2S2D", "off")
        if s4 and s2 and o4 and o2:
            d4, m4 = get_data(s4)
            d2, m2 = get_data(s2)
            do4, mo4 = get_data(o4)
            do2, mo2 = get_data(o2)
            nsm = min(len(d4["t"]), len(d2["t"]), len(do4["t"]), len(do2["t"]))
            assert max(float(np.max(np.abs(d4["t"][:nsm] - d2["t"][:nsm]))),
                       float(np.max(np.abs(d4["t"][:nsm] - do4["t"][:nsm])))) <= 1e-12
            ii = sample_indices(nsm, int(cfg["sample_cap_same_mixed"]))
            ts = [float(d4["t"][i]) for i in ii]
            sm_series = [
                dict(label="4S on - initial (um)", xs=ts,
                     ys=[float((m4["mean_edge"][i] - m4["mean_edge"][0]) * 1e6) for i in ii], color="#1f77b4"),
                dict(label="2S2D on - initial (um)", xs=ts,
                     ys=[float((m2["mean_edge"][i] - m2["mean_edge"][0]) * 1e6) for i in ii], color="#e8862b"),
                dict(label="4S net on-off (um)", xs=ts,
                     ys=[float((m4["mean_edge"][i] - mo4["mean_edge"][i]) * 1e6) for i in ii], color="#1f77b4", dash="6,4"),
                dict(label="2S2D net on-off (um)", xs=ts,
                     ys=[float((m2["mean_edge"][i] - mo2["mean_edge"][i]) * 1e6) for i in ii], color="#d62728", dash="6,4")
            ]
            off_dmax = max(float(np.max(np.abs(mo4["mean_edge"][:nsm] - mo4["mean_edge"][0]))),
                           float(np.max(np.abs(mo2["mean_edge"][:nsm] - mo2["mean_edge"][0])))) * 1e6
            sm_note = ("Stage A T=0.05 s G%d X0 pos_const, 4S %s (off %s) vs 2S2D %s (off %s); "
                       "max off mean-edge drift = %.3e um (exact-rest off is static)." %
                       (gnum, s4["run_id"], o4["run_id"], s2["run_id"], o2["run_id"], off_dmax))
            break

    # Recovery after switch-off (Item 7) from REAL executed trajectories ONLY (never synthesized).
    # Tier 1: COMPLETED full-horizon pulse + matching COMPLETED off at same T and grid.
    # Tier 2: if no full-horizon pair completed, real PARTIAL pulse trajectories that reached past
    #         u=0 completion (0.20 s) with matching COMPLETED off covering their observed interval;
    #         curves stop at last recorded node and are explicitly labelled PARTIAL (cutoff due to
    #         solver termination; long-term recovery UNRESOLVED, never extrapolated).
    t_off_sw = float(cfg["pulse_switch_off_complete_s"])

    def build_rec_obj(pe, oe, is_part):
        d_p, m_p = get_data(pe)
        d_o, m_o = get_data(oe)
        nrp = min(len(d_p["t"]), len(d_o["t"]))
        assert float(np.max(np.abs(d_p["t"][:nrp] - d_o["t"][:nrp]))) <= 1e-12
        ts_list = [float(v) for v in d_p["t"][:nrp]]
        t_last_obs = ts_list[-1]
        idx_v0 = max(i for i, tv in enumerate(ts_list) if tv <= t_off_sw + 1e-12)
        v0 = float((m_p["mean_edge"][idx_v0] - m_o["mean_edge"][idx_v0]) * 1e6)
        vend = float((m_p["mean_edge"][nrp - 1] - m_o["mean_edge"][nrp - 1]) * 1e6)
        dt_rec = max(0.0, t_last_obs - t_off_sw)
        frac_abs = (1.0 - abs(vend) / abs(v0)) if v0 != 0.0 else ""
        frac_txt = ("%.2f%%" % (100.0 * frac_abs)) if frac_abs != "" else "n/a (v0=0)"
        if not is_part:
            kind_txt = "COMPLETED FULL-HORIZON pair"
            end_txt = ("Full horizon T = %.4g s completed. Net mean-edge residual at u=0 completion "
                       "(0.20 s) = %.5f um, at end t = %.5f s = %.5f um (decayed fraction over observed "
                       "post-switch-off window = %s)." % (pe["T"], v0, t_last_obs, vend, frac_txt))
        else:
            kind_txt = ("PARTIAL TRAJECTORY (on run status = %s, truncated by solver termination: %s)"
                        % (pe.get("status", "?"), pe.get("failure_reason", "")[:60]))
            end_txt = ("Curve STOPS at last recorded node t = %.6f s (%.4f s of real u=0 relaxation "
                       "observed after switch-off completed at 0.20 s) and is NEVER extrapolated. Net "
                       "mean-edge residual at 0.20 s = %.5f um, at cutoff t = %.6f s = %.5f um (observed-window "
                       "decay fraction %s, NOT long-term recovery). Full asymptotic recovery is UNRESOLVED."
                       % (t_last_obs, dt_rec, v0, t_last_obs, vend, frac_txt))
        rec_note = ("Recovery data tier: %s. Real pulse run %s on G%d (planned T = %.4g s, attempt %s), "
                    "matched COMPLETED off %s. Pulse plateau ends at %.2f s, u ramps linearly to 0 over "
                    "0.15-0.20 s and is identically 0 for t >= 0.20 s. %s"
                    % (kind_txt, pe["run_id"], pe["grid"], pe["T"], pe["attempt"], oe["run_id"],
                       cfg["pulse_plateau_start_s"], end_txt))
        return dict(
            note=rec_note, partial=bool(is_part), t_off=t_off_sw, t_obs_end=t_last_obs,
            tmin=0.0, tmax=t_last_obs,
            series=[
                dict(label="net mean edge (on-off) (um)", xs=ts_list,
                     ys=[float((m_p["mean_edge"][i] - m_o["mean_edge"][i]) * 1e6) for i in range(nrp)],
                     color="#1f5fa8"),
                dict(label="net mean radius change (on-off) (um)", xs=ts_list,
                     ys=[float((m_p["mean_r_delta"][i] - m_o["mean_r_delta"][i]) * 1e6) for i in range(nrp)],
                     color="#7b3fb2"),
                dict(label="pulse on-run mean edge change from t0 (um)", xs=ts_list,
                     ys=[float((m_p["mean_edge"][i] - m_p["mean_edge"][0]) * 1e6) for i in range(nrp)],
                     color="#d62728", dash="6,4")])

    recovery = dict(note="UNOBSERVED: no pulse_pos trajectory reaching switch-off with matched COMPLETED off "
                         "exists. Recovery curve is NOT synthesized.",
                    partial=False, series=[], t_off=t_off_sw, tmin=0.0, tmax=1.0)
    pcands_full = [e for e in runs if e["signal"] == "pulse_pos" and find_off(e) is not None]
    pcands_full.sort(key=lambda e: (0 if e["comp"] == "4S" else 1, -e["T"], -e["grid"]))
    pcands_part = [e for e in partial_runs
                   if e["signal"] == "pulse_pos" and e["t_last_obs"] > t_off_sw + 0.005]
    pcands_part.sort(key=lambda e: (-e["t_last_obs"], 0 if e["comp"] == "4S" else 1, -e["grid"]))
    chosen_rec = None
    if pcands_full:
        chosen_rec = (pcands_full[0], find_off(pcands_full[0]), False)
    else:
        for pe in pcands_part:
            oe = find_off_covering(pe, pe["t_last_obs"])
            if oe is not None and oe["run_id"] != pe["run_id"]:
                chosen_rec = (pe, oe, True)
                break
    if chosen_rec is not None:
        recovery = build_rec_obj(*chosen_rec)
    else:
        pulse_status = {}
        ip = REPO / "runs/T011/a009/data/a009_runs_index.csv"
        if ip.exists():
            for r in csv.DictReader(open(ip, newline="", encoding="ascii")):
                if r["signal"] == "pulse_pos":
                    pulse_status[r["run_id"]] = r["status"]
        recovery["note"] += " Pulse index statuses: " + json.dumps(pulse_status, sort_keys=True)

    # Natural relaxation from sealed T010 a014 Q4_S0 G4 (u=0), plus S1-S0 net curve for cross-check
    s0_rel = "runs/T010/a014/data/runs/l2x_Q4_S0_g4_nominal_states.csv"
    s1_rel = "runs/T010/a014/data/runs/l2x_Q4_S1_g4_nominal_states.csv"
    verify_file(s0_rel, "runs/T010/a014", "data/runs/l2x_Q4_S0_g4_nominal_states.csv", strict)
    verify_file(s1_rel, "runs/T010/a014", "data/runs/l2x_Q4_S1_g4_nominal_states.csv", strict)
    d_nat = load_nom(REPO / s0_rel)
    d_s1 = load_nom(REPO / s1_rel)
    nnat = min(len(d_nat["t"]), len(d_s1["t"]))
    assert float(np.max(np.abs(d_nat["t"][:nnat] - d_s1["t"][:nnat]))) <= 1e-12
    nat_idx = sample_indices(nnat, int(cfg["sample_cap_natural"]))

    def mean_edges_of(x):
        return np.array([np.mean([np.linalg.norm(fr[j] - fr[i]) for i in range(4) for j in range(i + 1, 4)])
                         for fr in x])

    me_nat = mean_edges_of(d_nat["x"])
    me_s1 = mean_edges_of(d_s1["x"])
    net_s10 = (me_s1[:nnat] - me_nat[:nnat]) * 1e6
    natural_relax = dict(
        source="runs/T010/a014/data/runs/l2x_Q4_S0_g4_nominal_states.csv and l2x_Q4_S1_g4_nominal_states.csv (sha256 verified)",
        times=[float(v) for v in d_nat["t"][:nnat][nat_idx]],
        pos=d_nat["x"][:nnat][nat_idx].tolist(),
        rads=(h * np.exp(lam * d_nat["z"][:nnat]))[nat_idx].tolist(),
        mean_edge=[float(v) for v in me_nat[:nnat][nat_idx]],
        net_s1_minus_s0_um=[float(v) for v in net_s10[nat_idx]],
        net_s1_minus_s0_at_end_um=float(net_s10[nnat - 1]),
        s0_natural_change_at_end_um=float((me_nat[nnat - 1] - me_nat[0]) * 1e6))

    # Spin convergence from sealed a004 refinement_metrics.csv
    a4_rel = "runs/T011/a004/data/refinement_metrics.csv"
    verify_file(a4_rel, "runs/T011/a004", "data/refinement_metrics.csv", strict)
    rmet = list(csv.DictReader(open(REPO / a4_rel, newline="", encoding="ascii")))
    spin = {}
    for cname in ("Q2", "Q5"):
        pairs_x, ep, et = [], [], []
        for pi, pr in enumerate(("G4-G5", "G5-G6", "G6-G7"), start=1):
            row = [r for r in rmet if r["case"] == cname and r["pair"] == pr
                   and r["field"] == "w" and r["window"] == "early"][0]
            pairs_x.append(pi)
            ep.append(float(row["plain_rms"]))
            et.append(float(row["tw_rms"]))
        spin[cname] = dict(pair_x=pairs_x, early_plain=ep, early_tw=et)

    bundle = dict(
        h=h, lam=lam, strict_seal_verified=strict,
        initial_compressed_x=X_init.tolist(), equilibrium_x=X0.tolist(),
        scenarios=scenarios, same_vs_mixed=dict(note=sm_note, series=sm_series),
        recovery=recovery, natural_relax=natural_relax, spin_convergence=spin,
        credibility_rows=cred_rows_sel, coverage_notes=coverage_notes)

    (ROOT / "data").mkdir(parents=True, exist_ok=True)
    bjson = json.dumps(bundle, allow_nan=False, ensure_ascii=True, separators=(",", ":"))
    bjson.encode("ascii")
    (ROOT / "data" / "replay_bundle.json").write_text(bjson + "\n", encoding="ascii", newline="\n")

    js_text = json.dumps(bundle, allow_nan=False, ensure_ascii=True, separators=(",", ":"))
    js_text.encode("ascii")
    html = HTML_TEMPLATE.replace("__T011_BUNDLE_JSON__", js_text)
    html.encode("ascii")
    out_html = ROOT / "replay.html"
    out_html.write_text(html, encoding="ascii", newline="\n")

    s_idx = html.index("<script>\n") + len("<script>\n")
    e_idx = html.rindex("</script>")
    script_txt = html[s_idx:e_idx]
    script_txt.encode("ascii")
    (ROOT / "data" / "replay_script.js").write_text(script_txt, encoding="ascii", newline="\n")

    manifest = dict(
        n_scenarios=len(scenarios),
        scenario_ids=[s["id"] for s in scenarios],
        scenario_run_ids=[[s["attempt"], s["run_id"], s["off_run_id"]] for s in scenarios],
        strict_seal_verified=strict, natural_relax_sha_verified=True, spin_a004_sha_verified=True,
        work_ledger_crosscheck_max_abs_err=work_check_max_err,
        work_ledger_crosscheck_completed_max_abs_err=work_check_completed_max_err,
        work_ledger_partial_tail_after_last_nominal_max_abs=work_check_partial_tail_max,
        has_completed_pulse_recovery=(bool(recovery["series"]) and not recovery.get("partial", False)),
        recovery_included=bool(recovery["series"]),
        recovery_partial=bool(recovery.get("partial", False)),
        same_vs_mixed_series_count=len(sm_series),
        credibility_row_count=len(cred_rows_sel),
        cred_csv_info=cred_csv_info,
        index_hashes=index_hashes,
        status_counts=status_counts,
        replay_bundle_sha256=sha256_file(ROOT / "data" / "replay_bundle.json"),
        html_sha256=sha256_file(out_html),
        html_bytes=out_html.stat().st_size)
    (ROOT / "data" / "replay_bundle_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="ascii", newline="\n")
    print("REPLAY_BUILD scenarios %d html_mb %.2f strict=%s pulse_recovery=%s" %
          (len(scenarios), out_html.stat().st_size / 1e6, strict, bool(recovery["series"])))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
