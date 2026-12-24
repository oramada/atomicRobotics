"""Child-process-per-run OS wall-capped slot executor for T011 (pure ASCII).

Design guarantee (pre-registered):
- Each slot runs in its own OS child process via sys.executable (venv launcher).
- Child stdout/stderr go to log files on disk (never pipes, avoiding pipe-inheritance hangs).
- Parent waits with proc.wait(timeout=wall_cap_s). On timeout it terminates the WHOLE
  process tree via Windows `taskkill /F /T /PID <launcher_pid>` (kills launcher and base
  python grandchild together), with bounded taskkill timeout 10 s and bounded follow-up
  proc.wait(timeout=15 s). Thus measured slot harness wall dt satisfies
      dt <= wall_cap_s + overhead_s   (with overhead_s = 30.0 s)
  and budget reserve = wall_cap_s + overhead_s is a HARD reserve, not an estimate.
- Global budget admission rule (strict priority sequential stop-all rule):
  a slot is launched iff budget_stopped is False and w_cum + reserve <= B_cap.
  Once any slot fails admission, budget_stopped becomes True and all subsequent slots
  are written NOT_RUN_BUDGET without launching. Consequently cumulative harness wall
  w_cum is mathematically guaranteed <= B_cap for the entire attempt.
- Timed-out runs are recorded WALL_TIMEOUT_ABORT with partial files preserved and are
  NEVER re-run with relaxed tolerances or longer caps inside the same attempt.
"""
import csv
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

FIELDS = [
    "group", "stage", "run_id", "comp", "signal", "geometry", "role",
    "grid", "k_cell", "T", "off_run_id", "u_type",
    "status", "exec_mode", "source_attempt", "failure_reason",
    "n_substeps", "n_splits", "wall_time_s", "harness_wall_s", "source_wall_s",
    "cum_harness_wall_s", "wall_cap_s", "budget_reserve_s", "budget_skipped_reason",
    "max_newton_scaled_resid", "min_d_nodes", "q_min_nodes", "q_max_nodes",
    "z_abs_max", "ledger_gap", "W_drive_total", "D_resp_total",
]

OVERHEAD_S = 30.0


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_index(path, rows):
    tmp = path.with_suffix(".csv.tmp")
    with open(tmp, "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in FIELDS})
    os.replace(tmp, path)


def make_case_j(P4, spec):
    case_j = json.loads(json.dumps(P4["cases"]["Q1"]))
    case_j["case_id"] = "T011_" + spec["run_id"]
    case_j["T"] = float(spec["T"])
    case_j["t0"] = 0.0
    case_j["c"] = [list(row) for row in spec["c"]]
    case_j["gamma"] = [1.0, 1.0, 1.0, 1.0]
    case_j["u_spec"] = json.loads(json.dumps(spec["u_spec"]))
    case_j["u_kinks"] = [float(k) for k in spec["u_kinks"]]
    case_j["dissipation_enabled"] = True
    case_j["pair_order"] = "fwd"
    X = spec["X"]
    case_j["initial_state"] = dict(
        x=[list(r) for r in X],
        v=[[0.0, 0.0, 0.0] for _ in range(4)],
        w=[[0.0, 0.0, 0.0] for _ in range(4)],
        z=[0.0, 0.0, 0.0, 0.0],
    )
    return case_j


def expected_u_kinks(u_spec, T):
    if u_spec["type"] == "pwl":
        return [float(p[0]) for p in u_spec["points"][1:] if 1e-15 < float(p[0]) < float(T) - 1e-15]
    return []


def validate_slot_spec(spec):
    T = float(spec["T"])
    k = float(spec["k_cell"])
    nk = T / k
    if abs(nk - round(nk)) > 1e-8:
        raise ValueError("T not integer multiple of k_cell: %s T=%r k=%r" % (spec["run_id"], T, k))
    if abs(T / 0.01 - round(T / 0.01)) > 1e-8:
        raise ValueError("T not multiple of 0.01 s tick: %s T=%r" % (spec["run_id"], T))
    uks = expected_u_kinks(spec["u_spec"], T)
    if [round(x, 12) for x in spec["u_kinks"]] != [round(x, 12) for x in uks]:
        raise ValueError("u_kinks mismatch for %s: got %r expected %r" % (spec["run_id"], spec["u_kinks"], uks))
    for tk in spec["u_kinks"]:
        nr = tk / k
        if abs(nr - round(nr)) > 1e-8:
            raise ValueError("kink not on cell boundary: %s tk=%r" % (spec["run_id"], tk))
    if len(spec["X"]) != 4 or len(spec["c"]) != 4:
        raise ValueError("initial state/material rows must be 4")


def make_limits(gr):
    return dict(lim_omega=float(gr["lim_omega"]), lim_lambda=float(gr["lim_lambda"]),
                lim_rel_motion=float(gr["lim_rel_motion"]))


def kill_tree(proc):
    info = {"taskkill_rc": None, "taskkill_out": ""}
    try:
        kt = subprocess.run(["taskkill", "/F", "/T", "/PID", str(proc.pid)],
                            capture_output=True, text=True, timeout=10.0)
        info["taskkill_rc"] = kt.returncode
        info["taskkill_out"] = (kt.stdout + kt.stderr).strip()[:2000]
    except Exception as exc:
        info["taskkill_out"] = "taskkill_exc:" + str(exc)
    try:
        proc.wait(timeout=15.0)
    except Exception:
        try:
            proc.kill()
            proc.wait(timeout=5.0)
        except Exception:
            pass
    return info


def execute_slot(ctx, row_meta, case_j, wall_cap_s, extra_off_run_id=None):
    """Execute one fresh solver slot in a child OS process under hard wall cap."""
    ROOT = ctx["ROOT"]
    idx_path = ROOT / "data" / ctx["index_name"]
    rows = ctx["rows"]
    w_cum = ctx["w_cum"]
    b_cap = ctx["B_cap"]
    reserve = float(wall_cap_s) + OVERHEAD_S
    rid = row_meta["run_id"]
    gr = row_meta["grid_row"]
    sig_type = case_j["u_spec"]["type"]

    def base_row():
        return dict(
            group=row_meta["group"], stage=row_meta["stage"], run_id=rid,
            comp=row_meta["comp"], signal=row_meta["signal"], geometry=row_meta["geometry"],
            role=row_meta.get("role", ""), grid=row_meta["grid"], k_cell=float(gr["k_max"]),
            T=float(row_meta["T"]),
            off_run_id=row_meta.get("off_run_id") or extra_off_run_id or "",
            u_type=sig_type, status="", exec_mode="fresh_child_process",
            source_attempt="", failure_reason="", n_substeps=0, n_splits=0,
            wall_time_s=0.0, harness_wall_s=0.0, source_wall_s=0.0,
            cum_harness_wall_s=w_cum, wall_cap_s=float(wall_cap_s), budget_reserve_s=reserve,
            budget_skipped_reason="",
            max_newton_scaled_resid="", min_d_nodes="", q_min_nodes="", q_max_nodes="",
            z_abs_max="", ledger_gap="", W_drive_total="", D_resp_total="")

    allow = (not ctx["budget_stopped"]) and (ctx["w_cum"] + reserve <= b_cap)
    if not allow:
        ctx["budget_stopped"] = True
        r = base_row()
        r["status"] = "NOT_RUN_BUDGET"
        r["exec_mode"] = "not_launched"
        r["budget_skipped_reason"] = "cum_wall_plus_hard_reserve_gt_B_cap_or_budget_stopped"
        r["budget_reserve_s"] = reserve
        rows.append(r)
        write_index(idx_path, rows)
        print("SLOT_SKIP %s w_cum %.2f reserve %.2f B_cap %.2f" % (rid, w_cum, reserve, b_cap))
        sys.stdout.flush()
        return None

    # Collision guard: run_ids must be unique within the attempt (write_json_x uses 'x').
    for old in (ROOT / "data" / "runs").glob(rid + "*"):
        raise RuntimeError("run_id collision before launch: %s" % old)
    spec_path = ROOT / "data" / "slot_specs" / (rid + ".json")
    res_path = ROOT / "data" / "child_results" / (rid + ".json")
    log_out = ROOT / "logs" / (rid + "_child_stdout.log")
    log_err = ROOT / "logs" / (rid + "_child_stderr.log")
    spec_path.parent.mkdir(parents=True, exist_ok=True)
    res_path.parent.mkdir(parents=True, exist_ok=True)

    spec_doc = dict(
        run_id=rid, grid=int(row_meta["grid"]), k_cell=float(gr["k_max"]),
        lims=make_limits(gr), case_j=case_j, pr=ctx["pr"], label=ctx.get("label", "T011"),
    )
    spec_path.write_text(json.dumps(spec_doc, indent=2) + "\n", encoding="ascii", newline="\n")

    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["T008_ATTEMPT_ROOT"] = str(ROOT)
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    t0 = time.perf_counter()
    timed_out = False
    tree_info = {}
    with open(log_out, "wb") as fo, open(log_err, "wb") as fe:
        proc = subprocess.Popen(
            [sys.executable, "-B", str(ROOT / "src" / "run_child.py"), str(spec_path), str(res_path)],
            cwd=str(ROOT), env=env, stdout=fo, stderr=fe)
        try:
            proc.wait(timeout=float(wall_cap_s))
        except subprocess.TimeoutExpired:
            timed_out = True
            tree_info = kill_tree(proc)
        # Safety sweep if child returned but left a live launcher/grandchild (should not happen).
        if proc.poll() is not None and timed_out is False:
            # Verify launcher already exited; tasklist on proc.pid:
            q = subprocess.run(["tasklist", "/FI", "PID eq %d" % proc.pid, "/NH"],
                               capture_output=True, text=True)
            if str(proc.pid) in q.stdout:
                tree_info = kill_tree(proc)
    dt = time.perf_counter() - t0

    sc_path = ROOT / "data" / "runs" / (rid + "_summary_core.json")
    child = None
    if res_path.is_file():
        try:
            child = json.loads(res_path.read_text(encoding="ascii"))
        except Exception:
            child = None

    r = base_row()
    r["harness_wall_s"] = dt
    r["cum_harness_wall_s"] = ctx["w_cum"] + dt
    if timed_out:
        r["status"] = "WALL_TIMEOUT_ABORT"
        r["failure_reason"] = "os_wall_cap_exceeded_cap_%.1f_s_tree_killed" % float(wall_cap_s)
        if tree_info:
            r["failure_reason"] += "|" + tree_info.get("taskkill_out", "").replace("\n", " ")[:400]
    elif child is not None and "status" in child and sc_path.is_file():
        sc = json.loads(sc_path.read_text(encoding="ascii"))
        st_child = str(child["status"])
        st_sc = str(sc.get("status", st_child))
        if st_child != st_sc:
            r["status"] = "HARNESS_CHILD_ERROR"
            r["failure_reason"] = "status_mismatch_child_%s_sc_%s" % (st_child, st_sc)
        else:
            r["status"] = st_child
            r["failure_reason"] = "" if child.get("failure_reason") is None else str(child["failure_reason"])
            lt = child.get("ledger_totals", {})
            r["n_substeps"] = child.get("n_substeps", 0)
            r["n_splits"] = child.get("n_splits", 0)
            r["wall_time_s"] = child.get("wall_time_s", 0.0)
            r["max_newton_scaled_resid"] = child.get("max_newton_scaled_resid", "")
            r["min_d_nodes"] = child.get("min_d_nodes", "")
            r["q_min_nodes"] = child.get("q_min_nodes", "")
            r["q_max_nodes"] = child.get("q_max_nodes", "")
            r["z_abs_max"] = child.get("z_abs_max", "")
            r["ledger_gap"] = child.get("ledger_identity_gap", "")
            r["W_drive_total"] = lt.get("W_drive", "")
            r["D_resp_total"] = lt.get("D_resp", "")
    else:
        r["status"] = "HARNESS_CHILD_ERROR"
        r["failure_reason"] = "child_rc_%s_missing_result_or_summary_core" % str(proc.returncode)
        if child is not None and "child_exception" in child:
            r["failure_reason"] += "|" + child["child_exception"][:300]
    r["exec_mode"] = "fresh_child_process_timeout_kill" if timed_out else "fresh_child_process"
    rows.append(r)
    ctx["w_cum"] = float(r["cum_harness_wall_s"])
    write_index(idx_path, rows)
    print("SLOT_RUN %s %s subs %s wall %.2f cum %.2f" % (rid, r["status"], r["n_substeps"], dt, ctx["w_cum"]))
    sys.stdout.flush()
    return r


def copy_verified_from_sealed(ctx, source_attempt, source_dir, manifest_path, expected_manifest_sha,
                              run_ids, group, stage, off_run_id_fn):
    """Copy all files of given run_ids byte-identically after verifying sealed SHA256SUMS."""
    ROOT = ctx["ROOT"]
    rows = ctx["rows"]
    idx_path = ROOT / "data" / ctx["index_name"]
    actual_m_sha = sha256_file(manifest_path)
    if actual_m_sha != expected_manifest_sha:
        raise RuntimeError("sealed manifest sha mismatch for %s: %s" % (source_attempt, actual_m_sha))
    manifest = {}
    for line in manifest_path.read_text(encoding="ascii").splitlines():
        line = line.strip()
        if not line:
            continue
        digest, rel = line.split(None, 1)
        rel = rel.lstrip("*")
        manifest[rel.replace("\\", "/")] = digest
    copied = []
    for rid in run_ids:
        sc_rel = "data/runs/" + rid + "_summary_core.json"
        if sc_rel not in manifest:
            raise RuntimeError("missing summary_core in manifest for %s" % rid)
        src_sc = source_dir.parents[1] / sc_rel
        if not src_sc.is_file():
            # source_dir is .../<attempt>/data/runs; summary lives directly inside it
            src_sc = source_dir / (rid + "_summary_core.json")
        src_sc = source_dir / (rid + "_summary_core.json")
        rel_sc = "data/runs/" + rid + "_summary_core.json"
        if sha256_file(src_sc) != manifest[rel_sc]:
            raise RuntimeError("source summary hash mismatch before copy: %s" % rid)
        sc = json.loads(src_sc.read_text(encoding="ascii"))
        if sc.get("status") != "COMPLETED":
            raise RuntimeError("refusing to copy non-COMPLETED run %s" % rid)
        src_files = sorted(source_dir.glob(rid + "*"))
        if not src_files:
            raise RuntimeError("no source files found for %s" % rid)
        for sf in src_files:
            rel_key = "data/runs/" + sf.name
            if rel_key not in manifest:
                raise RuntimeError("file not in sealed manifest: %s" % rel_key)
            if sha256_file(sf) != manifest[rel_key]:
                raise RuntimeError("source file hash mismatch: %s" % rel_key)
            dst = ROOT / "data" / "runs" / sf.name
            dst.parent.mkdir(parents=True, exist_ok=True)
            with open(dst, "xb") as out:
                out.write(sf.read_bytes())
            if sha256_file(dst) != manifest[rel_key]:
                raise RuntimeError("dest hash mismatch after copy: %s" % dst)
            copied.append(dict(path="data/runs/" + sf.name, sha256=manifest[rel_key],
                               source_attempt=source_attempt, run_id=rid))
        # Reconstruct index fields from manifest entry of index row when available:
        idx_manifest_rows = ctx["source_index_lookup"][rid]
        r = dict(idx_manifest_rows)
        r["group"] = group
        r["stage"] = stage
        r["geometry"] = "X0"
        r["role"] = "R1_R2_copied"
        r["off_run_id"] = off_run_id_fn(r)
        r["status"] = "COMPLETED"
        r["exec_mode"] = "COPIED_FROM_" + source_attempt + "_VERIFIED"
        r["source_attempt"] = source_attempt
        r["source_wall_s"] = r.get("wall_time_s", 0.0)
        r["harness_wall_s"] = 0.0
        r["wall_cap_s"] = 0.0
        r["budget_reserve_s"] = 0.0
        r["budget_skipped_reason"] = ""
        r["cum_harness_wall_s"] = ctx["w_cum"]
        rows.append(r)
        print("SLOT_COPY %s from %s verified files" % (rid, source_attempt))
        sys.stdout.flush()
    write_index(idx_path, rows)
    prov_path = ROOT / "data" / ("provenance_copies_" + source_attempt + ".json")
    prov = dict(source_attempt=source_attempt, manifest_sha256=expected_manifest_sha,
                n_files=len(copied), files=copied)
    if prov_path.exists():
        old = json.loads(prov_path.read_text(encoding="ascii"))
        old["files"].extend(prov["files"])
        old["n_files"] = len(old["files"])
        prov = old
    prov_path.write_text(json.dumps(prov, indent=2) + "\n", encoding="ascii", newline="\n")
