"""Build the 8 required standalone T011 SVG figure classes from real trajectory bundle.

All data come from data/replay_bundle.json produced by build_replay.py (which reads only
real solver trajectory CSVs and sealed analyzer CSVs). Never synthesizes missing runs.
"""
import sys
sys.dont_write_bytecode = True

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import svgplot  # noqa: E402
import svg_extra  # noqa: E402

MS_C = "#2b78c5"
MD_C = "#e8862b"
PAL4 = ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e"]


def dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def mean_edge(pos):
    return sum(dist(pos[i], pos[j]) for i in range(4) for j in range(i + 1, 4)) / 6.0


def fit_scale(pos, rads, base_scale, half_box_px=125.0):
    c = svg_extra.centroid(pos)
    ext = 1e-6
    for p, r in zip(pos, rads):
        dxy = math.hypot(p[0] - c[0], p[1] - c[1]) + r
        if dxy > ext:
            ext = dxy
    return min(base_scale, half_box_px / ext)


def safe_plot(path, title, xlabel, ylabel, series, **kw):
    if path.exists():
        path.unlink()
    kw.setdefault("width", 1020)
    kw.setdefault("height", 560)
    svgplot.write_plot(str(path), title, xlabel, ylabel, series, **kw)


def safe_write_svg(path, lines, w, h):
    svg_extra.write_svg(path, lines, w, h)


def mat_colors_for(sc):
    return [MD_C if n == "D" else MS_C for n in sc["matNames"]]


def nearest_idx(times, target):
    best_i = min(range(len(times)), key=lambda i: abs(times[i] - target))
    return best_i


def main():
    cfg = json.loads((ROOT / "params" / "replay_figure_config.json").read_text(encoding="ascii"))
    bundle = json.loads((ROOT / "data" / "replay_bundle.json").read_text(encoding="ascii"))
    fdir = ROOT / "data" / "figures"
    fdir.mkdir(parents=True, exist_ok=True)
    h = float(bundle["h"])
    index = []

    # ---- Class 1: initial compressed vs exact static equilibrium structure (TRUE SCALE) ----
    Xc = bundle["initial_compressed_x"]
    Xe = bundle["equilibrium_x"]
    r_true = [h, h, h, h]
    p1 = []
    p1.append('<text x="560" y="24" text-anchor="middle" font-family="Arial,sans-serif" font-size="16" '
              'font-weight="bold" fill="#16283f">Class 1a: Initial compressed vs exact static equilibrium TET '
              '(TRUE SCALE M_pos=1, M_r=1)</text>')
    svg_extra.draw_tet_svg(
        p1, 280, 225, 3100, Xc, r_true, [MS_C] * 4,
        title="Initial compressed TET: edge 0.048 m, q = 0.96",
        banner="TRUE SCALE M_pos=1, M_r=1 | red edges: elastic overlap",
        banner2="d = 48.0 mm < r_i+r_j = 50.0 mm, core_d = 35 mm (no core overlap)",
        banner_color="#b3261e", overlap_check=True)
    svg_extra.draw_tet_svg(
        p1, 840, 225, 3100, Xe, r_true, [MS_C] * 4,
        title="Static equilibrium X0: edge 0.050 m, q = 1",
        banner="TRUE SCALE M_pos=1, M_r=1 | green edges: touching rest",
        banner2="d = 50.0 mm = r_i+r_j, U = -2.34375e-4 J, unperturbed u=0 deviation = 0",
        banner_color="#2d6e35", overlap_check=False)
    safe_write_svg(fdir / "fig01a_initial_vs_equilibrium_TRUE_SCALE.svg", p1, 1120, 440)
    index.append(dict(cls=1, files=["fig01a_initial_vs_equilibrium_TRUE_SCALE.svg"],
                      kind="geometry_true_scale", M_pos=1.0, M_r=1.0))

    nr = bundle["natural_relax"]
    me_chg = [(m - nr["mean_edge"][0]) * 1e6 for m in nr["mean_edge"]]
    p1b = fdir / "fig01b_natural_relaxation_S0_G4.svg"
    safe_plot(p1b,
              "Class 1b: Un-driven natural relaxation from compressed TET (Q4_S0 G4, u=0): end %.1f um" % me_chg[-1],
              "time (s)", "mean edge change from t0 (um)",
              [dict(label="S0 G4 u=0 mean edge - mean edge(0) (um)", xs=nr["times"], ys=me_chg, color="#1f77b4")])
    net10 = nr["net_s1_minus_s0_um"]
    p1c = fdir / "fig01c_net_command_S1_minus_S0_G4.svg"
    safe_plot(p1c,
              "Class 1c: Net command effect S1-S0 on same compressed G4 (end %.4f um, %.4f%% of natural)" %
              (net10[-1], 100.0 * abs(net10[-1] / me_chg[-1]) if me_chg[-1] != 0 else 0.0),
              "time (s)", "net mean edge S1 - S0 (um)",
              [dict(label="net mean edge (S1 - S0, um)", xs=nr["times"][:len(net10)], ys=net10, color="#d62728")])
    index.append(dict(cls=1, files=["fig01b_natural_relaxation_S0_G4.svg", "fig01c_net_command_S1_minus_S0_G4.svg"],
                      kind="natural_vs_command_curves"))

    # Pick representative scenarios from bundle for classes 2, 3, 5
    scen = bundle["scenarios"]

    def pick_scen(comp, sig, stage="A", prefer_grid=3):
        c = [s for s in scen if s["comp"] == comp and s["signal"] == sig and s["stage"] == stage]
        if not c:
            return None
        c.sort(key=lambda s: (-s["grid"], 0 if s["attempt"] == "a006" else 1))
        for pref in c:
            if pref["grid"] == prefer_grid:
                return pref
        return c[0]

    r1_4s = pick_scen("4S", "pos_const")
    r2_2s2d = pick_scen("2S2D", "pos_const")

    # ---- Class 2: synchronous driven vs undriven replay snapshots ----
    for tag, sc in (("4S", r1_4s), ("2S2D", r2_2s2d)):
        if sc is None:
            continue
        idx_end = len(sc["times"]) - 1
        t_end = sc["times"][idx_end]
        on_end = sc["pos_on"][idx_end]
        off_end = sc["pos_off"][idx_end]
        ron_end = sc["r_on"][idx_end]
        rof_end = sc["r_off"][idx_end]
        mc = mat_colors_for(sc)
        max_net_disp_um = max(dist(on_end[i], off_end[i]) for i in range(4)) * 1e6

        # 2a true scale
        q = []
        q.append('<text x="560" y="22" text-anchor="middle" font-family="Arial,sans-serif" font-size="15" '
                 'font-weight="bold" fill="#16283f">Class 2a TRUE SCALE: %s at t = %.6f s (end frame)</text>'
                 % (sc["id"], t_end))
        q.append('<text x="560" y="42" text-anchor="middle" font-family="Arial,sans-serif" font-size="11.5" '
                 'fill="#333">on = %s, off = %s; max net |x_on-x_off| = %.4f um</text>'
                 % (sc["run_id"], sc["off_run_id"], max_net_disp_um))
        svg_extra.draw_tet_svg(
            q, 280, 250, 3100, on_end, ron_end, mc,
            title="Driven on at TRUE SCALE",
            banner="TRUE SCALE: M_pos = 1, M_r = 1", banner2="dashed grey = off positions (true)",
            ghost_pos=off_end, banner_color="#2d6e35")
        svg_extra.draw_tet_svg(
            q, 840, 250, 3100, off_end, rof_end, mc,
            title="Undriven off control at TRUE SCALE",
            banner="TRUE SCALE: M_pos = 1, M_r = 1", banner2="u_off = 0 at identical physical time",
            banner_color="#2d6e35")
        f2a = "fig02a_%s_end_TRUE_SCALE.svg" % tag
        safe_write_svg(fdir / f2a, q, 1120, 455)

        # 2b magnified position difference
        Mp = float(cfg["fig02_mag_pos"])
        p_mag = [[off_end[i][k] + Mp * (on_end[i][k] - off_end[i][k]) for k in range(3)] for i in range(4)]
        q2 = []
        q2.append('<text x="560" y="22" text-anchor="middle" font-family="Arial,sans-serif" font-size="15" '
                  'font-weight="bold" fill="#16283f">Class 2b MAGNIFIED POSITION DIFFERENCE: %s at end</text>' % sc["id"])
        q2.append('<text x="560" y="42" text-anchor="middle" font-family="Arial,sans-serif" font-size="11.5" '
                  'fill="#b3261e">p_draw = p_off + %g*(p_on - p_off), M_pos = %g; true max net displacement = %.4f um</text>'
                  % (Mp, Mp, max_net_disp_um))
        s_draw = fit_scale(p_mag, ron_end, 3100.0, half_box_px=130.0)
        svg_extra.draw_tet_svg(
            q2, 280, 250, s_draw, p_mag, ron_end, mc,
            title="Magnified on positions + true-radii spheres",
            banner="DEFORMATION MAGNIFIED: M_pos = %g, M_r = 1" % Mp,
            banner2="camera px/m = %.0f (auto-fit); bar shows exact 10 mm" % s_draw,
            ghost_pos=off_end, banner_color="#b3261e", overlap_check=False)
        svg_extra.draw_tet_svg(
            q2, 840, 250, s_draw, off_end, rof_end, mc,
            title="Off reference drawn at same camera px/m",
            banner="Off geometry itself NOT magnified (M_pos=1 on off)",
            banner2="compare wireframe direction, NOT absolute proportions",
            banner_color="#2d6e35")
        f2b = "fig02b_%s_end_MAG_pos.svg" % tag
        safe_write_svg(fdir / f2b, q2, 1120, 455)

        # 2c magnified radius change
        Mr = float(cfg["fig02_mag_rad"])
        r_mag = [h + Mr * (r - h) for r in ron_end]
        r_off_mag = [h + Mr * (r - h) for r in rof_end]
        q3 = []
        q3.append('<text x="560" y="22" text-anchor="middle" font-family="Arial,sans-serif" font-size="15" '
                  'font-weight="bold" fill="#16283f">Class 2c MAGNIFIED RADIUS CHANGE: %s at end</text>' % sc["id"])
        q3.append('<text x="560" y="42" text-anchor="middle" font-family="Arial,sans-serif" font-size="11.5" '
                  'fill="#b3261e">r_draw = h + M_r*(r-h), M_r = %g; mean (r-h) on = %.4f um</text>'
                  % (Mr, (sum(ron_end) / 4.0 - h) * 1e6))
        s_r = fit_scale(on_end, r_mag, 3100.0, half_box_px=135.0)
        svg_extra.draw_tet_svg(
            q3, 280, 250, s_r, on_end, r_mag, mc,
            title="On positions true, radius change magnified",
            banner="RADIUS CHANGE MAGNIFIED: M_r = %g (M_pos = 1)" % Mr,
            banner2="visual sphere overlap due to magnification, NOT core overlap",
            ghost_pos=off_end, banner_color="#b3261e", overlap_check=False)
        svg_extra.draw_tet_svg(
            q3, 840, 250, s_r, off_end, r_off_mag, mc,
            title="Off radii with same formula (r_off ~ h)",
            banner="Off M_r formula identical (r_off - h ~ 0)",
            banner2="camera px/m = %.0f (auto-fit); bar = 10 mm" % s_r,
            banner_color="#2d6e35")
        f2c = "fig02c_%s_end_MAG_rad.svg" % tag
        safe_write_svg(fdir / f2c, q3, 1120, 455)
        index.append(dict(cls=2, scenario=sc["id"], files=[f2a, f2b, f2c],
                          kind="driven_vs_off_snapshots"))

    # ---- Class 3: radius change vs center-position change independent curves ----
    for tag, sc in (("4S", r1_4s), ("2S2D", r2_2s2d)):
        if sc is None:
            continue
        f3a = "fig03a_%s_radius_vs_center_on_change.svg" % tag
        safe_plot(fdir / f3a,
                  "Class 3a (%s): on-run radius change vs center edge change from t0" % tag,
                  "time (s)", "change from t0 (um)",
                  [dict(label="mean(r_i - h) on (um)", xs=sc["times"], ys=sc["curves"]["mean_r_delta_um"], color="#7b3fb2"),
                   dict(label="mean center edge change on (um)", xs=sc["times"], ys=sc["curves"]["mean_edge_delta_um"], color="#148f8b")])
        f3b = "fig03b_%s_net_radius_vs_net_center.svg" % tag
        safe_plot(fdir / f3b,
                  "Class 3b (%s): pure net command radius vs center changes (on - off)" % tag,
                  "time (s)", "net value (um)",
                  [dict(label="net mean radius change (um)", xs=sc["times"], ys=sc["curves"]["net_mean_r_delta_um"], color="#d62728"),
                   dict(label="net mean edge change (um)", xs=sc["times"], ys=sc["curves"]["net_mean_edge_um"], color="#1f5fa8"),
                   dict(label="mean net |x_on - x_off| (um)", xs=sc["times"], ys=sc["curves"]["net_center_disp_um"],
                        color="#e8862b", dash="6,4")])
        index.append(dict(cls=3, scenario=sc["id"], files=[f3a, f3b], kind="radius_vs_center"))

    # ---- Class 4: same vs mixed material mean edge ----
    sm = bundle["same_vs_mixed"]
    if sm["series"]:
        f4 = fdir / "fig04_same_vs_mixed_mean_edge.svg"
        safe_plot(f4, "Class 4: Same material (4S) vs mixed (2S2D) mean edge change",
                  "time (s)", "mean edge change (um)", sm["series"])
        (fdir / "fig04_note.txt").write_text(sm["note"] + "\n", encoding="ascii", newline="\n")
        index.append(dict(cls=4, files=["fig04_same_vs_mixed_mean_edge.svg"], kind="same_vs_mixed",
                          note=sm["note"]))

    # ---- Class 5: true shape change after removing global scale ----
    for tag, sc in (("4S", r1_4s), ("2S2D", r2_2s2d)):
        if sc is None:
            continue
        f5 = "fig05_%s_shape_change_scale_removed.svg" % tag
        safe_plot(fdir / f5,
                  "Class 5 (%s): shape deviation after removing scale/rotation/translation" % tag,
                  "time (s)", "shape deviation (um at initial edge)",
                  [dict(label="shape_dev_um on vs own t0 (scale-free)", xs=sc["times"],
                        ys=sc["curves"]["shape_dev_um"], color="#148f8b"),
                   dict(label="net Kabsch shape diff on vs off (um)", xs=sc["times"],
                        ys=sc["curves"]["net_shape_dev_um"], color="#d62728", dash="5,4")])
        index.append(dict(cls=5, scenario=sc["id"], files=[f5], kind="shape_after_scale_removal"))

    # ---- Class 6: net drive effect vs time across grids ----
    for comp in ("4S", "2S2D"):
        ser6 = []
        used_g = set()
        cands = [s for s in scen if s["comp"] == comp and s["signal"] == "pos_const"
                 and s["stage"] == "A" and abs(s["T"] - 0.05) < 1e-12]
        cands.sort(key=lambda s: (-s["grid"], 0 if s["attempt"] == "a006" else 1))
        for s in cands:
            if s["grid"] in used_g:
                continue
            used_g.add(s["grid"])
            ser6.append(dict(label="G%d net mean edge (end %+.3f um)" % (s["grid"], s["curves"]["net_mean_edge_um"][-1]),
                             xs=s["times"], ys=s["curves"]["net_mean_edge_um"],
                             color=PAL4[len(ser6) % 4], mark=True))
        if ser6:
            f6 = "fig06_%s_net_mean_edge_grids.svg" % comp
            safe_plot(fdir / f6, "Class 6 (%s): net drive mean edge Y_on - Y_off across grids" % comp,
                      "time (s)", "net mean edge (um)", ser6)
            index.append(dict(cls=6, files=[f6], kind="net_effect_vs_time_3grids", n_grids=len(ser6)))

    # ---- Class 7: recovery after switch-off (REAL pulse only, never synthesized) ----
    rec = bundle["recovery"]
    f7 = fdir / "fig07_recovery_after_switch_off.svg"
    if rec["series"]:
        rs = []
        cols7 = ["#1f5fa8", "#7b3fb2", "#d62728"]
        for i, s in enumerate(rec["series"]):
            kw = dict(label=s["label"], xs=s["xs"], ys=s["ys"], color=cols7[i % 3])
            if s.get("dash"):
                kw["dash"] = s["dash"]
            rs.append(kw)
        if rec.get("partial"):
            t7 = ("Class 7 PARTIAL recovery: curve stops at solver cutoff t=%.5f s (never extrapolated)" %
                  rec.get("t_obs_end", rec["tmax"]))
        else:
            t7 = "Class 7: Real COMPLETED pulse response and recovery (u=0 for t>=0.20 s)"
        safe_plot(f7, t7, "time (s)", "value (um, see legend)", rs, vlines=[(0.20, "u=0 at 0.20 s")])
        (fdir / "fig07_note.txt").write_text(rec["note"] + "\n", encoding="ascii", newline="\n")
        index.append(dict(cls=7, files=["fig07_recovery_after_switch_off.svg"], observed=True,
                          partial=bool(rec.get("partial")), t_obs_end=rec.get("t_obs_end")))
    else:
        svg_extra.write_notice_svg(f7, "Class 7: Recovery after switch-off -- UNOBSERVED (NOT synthesized)",
                                   [rec["note"][:115], rec["note"][115:230], rec["note"][230:345]])
        index.append(dict(cls=7, files=["fig07_recovery_after_switch_off.svg"], observed=False))

    # ---- Class 8: Q2/Q5 early-spin convergence with tolerance ----
    sp = bundle["spin_convergence"]
    ser8 = []
    for ci, (cn, col, col2) in enumerate((("Q2", "#1f77b4", "#6ab0de"), ("Q5", "#d62728", "#f08c8c"))):
        if cn in sp:
            ser8.append(dict(label="%s early w plain RMS" % cn, xs=sp[cn]["pair_x"], ys=sp[cn]["early_plain"],
                             color=col, mark=True))
            ser8.append(dict(label="%s early w TW RMS" % cn, xs=sp[cn]["pair_x"], ys=sp[cn]["early_tw"],
                             color=col2, dash="5,4", mark=True))
    f8 = fdir / "fig08_Q2_Q5_early_spin_convergence.svg"
    safe_plot(f8, "Class 8: Q2/Q5 early-spin RMS convergence (window [0, 3.125e-4] s, tol w=0.01)",
              "adjacent pair index (1=G4-G5, 2=G5-G6, 3=G6-G7)", "RMS spin difference w (1/s, log scale)",
              ser8, logy=True, xlim=(0.6, 3.4), hlines=[(float(cfg["spin_tol_w"]), "legacy tol w = 0.01", "#d62728")])
    index.append(dict(cls=8, files=["fig08_Q2_Q5_early_spin_convergence.svg"], kind="spin_convergence"))

    out_idx = dict(figure_classes_covered=sorted(set(i["cls"] for i in index)),
                   n_classes=len(set(i["cls"] for i in index)), items=index)
    (fdir / "figures_index.json").write_text(json.dumps(out_idx, indent=2) + "\n",
                                            encoding="ascii", newline="\n")
    n_svg = len(list(fdir.glob("*.svg")))
    # Verify ASCII on all SVG outputs
    for pth in fdir.glob("*.svg"):
        pth.read_text(encoding="ascii")
    print("FIGURES_BUILD classes %d svg_files %d" % (out_idx["n_classes"], n_svg))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
