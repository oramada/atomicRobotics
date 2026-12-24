"""T010 a014 figures: static SVGs from real run data, SMIL animation and an
interactive HTML replay. True scale everywhere (no magnification); scale bars
in metres; numbers come from sealed a011/a014 runs and a013/a014 tables."""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
A011 = ROOT.parent / "a011" / "data"
A013 = ROOT.parent / "a013" / "data"
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x  # noqa: E402
import svgplot  # noqa: E402
import scene_svg as sc  # noqa: E402

FIG = ROOT / "data" / "figures"
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
PIDS = ["01", "02", "03", "12", "13", "23"]
TOL = dict(x=1e-5, v=1e-3, w=1e-2, z=1e-5)


def load_nominal(data_dir, run_id, N=4):
    path = data_dir / "runs" / (run_id + "_nominal_states.csv")
    rows = list(csv.DictReader(open(path, "r", encoding="ascii", newline="")))
    out = dict(t=np.array([float(r["t"]) for r in rows]))
    for nm in ("x", "v", "w"):
        out[nm] = np.array([[[float(r["%s%d_%d" % (nm, i, k)]) for k in range(3)]
                             for i in range(N)] for r in rows])
    out["z"] = np.array([[float(r["z%d" % i]) for i in range(N)] for r in rows])
    return out


def edges_of(x):
    return np.array([np.linalg.norm(x[j] - x[i]) for (i, j) in PAIRS])


def mm(v):
    return v * 1e3


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    q1 = load_nominal(A011, "l2_Q1_g3")
    q2 = load_nominal(A011, "l2_Q2_g3")
    q4d1 = load_nominal(A011, "l2_Q4_D1_g3")
    q4s1 = load_nominal(A011, "l2_Q4_S1_g3")
    q4d0 = load_nominal(A011, "l2_Q4_D0_g3")
    q5 = load_nominal(A011, "l2_Q5_g3")
    d1f = load_nominal(ROOT / "data", "l2x_Q4_D1F_g3")
    s1f = load_nominal(ROOT / "data", "l2x_Q4_S1F_g3")

    # 1 Q1 tetra states
    panels = []
    for idx, lab in ((0, "t = 0 (all q = 0.96)"), (10, "contraction"),
                     (20, "just before contact exit"), (64, "t = 5 ms (cohesion)")):
        e = edges_of(q1["x"][idx])
        panels.append(dict(label="%s  t = %.4f ms" % (lab, q1["t"][idx] * 1e3),
                           x=q1["x"][idx], sub="mean edge %.4f mm, spread %.1e"
                           % (mm(e.mean()), (e.max() - e.min()) / e.mean()),
                           center=True))
    sc.write_wireframes(str(FIG / "fig_q1_tetra_states.svg"),
                        "Q1 symmetric tetrahedron contraction (G3, true scale, centred on geometric centre)",
                        panels,
                        "Edges all equal within 3.5e-14 relative; no rotation; panels centred on the geometric centre; true scale (no magnification).",
                        panel_h=320)

    # 2 Q2 states
    panels = []
    for idx in (0, 10, 20, 64):
        e = edges_of(q2["x"][idx])
        panels.append(dict(label="Q2  t = %.4f ms" % (q2["t"][idx] * 1e3),
                           x=q2["x"][idx],
                           sub="lat %.4f mm, base %.4f mm"
                           % (mm(e[[0, 1, 2]].mean()), mm(e[[3, 4, 5]].mean())),
                           center=True))
    sc.write_wireframes(str(FIG / "fig_q2_states.svg"),
                        "Q2 single-vertex (A) compression of the tetrahedron (G3, true scale)",
                        panels,
                        "Three base edges equal and three lateral edges equal to 1e-13; base 3-fold symmetry kept; panels centred on the geometric centre; true scale.",
                        panel_h=320)

    # 3 Q3/Q4 edges vs time (G3)
    tms = q4d1["t"] * 1e3
    e_d1 = np.array([edges_of(q4d1["x"][k]) for k in range(len(tms))])
    e_s1 = np.array([edges_of(q4s1["x"][k]) for k in range(len(tms))])
    e_d0 = np.array([edges_of(q4d0["x"][k]) for k in range(len(tms))])
    ser = [dict(label="D1 e01 (S-S)", xs=tms, ys=mm(e_d1[:, 0])),
           dict(label="D1 e23 (D-D)", xs=tms, ys=mm(e_d1[:, 5])),
           dict(label="D1 P-Q mean", xs=tms, ys=mm(e_d1[:, [1, 2, 3, 4]].mean(axis=1))),
           dict(label="S1 all six edges", xs=tms, ys=mm(e_s1.mean(axis=1))),
           dict(label="D0 e01", xs=tms, ys=mm(e_d0[:, 0])),
           dict(label="D0 e23", xs=tms, ys=mm(e_d0[:, 5])),
           dict(label="D0 P-Q mean", xs=tms, ys=mm(e_d0[:, [1, 2, 3, 4]].mean(axis=1)))]
    svgplot.write_plot(str(FIG / "fig_q3_q4_edges_vs_time.svg"),
                       "Q4 contacting tetrahedron (TET 0.048): six-edge evolution, G3",
                       "t (ms)", "edge length (mm)", ser, width=960, height=540)
    ser = [dict(label="D1 e01 - e23", xs=tms, ys=mm(e_d1[:, 0] - e_d1[:, 5])),
           dict(label="D1 e01 - P-Q mean", xs=tms, ys=mm(e_d1[:, 0] - e_d1[:, [1, 2, 3, 4]].mean(axis=1))),
           dict(label="D1 e23 - P-Q mean", xs=tms, ys=mm(e_d1[:, 5] - e_d1[:, [1, 2, 3, 4]].mean(axis=1))),
           dict(label="S1 spread (max-min)", xs=tms, ys=mm(e_s1.max(axis=1) - e_s1.min(axis=1)))]
    svgplot.write_plot(str(FIG / "fig_q4_edge_splitting.svg"),
                       "Q4 edge splitting (hetero D1 vs same-material S1), G3",
                       "t (ms)", "edge length difference (mm)", ser, width=960, height=500)

    # 4 Q1 edges + grids
    t1 = q1["t"] * 1e3
    e_q1 = np.array([edges_of(q1["x"][k]) for k in range(len(t1))])
    ser = [dict(label="G3 %s" % PID, xs=t1, ys=mm(e_q1[:, k]), width=1.1)
           for k, PID in enumerate(PIDS)]
    svgplot.write_plot(str(FIG / "fig_q1_edges_vs_time.svg"),
                       "Q1: six edge lengths vs time (G3, all six nearly coincident)",
                       "t (ms)", "edge length (mm)", ser, width=960, height=520)
    ser = []
    for gn in (1, 2, 3, 4):
        if gn < 4:
            d = load_nominal(A011, "l2_Q1_g%d" % gn)
        else:
            d = load_nominal(ROOT / "data", "l2x_Q1_g4")
        em = np.array([edges_of(d["x"][k]).mean() for k in range(len(d["t"]))])
        ser.append(dict(label="G%d mean edge" % gn, xs=d["t"] * 1e3, ys=mm(em)))
    svgplot.write_plot(str(FIG / "fig_q1_grids_mean_edge.svg"),
                       "Q1 mean edge: grid comparison G1-G4 (k = 3.125e-4 ... 3.906e-5 s)",
                       "t (ms)", "mean edge (mm)", ser, width=960, height=520)

    # 5 volume and height
    def geom_series(case, gn=3, dd=A011, run=None):
        d = load_nominal(dd, run or ("l2_%s_g%d" % (case, gn)))
        V = []
        A = []
        for k in range(len(d["t"])):
            x = d["x"][k]
            A.append(np.linalg.norm(np.cross(x[2] - x[1], x[3] - x[1])) / 2.0)
            V.append(np.dot(x[1] - x[0], np.cross(x[2] - x[0], x[3] - x[0])) / 6.0)
        return d["t"] * 1e3, np.array(V), np.array(A)

    ser = []
    for c in ("Q1", "Q2", "Q3", "Q4_S0", "Q4_D0", "Q4_D1"):
        tt, V, A = geom_series(c)
        ser.append(dict(label=c, xs=tt, ys=V / V[0]))
    svgplot.write_plot(str(FIG / "fig_volume_vs_time.svg"),
                       "Signed tetrahedron volume V_s / V_s(0) (G3; labels A,B,C,D = p0..p3)",
                       "t (ms)", "V_s / V_s(0)", ser, width=960, height=540)
    ser = []
    for c in ("Q1", "Q2", "Q3", "Q4_S0", "Q4_D0", "Q4_D1"):
        tt, V, A = geom_series(c)
        H = 3.0 * V / A
        ser.append(dict(label=c, xs=tt, ys=H / H[0]))
    svgplot.write_plot(str(FIG / "fig_height_vs_time.svg"),
                       "Height H / H(0) of apex over base (1,2,3) (G3)",
                       "t (ms)", "H / H(0)", ser, width=960, height=540)
    ser = []
    for c in ("Q1", "Q2", "Q3", "Q4_S0", "Q4_D0", "Q4_D1"):
        tt, V, A = geom_series(c)
        ser.append(dict(label=c, xs=tt, ys=A / A[0]))
    svgplot.write_plot(str(FIG / "fig_base_area_vs_time.svg"),
                       "Base triangle (1,2,3) area A / A(0) (G3)",
                       "t (ms)", "A / A(0)", ser, width=960, height=540)

    # 6 Q4 final edges bars
    groups = []
    for name, d in (("S1 same mat + drive", q4s1), ("D0 hetero no drive", q4d0),
                    ("D1 hetero + drive", q4d1), ("D1F non-contact + drive", d1f),
                    ("S1F non-contact + drive", s1f)):
        e = mm(edges_of(d["x"][-1]))
        groups.append(dict(label=name, bars=[(PID, float(e[k])) for k, PID in enumerate(PIDS)]))
    sc.write_bars(str(FIG / "fig_q4_final_edges.svg"),
                  "Final six edge lengths at t = 5 ms (G3), true values in mm",
                  groups, "edge length (mm)", note="Bars start at 0; S1/S1F all six equal; D0/D1 split into S-S, S-D and D-D edges; D1F/S1F non-contacting geometry fixed at 62 mm.")

    # 7 Q4F z and radius bars
    z1 = q4d1["z"][-1]
    zs1 = q4s1["z"][-1]
    zf_d = d1f["z"][-1]
    zf_s = s1f["z"][-1]
    groups = [dict(label="S1 contacting", bars=[("p%d" % i, float(zs1[i] * 1e4)) for i in range(4)]),
              dict(label="D1 contacting", bars=[("p%d" % i, float(z1[i] * 1e4)) for i in range(4)]),
              dict(label="S1F non-contact", bars=[("p%d" % i, float(zf_s[i] * 1e4)) for i in range(4)]),
              dict(label="D1F non-contact", bars=[("p%d" % i, float(zf_d[i] * 1e4)) for i in range(4)])]
    sc.write_bars(str(FIG / "fig_q4_z_final.svg"),
                  "Final internal state z (x 1e-4) per particle at t = 5 ms (G3)",
                  groups, "z x 1e-4",
                  note="S1F: all four equal +4.9896e-4; D1F: p0,p1 +4.9896e-4, p2,p3 +6.1982e-4; contacting S1 all -2.527e-2, D1 S -2.479e-2, D -4.791e-2.")
    h = 0.025
    lam = 0.12
    groups = []
    for name, d in (("S1 contacting", q4s1), ("D1 contacting", q4d1),
                    ("S1F non-contact", s1f), ("D1F non-contact", d1f)):
        r = h * np.exp(lam * d["z"][-1])
        groups.append(dict(label=name, bars=[("p%d" % i, float((r[i] - h) * 1e6)) for i in range(4)]))
    sc.write_bars(str(FIG / "fig_q4_radius_change.svg"),
                  "Final effective radius change r - h in micrometres at t = 5 ms (G3)",
                  groups, "(r - h) um",
                  note="r_i = h exp(lambda z_i). Non-contact: S1F +1.497 um all; D1F +1.497 (S) and +1.860 (D). Contacting radii shrink (negative). True values; no magnification.")

    # 8 Q5 spin and friction
    tq = q5["t"] * 1e3
    wn = np.linalg.norm(q5["w"], axis=2)
    ser = [dict(label="|w_%d|" % i, xs=tq, ys=wn[:, i]) for i in range(4)]
    svgplot.write_plot(str(FIG / "fig_q5_spins.svg"),
                       "Q5 spin magnitudes |w_i| versus time (G3)",
                       "t (ms)", "|w| (rad/s)", ser, width=960, height=520)
    rows = list(csv.DictReader(open(ROOT / "data" / "q5_pairs.csv", "r",
                                    encoding="ascii", newline="")))
    g3 = [r for r in rows if r["grid"] == "3"]
    ser = []
    for PID in PIDS:
        rr = [r for r in g3 if r["pair"] == PID]
        ser.append(dict(label="pair " + PID,
                        xs=[float(r["t"]) * 1e3 for r in rr],
                        ys=[float(r["D_ct_pow"]) * 1e3 for r in rr]))
    svgplot.write_plot(str(FIG / "fig_q5_friction_power.svg"),
                       "Q5 tangential dissipation power per pair (mW) versus time (G3)",
                       "t (ms)", "D_ct power (mW)", ser, width=960, height=540)
    ser = []
    for PID in ("01", "02", "03"):
        rr = [r for r in g3 if r["pair"] == PID]
        ser.append(dict(label="|tau on p0 from %s|" % PID,
                        xs=[float(r["t"]) * 1e3 for r in rr],
                        ys=[float(r["tau_i_norm"]) for r in rr]))
    svgplot.write_plot(str(FIG / "fig_q5_torque_on_p0.svg"),
                       "Q5 torque magnitude on particle 0 from its three partners (G3)",
                       "t (ms)", "|tau| (N m)", ser, width=960, height=520)

    # 9 cost
    cost = list(csv.DictReader(open(ROOT / "data" / "cost.csv", "r",
                                    encoding="ascii", newline="")))
    Ns = [int(r["N"]) for r in cost]
    ser = [dict(label="accepted substeps", xs=Ns,
                ys=[int(r["substeps"]) for r in cost]),
           dict(label="Newton solve calls", xs=Ns, ys=[int(r["solve_calls"]) for r in cost]),
           dict(label="Newton iterations (all)", xs=Ns,
                ys=[int(r["newton_iters_all"]) for r in cost]),
           dict(label="FD Jacobian columns", xs=Ns,
                ys=[int(r["jacobian_fd_columns"]) for r in cost]),
           dict(label="residual evals (lower bound)", xs=Ns,
                ys=[int(r["residual_evals_lower_bound"]) for r in cost])]
    svgplot.write_plot(str(FIG / "fig_cost_counters.svg"),
                       "Cost baseline at G2: counters versus particle number N (t = 0..5 ms)",
                       "N", "count (log scale)", ser, width=960, height=540, logy=True)
    ser = [dict(label="wall time per run (s)", xs=Ns, ys=[float(r["wall_time_s"]) for r in cost]),
           dict(label="wall per substep (s)", xs=Ns, ys=[float(r["wall_per_substep"]) for r in cost]),
           dict(label="wall per simulated second (s/s)", xs=Ns,
                ys=[float(r["wall_per_sim_time"]) for r in cost])]
    svgplot.write_plot(str(FIG / "fig_cost_wall.svg"),
                       "Cost baseline at G2: wall time versus N (log scale)",
                       "N", "seconds (log scale)", ser, width=960, height=520, logy=True)

    # 10 refinement error normalized by tolerance
    rows = []
    a13 = list(csv.DictReader(open(A013 / "a5_grid_convergence.csv", "r",
                                    encoding="ascii", newline="")))
    for r in a13:
        rows.append(dict(case=r["case"], pair=r["pair"], field=r["field"],
                         full=float(r["full_plain"]), early=float(r["early_plain"]),
                         tol=float(r["tol"])))
    a14 = list(csv.DictReader(open(ROOT / "data" / "a5_g3g4.csv", "r",
                                    encoding="ascii", newline="")))
    for r in a14:
        rows.append(dict(case=r["case"], pair=r["pair"], field=r["field"],
                         full=float(r["full_plain"]), early=float(r["early_plain"]),
                         tol=float(r["tol"])))
    pairs = ["G1-G2", "G2-G3", "G3-G4"]
    xs = [0, 1, 2]
    ser = []
    for case, f in (("Q2", "w"), ("Q2", "v"), ("Q5", "w"), ("Q5", "v"),
                    ("Q4_D0", "z"), ("Q4_D1", "z"), ("Q1", "w"), ("Q1", "x")):
        vals = []
        for pair in pairs:
            sel = [r for r in rows if r["case"] == case and r["pair"] == pair and r["field"] == f]
            vals.append(max(sel[0]["full"], sel[0]["early"]) / sel[0]["tol"])
        ser.append(dict(label="%s %s max(full,early)/tol" % (case, f), xs=xs, ys=vals))
    svgplot.write_plot(str(FIG / "fig_refinement_error.svg"),
                       "Grid refinement: max(full, early) plain RMS divided by legacy tolerance",
                       "grid pair (1=G1-G2, 2=G2-G3, 3=G3-G4)", "RMS / tolerance (log)",
                       ser, width=1000, height=580, logy=True,
                       hlines=[(1.0, "tolerance = 1")])

    # 11 animation Q1 G3
    frames = [dict(t=float(q1["t"][k]), x=q1["x"][k]) for k in range(len(q1["t"]))]
    sc.write_anim(str(FIG / "anim_Q1_g3.svg"),
                  "Q1 symmetric contraction, G3, 65 nominal frames (0..5 ms), true scale",
                  frames, 0.10,
                  "Frames are the 65 accepted nominal states every 0.078125 ms; loop 6.5 s; centred on geometric centre; true scale, no magnification.")

    # 12 interactive replay
    cases = {}
    for cid, dd, run, label in (
            ("Q1", A011, "l2_Q1_g3", "Q1 symmetric contraction (G3)"),
            ("Q2", A011, "l2_Q2_g3", "Q2 apex compression (G3)"),
            ("Q4_D1", A011, "l2_Q4_D1_g3", "Q4 different materials + drive (G3)"),
            ("Q4_D1F", ROOT / "data", "l2x_Q4_D1F_g3", "Q4F non-contact different materials + drive (G3)")):
        d = load_nominal(dd, run)
        fr = []
        for k in range(len(d["t"])):
            fr.append(dict(t=float(d["t"][k]),
                           x=[[float(v) for v in row] for row in d["x"][k]],
                           z=[float(v) for v in d["z"][k]]))
        cases[cid] = dict(label=label, frames=fr)
    payload = dict(cases=cases)
    html = HTML_HEAD + "<script>const DATA = " + json.dumps(payload) + ";</script>" + HTML_BODY
    with open(str(FIG / "replay.html"), "x", encoding="ascii", newline="\n") as fh:
        fh.write(html)
    print("FIG_DONE files", len(list(FIG.iterdir())))
    return 0


HTML_HEAD = """<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>T010 four-particle replay</title>
<style>
body{font-family:Arial,Helvetica,sans-serif;margin:16px;color:#111}
#wrap{display:flex;gap:18px;flex-wrap:wrap}
canvas{background:#fafafa;border:1px solid #ccc}
.panel{min-width:300px}
.row{margin:6px 0}
button{padding:4px 10px;margin-right:6px}
table{border-collapse:collapse;font-size:12px}
td{padding:2px 6px;border-bottom:1px solid #eee}
.note{font-size:12px;color:#444;max-width:520px}
</style></head><body>
<h3>T010 four-particle structures: interactive replay from real nominal states</h3>
<div class="row"><label>Case <select id="caseSel"></select></label>
<button id="play">Play</button><button id="pause">Pause</button>
<input id="slider" type="range" min="0" max="1" step="1" value="0" style="width:320px">
<span id="tlabel"></span></div>
<div id="wrap">
<div><canvas id="cv" width="520" height="470"></canvas>
<div class="note">True scale drawing, no magnification. Wireframe edges and particles are drawn from the stored nominal positions; panels are centred on the geometric centre. Scale bar 20 mm. Numeric values at the right are exact.</div></div>
<div class="panel"><div id="info"></div></div>
</div>
<script>
"""

HTML_BODY = """
const cv=document.getElementById('cv'), ctx=cv.getContext('2d');
const sel=document.getElementById('caseSel'), slider=document.getElementById('slider');
const tl=document.getElementById('tlabel'), info=document.getElementById('info');
for (const k of Object.keys(DATA.cases)) { const o=document.createElement('option'); o.value=k; o.textContent=DATA.cases[k].label; sel.appendChild(o); }
let playing=false, timer=null;
function basis(){ const k=[1.0,0.8,0.7]; const nk=Math.hypot(...k); const kn=k.map(v=>v/nk);
  let r=[-kn[1],kn[0],0]; const nr=Math.hypot(...r); r=r.map(v=>v/nr);
  let u=[r[1]*kn[2]-r[2]*kn[1], r[2]*kn[0]-r[0]*kn[2], r[0]*kn[1]-r[1]*kn[0]]; return [r,u]; }
const [RX,RY]=basis();
function proj(x,c){ let cx=0,cy=0,cz=0; for(const p of x){cx+=p[0];cy+=p[1];cz+=p[2];} cx/=4;cy/=4;cz/=4;
  return x.map(p=>{const q=[p[0]-cx,p[1]-cy,p[2]-cz]; return [q[0]*RX[0]+q[1]*RX[1]+q[2]*RX[2], q[0]*RY[0]+q[1]*RY[1]+q[2]*RY[2]];}); }
const EDGES=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], PIDS=['01','02','03','12','13','23'], LAB=['A','B','C','D'];
let scale=1;
function fitScale(){ const c=DATA.cases[sel.value]; let mx=1e-9;
  for(const f of c.frames){ const p=proj(f.x); for(const q of p){ mx=Math.max(mx,Math.abs(q[0]),Math.abs(q[1])); } }
  scale=Math.min(200/(mx), 190/(mx)); }
function draw(){
  const c=DATA.cases[sel.value]; const i=parseInt(slider.value); const f=c.frames[i];
  const p=proj(f.x); const cx=260, cy=255;
  ctx.clearRect(0,0,cv.width,cv.height);
  ctx.strokeStyle='#1f77b4'; ctx.lineWidth=2.2;
  for(const [a,b] of EDGES){ ctx.beginPath(); ctx.moveTo(cx+p[a][0]*scale, cy-p[a][1]*scale); ctx.lineTo(cx+p[b][0]*scale, cy-p[b][1]*scale); ctx.stroke(); }
  ctx.fillStyle='#d62728';
  for(let j=0;j<4;j++){ ctx.beginPath(); ctx.arc(cx+p[j][0]*scale, cy-p[j][1]*scale, 3.6, 0, 2*Math.PI); ctx.fill();
    ctx.fillStyle='#111'; ctx.fillText(LAB[j], cx+p[j][0]*scale+5, cy-p[j][1]*scale-4); ctx.fillStyle='#d62728'; }
  ctx.strokeStyle='#111'; ctx.lineWidth=3; ctx.beginPath(); ctx.moveTo(24,430); ctx.lineTo(24+0.02*scale,430); ctx.stroke();
  ctx.fillStyle='#111'; ctx.font='12px Arial'; ctx.fillText('scale bar 20 mm (true scale, no magnification)', 24, 446);
  ctx.fillText('frame '+i+'/'+(c.frames.length-1)+'   t = '+(f.t*1e3).toFixed(4)+' ms', 24, 30);
  tl.textContent=' t = '+(f.t*1e3).toFixed(4)+' ms';
  let rows=[];
  const e=EDGES.map(([a,b])=>Math.hypot(f.x[a][0]-f.x[b][0], f.x[a][1]-f.x[b][1], f.x[a][2]-f.x[b][2]));
  const e0=EDGES.map(([a,b])=>{const g=c.frames[0].x; return Math.hypot(g[a][0]-g[b][0], g[a][1]-g[b][1], g[a][2]-g[b][2]);});
  rows.push('<b>'+c.label+'</b>');
  rows.push('<table>');
  e.forEach((v,k)=>{ rows.push('<tr><td>edge '+PIDS[k]+'</td><td>'+(v*1e3).toFixed(5)+' mm</td><td>'+(100*(v/e0[k]-1)).toFixed(4)+' %</td></tr>'); });
  const V=(x)=>{ const a=[x[1][0]-x[0][0],x[1][1]-x[0][1],x[1][2]-x[0][2]], b=[x[2][0]-x[0][0],x[2][1]-x[0][1],x[2][2]-x[0][2]], cc=[x[3][0]-x[0][0],x[3][1]-x[0][1],x[3][2]-x[0][2]];
    const cr=[b[1]*cc[2]-b[2]*cc[1], b[2]*cc[0]-b[0]*cc[2], b[0]*cc[1]-b[1]*cc[0]]; return (a[0]*cr[0]+a[1]*cr[1]+a[2]*cr[2])/6; };
  rows.push('<tr><td>V_s</td><td>'+(V(f.x)*1e9).toFixed(3)+' mm^3</td><td>'+(100*(V(f.x)/V(c.frames[0].x)-1)).toFixed(4)+' %</td></tr>');
  f.z.forEach((zz,k)=>rows.push('<tr><td>z'+k+'</td><td>'+zz.toExponential(6)+'</td></tr>'));
  rows.push('</table>');
  rows.push('<div class="note">z and radius response: r_i = h exp(0.12 z_i); nominal states only, no interpolation.</div>');
  info.innerHTML=rows.join('');
}
function updateMax(){ slider.max = DATA.cases[sel.value].frames.length-1; if(parseInt(slider.value)>parseInt(slider.max)) slider.value=0; fitScale(); draw(); }
sel.onchange=updateMax; slider.oninput=draw;
document.getElementById('play').onclick=()=>{ if(playing) return; playing=true; timer=setInterval(()=>{ let i=parseInt(slider.value); const n=DATA.cases[sel.value].frames.length-1; slider.value = (i>=n)?0:i+1; draw(); }, 110); };
document.getElementById('pause').onclick=()=>{ playing=false; clearInterval(timer); };
updateMax();
</script></body></html>
"""

if __name__ == "__main__":
    raise SystemExit(main())
