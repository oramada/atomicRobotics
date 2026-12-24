"""Minimal pure-stdlib SVG writer (T010 a014): 3D wireframe panels, bar charts,
SMIL frame animation. Real data only; coordinates drawn at true scale (a scale
bar in metres is always drawn; no magnification is applied)."""
import sys
sys.dont_write_bytecode = True

import math
from xml.sax.saxutils import escape

import numpy as np

PALETTE = ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd",
           "#8c564b", "#e377c2", "#17becf"]
EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
VLAB = ["A", "B", "C", "D"]


def _basis():
    k = np.array([1.0, 0.8, 0.7])
    k /= np.linalg.norm(k)
    r = np.cross([0.0, 0.0, 1.0], k)
    r /= np.linalg.norm(r)
    u = np.cross(k, r)
    u /= np.linalg.norm(u)
    return r, u


def project(x, center=True):
    x = np.asarray(x, float)
    if center:
        x = x - x.mean(axis=0)
    r, u = _basis()
    return x @ r, x @ u


def _fmt(v, nd=2):
    return ("%." + str(nd) + "f") % v


def write_wireframes(path, title, panels, note="", width=None, panel_h=300,
                     scale_bar_m=0.02):
    n = len(panels)
    pw = 240
    width = width or max(720, 40 + n * pw)
    height = panel_h + 130
    projs = [project(pp["x"], pp.get("center", True)) for pp in panels]
    mx = max(max(float(np.max(np.abs(p[0]))), float(np.max(np.abs(p[1]))))
             for p in projs)
    scale = min((pw - 50) / (2 * mx), (panel_h - 90) / (2 * mx)) if mx > 0 else 1.0
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d">'
           % (width, height, width, height),
           '<rect x="0" y="0" width="%d" height="%d" fill="#ffffff"/>' % (width, height),
           '<text x="%d" y="26" text-anchor="middle" font-family="Arial" font-size="15" '
           'font-weight="bold" fill="#111">%s</text>' % (width // 2, escape(title))]
    for k, (pp, prj) in enumerate(zip(panels, projs)):
        cx = 20 + k * pw + pw / 2.0
        cy = 60 + panel_h / 2.0
        X = cx + prj[0] * scale
        Y = cy - prj[1] * scale
        out.append('<rect x="%d" y="%d" width="%d" height="%d" fill="#fafafa" stroke="#cccccc"/>'
                   % (20 + k * pw, 46, pw - 12, panel_h - 12))
        x = np.asarray(pp["x"], float)
        for (i, j) in EDGES:
            col = pp.get("colors", {}).get((i, j), "#1f77b4")
            out.append('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" '
                       'stroke-width="%.2f"/>' % (X[i], Y[i], X[j], Y[j], col,
                                                   pp.get("lw", 2.0)))
        for i in range(4):
            out.append('<circle cx="%.2f" cy="%.2f" r="3.2" fill="#d62728"/>'
                       % (X[i], Y[i]))
            dx = 5.0 * (1 if X[i] >= cx else -1)
            out.append('<text x="%.2f" y="%.2f" font-family="Arial" font-size="11" '
                       'fill="#111">%s</text>' % (X[i] + dx, Y[i] - 4, VLAB[i]))
        out.append('<text x="%.2f" y="%d" text-anchor="middle" font-family="Arial" '
                   'font-size="12" fill="#111">%s</text>' % (cx, 66, escape(pp["label"])))
        if pp.get("sub"):
            out.append('<text x="%.2f" y="%d" text-anchor="middle" font-family="Arial" '
                       'font-size="10" fill="#444">%s</text>'
                       % (cx, 66 + panel_h - 28, escape(pp["sub"])))
    sb = scale_bar_m * scale
    out.append('<line x1="24" y1="%d" x2="%.2f" y2="%d" stroke="#111" stroke-width="3"/>'
               % (height - 42, 24 + sb, height - 42))
    out.append('<text x="%.2f" y="%d" font-family="Arial" font-size="10" fill="#111">'
               'scale bar %g mm (true scale, no magnification)</text>'
               % (24 + sb + 6, height - 38, scale_bar_m * 1000.0))
    if note:
        out.append('<text x="24" y="%d" font-family="Arial" font-size="10" fill="#333">%s</text>'
                   % (height - 16, escape(note)))
    out.append("</svg>")
    with open(path, "x", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")


def write_bars(path, title, groups, ylabel, note="", width=920, height=470,
               bar_unit_scale=1.0):
    """groups: list of dict(label, bars: list of (name, value, color?), ymax?)
    Renders a grouped vertical bar chart with zero baseline."""
    n = len(groups)
    gw = (width - 110) / max(1, n)
    ymax = 0.0
    for g in groups:
        for (_, v, *_rest) in g["bars"]:
            ymax = max(ymax, float(v))
    if ymax <= 0:
        ymax = 1.0
    ymax *= 1.18
    base_y = height - 70
    top_y = 60
    ph = base_y - top_y
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d">'
           % (width, height, width, height),
           '<rect width="%d" height="%d" fill="#fff"/>' % (width, height),
           '<text x="%d" y="26" text-anchor="middle" font-family="Arial" font-size="15" '
           'font-weight="bold">%s</text>' % (width // 2, escape(title))]
    for k in range(6):
        frac = k / 5.0
        yv = ymax * frac
        yp = base_y - frac * ph
        out.append('<line x1="80" y1="%.1f" x2="%d" y2="%.1f" stroke="#e2e2e2"/>'
                   % (yp, width - 20, yp))
        out.append('<text x="74" y="%.1f" text-anchor="end" font-family="Arial" '
                   'font-size="10" fill="#333">%.4g</text>' % (yp + 3, yv))
    out.append('<line x1="80" y1="%d" x2="%d" y2="%d" stroke="#333"/>'
               % (base_y, width - 20, base_y))
    out.append('<text x="18" y="%d" font-family="Arial" font-size="11" fill="#222" '
               'transform="rotate(-90 18 %d)">%s</text>'
               % (base_y - ph // 2, base_y - ph // 2, escape(ylabel)))
    for gi, g in enumerate(groups):
        x0 = 90 + gi * gw
        nb = len(g["bars"])
        bw = min(48.0, (gw - 18) / max(1, nb))
        for bi, bar in enumerate(g["bars"]):
            name, v = bar[0], float(bar[1])
            col = bar[2] if len(bar) > 2 and bar[2] else PALETTE[bi % len(PALETTE)]
            bx = x0 + bi * bw + 4
            bh = abs(v) / ymax * ph
            if v >= 0:
                by = base_y - bh
            else:
                by = base_y
            out.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s"/>'
                       % (bx, by, bw - 2, max(1.0, bh), col))
            out.append('<text x="%.1f" y="%.1f" text-anchor="middle" font-family="Arial" '
                       'font-size="8.5" fill="#222" transform="rotate(-90 %.1f %.1f)">%.4g</text>'
                       % (bx + bw / 2.0, by - 3, bx + bw / 2.0, by - 3, v))
        out.append('<text x="%.1f" y="%d" text-anchor="middle" font-family="Arial" '
                   'font-size="11" fill="#111">%s</text>'
                   % (x0 + (gw - 8) / 2.0, base_y + 16, escape(g["label"])))
    ly = 48
    for g in groups:
        for bar in g["bars"]:
            break
    # legend from first group
    lx = 90
    for bi, bar in enumerate(groups[0]["bars"]):
        col = bar[2] if len(bar) > 2 and bar[2] else PALETTE[bi % len(PALETTE)]
        out.append('<rect x="%d" y="%d" width="11" height="11" fill="%s"/>'
                   % (lx, ly - 9, col))
        out.append('<text x="%d" y="%d" font-family="Arial" font-size="10">%s</text>'
                   % (lx + 15, ly, escape(bar[0])))
        lx += 32 + 6 * len(bar[0])
    if note:
        out.append('<text x="24" y="%d" font-family="Arial" font-size="10" fill="#333">%s</text>'
                   % (height - 14, escape(note)))
    out.append("</svg>")
    with open(path, "x", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")


def write_anim(path, title, frames, frame_s, note="", width=560, height=520,
               scale_bar_m=0.02):
    """frames: list of dict(t, x). Each frame shown for frame_s (SMIL display)."""
    projs = [project(f["x"], True) for f in frames]
    mx = max(max(float(np.max(np.abs(p[0]))), float(np.max(np.abs(p[1]))))
             for p in projs)
    scale = min((width - 150) / (2 * mx), (height - 170) / (2 * mx))
    cx, cy = width / 2.0, height / 2.0 + 10
    total = frame_s * len(frames)
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d">'
           % (width, height, width, height),
           '<rect width="%d" height="%d" fill="#fff"/>' % (width, height),
           '<text x="%d" y="26" text-anchor="middle" font-family="Arial" font-size="14" '
           'font-weight="bold">%s</text>' % (width // 2, escape(title))]
    for idx, (f, prj) in enumerate(zip(frames, projs)):
        X = cx + prj[0] * scale
        Y = cy - prj[1] * scale
        a = idx / float(len(frames))
        b = (idx + 1) / float(len(frames))
        out.append('<g style="display:none">')
        if idx == 0:
            out.append('<animate attributeName="display" values="inline;none" '
                       'keyTimes="0;%.6f" dur="%.3fs" repeatCount="indefinite" '
                       'calcMode="discrete"/>' % (b, total))
        elif idx == len(frames) - 1:
            out.append('<animate attributeName="display" values="none;inline" '
                       'keyTimes="0;%.6f" dur="%.3fs" repeatCount="indefinite" '
                       'calcMode="discrete"/>' % (a, total))
        else:
            out.append('<animate attributeName="display" values="none;inline;none" '
                       'keyTimes="0;%.6f;%.6f" dur="%.3fs" repeatCount="indefinite" '
                       'calcMode="discrete"/>' % (a, b, total))
        x = np.asarray(f["x"], float)
        for (i, j) in EDGES:
            out.append('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#1f77b4" '
                       'stroke-width="2.2"/>' % (X[i], Y[i], X[j], Y[j]))
        for i in range(4):
            out.append('<circle cx="%.2f" cy="%.2f" r="3.5" fill="#d62728"/>' % (X[i], Y[i]))
            out.append('<text x="%.2f" y="%.2f" font-family="Arial" font-size="11">%s</text>'
                       % (X[i] + 5, Y[i] - 4, VLAB[i]))
        out.append('<text x="%d" y="%d" text-anchor="middle" font-family="Arial" font-size="12">'
                   't = %.4f ms</text>' % (width // 2, 52, f["t"] * 1e3))
        out.append("</g>")
    sb = scale_bar_m * scale
    out.append('<line x1="24" y1="%d" x2="%.2f" y2="%d" stroke="#111" stroke-width="3"/>'
               % (height - 46, 24 + sb, height - 46))
    out.append('<text x="%.2f" y="%d" font-family="Arial" font-size="10">'
               'scale bar %g mm (true scale)</text>' % (24 + sb + 6, height - 42,
                                                        scale_bar_m * 1000.0))
    out.append('<text x="24" y="%d" font-family="Arial" font-size="10" fill="#333">'
               '%s</text>' % (height - 20, escape(note)))
    out.append("</svg>")
    with open(path, "x", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")
