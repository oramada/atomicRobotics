"""Minimal pure-stdlib SVG line chart writer for T009 a003 (no matplotlib)."""
import sys
sys.dont_write_bytecode = True

import math
from xml.sax.saxutils import escape

PALETTE = ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd",
           "#8c564b", "#e377c2", "#17becf", "#bcbd22", "#7f7f7f"]


def _fmt(v):
    if v == 0:
        return "0"
    av = abs(v)
    if 1e-3 <= av < 1e4:
        return "%.4g" % v
    return "%.2e" % v


def write_plot(path, title, xlabel, ylabel, series, width=920, height=520,
               xlim=None, ylim=None, logy=False, hlines=None, vlines=None,
               xfmt=None, yfmt=None):
    """series: list of dict with keys label, xs, ys, optional color, dash, width."""
    hlines = hlines or []
    vlines = vlines or []
    xmin = xmax = None
    ymin = ymax = None
    for s in series:
        for x, y in zip(s["xs"], s["ys"]):
            if x is None or y is None:
                continue
            if logy and (not (y > 0.0)):
                continue
            if xmin is None or x < xmin:
                xmin = x
            if xmax is None or x > xmax:
                xmax = x
            if ymin is None or y < ymin:
                ymin = y
            if ymax is None or y > ymax:
                ymax = y
    for hv in hlines:
        y = hv[0] if isinstance(hv, (tuple, list)) else hv
        if logy and not (y > 0.0):
            continue
        ymin = y if ymin is None else min(ymin, y)
        ymax = y if ymax is None else max(ymax, y)
    for vv in vlines:
        x = vv[0] if isinstance(vv, (tuple, list)) else vv
        xmin = x if xmin is None else min(xmin, x)
        xmax = x if xmax is None else max(xmax, x)
    if xlim:
        xmin, xmax = xlim
    if ylim:
        ymin, ymax = ylim
        if logy:
            ymin = math.log10(ymin)
            ymax = math.log10(ymax)
    if logy:
        if ymin is None or ymin <= 0:
            vals = [y for s in series for y in s["ys"] if y is not None and y > 0.0]
            ymin = min(vals) if vals else 1e-12
        if ymax is None or ymax <= 0:
            ymax = 1.0
        lo = math.log10(ymin)
        hi = math.log10(ymax)
    else:
        if xmin is None:
            xmin, xmax = 0.0, 1.0
        if ymin is None:
            ymin, ymax = 0.0, 1.0
        lo, hi = ymin, ymax
    if xmax == xmin:
        xmax = xmin + 1.0
    if hi == lo:
        hi = lo + 1.0
    padx = 0.0 if xlim else 0.03 * (xmax - xmin)
    if not xlim:
        xmin -= padx
        xmax += padx
    if not ylim:
        pady = 0.06 * (hi - lo)
        lo -= pady
        hi += pady
    L, R, T, B = 78, 24, 54, 58
    pw = width - L - R
    ph = height - T - B

    def X(x):
        return L + (x - xmin) / (xmax - xmin) * pw

    def Y(y):
        if logy:
            yy = math.log10(y) if y > 0 else lo
        else:
            yy = y
        return T + ph - (yy - lo) / (hi - lo) * ph

    out = []
    out.append('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d">'
               % (width, height, width, height))
    out.append('<rect x="0" y="0" width="%d" height="%d" fill="#ffffff"/>' % (width, height))
    out.append('<text x="%d" y="24" text-anchor="middle" font-family="Arial,Helvetica,sans-serif" '
               'font-size="15" font-weight="bold" fill="#111111">%s</text>'
               % (width // 2, escape(title)))
    # grid and ticks
    for k in range(6):
        frac = k / 5.0
        xv = xmin + frac * (xmax - xmin)
        xp = L + frac * pw
        out.append('<line x1="%.2f" y1="%d" x2="%.2f" y2="%d" stroke="#dddddd" stroke-width="1"/>'
                   % (xp, T, xp, T + ph))
        lab = xfmt(xv) if xfmt else _fmt(xv)
        out.append('<text x="%.2f" y="%d" text-anchor="middle" font-family="Arial,Helvetica,sans-serif" '
                   'font-size="11" fill="#333333">%s</text>' % (xp, T + ph + 18, escape(str(lab))))
        yv = lo + frac * (hi - lo)
        yval = (10.0 ** yv) if logy else yv
        yp = T + ph - frac * ph
        out.append('<line x1="%d" y1="%.2f" x2="%d" y2="%.2f" stroke="#dddddd" stroke-width="1"/>'
                   % (L, yp, L + pw, yp))
        lab = yfmt(yval) if yfmt else _fmt(yval)
        out.append('<text x="%d" y="%.2f" text-anchor="end" font-family="Arial,Helvetica,sans-serif" '
                   'font-size="11" fill="#333333">%s</text>' % (L - 8, yp + 4, escape(str(lab))))
    out.append('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#444444" stroke-width="1"/>'
               % (L, T, pw, ph))
    out.append('<text x="%d" y="%d" text-anchor="middle" font-family="Arial,Helvetica,sans-serif" '
               'font-size="12" fill="#222222">%s</text>' % (L + pw // 2, height - 14, escape(xlabel)))
    out.append('<text x="18" y="%d" text-anchor="middle" font-family="Arial,Helvetica,sans-serif" '
               'font-size="12" fill="#222222" transform="rotate(-90 18 %d)">%s</text>'
               % (T + ph // 2, T + ph // 2, escape(ylabel)))
    for hv in hlines:
        y = hv[0] if isinstance(hv, (tuple, list)) else hv
        lab = hv[1] if isinstance(hv, (tuple, list)) and len(hv) > 1 else None
        hcol = hv[2] if isinstance(hv, (tuple, list)) and len(hv) > 2 else "#555555"
        if logy and not (y > 0.0):
            continue
        yp = Y(y)
        out.append('<line x1="%d" y1="%.2f" x2="%d" y2="%.2f" stroke="%s" '
                   'stroke-width="1.6" stroke-dasharray="5,4"/>' % (L, yp, L + pw, yp, hcol))
        if lab:
            out.append('<text x="%d" y="%.2f" text-anchor="end" font-family="Arial,Helvetica,sans-serif" '
                       'font-size="10.5" font-weight="bold" fill="%s">%s</text>' % (L + pw - 3, yp - 5, hcol, escape(str(lab))))
    for vv in vlines:
        x = vv[0] if isinstance(vv, (tuple, list)) else vv
        xp = X(x)
        out.append('<line x1="%.2f" y1="%d" x2="%.2f" y2="%d" stroke="#777777" '
                   'stroke-width="1" stroke-dasharray="3,4"/>' % (xp, T, xp, T + ph))
    # series
    for si, s in enumerate(series):
        col = s.get("color", PALETTE[si % len(PALETTE)])
        sw = s.get("width", 1.6)
        dash = s.get("dash")
        pts = []
        for x, y in zip(s["xs"], s["ys"]):
            if x is None or y is None:
                pts.append(None)
                continue
            if logy and not (y > 0.0):
                pts.append(None)
                continue
            pts.append((X(x), Y(y)))
        # break into segments on None
        seg = []
        segs = []
        for p in pts:
            if p is None:
                if len(seg) > 1:
                    segs.append(seg)
                seg = []
            else:
                seg.append(p)
        if len(seg) > 1:
            segs.append(seg)
        attr = 'fill="none" stroke="%s" stroke-width="%.2f" stroke-linejoin="round"' % (col, sw)
        if dash:
            attr += ' stroke-dasharray="%s"' % dash
        for sg in segs:
            d = " ".join(("%.2f,%.2f" % (p[0], p[1])) for p in sg)
            out.append('<polyline points="%s" %s/>' % (d, attr))
        singles = [p[0] for p in pts if p is not None and len(segs) == 0]
        if len(pts) == 1 and pts[0] is not None:
            out.append('<circle cx="%.2f" cy="%.2f" r="2.2" fill="%s"/>' % (pts[0][0], pts[0][1], col))
        if s.get("mark"):
            for p in pts:
                if p is not None:
                    out.append('<circle cx="%.2f" cy="%.2f" r="4.0" fill="%s" stroke="#ffffff" stroke-width="1"/>' % (p[0], p[1], col))
    # legend
    lx = L + 10
    ly = T + 8
    for si, s in enumerate(series[:14]):
        col = s.get("color", PALETTE[si % len(PALETTE)])
        dash = s.get("dash")
        out.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="%s" stroke-width="2"%s/>'
                   % (lx, ly + si * 15, lx + 26, ly + si * 15, col,
                      (' stroke-dasharray="%s"' % dash) if dash else ""))
        out.append('<text x="%d" y="%d" font-family="Arial,Helvetica,sans-serif" font-size="10.5" '
                   'fill="#111111">%s</text>' % (lx + 32, ly + si * 15 + 4, escape(s["label"])))
    out.append('</svg>')
    with open(path, "x", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")
