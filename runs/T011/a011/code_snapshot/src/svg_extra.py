"""Pure-Python SVG 3D tetrahedron projection helpers for T011 static figures. ASCII only."""
import sys
sys.dont_write_bytecode = True

import math
from xml.sax.saxutils import escape

PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
PAIRS = [(int(i), int(j)) for (i, j) in PAIRS]


def rot_pt(p, yaw=0.55, pitch=0.35):
    cy, sy = math.cos(yaw), math.sin(yaw)
    cp, sp = math.cos(pitch), math.sin(pitch)
    x1 = cy * p[0] + sy * p[2]
    z1 = -sy * p[0] + cy * p[2]
    y2 = cp * p[1] - sp * z1
    z2 = sp * p[1] + cp * z1
    return (x1, y2, z2)


def centroid(pos):
    return tuple(sum(p[k] for p in pos) / len(pos) for k in range(3))


def project_points(pos, cx, cy, scale, yaw=0.55, pitch=0.35):
    c = centroid(pos)
    out = []
    for p in pos:
        q = rot_pt((p[0] - c[0], p[1] - c[1], p[2] - c[2]), yaw, pitch)
        out.append((cx + q[0] * scale, cy - q[1] * scale, q[2]))
    return out


def draw_tet_svg(out, cx, cy, scale, pos, rads, mat_colors, title="", banner="", banner2="",
                 banner_color="#8c1d18", ghost_pos=None, edge_color="#2c3e50", yaw=0.55, pitch=0.35,
                 overlap_check=True):
    """Append a projected tetrahedron (plus optional dashed ghost) to SVG line list `out`.
    All geometric positions and radii passed here must already be in the desired drawing
    coordinates (caller computes any magnification and states factors in banner)."""
    p2 = project_points(pos, cx, cy, scale, yaw, pitch)
    if ghost_pos is not None:
        g2 = project_points(ghost_pos, cx, cy, scale, yaw, pitch)
        for i, j in PAIRS:
            out.append('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#7d8a99" '
                       'stroke-width="1.5" stroke-dasharray="5,4"/>' %
                       (g2[i][0], g2[i][1], g2[j][0], g2[j][1]))
        out.append('<text x="%.1f" y="%.1f" font-family="Arial,sans-serif" font-size="11" fill="#5a6878">'
                   'dashed grey = off control (M_pos=1 on off)</text>' % (cx - 125, cy + 135))
    for i, j in PAIRS:
        dx = pos[i][0] - pos[j][0]
        dy = pos[i][1] - pos[j][1]
        dz = pos[i][2] - pos[j][2]
        d = math.sqrt(dx * dx + dy * dy + dz * dz)
        col = edge_color
        if overlap_check and d < rads[i] + rads[j]:
            col = "#d62728"
        out.append('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="2.2"/>'
                   % (p2[i][0], p2[i][1], p2[j][0], p2[j][1], col))
    order = sorted(range(4), key=lambda k: p2[k][2])
    for idx in order:
        rpx = max(2.0, rads[idx] * scale)
        out.append('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" fill-opacity="0.38" '
                   'stroke="%s" stroke-width="1.3"/>' % (p2[idx][0], p2[idx][1], rpx,
                                                       mat_colors[idx], mat_colors[idx]))
    for idx in range(4):
        out.append('<text x="%.1f" y="%.1f" text-anchor="middle" font-family="Arial,sans-serif" '
                   'font-size="11" font-weight="bold" fill="#111111">p%d</text>'
                   % (p2[idx][0], p2[idx][1] + 4, idx))
    # scale bar (10 mm true length at this drawing scale)
    bx = cx - 170
    by = cy - 135
    bar_px = 0.01 * scale
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#222222" stroke-width="2"/>'
               % (bx, by, bx + bar_px, by))
    out.append('<text x="%.1f" y="%.1f" font-family="Arial,sans-serif" font-size="10.5" fill="#222222">'
               'bar = 10 mm (%.1f px)</text>' % (bx, by - 6, bar_px))
    if title:
        out.append('<text x="%.1f" y="%.1f" text-anchor="middle" font-family="Arial,sans-serif" '
                   'font-size="13" font-weight="bold" fill="#16283f">%s</text>' % (cx, cy - 158, escape(title)))
    if banner:
        out.append('<text x="%.1f" y="%.1f" text-anchor="middle" font-family="Arial,sans-serif" '
                   'font-size="11.5" font-weight="bold" fill="%s">%s</text>' % (cx, cy + 172, banner_color, escape(banner)))
    if banner2:
        out.append('<text x="%.1f" y="%.1f" text-anchor="middle" font-family="Arial,sans-serif" '
                   'font-size="10.5" fill="#333333">%s</text>' % (cx, cy + 190, escape(banner2)))


def write_svg(path, lines, width, height):
    body = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d">'
            % (width, height, width, height),
            '<rect x="0" y="0" width="%d" height="%d" fill="#ffffff"/>' % (width, height)]
    body.extend(lines)
    body.append('</svg>')
    text = "\n".join(body) + "\n"
    text.encode("ascii")
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write(text)


def write_notice_svg(path, title, message_lines, width=980, height=420):
    lines = ['<text x="%.1f" y="52" text-anchor="middle" font-family="Arial,sans-serif" '
             'font-size="16" font-weight="bold" fill="#8c1d18">%s</text>' % (width / 2.0, escape(title))]
    y = 110
    for ml in message_lines:
        lines.append('<text x="50" y="%d" font-family="Arial,sans-serif" font-size="13" fill="#222222">%s</text>'
                     % (y, escape(ml)))
        y += 26
    write_svg(path, lines, width, height)
