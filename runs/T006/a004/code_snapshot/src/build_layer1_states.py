"""Deterministic generator for frozen Layer 1 endpoint states (no DG evaluation, no author calls)."""
import json
import math

H = 0.025
LAM = 0.12
CORE_D = 1.4 * H


def unit(v):
    n = math.sqrt(sum(x * x for x in v))
    return [x / n for x in v]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def scale(a, s):
    return [x * s for x in a]


def make_ep(qm, zm, qp, zp, tilt, b=(0.8, 0.6), c_u=None, lat_shift=(0.001, -0.002, 0.0015),
            u_dir=(0.6, 0.8, 0.0), perp_dir=(-0.8, 0.6, 0.3)):
    u = unit(u_dir)
    perp_raw = perp_dir
    dot_up = sum(a * b for a, b in zip(u, perp_raw))
    perp = unit([perp_raw[i] - dot_up * u[i] for i in range(3)])
    r0m, r1m = H * math.exp(LAM * zm[0]), H * math.exp(LAM * zm[1])
    r0p, r1p = H * math.exp(LAM * zp[0]), H * math.exp(LAM * zp[1])
    dm = qm * (r0m + r1m)
    dp = qp * (r0p + r1p)
    am = scale(u, dm)
    u_plus = add(scale(u, math.cos(tilt)), scale(perp, math.sin(tilt)))
    ap = scale(u_plus, dp)
    # midpoint of positions offset by fixed vector so translational work terms nontrivial
    c_minus = (0.03, -0.01, 0.02)
    x0m = sub(c_minus, scale(am, 0.5))
    x1m = add(c_minus, scale(am, 0.5))
    c_plus = add(c_minus, lat_shift)
    x0p = sub(c_plus, scale(ap, 0.5))
    x1p = add(c_plus, scale(ap, 0.5))
    return dict(x0m=x0m, x1m=x1m, z0m=zm[0], z1m=zm[1], x0p=x0p, x1p=x1p, z0p=zp[0], z1p=zp[1],
                b0=b[0], b1=b[1], c=c_u if c_u is not None else [[b[0], 0.5, 1.0, 1.5], [b[1], 0.5, 1.0, 1.5]],
                u_stage=0.15, gamma=[1.0, 1.0])


def main():
    states = []

    def push(name, ep, vb, wb, group):
        # verify geometry legality and record separations
        am = sub(ep["x1m"], ep["x0m"])
        ap = sub(ep["x1p"], ep["x0p"])
        x0b = [0.5 * (a + b) for a, b in zip(ep["x0m"], ep["x0p"])]
        x1b = [0.5 * (a + b) for a, b in zip(ep["x1m"], ep["x1p"])]
        dm = math.sqrt(sum(x * x for x in am))
        dp = math.sqrt(sum(x * x for x in ap))
        db = math.sqrt(sum((b - a) ** 2 for a, b in zip(x0b, x1b)))
        assert min(dm, dp, db) >= CORE_D, (name, dm, dp, db)
        assert max(abs(ep["z0m"]), abs(ep["z1m"]), abs(ep["z0p"]), abs(ep["z1p"])) < 0.99
        ep = dict(ep)
        ep.update(id=name, group=group, vb0=vb[0], vb1=vb[1], wb0=wb[0], wb1=wb[1],
                  d_minus_geom=dm, d_plus_geom=dp, d_mid_geom=db)
        states.append(ep)

    vb1 = ((0.08, -0.03, 0.02), (-0.05, 0.06, -0.04))
    wb1 = ((2.0, -1.0, 3.0), (-1.5, 4.0, 0.5))
    vb2 = ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
    wb2 = ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))

    push("L1_d_pos", make_ep(1.02, (0.02, -0.03), 1.06, (0.02, -0.03), 0.08), vb1, wb1, "basic")
    push("L1_d_neg", make_ep(1.10, (0.0, 0.0), 1.00, (0.0, 0.0), -0.05), vb1, wb1, "basic")
    push("L1_all_dz", make_ep(1.06, (0.05, -0.04), 0.96, (-0.08, 0.07), 0.30), vb1, wb1, "basic")
    ep_z = make_ep(1.05, (0.05, -0.04), 1.05, (-0.12, 0.09), 0.0, lat_shift=(0.0, 0.0, 0.0))
    ep_z["x0p"], ep_z["x1p"] = list(ep_z["x0m"]), list(ep_z["x1m"])
    push("L1_pure_z_fixed_x", ep_z, vb1, wb1, "zero_components")
    assert states[-1]["x0p"] == states[-1]["x0m"] and states[-1]["x1p"] == states[-1]["x1m"]
    assert states[-1]["z0p"] != states[-1]["z0m"] and states[-1]["z1p"] != states[-1]["z1m"]

    ep_z0 = make_ep(1.08, (0.03, -0.02), 1.08, (0.14, -0.02), 0.0, lat_shift=(0.0, 0.0, 0.0))
    ep_z0["x0p"], ep_z0["x1p"] = list(ep_z0["x0m"]), list(ep_z0["x1m"])
    push("L1_pure_z0_fixed_x", ep_z0, vb2, wb2, "zero_components")
    assert states[-1]["x0p"] == states[-1]["x0m"] and states[-1]["x1p"] == states[-1]["x1m"]
    assert states[-1]["z0p"] != states[-1]["z0m"] and states[-1]["z1p"] == states[-1]["z1m"]
    push("L1_zero_increment", make_ep(1.07, (0.04, -0.06), 1.07, (0.04, -0.06), 0.0, lat_shift=(0.0, 0.0, 0.0)), vb1, wb1, "zero_components")
    push("L1_cross_q1_down", make_ep(1.03, (0.02, 0.02), 0.96, (-0.03, -0.03), 0.15), vb1, wb1, "kinks")
    push("L1_cross_q1_up", make_ep(0.97, (-0.02, -0.02), 1.04, (0.03, 0.03), -0.12), vb1, wb1, "kinks")
    push("L1_exact_q1_end", make_ep(1.05, (0.0, 0.0), 1.0, (0.0, 0.0), 0.1), vb1, wb1, "kinks")
    push("L1_near_q1_below", make_ep(0.9999999, (0.01, -0.01), 0.9999998, (0.01, -0.01), 0.02), vb1, wb1, "kinks")
    push("L1_near_q1_above", make_ep(1.0000001, (0.01, -0.01), 1.0000002, (0.01, -0.01), 0.02), vb1, wb1, "kinks")
    push("L1_cutoff_down", make_ep(1.23, (0.0, 0.0), 1.17, (0.02, -0.02), 0.2), vb1, wb1, "cutoff")
    push("L1_cutoff_up", make_ep(1.18, (0.02, 0.01), 1.22, (-0.01, 0.0), -0.2), vb1, wb1, "cutoff")
    push("L1_oblique_nbar", make_ep(1.12, (-0.05, 0.08), 1.09, (0.06, -0.05), 0.45, lat_shift=(-0.003, 0.002, -0.001)), vb2, wb2, "central_direction")

    # Limit sequence around fixed midpoint arguments away from kinks
    # base midpoint (d_bar, z0_bar, z1_bar) and base increments (dd, dz0, dz1)
    d_bar_base = 0.05375
    z0_bar_base = 0.05
    z1_bar_base = -0.04
    dd_base = 0.003
    dz0_base = 0.15
    dz1_base = -0.12
    u_dir = unit([0.6, 0.8, 0.0])
    perp_dir = unit([-u_dir[1], u_dir[0], 0.0])
    limit_specs = dict(d_bar=d_bar_base, z0_bar=z0_bar_base, z1_bar=z1_bar_base,
                       dd_base=dd_base, dz0_base=dz0_base, dz1_base=dz1_base,
                       scales=[1.0, 0.1, 0.01, 0.001], tilt=0.25, b=[0.8, 0.6],
                       u_dir=u_dir, perp_dir=perp_dir, x_mid_center=[0.03, -0.01, 0.02])
    # verify smoothness and legality of all limit endpoints before freezing
    tilt = limit_specs["tilt"]
    for sc in limit_specs["scales"]:
        dd = sc * dd_base
        dm, dp = d_bar_base - 0.5 * dd, d_bar_base + 0.5 * dd
        z0m, z0p = z0_bar_base - 0.5 * sc * dz0_base, z0_bar_base + 0.5 * sc * dz0_base
        z1m, z1p = z1_bar_base - 0.5 * sc * dz1_base, z1_bar_base + 0.5 * sc * dz1_base
        for qv, zz0, zz1 in ((dm / (H * (math.exp(LAM * z0m) + math.exp(LAM * z1m))), z0m, z1m),
                             (dp / (H * (math.exp(LAM * z0p) + math.exp(LAM * z1p))), z0p, z1p)):
            assert 1.02 < qv < 1.18, ("limit endpoint q not smooth cohesive interior", sc, qv)
        assert min(dm, dp) >= CORE_D
        _ = (tilt, u_dir, perp_dir)
    out = dict(task="T006", purpose="Frozen Layer 1 endpoint states and continuous-limit sequence",
               states=states, limit_specs=limit_specs)
    with open("params/layer1_states.json", "w", encoding="ascii", newline="\n") as fh:
        json.dump(out, fh, indent=2)
    nbar_diff = None
    ob = [s for s in states if s["id"] == "L1_oblique_nbar"][0]
    am = sub(ob["x1m"], ob["x0m"])
    ap = sub(ob["x1p"], ob["x0p"])
    dm = math.sqrt(sum(x * x for x in am))
    dp = math.sqrt(sum(x * x for x in ap))
    nbar = scale(add(ap, am), 1.0 / (dm + dp))
    nbar_norm = math.sqrt(sum(x * x for x in nbar))
    print("states count:", len(states), "min endpoint/mid separation:",
          min(min(s["d_minus_geom"], s["d_plus_geom"], s["d_mid_geom"]) for s in states))
    print("oblique nbar norm (expected != 1):", nbar_norm)
    assert abs(nbar_norm - 1.0) > 1e-3, "oblique test failed to produce non-unit n_bar"
    # ensure all states for author contact cross-check inside neighbor radius or mark flag later
    print("max stage distance:", max(s["d_mid_geom"] for s in states))


if __name__ == "__main__":
    main()
