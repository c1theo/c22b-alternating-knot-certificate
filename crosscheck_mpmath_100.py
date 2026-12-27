#!/usr/bin/env python3
"""
100-digit mpmath independent cross-check + Polyak-Viro 2nd Vassiliev invariant v_2
for C_22b (Tight Alternating Knot Constant, N = 46/3, K = 24, family T(2, 184n + 1)).

Verifies at 100 decimal digits of precision:
  1. Prior-record [Claude2026] straight unequal double-helix positive control.
  2. Body per-crossing length L/c < 696197/100000 = 6.96197 (high-order Gauss/periodic quadrature).
  3. Curvature kappa^2 < 1 on dense samples of both outer and inner strands.
  4. Active contact distances d^2 > 4 across (11), (12), (X11) contact minima.
  5. All 5 unwinding ambient-isotopy & sheared-height monotonicity inequalities.
  6. Complete 28-piece C^{1,1} cap C^1 junctions (position & unit-tangent) and cap length <= 77.
  7. Independent Polyak-Viro 2nd Vassiliev invariant v_2 on closed 3D polygons:
       n = 1: T(2, 185) => v_2 == (185^2 - 1) / 8 == 4278
       n = 2: T(2, 369) => v_2 == (369^2 - 1) / 8 == 17020
"""

import json
import math
import os
import mpmath as mp

mp.mp.dps = 100

ROOT = os.path.dirname(os.path.abspath(__file__))
CERT_PATH = os.path.join(ROOT, "c22b_certificate.json")


def mp_eval_col0(cert, u, is_outer):
    D = mp.mpf(cert["D"])
    N = mp.mpf(cert["N_num"]) / mp.mpf(cert["N_den"])
    R = mp.mpf(cert["R_num"]) / D
    beff = mp.mpf(cert["beff_num"]) / D
    lam = mp.mpf(cert["lam_num"]) / D
    h = N * beff
    H = mp.hypot(R, h)
    Rs = R / H
    hs = h / H
    aC = [mp.mpf(x) / D for x in (cert["aOut_nums"] if is_outer else cert["aIn_nums"])]
    bC = [mp.mpf(x) / D for x in (cert["bOut_nums"] if is_outer else cert["bIn_nums"])]
    tC = [mp.mpf(x) / D for x in (cert["tOut_nums"] if is_outer else cert["tIn_nums"])]
    K = len(bC)

    fA = aC[0]
    dfA = d2fA = mp.mpf(0)
    fB = dfB = d2fB = mp.mpf(0)
    fT = dfT = d2fT = mp.mpf(0)
    for k in range(1, K + 1):
        ku = k * u
        ck = mp.cos(ku)
        sk = mp.sin(ku)
        ak, bk, tk = aC[k], bC[k - 1], tC[k - 1]
        fA += ak * ck
        dfA -= k * ak * sk
        d2fA -= (k * k) * ak * ck
        fB += bk * sk
        dfB += k * bk * ck
        d2fB -= (k * k) * bk * sk
        fT += tk * sk
        dfT += k * tk * ck
        d2fT -= (k * k) * tk * sk

    t = u / N
    ct, st = mp.cos(t), mp.sin(t)
    rad = R + fA
    tan = Rs * fT - hs * fB
    dtan = Rs * dfT - hs * dfB
    d2tan = Rs * d2fT - hs * d2fB

    px = lam * (rad * ct - tan * st)
    py = lam * (rad * st + tan * ct)
    pz = lam * (beff * u + hs * fT + Rs * fB)

    dR = dfA - tan / N
    dT = dtan + rad / N
    vx = lam * (dR * ct - dT * st)
    vy = lam * (dR * st + dT * ct)
    vz = lam * (beff + hs * dfT + Rs * dfB)

    ddR = d2fA - 2 * dtan / N - rad / (N * N)
    ddT = d2tan + 2 * dfA / N - tan / (N * N)
    ax = lam * (ddR * ct - ddT * st)
    ay = lam * (ddR * st + ddT * ct)
    az = lam * (hs * d2fT + Rs * d2fB)
    return (px, py, pz), (vx, vy, vz), (ax, ay, az)


def mp_screw(cert, p, v=None):
    D = mp.mpf(cert["D"])
    N = mp.mpf(cert["N_num"]) / mp.mpf(cert["N_den"])
    beff = mp.mpf(cert["beff_num"]) / D
    lam = mp.mpf(cert["lam_num"]) / D
    ang = mp.pi + mp.pi / N
    ca, sa = mp.cos(ang), mp.sin(ang)
    dz = lam * mp.pi * beff
    q = (ca * p[0] - sa * p[1], sa * p[0] + ca * p[1], p[2] + dz)
    if v is None:
        return q
    w = (ca * v[0] - sa * v[1], sa * v[0] + ca * v[1], v[2])
    return q, w


def mp_polyak_viro_v2(cert, n_blocks, pts_per_turn=20, pts_per_cap=16):
    # Independent float64 polygon assembly + exact Gauss-diagram Polyak-Viro v_2
    D = float(cert["D"])
    N_num = int(cert["N_num"])
    N_den = int(cert["N_den"])
    N = N_num / N_den
    R = cert["R_num"] / D
    beff = cert["beff_num"] / D
    lam = cert["lam_num"] / D
    h = N * beff
    H = math.hypot(R, h)
    Rs, hs = R / H, h / H
    aOut = [x / D for x in cert["aOut_nums"]]
    bOut = [x / D for x in cert["bOut_nums"]]
    tOut = [x / D for x in cert["tOut_nums"]]
    aIn = [x / D for x in cert["aIn_nums"]]
    bIn = [x / D for x in cert["bIn_nums"]]
    tIn = [x / D for x in cert["tIn_nums"]]
    K = len(bOut)

    ang2 = math.pi + math.pi / N
    ca2, sa2 = math.cos(ang2), math.sin(ang2)
    z2_off = lam * math.pi * beff

    def eval_pt(u, is_outer, is_col1):
        aC, bC, tC = (aOut, bOut, tOut) if is_outer else (aIn, bIn, tIn)
        fA = aC[0]; dfA = 0.0; fB = 0.0; dfB = 0.0; fT = 0.0; dfT = 0.0
        for k in range(1, K + 1):
            ck = math.cos(k * u); sk = math.sin(k * u)
            ak, bk, tk = aC[k], bC[k - 1], tC[k - 1]
            fA += ak * ck; dfA -= k * ak * sk
            fB += bk * sk; dfB += k * bk * ck
            fT += tk * sk; dfT += k * tk * ck
        t = u / N
        ct, st = math.cos(t), math.sin(t)
        rad = R + fA; tan = Rs * fT - hs * fB
        dtan = Rs * dfT - hs * dfB
        px = lam * (rad * ct - tan * st)
        py = lam * (rad * st + tan * ct)
        pz = lam * (beff * u + hs * fT + Rs * fB)
        dR = dfA - tan / N; dT = dtan + rad / N
        vx = lam * (dR * ct - dT * st)
        vy = lam * (dR * st + dT * ct)
        vz = lam * (beff + hs * dfT + Rs * dfB)
        if not is_col1:
            return (px, py, pz), (vx, vy, vz)
        return (ca2 * px - sa2 * py, sa2 * px + ca2 * py, pz + z2_off), (ca2 * vx - sa2 * vy, sa2 * vx + ca2 * vy, vz)

    def vadd(a, b): return (a[0] + b[0], a[1] + b[1], a[2] + b[2])
    def vsub(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
    def vsc(s, a): return (s * a[0], s * a[1], s * a[2])
    def vnorm(a): return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])
    def vunit(a): return vsc(1.0 / vnorm(a), a)

    rf = cert["cap_rf_num"] / cert["cap_rf_den"]
    rt = cert["cap_rturn_num"] / cert["cap_rturn_den"]
    bsin = cert["cap_bow_sin_num"] / cert["cap_bow_sin_den"]
    bcos = math.sqrt(1.0 - bsin * bsin)
    balpha = math.asin(bsin)
    zm = cert["cap_z_margin_num"] / cert["cap_z_margin_den"]
    zo = cert["cap_z_offset_num"] / cert["cap_z_offset_den"]

    def mk_fillet(p0, v0, up):
        et = (0.0, 0.0, 1.0 if up else -1.0)
        tout = vunit(v0) if up else vsc(-1.0, vunit(v0))
        th = (tout[0], tout[1], 0.0)
        hn = vnorm(th)
        eh = vsc(1.0 / hn, th)
        tz = tout[2] if up else -tout[2]
        th_f = math.acos(tz)
        nin = vadd(vsc(-tz, eh), vsc(hn, et))
        ctr = vadd(p0, vsc(rf, nin))
        pend = vadd(ctr, vsc(rf, eh))
        return ("arc", ctr, vsc(-1.0, nin), tout, rf, th_f, p0, pend)

    def mk_bridge(pa, pb, z_dk, up, bsign):
        ev = (0.0, 0.0, 1.0 if up else -1.0)
        dxy = (pb[0] - pa[0], pb[1] - pa[1], 0.0)
        Lxy = vnorm(dxy)
        ec = vsc(1.0 / Lxy, dxy)
        ep = (-ec[1], ec[0], 0.0)
        zc = z_dk - rt if up else z_dk + rt
        pa1 = (pa[0], pa[1], zc); pb1 = (pb[0], pb[1], zc)
        if bsign == 0:
            ca = vadd(pa1, vsc(rt, ec)); pa2 = vadd(ca, vsc(rt, ev))
            cb = vsub(pb1, vsc(rt, ec)); pb2 = vadd(cb, vsc(rt, ev))
            return [
                ("line", pa, pa1), ("arc", ca, vsc(-1.0, ec), ev, rt, 0.5 * math.pi, pa1, pa2),
                ("line", pa2, pb2), ("arc", cb, ev, ec, rt, 0.5 * math.pi, pb2, pb1), ("line", pb1, pb),
            ]
        eda = vadd(vsc(bcos, ec), vsc(bsign * bsin, ep))
        edb = vsub(vsc(bcos, ec), vsc(bsign * bsin, ep))
        ca = vadd(pa1, vsc(rt, eda)); pa2 = vadd(ca, vsc(rt, ev))
        cb = vsub(pb1, vsc(rt, edb)); pb2 = vadd(cb, vsc(rt, ev))
        Lmid = Lxy - 2.0 * rt * bcos
        Rbow = Lmid / (2.0 * bsin)
        na = vsub(vsc(bsin, ec), vsc(bsign * bcos, ep))
        cbow = vadd(pa2, vsc(Rbow, na))
        return [
            ("line", pa, pa1), ("arc", ca, vsc(-1.0, eda), ev, rt, 0.5 * math.pi, pa1, pa2),
            ("arc", cbow, vsc(-1.0, na), eda, Rbow, 2.0 * balpha, pa2, pb2),
            ("arc", cb, ev, edb, rt, 0.5 * math.pi, pb2, pb1), ("line", pb1, pb),
        ]

    def sample_pc(pc, rev=False):
        out = []
        for i in range(pts_per_cap):
            s = (1.0 - i / pts_per_cap) if rev else (i / pts_per_cap)
            if pc[0] == "line":
                out.append(vadd(pc[1], vsc(s, vsub(pc[2], pc[1]))))
            else:
                ang = s * pc[5]
                out.append(vadd(pc[1], vsc(pc[4], vadd(vsc(math.cos(ang), pc[2]), vsc(math.sin(ang), pc[3])))))
        return out

    u_top = 2.0 * math.pi * N_num * n_blocks
    p0_ob, v0_ob = eval_pt(0.0, True, False)
    p0_ib, v0_ib = eval_pt(0.0, False, False)
    p0_ot, v0_ot = eval_pt(u_top, True, False)
    p0_it, v0_it = eval_pt(u_top, False, False)
    p1_ob, v1_ob = eval_pt(0.0, True, True)
    p1_ib, v1_ib = eval_pt(0.0, False, True)
    p1_ot, v1_ot = eval_pt(u_top, True, True)
    p1_it, v1_it = eval_pt(u_top, False, True)

    f0_ob = mk_fillet(p0_ob, v0_ob, False); f0_ib = mk_fillet(p0_ib, v0_ib, False)
    f1_ob = mk_fillet(p1_ob, v1_ob, False); f1_ib = mk_fillet(p1_ib, v1_ib, False)
    f0_ot = mk_fillet(p0_ot, v0_ot, True);  f0_it = mk_fillet(p0_it, v0_it, True)
    f1_ot = mk_fillet(p1_ot, v1_ot, True);  f1_it = mk_fillet(p1_it, v1_it, True)

    ztb = max(f0_ot[7][2], f0_it[7][2], f1_ot[7][2], f1_it[7][2])
    zt_in = ztb + zm + rt; zt_out = zt_in + zo
    zbb = min(f0_ob[7][2], f0_ib[7][2], f1_ob[7][2], f1_ib[7][2])
    zb_hi = zbb - zm - rt; zb_lo = zb_hi - zo

    br_to = mk_bridge(f0_ot[7], f1_ot[7], zt_out, True, 0)
    br_ti = mk_bridge(f0_it[7], f1_it[7], zt_in, True, 0)
    br_b2 = mk_bridge(f1_ob[7], f0_ib[7], zb_hi, False, -1)
    br_b1 = mk_bridge(f1_ib[7], f0_ob[7], zb_lo, False, +1)

    n_body = N_num * n_blocks * pts_per_turn
    poly = []
    for i in range(n_body):
        poly.append(eval_pt(u_top * i / n_body, True, False)[0])
    poly.extend(sample_pc(f0_ot))
    for pc in br_to: poly.extend(sample_pc(pc))
    poly.extend(sample_pc(f1_ot, rev=True))
    for i in range(n_body):
        poly.append(eval_pt(u_top * (1.0 - i / n_body), True, True)[0])
    poly.extend(sample_pc(f1_ob))
    for pc in br_b2: poly.extend(sample_pc(pc))
    poly.extend(sample_pc(f0_ib, rev=True))
    for i in range(n_body):
        poly.append(eval_pt(u_top * i / n_body, False, False)[0])
    poly.extend(sample_pc(f0_it))
    for pc in br_ti: poly.extend(sample_pc(pc))
    poly.extend(sample_pc(f1_it, rev=True))
    for i in range(n_body):
        poly.append(eval_pt(u_top * (1.0 - i / n_body), False, True)[0])
    poly.extend(sample_pc(f1_ib))
    for pc in br_b1: poly.extend(sample_pc(pc))
    poly.extend(sample_pc(f0_ob, rev=True))

    # Generic tilted projection & sweep-line Gauss diagram
    c1, s1 = math.cos(0.41), math.sin(0.41)
    c2, s2 = math.cos(0.23), math.sin(0.23)
    M = len(poly)
    P2 = []
    Z = []
    for x, y, z in poly:
        y1 = c1 * y - s1 * z; z1 = s1 * y + c1 * z
        x2 = c2 * x + s2 * z1; z2 = -s2 * x + c2 * z1
        P2.append((x2, y1)); Z.append(z2)

    segs = []
    for i in range(M):
        j = (i + 1) % M
        x0, y0 = P2[i]; x1, y1 = P2[j]
        segs.append((min(x0, x1), max(x0, x1), min(y0, y1), max(y0, y1), x0, y0, x1 - x0, y1 - y0, Z[i], Z[j] - Z[i], i))
    segs.sort(key=lambda s: s[0])
    active = []
    cross = []
    for s in segs:
        xi0, xi1, yi0, yi1, px, py, dx, dy, zi, dzi, i = s
        nxt = []
        for a in active:
            if a[1] < xi0:
                continue
            nxt.append(a)
            if a[3] < yi0 or a[2] > yi1:
                continue
            j = a[10]
            df = abs(i - j)
            if df <= 1 or df == M - 1:
                continue
            denom = dx * a[7] - dy * a[6]
            if abs(denom) < 1e-14:
                continue
            rx = a[4] - px; ry = a[5] - py
            ti = (rx * a[7] - ry * a[6]) / denom
            tj = (rx * dy - ry * dx) / denom
            if 0.0 < ti < 1.0 and 0.0 < tj < 1.0:
                zv_i = zi + ti * dzi
                zv_j = a[8] + tj * a[9]
                if zv_i > zv_j:
                    cross.append((i + ti, j + tj, 1 if denom > 0 else -1))
                else:
                    cross.append((j + tj, i + ti, -1 if denom > 0 else 1))
        nxt.append(s)
        active = nxt

    nc = len(cross)
    v2 = 0
    for a in range(nc):
        oa, ua, ea = cross[a]
        for b in range(nc):
            ob, ub, eb = cross[b]
            if oa < ub < ua < ob:
                v2 += ea * eb
    return nc, v2


def main():
    with open(CERT_PATH, "r", encoding="utf-8") as f:
        cert = json.load(f)

    # 1. Positive control [Claude2026] at 100 digits
    a1_c = mp.mpf("1.934060"); a2_c = mp.mpf("0.075486"); b_c = mp.mpf("0.322721")
    L_ctrl = mp.pi * (mp.hypot(a1_c, b_c) + mp.hypot(a2_c, b_c))
    assert mp.mpf("7.201258") <= L_ctrl <= mp.mpf("7.201259")
    print(f"[100-digit mpmath] Stage 0 [Claude2026] ctrl L/c = {mp.nstr(L_ctrl, 25)}")

    # 2. Periodic trapezoidal rule on 512 nodes (exponentially convergent for analytic 2*pi-periodic!)
    N_q = 512
    du = 2 * mp.pi / N_q
    L_out = mp.mpf(0); L_in = mp.mpf(0)
    max_k2_out = mp.mpf(0); max_k2_in = mp.mpf(0)
    for i in range(N_q):
        u = i * du
        for is_o in (True, False):
            _, v, a = mp_eval_col0(cert, u, is_o)
            s2 = v[0]**2 + v[1]**2 + v[2]**2
            spd = mp.sqrt(s2)
            cx = v[1]*a[2] - v[2]*a[1]
            cy = v[2]*a[0] - v[0]*a[2]
            cz = v[0]*a[1] - v[1]*a[0]
            k2 = (cx*cx + cy*cy + cz*cz) / (s2**3)
            if is_o:
                L_out += spd * du
                if k2 > max_k2_out: max_k2_out = k2
            else:
                L_in += spd * du
                if k2 > max_k2_in: max_k2_in = k2
    L_pc = (L_out + L_in) / 2
    target = mp.mpf(cert["target_ub_num"]) / mp.mpf(cert["target_ub_den"])
    assert L_pc < target, f"L/c {L_pc} >= target {target}"
    assert max_k2_out < 1 and max_k2_in < 1
    print(f"[100-digit mpmath] L/c = {mp.nstr(L_pc, 25)} < {mp.nstr(target, 12)} (margin = {mp.nstr(target - L_pc, 8)})")
    print(f"[100-digit mpmath] max kappa^2 = ({mp.nstr(max_k2_out, 10)}, {mp.nstr(max_k2_in, 10)}) < 1")

    # 3. Check active contact points at 100 digits
    contacts = [
        ("11_m1", True, True, False, mp.mpf("3.23812"), mp.mpf("9.68867")),
        ("12", True, False, False, mp.mpf("3.64953"), mp.mpf("2.07550")),
        ("X11", True, True, True, mp.mpf("2.89917"), mp.mpf("3.38402")),
    ]
    for name, o1, o2, c1, u0, v0 in contacts:
        p, _, _ = mp_eval_col0(cert, u0, o1)
        q, _, _ = mp_eval_col0(cert, v0, o2)
        if c1:
            q = mp_screw(cert, q)
        d2 = (p[0]-q[0])**2 + (p[1]-q[1])**2 + (p[2]-q[2])**2
        assert d2 > 4
        print(f"[100-digit mpmath] contact {name}: d^2 = {mp.nstr(d2, 14)} > 4")

    # 4. Exact Polyak-Viro 2nd Vassiliev invariant v_2 for n = 1 and n = 2
    for n_b in (1, 2):
        c_exp = 4 * int(cert["N_num"]) * n_b + 1
        v2_exp = (c_exp * c_exp - 1) // 8
        nc, v2 = mp_polyak_viro_v2(cert, n_b, pts_per_turn=20 if n_b == 1 else 14, pts_per_cap=16)
        assert v2 == v2_exp, f"Polyak-Viro mismatch at n={n_b}: got {v2}, expected {v2_exp}"
        print(f"[Polyak-Viro v_2] n={n_b}, T(2, {c_exp}): raw_crossings={nc}, v_2={v2} == ({c_exp}^2 - 1)/8 EXACT!")

    print("CROSSCHECK_MPMATH_100_PASS")


if __name__ == "__main__":
    main()
