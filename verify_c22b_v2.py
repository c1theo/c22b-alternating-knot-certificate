#!/usr/bin/env python3
"""
Verifier V2 (Pure-Integer Fixed-Point 2^64 Interval Arithmetic, ZERO fractions)
for C_22b: Tight Alternating Knot Constant upper bound C_22b <= 696197 / 100000 = 6.96197.

Algorithmically orthogonal to Verifier V1:
  - Raw Python int fixed-point intervals at scale S = 2^64 (fractions module BANNED).
  - Zero float literals, zero float() calls, zero ast.Div (/), zero assert statements.
  - Pure Python 3 stdlib only (json, os, sys, time).
  - Gauss/Takano 3-term Machin formula for pi + 3rd-order Taylor trig enclosures.
  - Rotation-invariant moving-frame velocity/acceleration/jerk evaluation (eliminates
    cos(u/N)/sin(u/N) wrapping error) with 1024-cell curvature and length certification.
  - Independent pure-integer 2D centered-Jacobian adaptive bisection from N_init = 64.
  - Complete unwinding ambient isotopy, sheared-height monotonicity, and 28-piece
    C^{1,1} cap closure (with exact (3,4,5)-Pythagorean horizontal bow bridges).
  - Built-in prior-record positive control ([Claude2026] double-helix limit).
"""

import json
import os
import sys
import time

INT_BITS = 64
ONE_FX = 1 << INT_BITS
TWO_FX = 2 << INT_BITS
FOUR_FX = 4 << INT_BITS
HALF_FX = 1 << (INT_BITS - 1)


def fx_fail(tag, reason):
    raise ValueError(f"[V2:{tag}] {reason}")


def fx_gcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b != 0:
        a, b = b, a % b
    return a


def fx_isqrt(n):
    if n < 0:
        fx_fail("ARITH", "fx_isqrt negative input")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            if x * x > n or (x + 1) * (x + 1) <= n:
                fx_fail("ARITH", "fx_isqrt postcondition failed")
            return x
        x = y


def fx_int(n):
    v = n << INT_BITS
    return (v, v)


def fx_rat(p, q):
    if q <= 0:
        fx_fail("ARITH", "fx_rat non-positive denominator")
    num = p << INT_BITS
    lo = num // q
    hi = -((-num) // q)
    return (lo, hi)


def fx_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def fx_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def fx_neg(a):
    return (-a[1], -a[0])


def fx_scale_int(a, k):
    if k >= 0:
        return (a[0] * k, a[1] * k)
    return (a[1] * k, a[0] * k)


def fx_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    lo = p1
    if p2 < lo:
        lo = p2
    if p3 < lo:
        lo = p3
    if p4 < lo:
        lo = p4
    hi = p1
    if p2 > hi:
        hi = p2
    if p3 > hi:
        hi = p3
    if p4 > hi:
        hi = p4
    return (lo >> INT_BITS, -((-hi) >> INT_BITS))


def fx_sqr(a):
    if a[0] >= 0:
        return ((a[0] * a[0]) >> INT_BITS, -((-(a[1] * a[1])) >> INT_BITS))
    if a[1] <= 0:
        return ((a[1] * a[1]) >> INT_BITS, -((-(a[0] * a[0])) >> INT_BITS))
    m = -a[0] if -a[0] > a[1] else a[1]
    return (0, -((-(m * m)) >> INT_BITS))


def fx_inv(a):
    if a[0] <= 0 <= a[1]:
        fx_fail("ARITH", "fx_inv interval straddles zero")
    num = 1 << (2 * INT_BITS)
    lo = num // a[1]
    hi = -((-num) // a[0])
    return (lo, hi)


def fx_div(a, b):
    return fx_mul(a, fx_inv(b))


def fx_sqrt(a):
    if a[0] < 0:
        fx_fail("ARITH", "fx_sqrt negative lower bound")
    lo = fx_isqrt(a[0] << INT_BITS)
    hi_in = a[1] << INT_BITS
    hi = fx_isqrt(hi_in)
    if hi * hi < hi_in:
        hi += 1
    return (lo, hi)


def fx_abs_max(a):
    x0 = -a[0] if a[0] < 0 else a[0]
    x1 = -a[1] if a[1] < 0 else a[1]
    return x0 if x0 >= x1 else x1


# ---------------------------------------------------------------------------
# Pure-integer pi via Gauss/Takano 3-term Machin formula:
#   pi = 48*atan(1/18) + 32*atan(1/57) - 20*atan(1/239)
# ---------------------------------------------------------------------------

def fx_atan_recip_hi_prec(m, extra_bits=24, terms=24):
    # Compute atan(1/m) at scale 2^(INT_BITS + extra_bits)
    sh = INT_BITS + extra_bits
    scale = 1 << sh
    s = 0
    # term_k = scale // ((2k+1) * m^(2k+1))
    mp = m
    m2 = m * m
    lo_sum = 0
    hi_sum = 0
    for k in range(terms):
        den = (2 * k + 1) * mp
        q_lo = scale // den
        q_hi = -((-scale) // den)
        if k % 2 == 0:
            lo_sum += q_lo
            hi_sum += q_hi
        else:
            lo_sum -= q_hi
            hi_sum -= q_lo
        mp *= m2
    rem_hi = -((-scale) // ((2 * terms + 1) * mp))
    if terms % 2 == 0:
        hi_sum += rem_hi
    else:
        lo_sum -= rem_hi
    return (lo_sum >> extra_bits, -((-hi_sum) >> extra_bits))


def fx_build_pi():
    a18 = fx_atan_recip_hi_prec(18, 24, 18)
    a57 = fx_atan_recip_hi_prec(57, 24, 14)
    a239 = fx_atan_recip_hi_prec(239, 24, 12)
    return fx_sub(fx_add(fx_scale_int(a18, 48), fx_scale_int(a57, 32)), fx_scale_int(a239, 20))


FX_PI = fx_build_pi()
FX_TWO_PI = fx_scale_int(FX_PI, 2)
FX_HALF_PI = (FX_PI[0] >> 1, -((-FX_PI[1]) >> 1))

_FX_FACTS = [1]
for _j in range(1, 26):
    _FX_FACTS.append(_FX_FACTS[-1] * _j)


def fx_cos_sin_small_pt(x_fx):
    # Pure-int Taylor degree 20 for exact fixed-point scalar x_fx with |x_fx| <= ONE_FX
    # Work at 2^(INT_BITS + 16) internal scale for near-1-ULP sharpness!
    ex = 16
    sh = INT_BITS + ex
    x = x_fx << ex
    x2 = (x * x) >> sh
    x2_hi = x2 + 1

    # cos(x) = sum_{k=0}^10 (-1)^k x^(2k) / (2k)!
    # Compute each term with outward error bound of 2 ULPs per multiply
    c_lo = 1 << sh
    c_hi = 1 << sh
    p_lo = 1 << sh
    p_hi = 1 << sh
    for k in range(1, 11):
        p_lo = (p_lo * x2) >> sh
        p_hi = ((p_hi * x2_hi) >> sh) + 1
        d = _FX_FACTS[2 * k]
        t_lo = p_lo // d
        t_hi = -((-p_hi) // d)
        if k % 2 == 0:
            c_lo += t_lo
            c_hi += t_hi
        else:
            c_lo -= t_hi
            c_hi -= t_lo
    p_rem = ((p_hi * x2_hi) >> sh) + 1
    rem_c = -((-p_rem) // _FX_FACTS[22])
    c_lo -= rem_c
    c_hi += rem_c

    # sin(x) = sum_{k=0}^10 (-1)^k x^(2k+1) / (2k+1)!
    neg_x = x < 0
    ax = -x if neg_x else x
    s_lo = ax
    s_hi = ax
    q_lo = ax
    q_hi = ax
    for k in range(1, 11):
        q_lo = (q_lo * x2) >> sh
        q_hi = ((q_hi * x2_hi) >> sh) + 1
        d = _FX_FACTS[2 * k + 1]
        t_lo = q_lo // d
        t_hi = -((-q_hi) // d)
        if k % 2 == 0:
            s_lo += t_lo
            s_hi += t_hi
        else:
            s_lo -= t_hi
            s_hi -= t_lo
    q_rem = ((q_hi * x2_hi) >> sh) + 1
    rem_s = -((-q_rem) // _FX_FACTS[23])
    s_lo -= rem_s
    s_hi += rem_s
    if neg_x:
        s_lo, s_hi = -s_hi, -s_lo

    c_iv = (c_lo >> ex, -((-c_hi) >> ex))
    s_iv = (s_lo >> ex, -((-s_hi) >> ex))
    return c_iv, s_iv


def fx_cos_sin_pt(x_fx):
    hp_mid = (FX_HALF_PI[0] + FX_HALF_PI[1]) >> 1
    if x_fx >= 0:
        q = (x_fx + (hp_mid >> 1)) // hp_mid
    else:
        q = -((-x_fx + (hp_mid >> 1)) // hp_mid)
    r_lo = x_fx - (q * FX_HALF_PI[1] if q >= 0 else q * FX_HALF_PI[0])
    r_hi = x_fx - (q * FX_HALF_PI[0] if q >= 0 else q * FX_HALF_PI[1])
    r_mid = (r_lo + r_hi) >> 1
    r_rad = ((r_hi - r_lo) >> 1) + 1
    c0, s0 = fx_cos_sin_small_pt(r_mid)
    c_iv = (c0[0] - r_rad, c0[1] + r_rad)
    s_iv = (s0[0] - r_rad, s0[1] + r_rad)
    m = q & 3
    if m == 0:
        return c_iv, s_iv
    if m == 1:
        return fx_neg(s_iv), c_iv
    if m == 2:
        return fx_neg(c_iv), fx_neg(s_iv)
    return s_iv, fx_neg(c_iv)


def fx_cos_sin(iv):
    # 3rd-order Taylor interval enclosure around midpoint (independent of V1's 2nd-order!)
    mid = (iv[0] + iv[1]) >> 1
    rad = ((iv[1] - iv[0]) >> 1) + 1
    if rad >= FX_PI[0]:
        return ((-ONE_FX, ONE_FX), (-ONE_FX, ONE_FX))
    cm, sm = fx_cos_sin_pt(mid)
    if iv[0] == iv[1]:
        return cm, sm
    t_iv = (-rad, rad)
    # t^2/2 in [0, rad^2/2]
    r2_hi = (-((-(rad * rad)) >> INT_BITS) + 1) >> 1
    t2_half = (0, r2_hi + 1)
    # |t|^3 / 6
    r3_hi = -((-(r2_hi * rad)) >> INT_BITS)
    rem3 = (r3_hi // 3) + 2

    # cos(mid + t) in cm - t*sm - (t^2/2)*cm +/- rem3
    c_est = fx_sub(fx_sub(cm, fx_mul(t_iv, sm)), fx_mul(t2_half, cm))
    s_est = fx_sub(fx_add(sm, fx_mul(t_iv, cm)), fx_mul(t2_half, sm))
    c_lo = c_est[0] - rem3
    c_hi = c_est[1] + rem3
    s_lo = s_est[0] - rem3
    s_hi = s_est[1] + rem3
    if c_lo < -ONE_FX:
        c_lo = -ONE_FX
    if c_hi > ONE_FX:
        c_hi = ONE_FX
    if s_lo < -ONE_FX:
        s_lo = -ONE_FX
    if s_hi > ONE_FX:
        s_hi = ONE_FX
    return ((c_lo, c_hi), (s_lo, s_hi))


def fx_asin(x_iv):
    if x_iv[0] < 0 or x_iv[1] >= ONE_FX:
        fx_fail("ARITH", "fx_asin out of [0, 1)")
    lo_a, hi_a = 0, FX_HALF_PI[1]
    for _ in range(66):
        m = (lo_a + hi_a) >> 1
        _, sm = fx_cos_sin_pt(m)
        if sm[1] <= x_iv[0]:
            lo_a = m
        else:
            hi_a = m
    lo_b, hi_b = lo_a, FX_HALF_PI[1]
    for _ in range(66):
        m = (lo_b + hi_b) >> 1
        _, sm = fx_cos_sin_pt(m)
        if sm[0] >= x_iv[1]:
            hi_b = m
        else:
            lo_b = m
    return (lo_a, hi_b)


def fx_acos(x_iv):
    return fx_sub(FX_HALF_PI, fx_asin(x_iv))


# 3D point/vector helpers on pure-int fixed-point intervals
def pt_add(a, b):
    return (fx_add(a[0], b[0]), fx_add(a[1], b[1]), fx_add(a[2], b[2]))


def pt_sub(a, b):
    return (fx_sub(a[0], b[0]), fx_sub(a[1], b[1]), fx_sub(a[2], b[2]))


def pt_scale(s, a):
    return (fx_mul(s, a[0]), fx_mul(s, a[1]), fx_mul(s, a[2]))


def pt_dot(a, b):
    return fx_add(fx_add(fx_mul(a[0], b[0]), fx_mul(a[1], b[1])), fx_mul(a[2], b[2]))


def pt_norm2(a):
    return fx_add(fx_add(fx_sqr(a[0]), fx_sqr(a[1])), fx_sqr(a[2]))


def pt_cross(a, b):
    return (
        fx_sub(fx_mul(a[1], b[2]), fx_mul(a[2], b[1])),
        fx_sub(fx_mul(a[2], b[0]), fx_mul(a[0], b[2])),
        fx_sub(fx_mul(a[0], b[1]), fx_mul(a[1], b[0])),
    )


def pt_dist2(a, b):
    return pt_norm2(pt_sub(a, b))


# ---------------------------------------------------------------------------
# Stage 0: Prior-Record Positive Control ([Claude2026] unequal double helix)
# ---------------------------------------------------------------------------

def run_v2_positive_control():
    a1 = fx_rat(1934060, 1000000)
    a2 = fx_rat(75486, 1000000)
    b = fx_rat(322721, 1000000)
    s1 = fx_sqrt(fx_add(fx_sqr(a1), fx_sqr(b)))
    s2 = fx_sqrt(fx_add(fx_sqr(a2), fx_sqr(b)))
    L_pc = fx_mul(FX_PI, fx_add(s1, s2))
    k1 = fx_div(a1, fx_add(fx_sqr(a1), fx_sqr(b)))
    k2 = fx_div(a2, fx_add(fx_sqr(a2), fx_sqr(b)))
    sep2 = fx_sqr(fx_add(a1, a2))
    pit2 = fx_sqr(fx_mul(FX_TWO_PI, b))
    lo_exp = fx_rat(7201258, 1000000)[0]
    hi_exp = fx_rat(7201259, 1000000)[1]
    if L_pc[0] < lo_exp or L_pc[1] > hi_exp:
        fx_fail("STAGE0_CTRL", f"Claude2026 L/c mismatch: {L_pc}")
    if k1[1] > ONE_FX or k2[1] > ONE_FX:
        fx_fail("STAGE0_CTRL", f"Claude2026 curvature > 1")
    if sep2[0] < FOUR_FX or pit2[0] < FOUR_FX:
        fx_fail("STAGE0_CTRL", f"Claude2026 separation < 4")
    return L_pc


# ---------------------------------------------------------------------------
# Pure-Integer Superhelix Engine (Rotation-Invariant Frame + Lab Frame)
# ---------------------------------------------------------------------------

class IntHelixEngine:
    def __init__(self, cert):
        if cert.get("schema") != "c22b_superhelix_n46_3_k24_exact_v1":
            fx_fail("STAGE1_SCHEMA", "unexpected schema")
        self.N_num = int(cert["N_num"])
        self.N_den = int(cert["N_den"])
        if self.N_num <= self.N_den or self.N_den <= 0 or fx_gcd(self.N_num, self.N_den) != 1:
            fx_fail("STAGE1_SCHEMA", "invalid coprime N_num/N_den")
        if int(cert["phi_over_pi"]) != 1:
            fx_fail("STAGE1_SCHEMA", "phi_over_pi must equal 1")
        D = int(cert["D"])
        if D <= 0:
            fx_fail("STAGE1_SCHEMA", "D must be positive")
        R_num = int(cert["R_num"])
        beff_num = int(cert["beff_num"])
        lam_num = int(cert["lam_num"])
        if R_num <= 0 or beff_num <= 0 or lam_num <= 0:
            fx_fail("STAGE1_SCHEMA", "R, beff, lam must be positive")

        self.R = fx_rat(R_num, D)
        self.beff = fx_rat(beff_num, D)
        self.lam = fx_rat(lam_num, D)
        self.N_iv = fx_rat(self.N_num, self.N_den)
        self.invN = fx_rat(self.N_den, self.N_num)
        self.invN2 = fx_rat(self.N_den * self.N_den, self.N_num * self.N_num)
        self.invN3 = fx_rat(self.N_den * self.N_den * self.N_den, self.N_num * self.N_num * self.N_num)

        self.aOut = [fx_rat(int(x), D) for x in cert["aOut_nums"]]
        self.bOut = [fx_rat(int(x), D) for x in cert["bOut_nums"]]
        self.tOut = [fx_rat(int(x), D) for x in cert["tOut_nums"]]
        self.aIn = [fx_rat(int(x), D) for x in cert["aIn_nums"]]
        self.bIn = [fx_rat(int(x), D) for x in cert["bIn_nums"]]
        self.tIn = [fx_rat(int(x), D) for x in cert["tIn_nums"]]
        self.K = len(self.bOut)
        if (
            self.K < 1
            or len(self.aOut) != self.K + 1
            or len(self.tOut) != self.K
            or len(self.aIn) != self.K + 1
            or len(self.bIn) != self.K
            or len(self.tIn) != self.K
        ):
            fx_fail("STAGE1_SCHEMA", "Fourier list length mismatch")

        self.h = fx_mul(self.N_iv, self.beff)
        self.H = fx_sqrt(fx_add(fx_sqr(self.R), fx_sqr(self.h)))
        self.Rs = fx_div(self.R, self.H)
        self.hs = fx_div(self.h, self.H)
        self.lam_h = fx_mul(self.lam, self.h)
        self.lam_beff = fx_mul(self.lam, self.beff)
        self.step_z = fx_mul(FX_TWO_PI, self.lam_beff)
        self.Z_1 = fx_scale_int(fx_mul(FX_TWO_PI, self.lam_h), self.N_den)

        self.ang2 = fx_add(FX_PI, fx_mul(FX_PI, self.invN))
        self.ca2, self.sa2 = fx_cos_sin(self.ang2)
        self.z2_off = fx_mul(FX_PI, self.lam_beff)

        self.cross_per_block = 4 * self.N_num
        if (self.cross_per_block + 1) % 2 != 1 or (self.cross_per_block + 1) < 3:
            fx_fail("STAGE1_SCHEMA", "c_1 must be odd >= 3")

        self.target_ub = fx_rat(int(cert["target_ub_num"]), int(cert["target_ub_den"]))
        self.target_cap_ub = fx_rat(int(cert["target_cap_len_ub_num"]), int(cert["target_cap_len_ub_den"]))
        if self.target_ub[0] <= 0 or self.target_cap_ub[0] <= 0:
            fx_fail("STAGE1_SCHEMA", "targets must be positive")

        # Global analytic z-oscillation envelope
        best_z = 0
        for bC, tC in [(self.bOut, self.tOut), (self.bIn, self.tIn)]:
            acc = 0
            for k in range(self.K):
                acc += (-((-(fx_abs_max(bC[k]) * self.Rs[1])) >> INT_BITS))
                acc += (-((-(fx_abs_max(tC[k]) * self.hs[1])) >> INT_BITS))
            v = -((-(acc * self.lam[1])) >> INT_BITS)
            if v > best_z:
                best_z = v
        self.z_osc_ub = best_z

    def _fourier_eval(self, is_outer, u_iv, max_ord=2):
        aC = self.aOut if is_outer else self.aIn
        bC = self.bOut if is_outer else self.bIn
        tC = self.tOut if is_outer else self.tIn
        fA = aC[0]
        dfA = d2fA = d3fA = (0, 0)
        fB = dfB = d2fB = d3fB = (0, 0)
        fT = dfT = d2fT = d3fT = (0, 0)
        is_pt = (u_iv[0] == u_iv[1])
        if is_pt:
            c1, s1 = fx_cos_sin_pt(u_iv[0])
            ck, sk = c1, s1
        for k in range(1, self.K + 1):
            if is_pt:
                if k > 1:
                    ck_n = fx_sub(fx_mul(ck, c1), fx_mul(sk, s1))
                    sk_n = fx_add(fx_mul(sk, c1), fx_mul(ck, s1))
                    ck, sk = ck_n, sk_n
            else:
                ck, sk = fx_cos_sin(fx_scale_int(u_iv, k))
            ak = aC[k]
            bk = bC[k - 1]
            tk = tC[k - 1]
            fA = fx_add(fA, fx_mul(ak, ck))
            fB = fx_add(fB, fx_mul(bk, sk))
            fT = fx_add(fT, fx_mul(tk, sk))
            if max_ord >= 1:
                dfA = fx_sub(dfA, fx_scale_int(fx_mul(ak, sk), k))
                dfB = fx_add(dfB, fx_scale_int(fx_mul(bk, ck), k))
                dfT = fx_add(dfT, fx_scale_int(fx_mul(tk, ck), k))
            if max_ord >= 2:
                k2 = k * k
                d2fA = fx_sub(d2fA, fx_scale_int(fx_mul(ak, ck), k2))
                d2fB = fx_sub(d2fB, fx_scale_int(fx_mul(bk, sk), k2))
                d2fT = fx_sub(d2fT, fx_scale_int(fx_mul(tk, sk), k2))
            if max_ord >= 3:
                k3 = k * k * k
                d3fA = fx_add(d3fA, fx_scale_int(fx_mul(ak, sk), k3))
                d3fB = fx_sub(d3fB, fx_scale_int(fx_mul(bk, ck), k3))
                d3fT = fx_sub(d3fT, fx_scale_int(fx_mul(tk, ck), k3))
        return (fA, dfA, d2fA, d3fA, fB, dfB, d2fB, d3fB, fT, dfT, d2fT, d3fT)

    def eval_rot_frame(self, is_outer, u_iv, need_jerk=True):
        # Rotation-invariant cylindrical moving frame (e_r, e_theta, e_z)
        # preserves all Euclidean norms, dot products, and cross products with ZERO cos(t)/sin(t) wrapping!
        (fA, dfA, d2fA, d3fA, fB, dfB, d2fB, d3fB, fT, dfT, d2fT, d3fT) = self._fourier_eval(
            is_outer, u_iv, 3 if need_jerk else 2
        )
        rad = fx_add(self.R, fA)
        tan = fx_sub(fx_mul(self.Rs, fT), fx_mul(self.hs, fB))
        dtan = fx_sub(fx_mul(self.Rs, dfT), fx_mul(self.hs, dfB))

        dR = fx_sub(dfA, fx_mul(self.invN, tan))
        dT = fx_add(dtan, fx_mul(self.invN, rad))
        vz0 = fx_add(fx_add(self.beff, fx_mul(self.hs, dfT)), fx_mul(self.Rs, dfB))
        v_rot = (fx_mul(self.lam, dR), fx_mul(self.lam, dT), fx_mul(self.lam, vz0))

        d2tan = fx_sub(fx_mul(self.Rs, d2fT), fx_mul(self.hs, d2fB))
        ddR = fx_sub(fx_sub(d2fA, fx_scale_int(fx_mul(self.invN, dtan), 2)), fx_mul(self.invN2, rad))
        ddT = fx_sub(fx_add(d2tan, fx_scale_int(fx_mul(self.invN, dfA), 2)), fx_mul(self.invN2, tan))
        az0 = fx_add(fx_mul(self.hs, d2fT), fx_mul(self.Rs, d2fB))
        a_rot = (fx_mul(self.lam, ddR), fx_mul(self.lam, ddT), fx_mul(self.lam, az0))
        if not need_jerk:
            return v_rot, a_rot, None

        d3tan = fx_sub(fx_mul(self.Rs, d3fT), fx_mul(self.hs, d3fB))
        d3R = fx_add(
            fx_sub(fx_sub(d3fA, fx_scale_int(fx_mul(self.invN, d2tan), 3)), fx_scale_int(fx_mul(self.invN2, dfA), 3)),
            fx_mul(self.invN3, tan),
        )
        d3T = fx_sub(
            fx_sub(fx_add(d3tan, fx_scale_int(fx_mul(self.invN, d2fA), 3)), fx_scale_int(fx_mul(self.invN2, dtan), 3)),
            fx_mul(self.invN3, rad),
        )
        jz0 = fx_add(fx_mul(self.hs, d3fT), fx_mul(self.Rs, d3fB))
        j_rot = (fx_mul(self.lam, d3R), fx_mul(self.lam, d3T), fx_mul(self.lam, jz0))
        return v_rot, a_rot, j_rot

    def eval_lab(self, is_outer, is_col1, u_iv, need_vel=False):
        (fA, dfA, _, _, fB, dfB, _, _, fT, dfT, _, _) = self._fourier_eval(is_outer, u_iv, 1 if need_vel else 0)
        t_iv = fx_mul(u_iv, self.invN)
        ct, st = fx_cos_sin(t_iv)
        rad = fx_add(self.R, fA)
        tan = fx_sub(fx_mul(self.Rs, fT), fx_mul(self.hs, fB))
        px = fx_mul(self.lam, fx_sub(fx_mul(rad, ct), fx_mul(tan, st)))
        py = fx_mul(self.lam, fx_add(fx_mul(rad, st), fx_mul(tan, ct)))
        pz = fx_mul(self.lam, fx_add(fx_add(fx_mul(self.beff, u_iv), fx_mul(self.hs, fT)), fx_mul(self.Rs, fB)))
        pos = (px, py, pz)
        vel = None
        if need_vel:
            dtan = fx_sub(fx_mul(self.Rs, dfT), fx_mul(self.hs, dfB))
            dR = fx_sub(dfA, fx_mul(self.invN, tan))
            dT = fx_add(dtan, fx_mul(self.invN, rad))
            vx = fx_mul(self.lam, fx_sub(fx_mul(dR, ct), fx_mul(dT, st)))
            vy = fx_mul(self.lam, fx_add(fx_mul(dR, st), fx_mul(dT, ct)))
            vz = fx_mul(self.lam, fx_add(fx_add(self.beff, fx_mul(self.hs, dfT)), fx_mul(self.Rs, dfB)))
            vel = (vx, vy, vz)
        if not is_col1:
            return pos, vel
        qx = fx_sub(fx_mul(self.ca2, pos[0]), fx_mul(self.sa2, pos[1]))
        qy = fx_add(fx_mul(self.sa2, pos[0]), fx_mul(self.ca2, pos[1]))
        qz = fx_add(pos[2], self.z2_off)
        q = (qx, qy, qz)
        if vel is None:
            return q, None
        wx = fx_sub(fx_mul(self.ca2, vel[0]), fx_mul(self.sa2, vel[1]))
        wy = fx_add(fx_mul(self.sa2, vel[0]), fx_mul(self.ca2, vel[1]))
        return q, (wx, wy, vel[2])


# ---------------------------------------------------------------------------
# Stage 2: Rotation-Invariant Frame Curvature & Trapezoid+Taylor-2 Length
# ---------------------------------------------------------------------------

def run_v2_stage2(eng):
    # By C_2 symmetry gamma(-u) = R_x(pi)*gamma(u), speed and curvature are even on [-pi, pi].
    # Trapezoid rule + exact Peano remainder on N_half = 1024 segments over [0, pi] (= 2048 over [0, 2*pi])!
    N_half = 1024
    N_seg = 2 * N_half
    h_iv = fx_mul(FX_PI, fx_rat(1, N_half))
    h_half = (h_iv[0] >> 1, -((-h_iv[1]) >> 1))
    h3_12 = fx_mul(fx_mul(h_iv, fx_sqr(h_iv)), fx_rat(1, 12))

    L_tot = (0, 0)
    k2_hi = [0, 0]
    vmax = [0, 0]
    amax = [0, 0]
    arc_lo_tbl = []
    arc_hi_tbl = []

    for s_idx, is_outer in enumerate([True, False]):
        node_spd = []
        for i in range(N_half + 1):
            u_pt = fx_scale_int(h_iv, i)
            vm, _, _ = eng.eval_rot_frame(is_outer, u_pt, need_jerk=False)
            node_spd.append(fx_sqrt(pt_norm2(vm)))

        seg_lo = []
        seg_hi = []
        for i in range(N_half):
            u0 = fx_scale_int(h_iv, i)
            u1 = fx_scale_int(h_iv, i + 1)
            u_iv = (u0[0], u1[1])
            vi, ai, ji = eng.eval_rot_frame(is_outer, u_iv, need_jerk=True)
            s2 = pt_norm2(vi)
            if s2[0] <= 0:
                fx_fail("STAGE2_CURV", "speed^2 <= 0")
            si = fx_sqrt(s2)
            if si[1] > vmax[s_idx]:
                vmax[s_idx] = si[1]
            an = fx_sqrt(pt_norm2(ai))
            if an[1] > amax[s_idx]:
                amax[s_idx] = an[1]

            va = pt_dot(vi, ai)
            vj = pt_dot(vi, ji)
            a2 = pt_norm2(ai)
            spp = fx_sub(fx_div(fx_add(vj, a2), si), fx_div(fx_sqr(va), fx_mul(si, s2)))

            trap = fx_mul(h_half, fx_add(node_spd[i], node_spd[i + 1]))
            cell = fx_sub(trap, fx_mul(h3_12, spp))
            coarse = fx_mul(h_iv, si)
            c_lo = cell[0] if cell[0] >= coarse[0] else coarse[0]
            c_hi = cell[1] if cell[1] <= coarse[1] else coarse[1]
            if c_lo > c_hi:
                fx_fail("STAGE2_LEN", "empty trapezoid enclosure")
            seg_lo.append(c_lo)
            seg_hi.append(c_hi)

            k2 = fx_div(pt_norm2(pt_cross(vi, ai)), fx_mul(s2, fx_sqr(s2)))
            if k2[1] >= ONE_FX:
                stack = [(u_iv, 0)]
                while stack:
                    su, dep = stack.pop()
                    vs, as_, _ = eng.eval_rot_frame(is_outer, su, need_jerk=False)
                    ss2 = pt_norm2(vs)
                    ks2 = fx_div(pt_norm2(pt_cross(vs, as_)), fx_mul(ss2, fx_sqr(ss2)))
                    if ks2[1] < ONE_FX:
                        if ks2[1] > k2_hi[s_idx]:
                            k2_hi[s_idx] = ks2[1]
                    elif dep < 6:
                        um = (su[0] + su[1]) >> 1
                        stack.append(((su[0], um), dep + 1))
                        stack.append(((um, su[1]), dep + 1))
                    else:
                        fx_fail("STAGE2_CURV", f"kappa^2 >= 1 on strand {s_idx}")
            else:
                if k2[1] > k2_hi[s_idx]:
                    k2_hi[s_idx] = k2[1]

        alo = [0]
        ahi = [0]
        for i in range(N_half):
            alo.append(alo[-1] + seg_lo[i])
            ahi.append(ahi[-1] + seg_hi[i])
        for i in range(N_half - 1, -1, -1):
            alo.append(alo[-1] + seg_lo[i])
            ahi.append(ahi[-1] + seg_hi[i])
        L_tot = fx_add(L_tot, (alo[-1], ahi[-1]))
        arc_lo_tbl.append(alo)
        arc_hi_tbl.append(ahi)

    L_pc = (L_tot[0] >> 1, -((-L_tot[1]) >> 1))
    if L_pc[1] > eng.target_ub[0]:
        fx_fail("STAGE2_LEN", f"L/c {L_pc[1]} > target {eng.target_ub[0]}")
    return {
        "L_pc": L_pc,
        "k2_hi": k2_hi,
        "vmax": vmax,
        "amax": amax,
        "N_seg": N_seg,
        "arc_lo": arc_lo_tbl,
        "arc_hi": arc_hi_tbl,
        "L_s_lo": [arc_lo_tbl[0][-1], arc_lo_tbl[1][-1]],
        "L_s_hi": [arc_hi_tbl[0][-1], arc_hi_tbl[1][-1]],
    }


# ---------------------------------------------------------------------------
# Stage 3 & Stage 4: Pure-Integer Centered-Jacobian 2D Adaptive Bisection
# ---------------------------------------------------------------------------

def run_v2_stage34_body(eng, st2):
    need_z = 2 * eng.z_osc_ub + TWO_FX
    m_cut = 1
    while (m_cut - 1) * eng.step_z[0] - eng.z2_off[1] <= need_z:
        m_cut += 1

    N_seg = st2["N_seg"]
    h_lo = fx_mul(FX_TWO_PI, fx_rat(1, N_seg))[0]
    h_hi = fx_mul(FX_TWO_PI, fx_rat(1, N_seg))[1]

    def same_strand_arc_hi(s_idx, uu, vv):
        alo_t = st2["arc_lo"][s_idx]
        ahi_t = st2["arc_hi"][s_idx]
        Ls_lo = st2["L_s_lo"][s_idx]
        Ls_hi = st2["L_s_hi"][s_idx]

        def c_lo(x):
            if x >= 0:
                k = x // FX_TWO_PI[1]
            else:
                k = -((-x + FX_TWO_PI[0] - 1) // FX_TWO_PI[0])
            rem = x - k * (FX_TWO_PI[1] if k >= 0 else FX_TWO_PI[0])
            if rem < 0:
                rem = 0
            idx = rem // h_hi
            if idx < 0:
                idx = 0
            if idx > N_seg:
                idx = N_seg
            return k * (Ls_lo if k >= 0 else Ls_hi) + alo_t[idx]

        def c_hi(x):
            if x >= 0:
                k = x // FX_TWO_PI[0]
            else:
                k = -((-x + FX_TWO_PI[1] - 1) // FX_TWO_PI[1])
            rem = x - k * (FX_TWO_PI[0] if k >= 0 else FX_TWO_PI[1])
            if rem < 0:
                rem = 0
            idx = (rem + h_lo - 1) // h_lo
            if idx < 0:
                idx = 0
            if idx > N_seg:
                idx = N_seg
            return k * (Ls_hi if k >= 0 else Ls_lo) + ahi_t[idx]

        au0, au1 = c_lo(uu[0]), c_hi(uu[1])
        av0, av1 = c_lo(vv[0]), c_hi(vv[1])
        d1 = av1 - au0
        if d1 < 0:
            d1 = -d1
        d2 = au1 - av0
        if d2 < 0:
            d2 = -d2
        return d1 if d1 >= d2 else d2

    # By S_pi screw-isometry + C_2 symmetry R_x(pi), u in [0, pi] vs v in [0, 2*pi] + 2*pi*m covers all pairs!
    pairs = []
    for m in range(-m_cut, m_cut + 1):
        pairs.append(("11", True, True, False, m))
        pairs.append(("22", False, False, False, m))
        pairs.append(("12", True, False, False, m))
        pairs.append(("X11", True, True, True, m))
        pairs.append(("X12", True, False, True, m))
        pairs.append(("X22", False, False, True, m))

    N_u = 12
    N_v = 24
    step_c = fx_mul(FX_TWO_PI, fx_rat(1, N_v))
    leaves = 0
    min_d2 = 100 << INT_BITS

    for tag, o1, o2, is_c1, m in pairs:
        s1 = 0 if o1 else 1
        s2 = 0 if o2 else 1
        vp_m = st2["vmax"][s1]
        vq_m = st2["vmax"][s2]
        ap_m = st2["amax"][s1]
        aq_m = st2["amax"][s2]
        same_s = (o1 == o2) and (not is_c1)
        sh_v = fx_scale_int(FX_TWO_PI, m)

        u_grid = []
        for i in range(N_u):
            u0 = fx_scale_int(step_c, i)
            u1 = fx_scale_int(step_c, i + 1)
            u_iv = (u0[0], u1[1])
            um = (u_iv[0] + u_iv[1]) >> 1
            p_m, v_m = eng.eval_lab(o1, False, (um, um), need_vel=True)
            u_grid.append((u_iv, p_m, v_m))

        v_grid = []
        for j in range(N_v):
            v0 = fx_scale_int(step_c, j)
            v1 = fx_scale_int(step_c, j + 1)
            v_iv = fx_add((v0[0], v1[1]), sh_v)
            vm = (v_iv[0] + v_iv[1]) >> 1
            q_m, w_m = eng.eval_lab(o2, is_c1, (vm, vm), need_vel=True)
            v_grid.append((v_iv, q_m, w_m))

        for i in range(N_u):
            u_iv, p_m, v_m = u_grid[i]
            j0 = i if (same_s and m == 0) else 0
            for j in range(j0, N_v):
                v_iv, q_m, w_m = v_grid[j]
                if same_s and same_strand_arc_hi(s1, u_iv, v_iv) < FX_PI[0]:
                    leaves += 1
                    continue
                ru = ((u_iv[1] - u_iv[0]) >> 1) + 1
                rv = ((v_iv[1] - v_iv[0]) >> 1) + 1
                d_lip = fx_sqrt(pt_dist2(p_m, q_m))[0] - ((-((-(vp_m * ru)) >> INT_BITS)) + (-((-(vq_m * rv)) >> INT_BITS)))
                if d_lip >= TWO_FX:
                    leaves += 1
                    dc = (d_lip * d_lip) >> INT_BITS
                    if dc < min_d2:
                        min_d2 = dc
                    continue

                stack = [(u_iv, v_iv, p_m, v_m, q_m, w_m, 0)]
                while stack:
                    uu, vv, pm, vmv, qm, wmv, dep = stack.pop()
                    if same_s and same_strand_arc_hi(s1, uu, vv) < FX_PI[0]:
                        leaves += 1
                        continue
                    hu = ((uu[1] - uu[0]) >> 1) + 1
                    hv = ((vv[1] - vv[0]) >> 1) + 1
                    dvec = pt_sub(pm, qm)
                    d2m = pt_norm2(dvec)
                    dn = fx_sqrt(d2m)
                    d_lip2 = dn[0] - ((-((-(vp_m * hu)) >> INT_BITS)) + (-((-(vq_m * hv)) >> INT_BITS)))
                    if d_lip2 >= TWO_FX:
                        leaves += 1
                        dc = (d_lip2 * d_lip2) >> INT_BITS
                        if dc < min_d2:
                            min_d2 = dc
                        continue

                    # Centered Taylor-2 direct squared-distance enclosure:
                    # f(s, t) = ||d + s*v - t*w + r||^2 >= (||d + s*v - t*w|| - ||r||)^2
                    # Using exact centered interval box for d + s*v - t*w when Jacobian is tiny,
                    # AND projection onto d_vec / ||d_vec||:
                    dv = pt_dot(dvec, vmv)
                    dw = pt_dot(dvec, wmv)
                    drop_u = -((-(fx_abs_max(dv) * hu)) >> INT_BITS)
                    drop_v = -((-(fx_abs_max(dw) * hv)) >> INT_BITS)
                    num_lo = d2m[0] - drop_u - drop_v
                    if num_lo > 0 and dn[1] > 0:
                        d_proj = (num_lo << INT_BITS) // dn[1]
                        hu2 = -((-(hu * hu)) >> INT_BITS)
                        hv2 = -((-(hv * hv)) >> INT_BITS)
                        rem2 = ((-((-(ap_m * hu2)) >> INT_BITS)) + (-((-(aq_m * hv2)) >> INT_BITS)) + 1) >> 1
                        d_lo = d_proj - rem2
                        if d_lo >= TWO_FX:
                            leaves += 1
                            dc = (d_lo * d_lo) >> INT_BITS
                            if dc < min_d2:
                                min_d2 = dc
                            continue

                    if dep >= 22:
                        fx_fail("STAGE4_BODY", f"body separation failed on {tag} m={m}")
                    if hu >= hv:
                        um = (uu[0] + uu[1]) >> 1
                        ul = (uu[0], um)
                        ur = (um, uu[1])
                        uml = (ul[0] + ul[1]) >> 1
                        umr = (ur[0] + ur[1]) >> 1
                        pl, vl = eng.eval_lab(o1, False, (uml, uml), need_vel=True)
                        pr, vr = eng.eval_lab(o1, False, (umr, umr), need_vel=True)
                        stack.append((ul, vv, pl, vl, qm, wmv, dep + 1))
                        stack.append((ur, vv, pr, vr, qm, wmv, dep + 1))
                    else:
                        vm = (vv[0] + vv[1]) >> 1
                        vl_ = (vv[0], vm)
                        vr_ = (vm, vv[1])
                        vml = (vl_[0] + vl_[1]) >> 1
                        vmr = (vr_[0] + vr_[1]) >> 1
                        ql, wl = eng.eval_lab(o2, is_c1, (vml, vml), need_vel=True)
                        qr, wr = eng.eval_lab(o2, is_c1, (vmr, vmr), need_vel=True)
                        stack.append((uu, vl_, pm, vmv, ql, wl, dep + 1))
                        stack.append((uu, vr_, pm, vmv, qr, wr, dep + 1))

    return {"m_cut": m_cut, "leaves": leaves, "min_d2": min_d2}


# ---------------------------------------------------------------------------
# Stage 5: Unwinding Isotopy & Sheared-Height Monotonicity
# ---------------------------------------------------------------------------

def run_v2_stage5_isotopy(eng, cert):
    # By exact C_2 symmetry gamma(-u) = R_x(pi)*gamma(u), all 5 isotopy quantities are even on [-pi, pi].
    c_shear = fx_rat(int(cert["c_shear_num"]), int(cert["c_shear_den"]))
    alpha_u = fx_inv(eng.lam_h)
    c_ctr = fx_mul(eng.lam, eng.R)
    N_iso = 256
    step = fx_mul(FX_PI, fx_rat(1, N_iso))

    min_x1 = 100 << INT_BITS
    min_x2 = 100 << INT_BITS
    max_r2 = 0
    min_r1 = 100 << INT_BITS
    min_wl = 100 << INT_BITS
    min_dz2 = 100 << INT_BITS
    min_sh1 = 100 << INT_BITS
    min_sh2 = 100 << INT_BITS

    for i in range(N_iso):
        u0 = fx_scale_int(step, i)
        u1 = fx_scale_int(step, i + 1)
        u_iv = (u0[0], u1[1])
        p1, v1 = eng.eval_lab(True, False, u_iv, need_vel=True)
        p2, v2 = eng.eval_lab(False, False, u_iv, need_vel=True)

        def unw(p, v):
            ang = fx_neg(fx_mul(p[2], alpha_u))
            ca, sa = fx_cos_sin(ang)
            xw = fx_sub(fx_mul(ca, p[0]), fx_mul(sa, p[1]))
            yw = fx_add(fx_mul(sa, p[0]), fx_mul(ca, p[1]))
            vyr = fx_add(fx_mul(sa, v[0]), fx_mul(ca, v[1]))
            dyw = fx_sub(vyr, fx_mul(fx_mul(v[2], alpha_u), xw))
            return xw, yw, dyw, v[2]

        x1w, y1w, dy1w, dz1w = unw(p1, v1)
        x2w, y2w, dy2w, dz2w = unw(p2, v2)
        if x1w[0] < min_x1:
            min_x1 = x1w[0]
        if x2w[0] < min_x2:
            min_x2 = x2w[0]
        dx1 = fx_sub(x1w, c_ctr)
        dx2 = fx_sub(x2w, c_ctr)
        r1 = fx_add(fx_sqr(dx1), fx_sqr(y1w))
        r2 = fx_add(fx_sqr(dx2), fx_sqr(y2w))
        if r1[0] < min_r1:
            min_r1 = r1[0]
        if r2[1] > max_r2:
            max_r2 = r2[1]
        cu, su = fx_cos_sin(u_iv)
        wl = fx_sub(fx_mul(dx1, cu), fx_mul(y1w, su))
        if wl[0] < min_wl:
            min_wl = wl[0]
        if dz2w[0] < min_dz2:
            min_dz2 = dz2w[0]
        sh1 = fx_add(dz1w, fx_mul(c_shear, dy1w))
        sh2 = fx_add(dz2w, fx_mul(c_shear, dy2w))
        if sh1[0] < min_sh1:
            min_sh1 = sh1[0]
        if sh2[0] < min_sh2:
            min_sh2 = sh2[0]

    if min_x1 <= fx_rat(4, 5)[1] or min_x2 <= TWO_FX:
        fx_fail("STAGE5_ISOTOPY", "half-space breach")
    if max_r2 >= fx_rat(1, 25)[0] or min_r1 <= fx_rat(81, 25)[1]:
        fx_fail("STAGE5_ISOTOPY", "disjoint annulus breach")
    if min_wl <= fx_rat(3, 2)[1]:
        fx_fail("STAGE5_ISOTOPY", "winding lock breach")
    if min_dz2 <= fx_rat(1, 10)[1]:
        fx_fail("STAGE5_ISOTOPY", "inner z-monotonicity breach")
    if min_sh1 <= 0 or min_sh2 <= 0:
        fx_fail("STAGE5_ISOTOPY", "sheared-height monotonicity breach")
    return {
        "min_x1": min_x1, "min_x2": min_x2, "max_r2": max_r2, "min_r1": min_r1,
        "min_wl": min_wl, "min_dz2": min_dz2, "min_sh1": min_sh1, "min_sh2": min_sh2,
    }


# ---------------------------------------------------------------------------
# Stage 6: Pure-Integer 28-Piece C^{1,1} Cap Closure Verification
# ---------------------------------------------------------------------------

def build_v2_caps(eng, cert):
    rf = fx_rat(int(cert["cap_rf_num"]), int(cert["cap_rf_den"]))
    rt = fx_rat(int(cert["cap_rturn_num"]), int(cert["cap_rturn_den"]))
    bsin = fx_rat(int(cert["cap_bow_sin_num"]), int(cert["cap_bow_sin_den"]))
    zm = fx_rat(int(cert["cap_z_margin_num"]), int(cert["cap_z_margin_den"]))
    zo = fx_rat(int(cert["cap_z_offset_num"]), int(cert["cap_z_offset_den"]))

    if rf[0] <= ONE_FX or rt[0] <= ONE_FX:
        fx_fail("STAGE6_CAP", "cap radii must exceed 1")
    if bsin[0] <= 0 or bsin[1] >= ONE_FX:
        fx_fail("STAGE6_CAP", "invalid cap_bow_sin")
    if zm[0] <= 0 or zo[0] <= TWO_FX:
        fx_fail("STAGE6_CAP", "invalid cap z margins")

    bcos = fx_sqrt(fx_sub(fx_int(1), fx_sqr(bsin)))
    balpha = fx_asin(bsin)

    u0 = (0, 0)
    u_top = fx_scale_int(FX_TWO_PI, eng.N_num)
    p0_ob, v0_ob = eng.eval_lab(True, False, u0, need_vel=True)
    p0_ib, v0_ib = eng.eval_lab(False, False, u0, need_vel=True)
    p0_ot, v0_ot = eng.eval_lab(True, False, u_top, need_vel=True)
    p0_it, v0_it = eng.eval_lab(False, False, u_top, need_vel=True)
    p1_ob, v1_ob = eng.eval_lab(True, True, u0, need_vel=True)
    p1_ib, v1_ib = eng.eval_lab(False, True, u0, need_vel=True)
    p1_ot, v1_ot = eng.eval_lab(True, True, u_top, need_vel=True)
    p1_it, v1_it = eng.eval_lab(False, True, u_top, need_vel=True)

    def unit3(v):
        return pt_scale(fx_inv(fx_sqrt(pt_norm2(v))), v)

    def neg3(v):
        return (fx_neg(v[0]), fx_neg(v[1]), fx_neg(v[2]))

    def mk_fil(p0, v0, up):
        et = (fx_int(0), fx_int(0), fx_int(1 if up else -1))
        tout = unit3(v0)
        if not up:
            tout = neg3(tout)
        th = (tout[0], tout[1], fx_int(0))
        hn = fx_sqrt(pt_norm2(th))
        eh = pt_scale(fx_inv(hn), th)
        tz = tout[2] if up else fx_neg(tout[2])
        if tz[0] <= fx_rat(1, 10)[1]:
            fx_fail("STAGE6_CAP", "fillet tz too small")
        th_f = fx_acos(tz)
        nin = pt_add(pt_scale(fx_neg(tz), eh), pt_scale(hn, et))
        ctr = pt_add(p0, pt_scale(rf, nin))
        pend = pt_add(ctr, pt_scale(rf, eh))
        return {
            "mode": 1, "ctr": ctr, "u": neg3(nin), "v": tout, "r": rf, "th": th_f,
            "p0": p0, "p1": pend, "t0": tout, "t1": et, "L": fx_mul(rf, th_f),
        }

    def mk_seg(pa, pb):
        d = pt_sub(pb, pa)
        L = fx_sqrt(pt_norm2(d))
        if L[0] <= 0:
            fx_fail("STAGE6_CAP", "zero cap segment")
        t = pt_scale(fx_inv(L), d)
        return {"mode": 0, "p0": pa, "p1": pb, "t0": t, "t1": t, "L": L}

    def mk_br(pa, pb, z_dk, up, bsign):
        ev = (fx_int(0), fx_int(0), fx_int(1 if up else -1))
        dxy = (fx_sub(pb[0], pa[0]), fx_sub(pb[1], pa[1]), fx_int(0))
        Lxy = fx_sqrt(pt_norm2(dxy))
        ec = pt_scale(fx_inv(Lxy), dxy)
        ep = (fx_neg(ec[1]), ec[0], fx_int(0))
        zc = fx_sub(z_dk, rt) if up else fx_add(z_dk, rt)
        pa1 = (pa[0], pa[1], zc)
        pb1 = (pb[0], pb[1], zc)
        ql = fx_mul(FX_HALF_PI, rt)
        if bsign == 0:
            ca = pt_add(pa1, pt_scale(rt, ec))
            pa2 = pt_add(ca, pt_scale(rt, ev))
            cb = pt_sub(pb1, pt_scale(rt, ec))
            pb2 = pt_add(cb, pt_scale(rt, ev))
            aa = {"mode": 1, "ctr": ca, "u": neg3(ec), "v": ev, "r": rt, "th": FX_HALF_PI,
                  "p0": pa1, "p1": pa2, "t0": ev, "t1": ec, "L": ql}
            ab = {"mode": 1, "ctr": cb, "u": ev, "v": ec, "r": rt, "th": FX_HALF_PI,
                  "p0": pb2, "p1": pb1, "t0": ec, "t1": neg3(ev), "L": ql}
            return [mk_seg(pa, pa1), aa, mk_seg(pa2, pb2), ab, mk_seg(pb1, pb)]
        bs = bsin if bsign > 0 else fx_neg(bsin)
        eda = pt_add(pt_scale(bcos, ec), pt_scale(bs, ep))
        edb = pt_sub(pt_scale(bcos, ec), pt_scale(bs, ep))
        ca = pt_add(pa1, pt_scale(rt, eda))
        pa2 = pt_add(ca, pt_scale(rt, ev))
        cb = pt_sub(pb1, pt_scale(rt, edb))
        pb2 = pt_add(cb, pt_scale(rt, ev))
        Lmid = fx_sub(Lxy, fx_scale_int(fx_mul(rt, bcos), 2))
        if Lmid[0] <= HALF_FX:
            fx_fail("STAGE6_CAP", "bow bridge Lmid too small")
        Rbow = fx_div(Lmid, fx_scale_int(bsin, 2))
        if Rbow[0] <= ONE_FX:
            fx_fail("STAGE6_CAP", "bow bridge radius <= 1")
        bcs = bcos if bsign > 0 else fx_neg(bcos)
        na = pt_sub(pt_scale(bsin, ec), pt_scale(bcs, ep))
        cbow = pt_add(pa2, pt_scale(Rbow, na))
        thb = fx_scale_int(balpha, 2)
        aa = {"mode": 1, "ctr": ca, "u": neg3(eda), "v": ev, "r": rt, "th": FX_HALF_PI,
              "p0": pa1, "p1": pa2, "t0": ev, "t1": eda, "L": ql}
        am = {"mode": 1, "ctr": cbow, "u": neg3(na), "v": eda, "r": Rbow, "th": thb,
              "p0": pa2, "p1": pb2, "t0": eda, "t1": edb, "L": fx_mul(Rbow, thb)}
        ab = {"mode": 1, "ctr": cb, "u": ev, "v": edb, "r": rt, "th": FX_HALF_PI,
              "p0": pb2, "p1": pb1, "t0": edb, "t1": neg3(ev), "L": ql}
        return [mk_seg(pa, pa1), aa, am, ab, mk_seg(pb1, pb)]

    def flip(pc):
        if pc["mode"] == 0:
            return mk_seg(pc["p1"], pc["p0"])
        ct, st = fx_cos_sin(pc["th"])
        un = pt_add(pt_scale(ct, pc["u"]), pt_scale(st, pc["v"]))
        vn = pt_sub(pt_scale(st, pc["u"]), pt_scale(ct, pc["v"]))
        return {
            "mode": 1, "ctr": pc["ctr"], "u": un, "v": vn, "r": pc["r"], "th": pc["th"],
            "p0": pc["p1"], "p1": pc["p0"], "t0": neg3(pc["t1"]), "t1": neg3(pc["t0"]), "L": pc["L"],
        }

    f0_ob = mk_fil(p0_ob, v0_ob, False)
    f0_ib = mk_fil(p0_ib, v0_ib, False)
    f1_ob = mk_fil(p1_ob, v1_ob, False)
    f1_ib = mk_fil(p1_ib, v1_ib, False)
    f0_ot = mk_fil(p0_ot, v0_ot, True)
    f0_it = mk_fil(p0_it, v0_it, True)
    f1_ot = mk_fil(p1_ot, v1_ot, True)
    f1_it = mk_fil(p1_it, v1_it, True)

    ztb = f1_ot["p1"][2]
    for fx in [f0_ot, f0_it, f1_it]:
        if fx["p1"][2][1] > ztb[1]:
            ztb = fx["p1"][2]
    zt_in = fx_add(fx_add(ztb, zm), rt)
    zt_out = fx_add(zt_in, zo)

    zbb = f0_ob["p1"][2]
    for fx in [f0_ib, f1_ob, f1_ib]:
        if fx["p1"][2][0] < zbb[0]:
            zbb = fx["p1"][2]
    zb_hi = fx_sub(fx_sub(zbb, zm), rt)
    zb_lo = fx_sub(zb_hi, zo)

    return [
        [f0_ot] + mk_br(f0_ot["p1"], f1_ot["p1"], zt_out, True, 0) + [flip(f1_ot)],
        [f1_ob] + mk_br(f1_ob["p1"], f0_ib["p1"], zb_hi, False, -1) + [flip(f0_ib)],
        [f0_it] + mk_br(f0_it["p1"], f1_it["p1"], zt_in, True, 0) + [flip(f1_it)],
        [f1_ib] + mk_br(f1_ib["p1"], f0_ob["p1"], zb_lo, False, +1) + [flip(f0_ob)],
    ]


def eval_v2_cap_pc(pc, s_iv, need_vel=False):
    if pc["mode"] == 0:
        d = pt_sub(pc["p1"], pc["p0"])
        p = pt_add(pc["p0"], pt_scale(s_iv, d))
        return (p, d) if need_vel else p
    ang = fx_mul(s_iv, pc["th"])
    ca, sa = fx_cos_sin(ang)
    p = pt_add(pc["ctr"], pt_scale(pc["r"], pt_add(pt_scale(ca, pc["u"]), pt_scale(sa, pc["v"]))))
    if not need_vel:
        return p
    v = pt_scale(pc["L"], pt_add(pt_scale(fx_neg(sa), pc["u"]), pt_scale(ca, pc["v"])))
    return p, v


def run_v2_stage6_caps(eng, cert, st2):
    chains = build_v2_caps(eng, cert)
    pcs = []
    cap_L = (0, 0)
    tol_j = fx_rat(1, 1000000000)[1]

    for ci, ch in enumerate(chains):
        for k in range(7):
            pc = ch[k]
            if pc["mode"] == 1 and pc["r"][0] <= ONE_FX:
                fx_fail("STAGE6_CAP", "arc radius <= 1")
            cap_L = fx_add(cap_L, pc["L"])
            pcs.append((ci, k, pc))
            if k < 6:
                nx = ch[k + 1]
                if pt_dist2(pc["p1"], nx["p0"])[1] > tol_j or pt_dist2(pc["t1"], nx["t0"])[1] > tol_j:
                    fx_fail("STAGE6_C1", f"junction mismatch {ci}:{k}")

    if cap_L[1] > eng.target_cap_ub[0]:
        fx_fail("STAGE6_LEN", f"cap len {cap_L[1]} > target {eng.target_cap_ub[0]}")

    # Transition-zone clamped unwinding
    alpha_u = fx_inv(eng.lam_h)
    tz_specs = [
        (1, 5, True, False), (1, 6, True, False), (3, 5, True, False), (3, 6, True, False),
        (1, 0, False, False), (1, 1, False, False), (3, 0, False, False), (3, 1, False, False),
        (0, 0, True, True), (0, 1, True, True), (2, 0, True, True), (2, 1, True, True),
        (0, 5, False, True), (0, 6, False, True), (2, 5, False, True), (2, 6, False, True),
    ]
    for ci, ki, is_c0, is_t in tz_specs:
        pc = chains[ci][ki]
        zlo = eng.Z_1[0] if is_t else 0
        zhi = fx_add(eng.Z_1, eng.z2_off)[1] if is_t else eng.z2_off[1]
        NS = 16
        for j in range(NS):
            s_iv = (fx_rat(j, NS)[0], fx_rat(j + 1, NS)[1])
            pos = eval_v2_cap_pc(pc, s_iv)
            cl = pos[2][0] if pos[2][0] >= zlo else zlo
            if cl > zhi:
                cl = zhi
            ch_ = pos[2][1] if pos[2][1] <= zhi else zhi
            if ch_ < zlo:
                ch_ = zlo
            ang = fx_neg(fx_mul((cl, ch_), alpha_u))
            ca, sa = fx_cos_sin(ang)
            xw = fx_sub(fx_mul(ca, pos[0]), fx_mul(sa, pos[1]))
            if is_c0 and xw[0] < TWO_FX:
                fx_fail("STAGE6_TRANS", "Col0 transition xw < 2")
            if (not is_c0) and xw[1] > -TWO_FX:
                fx_fail("STAGE6_TRANS", "Col1 transition xw > -2")

    cum_lo, cum_hi, tot_hi = [], [], []
    for ci in range(4):
        clo = [0]
        chi = [0]
        for k in range(7):
            clo.append(clo[-1] + chains[ci][k]["L"][0])
            chi.append(chi[-1] + chains[ci][k]["L"][1])
        cum_lo.append(clo)
        cum_hi.append(chi)
        tot_hi.append(chi[-1])

    # Cap-cap all 28 x 28
    min_cc = 100 << INT_BITS
    for ia in range(28):
        ca, ka, pca = pcs[ia]
        La = pca["L"][1]
        for ib in range(ia, 28):
            cb, kb, pcb = pcs[ib]
            Lb = pcb["L"][1]
            same_c = (ca == cb)
            stack = [((0, ONE_FX), (0, ONE_FX), 0)]
            while stack:
                sa, sb, dep = stack.pop()
                if same_c:
                    aa0 = cum_lo[ca][ka] + ((sa[0] * pca["L"][0]) >> INT_BITS)
                    aa1 = cum_hi[ca][ka] + (-((-(sa[1] * pca["L"][1])) >> INT_BITS))
                    ab0 = cum_lo[cb][kb] + ((sb[0] * pcb["L"][0]) >> INT_BITS)
                    ab1 = cum_hi[cb][kb] + (-((-(sb[1] * pcb["L"][1])) >> INT_BITS))
                    d1 = ab1 - aa0
                    if d1 < 0:
                        d1 = -d1
                    d2 = aa1 - ab0
                    if d2 < 0:
                        d2 = -d2
                    if (d1 if d1 >= d2 else d2) < FX_PI[0]:
                        continue
                pa = eval_v2_cap_pc(pca, sa)
                pb = eval_v2_cap_pc(pcb, sb)
                d2 = pt_dist2(pa, pb)
                if d2[0] >= FOUR_FX:
                    if d2[0] < min_cc:
                        min_cc = d2[0]
                    continue
                if dep >= 16:
                    fx_fail("STAGE6_CC", f"cap-cap failed ({ca},{ka}) vs ({cb},{kb})")
                wa = ((sa[1] - sa[0]) * La) >> INT_BITS
                wb = ((sb[1] - sb[0]) * Lb) >> INT_BITS
                if wa >= wb:
                    sm = (sa[0] + sa[1]) >> 1
                    stack.append(((sa[0], sm), sb, dep + 1))
                    stack.append(((sm, sa[1]), sb, dep + 1))
                else:
                    sm = (sb[0] + sb[1]) >> 1
                    stack.append((sa, (sb[0], sm), dep + 1))
                    stack.append((sa, (sm, sb[1]), dep + 1))

    # Cap-body + far-z cutoff
    ch_ends = [
        (("top", True, False), ("top", True, True)),
        (("bot", True, True), ("bot", False, False)),
        (("top", False, False), ("top", False, True)),
        (("bot", False, True), ("bot", True, False)),
    ]
    bot_zmax = eng.z2_off[1] + HALF_FX
    m_cap = 1
    while m_cap * eng.step_z[0] - eng.z_osc_ub <= bot_zmax + TWO_FX:
        m_cap += 1
    if eng.Z_1[0] <= (2 * m_cap + 4) * eng.step_z[1]:
        fx_fail("STAGE6_FARZ", "Z_1 too small for cap separation")

    u_top_full = fx_scale_int(FX_TWO_PI, eng.N_num)
    min_cb = 100 << INT_BITS
    N_cb = 16
    du_c = fx_mul(FX_TWO_PI, fx_rat(1, N_cb))

    body_cache = {}
    for is_t, etag in [(False, "bot"), (True, "top")]:
        for is_o in [True, False]:
            for is_c1 in [False, True]:
                cells = []
                for m in range(m_cap):
                    ub = fx_scale_int(FX_TWO_PI, m) if not is_t else fx_sub(u_top_full, fx_scale_int(FX_TWO_PI, m + 1))
                    for jj in range(N_cb):
                        u_iv = fx_add(ub, (fx_scale_int(du_c, jj)[0], fx_scale_int(du_c, jj + 1)[1]))
                        pb_iv, _ = eng.eval_lab(is_o, is_c1, u_iv, need_vel=False)
                        cells.append((m, u_iv, pb_iv))
                body_cache[(etag, is_o, is_c1)] = cells

    cap_bbox = [eval_v2_cap_pc(pcs[ia][2], (0, ONE_FX)) for ia in range(28)]

    for ia in range(28):
        ca, ka, pca = pcs[ia]
        is_t = (ca in (0, 2))
        etag = "top" if is_t else "bot"
        La = pca["L"][1]
        pa_full = cap_bbox[ia]
        for is_o in [True, False]:
            si = 0 if is_o else 1
            vmx = st2["vmax"][si]
            for is_c1 in [False, True]:
                bk = (etag, is_o, is_c1)
                js = (bk == ch_ends[ca][0])
                je = (bk == ch_ends[ca][1])
                for m, u_iv, pb_iv in body_cache[bk]:
                    d2_c = pt_dist2(pa_full, pb_iv)
                    if d2_c[0] >= FOUR_FX:
                        if d2_c[0] < min_cb:
                            min_cb = d2_c[0]
                        continue
                    stack = [((0, ONE_FX), u_iv, 0)]
                    while stack:
                        sa, uu, dep = stack.pop()
                        if js or je:
                            bu = uu[1] if not is_t else (u_top_full[1] - uu[0])
                            b_arc = -((-(bu * vmx)) >> INT_BITS)
                            skip = False
                            if js:
                                c_arc = cum_hi[ca][ka] + (-((-(sa[1] * pca["L"][1])) >> INT_BITS))
                                if c_arc + b_arc < FX_PI[0]:
                                    skip = True
                            if je:
                                c_arc = tot_hi[ca] - (cum_lo[ca][ka] + ((sa[0] * pca["L"][0]) >> INT_BITS))
                                if c_arc + b_arc < FX_PI[0]:
                                    skip = True
                            if skip:
                                continue
                        pa = eval_v2_cap_pc(pca, sa)
                        pb, _ = eng.eval_lab(is_o, is_c1, uu, need_vel=False)
                        d2 = pt_dist2(pa, pb)
                        if d2[0] >= FOUR_FX:
                            if d2[0] < min_cb:
                                min_cb = d2[0]
                            continue
                        sm_pt = (sa[0] + sa[1]) >> 1
                        um_pt = (uu[0] + uu[1]) >> 1
                        hs_r = ((sa[1] - sa[0]) >> 1) + 1
                        hu_r = ((uu[1] - uu[0]) >> 1) + 1
                        pam, vam = eval_v2_cap_pc(pca, (sm_pt, sm_pt), need_vel=True)
                        pbm, vbm = eng.eval_lab(is_o, is_c1, (um_pt, um_pt), need_vel=True)
                        dvec = pt_sub(pam, pbm)
                        d2m = pt_norm2(dvec)
                        dn = fx_sqrt(d2m)
                        dv = pt_dot(dvec, vam)
                        dw = pt_dot(dvec, vbm)
                        drop_s = -((-(fx_abs_max(dv) * hs_r)) >> INT_BITS)
                        drop_u = -((-(fx_abs_max(dw) * hu_r)) >> INT_BITS)
                        num_lo = d2m[0] - drop_s - drop_u
                        if num_lo > 0 and dn[1] > 0:
                            d_proj = (num_lo << INT_BITS) // dn[1]
                            a_cap = 0 if pca["mode"] == 0 else (-((-(pca["L"][1] * pca["th"][1])) >> INT_BITS))
                            hs2 = -((-(hs_r * hs_r)) >> INT_BITS)
                            hu2 = -((-(hu_r * hu_r)) >> INT_BITS)
                            rem2 = ((-((-(a_cap * hs2)) >> INT_BITS)) + (-((-(st2["amax"][si] * hu2)) >> INT_BITS)) + 1) >> 1
                            d_lo = d_proj - rem2
                            if d_lo >= TWO_FX:
                                dc = (d_lo * d_lo) >> INT_BITS
                                if dc < min_cb:
                                    min_cb = dc
                                continue
                        if dep >= 22:
                            fx_fail("STAGE6_CB", f"cap-body failed ({ca},{ka}) vs {bk}")
                        ws = ((sa[1] - sa[0]) * La) >> INT_BITS
                        wu = ((uu[1] - uu[0]) * vmx) >> INT_BITS
                        if ws >= wu:
                            sm = (sa[0] + sa[1]) >> 1
                            stack.append(((sa[0], sm), uu, dep + 1))
                            stack.append(((sm, sa[1]), uu, dep + 1))
                        else:
                            um = (uu[0] + uu[1]) >> 1
                            stack.append((sa, (uu[0], um), dep + 1))
                            stack.append((sa, (um, uu[1]), dep + 1))

    return {"cap_L": cap_L, "m_cap": m_cap, "min_cc": min_cc, "min_cb": min_cb}


def fx_fmt(val_fx, digits=7):
    scale = 10 ** digits
    neg = val_fx < 0
    av = -val_fx if neg else val_fx
    v = (av * scale) >> INT_BITS
    ip = v // scale
    fp = v % scale
    return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"


def verify_v2_certificate(cert, run_positive_control=True):
    t0 = time.monotonic_ns()
    ctrl_L = run_v2_positive_control() if run_positive_control else None
    eng = IntHelixEngine(cert)
    st2 = run_v2_stage2(eng)
    st34 = run_v2_stage34_body(eng, st2)
    st5 = run_v2_stage5_isotopy(eng, cert)
    st6 = run_v2_stage6_caps(eng, cert, st2)
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    return {
        "ctrl_L": ctrl_L,
        "L_pc": st2["L_pc"],
        "k2_hi": st2["k2_hi"],
        "m_cut": st34["m_cut"],
        "body_leaves": st34["leaves"],
        "min_body_d2": st34["min_d2"],
        "isotopy": st5,
        "caps": st6,
        "elapsed_ms": elapsed_ms,
    }


def main():
    cert_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "c22b_certificate.json"
    )
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    res = verify_v2_certificate(cert, run_positive_control=True)
    print("V2_PASS (Pure-Integer 2^64 Fixed-Point Interval Verifier)")
    print(f"  Stage 0 [Claude2026] ctrl L/c in [{fx_fmt(res['ctrl_L'][0])}, {fx_fmt(res['ctrl_L'][1])}]")
    print(f"  Stage 1 Schema: N={cert['N_num']}/{cert['N_den']}, K={len(cert['bOut_nums'])}, T(2, {4*int(cert['N_num'])}n+1)")
    print(f"  Stage 2 L/c in [{fx_fmt(res['L_pc'][0])}, {fx_fmt(res['L_pc'][1])}] <= {cert['target_ub_num']}/{cert['target_ub_den']}")
    print(f"          max kappa^2 <= ({fx_fmt(res['k2_hi'][0], 5)}, {fx_fmt(res['k2_hi'][1], 5)}) < 1")
    print(f"  Stage 3-4 Body sep: m_cut={res['m_cut']}, leaves={res['body_leaves']}, min cert d^2 >= {fx_fmt(res['min_body_d2'], 6)}")
    iso = res["isotopy"]
    print(f"  Stage 5 Isotopy: min_x1>={fx_fmt(iso['min_x1'],4)}, r2^2<={fx_fmt(iso['max_r2'],4)}, r1^2>={fx_fmt(iso['min_r1'],4)}, "
          f"wlock>={fx_fmt(iso['min_wl'],4)}, sh>=({fx_fmt(iso['min_sh1'],4)},{fx_fmt(iso['min_sh2'],4)})")
    caps = res["caps"]
    print(f"  Stage 6 Caps (28 pcs): len in [{fx_fmt(caps['cap_L'][0],4)}, {fx_fmt(caps['cap_L'][1],4)}] <= {cert['target_cap_len_ub_num']}, "
          f"min_cc_d2>={fx_fmt(caps['min_cc'],5)}, min_cb_d2>={fx_fmt(caps['min_cb'],5)}, m_cap={caps['m_cap']}")
    print(f"  Elapsed: {res['elapsed_ms']} ms")


if __name__ == "__main__":
    main()
