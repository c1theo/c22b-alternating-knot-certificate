#!/usr/bin/env python3
"""
Verifier V1 (Exact fractions.Fraction Interval Arithmetic) for C_22b:
Tight Alternating Knot Constant upper bound C_22b <= 696197 / 100000 = 6.96197.

Algorithmic architecture (independent of Verifier V2):
  - Exact fractions.Fraction outward-rounded dyadic intervals (2^56 bracket scale).
  - Zero float literals, zero float() calls, zero ast.Div (/), zero assert statements.
  - Pure Python 3 stdlib only (fractions, json, os, sys, time).
  - Machin-formula pi + range-reduced Taylor-11 sin/cos intervals.
  - Direct lab-frame midpoint-Taylor-2 quadrature for body length and curvature.
  - Adaptive 2D Taylor-1 quadratic-form branch-and-bound for body-body separation.
  - Complete unwinding ambient isotopy, sheared-height monotonicity, and 28-piece
    C^{1,1} cap closure (with exact (3,4,5)-Pythagorean horizontal bow bridges).
  - Includes built-in prior-record positive control ([Claude2026] double-helix limit).
"""

from fractions import Fraction
import json
import os
import sys
import time

FBITS = 56
FSCALE = 1 << FBITS
FZERO = Fraction(0, 1)
FONE = Fraction(1, 1)
FTWO = Fraction(2, 1)
FFOUR = Fraction(4, 1)


def fr_fail(stage, msg):
    raise ValueError(f"[V1:{stage}] {msg}")


def fr_gcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b != 0:
        a, b = b, a % b
    return a


def fr_isqrt(n):
    if n < 0:
        fr_fail("ARITH", "fr_isqrt negative input")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            if x * x > n or (x + 1) * (x + 1) <= n:
                fr_fail("ARITH", "fr_isqrt postcondition failed")
            return x
        x = y


def fr_floor(x):
    return Fraction((x.numerator << FBITS) // x.denominator, FSCALE)


def fr_ceil(x):
    return Fraction(-(((-x.numerator) << FBITS) // x.denominator), FSCALE)


def fr_tight(iv):
    return (fr_floor(iv[0]), fr_ceil(iv[1]))


def fr_int(n):
    v = Fraction(n, 1)
    return (v, v)


def fr_rat(p, q):
    if q <= 0:
        fr_fail("ARITH", "non-positive denominator")
    v = Fraction(p, q)
    return (fr_floor(v), fr_ceil(v))


def fr_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def fr_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def fr_neg(a):
    return (-a[1], -a[0])


def fr_mul_int(a, k):
    if k >= 0:
        return (a[0] * k, a[1] * k)
    return (a[1] * k, a[0] * k)


def fr_mul_pair_lo(x, y):
    num = x.numerator * y.numerator
    den = x.denominator * y.denominator
    return Fraction((num << FBITS) // den, FSCALE)


def fr_mul_pair_hi(x, y):
    num = x.numerator * y.numerator
    den = x.denominator * y.denominator
    return Fraction(-(((-num) << FBITS) // den), FSCALE)


def fr_mul(a, b):
    a0, a1 = a
    b0, b1 = b
    if a0 >= FZERO:
        if b0 >= FZERO:
            return (fr_mul_pair_lo(a0, b0), fr_mul_pair_hi(a1, b1))
        if b1 <= FZERO:
            return (fr_mul_pair_lo(a1, b0), fr_mul_pair_hi(a0, b1))
        return (fr_mul_pair_lo(a1, b0), fr_mul_pair_hi(a1, b1))
    if a1 <= FZERO:
        if b0 >= FZERO:
            return (fr_mul_pair_lo(a0, b1), fr_mul_pair_hi(a1, b0))
        if b1 <= FZERO:
            return (fr_mul_pair_lo(a1, b1), fr_mul_pair_hi(a0, b0))
        return (fr_mul_pair_lo(a0, b1), fr_mul_pair_hi(a0, b0))
    if b0 >= FZERO:
        return (fr_mul_pair_lo(a0, b1), fr_mul_pair_hi(a1, b1))
    if b1 <= FZERO:
        return (fr_mul_pair_lo(a1, b0), fr_mul_pair_hi(a0, b0))
    l1 = fr_mul_pair_lo(a0, b1)
    l2 = fr_mul_pair_lo(a1, b0)
    h1 = fr_mul_pair_hi(a0, b0)
    h2 = fr_mul_pair_hi(a1, b1)
    return (l1 if l1 <= l2 else l2, h1 if h1 >= h2 else h2)


def fr_sqr(a):
    if a[0] >= FZERO:
        return (fr_mul_pair_lo(a[0], a[0]), fr_mul_pair_hi(a[1], a[1]))
    if a[1] <= FZERO:
        return (fr_mul_pair_lo(a[1], a[1]), fr_mul_pair_hi(a[0], a[0]))
    m = -a[0] if -a[0] > a[1] else a[1]
    return (FZERO, fr_mul_pair_hi(m, m))


def fr_inv(a):
    if a[0] <= FZERO <= a[1]:
        fr_fail("ARITH", "fr_inv interval contains zero")
    lo = Fraction(a[1].denominator, a[1].numerator)
    hi = Fraction(a[0].denominator, a[0].numerator)
    return (fr_floor(lo), fr_ceil(hi))


def fr_div(a, b):
    return fr_mul(a, fr_inv(b))


def fr_sqrt_frac_lo(x):
    if x < FZERO:
        fr_fail("ARITH", "fr_sqrt_frac_lo negative")
    if x == FZERO:
        return FZERO
    # floor(sqrt(p/q) * FSCALE) = isqrt( (p * FSCALE^2) // q )
    num = (x.numerator << (2 * FBITS)) // x.denominator
    return Fraction(fr_isqrt(num), FSCALE)


def fr_sqrt_frac_hi(x):
    if x < FZERO:
        fr_fail("ARITH", "fr_sqrt_frac_hi negative")
    if x == FZERO:
        return FZERO
    # ceil(sqrt(p/q) * FSCALE)
    num = -(((-x.numerator) << (2 * FBITS)) // x.denominator)
    r = fr_isqrt(num)
    if r * r * x.denominator < (x.numerator << (2 * FBITS)):
        r += 1
    return Fraction(r, FSCALE)


def fr_sqrt(a):
    if a[0] < FZERO:
        fr_fail("ARITH", "fr_sqrt interval below zero")
    return (fr_sqrt_frac_lo(a[0]), fr_sqrt_frac_hi(a[1]))


def fr_abs_hi(a):
    m0 = -a[0] if a[0] < FZERO else a[0]
    m1 = -a[1] if a[1] < FZERO else a[1]
    return m0 if m0 >= m1 else m1


def fr_hull(a, b):
    return (a[0] if a[0] <= b[0] else b[0], a[1] if a[1] >= b[1] else b[1])


# ---------------------------------------------------------------------------
# Machin-formula pi and Taylor-11 sin/cos/atan in exact Fraction intervals
# ---------------------------------------------------------------------------

def fr_atan_unit_recip(m, terms=32):
    # Alternating series for atan(1/m) = sum_{k=0}^{terms-1} (-1)^k / ((2k+1) * m^(2k+1))
    s = FZERO
    p = m
    m2 = m * m
    for k in range(terms):
        term = Fraction(1, (2 * k + 1) * p)
        if k % 2 == 0:
            s += term
        else:
            s -= term
        p *= m2
    rem = Fraction(1, (2 * terms + 1) * p)
    if terms % 2 == 0:
        return (fr_floor(s), fr_ceil(s + rem))
    return (fr_floor(s - rem), fr_ceil(s))


def fr_make_pi():
    a5 = fr_atan_unit_recip(5, 36)
    a239 = fr_atan_unit_recip(239, 14)
    # pi = 16*atan(1/5) - 4*atan(1/239)
    return fr_tight(fr_sub(fr_mul_int(a5, 16), fr_mul_int(a239, 4)))


FR_PI = fr_make_pi()
FR_TWO_PI = fr_mul_int(FR_PI, 2)
FR_HALF_PI = fr_tight(fr_mul(FR_PI, (Fraction(1, 2), Fraction(1, 2))))
FR_QTR_PI = fr_tight(fr_mul(FR_PI, (Fraction(1, 4), Fraction(1, 4))))

# Precompute factorials and reciprocal intervals for Taylor sin/cos on [-pi/4, pi/4]
_FACTS = [1]
for _i in range(1, 24):
    _FACTS.append(_FACTS[-1] * _i)
_INV_FACT_EVEN = [fr_rat(1, _FACTS[2 * _k]) for _k in range(10)]
_INV_FACT_ODD = [fr_rat(1, _FACTS[2 * _k + 1]) for _k in range(10)]
_HALF = Fraction(1, 2)


def fr_sin_cos_point_small(x):
    # Exact point x (Fraction) with |x| <= 1: outward-rounded dyadic Taylor-18 (keeps denominators <= 2^56!)
    x_iv = (fr_floor(x), fr_ceil(x))
    x2_iv = fr_sqr(x_iv)
    c_iv = fr_int(1)
    xp = fr_int(1)
    for k in range(1, 9):
        xp = fr_mul(xp, x2_iv)
        t = fr_mul(xp, _INV_FACT_EVEN[k])
        if k % 2 == 0:
            c_iv = fr_add(c_iv, t)
        else:
            c_iv = fr_sub(c_iv, t)
    xp_rem = fr_mul(xp, x2_iv)
    c_rem = fr_ceil(fr_abs_hi(xp_rem) * Fraction(1, _FACTS[18]))
    c_iv = (fr_floor(c_iv[0] - c_rem), fr_ceil(c_iv[1] + c_rem))

    s_iv = x_iv
    yp = x_iv
    for k in range(1, 9):
        yp = fr_mul(yp, x2_iv)
        t = fr_mul(yp, _INV_FACT_ODD[k])
        if k % 2 == 0:
            s_iv = fr_add(s_iv, t)
        else:
            s_iv = fr_sub(s_iv, t)
    yp_rem = fr_mul(yp, x2_iv)
    s_rem = fr_ceil(fr_abs_hi(yp_rem) * Fraction(1, _FACTS[19]))
    s_iv = (fr_floor(s_iv[0] - s_rem), fr_ceil(s_iv[1] + s_rem))
    return c_iv, s_iv


def fr_cos_sin_point(x):
    # Reduce exact point Fraction x by nearest multiple of pi/2
    # q = round(x / (pi/2)) using midpoint of FR_HALF_PI
    hp_mid = (FR_HALF_PI[0] + FR_HALF_PI[1]) * Fraction(1, 2)
    # integer quotient nearest to x / hp_mid
    num = x.numerator * hp_mid.denominator
    den = x.denominator * hp_mid.numerator
    if num >= 0:
        q = (2 * num + den) // (2 * den)
    else:
        q = -((-2 * num + den) // (2 * den))
    # r_iv = x - q * FR_HALF_PI
    r_iv = fr_sub((x, x), fr_mul_int(FR_HALF_PI, q))
    # Evaluate at midpoint of r_iv and propagate radius via |sin'|, |cos'| <= 1
    r_mid = (r_iv[0] + r_iv[1]) * Fraction(1, 2)
    r_rad = (r_iv[1] - r_iv[0]) * Fraction(1, 2)
    c0, s0 = fr_sin_cos_point_small(r_mid)
    c_iv = (fr_floor(c0[0] - r_rad), fr_ceil(c0[1] + r_rad))
    s_iv = (fr_floor(s0[0] - r_rad), fr_ceil(s0[1] + r_rad))
    m = q % 4
    if m == 0:
        return c_iv, s_iv
    if m == 1:
        return fr_neg(s_iv), c_iv
    if m == 2:
        return fr_neg(c_iv), fr_neg(s_iv)
    return s_iv, fr_neg(c_iv)


def fr_cos_sin(iv):
    # Tight interval enclosure for cos(iv), sin(iv) via midpoint + Lipschitz + monotonicity check!
    mid = (iv[0] + iv[1]) * Fraction(1, 2)
    rad = (iv[1] - iv[0]) * Fraction(1, 2)
    if rad >= FR_PI[0]:
        return ((-FONE, FONE), (-FONE, FONE))
    cm, sm = fr_cos_sin_point(mid)
    if rad == FZERO:
        return cm, sm
    # Taylor-2 on [mid-rad, mid+rad]:
    # cos(mid+t) = cos(mid) - t*sin(mid) - (t^2/2)*cos(xi), |cos(xi)| <= 1
    # sin(mid+t) = sin(mid) + t*cos(mid) - (t^2/2)*sin(xi), |sin(xi)| <= 1
    t_iv = (-rad, rad)
    rem = fr_ceil(rad * rad * Fraction(1, 2))
    c_lin = fr_sub(cm, fr_mul(t_iv, sm))
    s_lin = fr_add(sm, fr_mul(t_iv, cm))
    c_lo = c_lin[0] - rem
    c_hi = c_lin[1] + rem
    s_lo = s_lin[0] - rem
    s_hi = s_lin[1] + rem
    if c_lo < -FONE:
        c_lo = -FONE
    if c_hi > FONE:
        c_hi = FONE
    if s_lo < -FONE:
        s_lo = -FONE
    if s_hi > FONE:
        s_hi = FONE
    return ((fr_floor(c_lo), fr_ceil(c_hi)), (fr_floor(s_lo), fr_ceil(s_hi)))


def fr_asin_iv(x_iv):
    # Enclosure for asin(x) for x in [0, 0.99] via Newton / bisection on sin(t) = x!
    if x_iv[0] < FZERO or x_iv[1] >= FONE:
        fr_fail("ARITH", "fr_asin_iv out of [0, 1)")
    # Bisect lo so sin(lo)_hi <= x_iv[0] and hi so sin(hi)_lo >= x_iv[1]
    a_lo = FZERO
    a_hi = FR_HALF_PI[1]
    for _ in range(56):
        m = (a_lo + a_hi) * Fraction(1, 2)
        _, sm = fr_cos_sin_point(m)
        if sm[1] <= x_iv[0]:
            a_lo = m
        else:
            a_hi = m
    b_lo = a_lo
    b_hi = FR_HALF_PI[1]
    for _ in range(56):
        m = (b_lo + b_hi) * Fraction(1, 2)
        _, sm = fr_cos_sin_point(m)
        if sm[0] >= x_iv[1]:
            b_hi = m
        else:
            b_lo = m
    return (fr_floor(a_lo), fr_ceil(b_hi))


def fr_acos_iv(x_iv):
    # acos(x) = pi/2 - asin(x) for x in [0, 1)
    return fr_sub(FR_HALF_PI, fr_asin_iv(x_iv))


# 3D vector helpers on Fraction intervals
def v3_add(a, b):
    return (fr_add(a[0], b[0]), fr_add(a[1], b[1]), fr_add(a[2], b[2]))


def v3_sub(a, b):
    return (fr_sub(a[0], b[0]), fr_sub(a[1], b[1]), fr_sub(a[2], b[2]))


def v3_scale(s, a):
    return (fr_mul(s, a[0]), fr_mul(s, a[1]), fr_mul(s, a[2]))


def v3_dot(a, b):
    return fr_add(fr_add(fr_mul(a[0], b[0]), fr_mul(a[1], b[1])), fr_mul(a[2], b[2]))


def v3_norm2(a):
    return fr_add(fr_add(fr_sqr(a[0]), fr_sqr(a[1])), fr_sqr(a[2]))


def v3_cross(a, b):
    return (
        fr_sub(fr_mul(a[1], b[2]), fr_mul(a[2], b[1])),
        fr_sub(fr_mul(a[2], b[0]), fr_mul(a[0], b[2])),
        fr_sub(fr_mul(a[0], b[1]), fr_mul(a[1], b[0])),
    )


def v3_dist2(a, b):
    return v3_norm2(v3_sub(a, b))


# ---------------------------------------------------------------------------
# Stage 0: Prior-Record Positive Control ([Claude2026] unequal double helix)
# ---------------------------------------------------------------------------

def verify_v1_positive_control():
    # [Claude2026]: a1 = 1.934060, a2 = 0.075486, b = 0.322721
    # Per-crossing length = pi * (sqrt(a1^2 + b^2) + sqrt(a2^2 + b^2)) = 7.20126099...
    a1 = fr_rat(1934060, 1000000)
    a2 = fr_rat(75486, 1000000)
    b = fr_rat(322721, 1000000)
    s1 = fr_sqrt(fr_add(fr_sqr(a1), fr_sqr(b)))
    s2 = fr_sqrt(fr_add(fr_sqr(a2), fr_sqr(b)))
    L_pc = fr_mul(FR_PI, fr_add(s1, s2))
    # Curvature of helix (a, b): k = a / (a^2 + b^2) <= 1
    k1 = fr_div(a1, fr_add(fr_sqr(a1), fr_sqr(b)))
    k2 = fr_div(a2, fr_add(fr_sqr(a2), fr_sqr(b)))
    # Radial separation at same height: (a1 + a2)^2 >= 4
    sep_sq = fr_sqr(fr_add(a1, a2))
    # Vertical pitch separation on outer strand: (2*pi*b)^2 >= 4
    pitch_sq = fr_sqr(fr_mul(FR_TWO_PI, b))
    if not (Fraction(7201258, 1000000) <= L_pc[0] and L_pc[1] <= Fraction(7201259, 1000000)):
        fr_fail("STAGE0_CTRL", f"Claude2026 L/c out of range: {L_pc}")
    if k1[1] > FONE or k2[1] > FONE:
        fr_fail("STAGE0_CTRL", f"Claude2026 curvature > 1: {k1}, {k2}")
    if sep_sq[0] < FFOUR or pitch_sq[0] < FFOUR:
        fr_fail("STAGE0_CTRL", f"Claude2026 separation < 4: {sep_sq}, {pitch_sq}")
    return L_pc


# ---------------------------------------------------------------------------
# Superhelix Model (Exact Fraction Intervals, Lab-Frame Evaluation)
# ---------------------------------------------------------------------------

class RatSuperhelix:
    def __init__(self, cert):
        if cert.get("schema") != "c22b_superhelix_n46_3_k24_exact_v1":
            fr_fail("STAGE1_SCHEMA", "unexpected schema")
        self.N_num = int(cert["N_num"])
        self.N_den = int(cert["N_den"])
        if self.N_num <= self.N_den or self.N_den <= 0:
            fr_fail("STAGE1_SCHEMA", "invalid N_num/N_den")
        if fr_gcd(self.N_num, self.N_den) != 1:
            fr_fail("STAGE1_SCHEMA", "N_num and N_den must be coprime")
        if int(cert["phi_over_pi"]) != 1:
            fr_fail("STAGE1_SCHEMA", "phi_over_pi must be 1")
        D = int(cert["D"])
        if D <= 0:
            fr_fail("STAGE1_SCHEMA", "D must be positive")
        R_num = int(cert["R_num"])
        beff_num = int(cert["beff_num"])
        lam_num = int(cert["lam_num"])
        if R_num <= 0 or beff_num <= 0 or lam_num <= 0:
            fr_fail("STAGE1_SCHEMA", "R, beff, lam must be positive")

        self.R = fr_rat(R_num, D)
        self.beff = fr_rat(beff_num, D)
        self.lam = fr_rat(lam_num, D)
        self.N_iv = fr_rat(self.N_num, self.N_den)
        self.invN = fr_rat(self.N_den, self.N_num)
        self.invN2 = fr_rat(self.N_den * self.N_den, self.N_num * self.N_num)
        self.invN3 = fr_rat(self.N_den * self.N_den * self.N_den, self.N_num * self.N_num * self.N_num)

        self.aOut = [fr_rat(int(x), D) for x in cert["aOut_nums"]]
        self.bOut = [fr_rat(int(x), D) for x in cert["bOut_nums"]]
        self.tOut = [fr_rat(int(x), D) for x in cert["tOut_nums"]]
        self.aIn = [fr_rat(int(x), D) for x in cert["aIn_nums"]]
        self.bIn = [fr_rat(int(x), D) for x in cert["bIn_nums"]]
        self.tIn = [fr_rat(int(x), D) for x in cert["tIn_nums"]]
        self.K = len(self.bOut)
        if (
            self.K < 1
            or len(self.aOut) != self.K + 1
            or len(self.tOut) != self.K
            or len(self.aIn) != self.K + 1
            or len(self.bIn) != self.K
            or len(self.tIn) != self.K
        ):
            fr_fail("STAGE1_SCHEMA", "Fourier harmonic list lengths inconsistent")

        # h = N * beff, H = sqrt(R^2 + h^2)
        self.h = fr_mul(self.N_iv, self.beff)
        self.H = fr_sqrt(fr_add(fr_sqr(self.R), fr_sqr(self.h)))
        self.Rs = fr_div(self.R, self.H)
        self.hs = fr_div(self.h, self.H)
        self.lam_h = fr_mul(self.lam, self.h)
        self.lam_beff = fr_mul(self.lam, self.beff)

        # Single 2*pi period step and n=1 block height Z_1 = 2*pi * N_den * lam * h
        self.step_z = fr_mul(FR_TWO_PI, self.lam_beff)
        self.Z_1 = fr_mul_int(fr_mul(FR_TWO_PI, self.lam_h), self.N_den)

        # Rigid half-pitch screw isometry S_pi: CCW rotation by pi + pi/N, z-shift by lam*pi*beff
        self.ang2 = fr_add(FR_PI, fr_mul(FR_PI, self.invN))
        self.ca2, self.sa2 = fr_cos_sin(self.ang2)
        self.z2_off = fr_mul(FR_PI, self.lam_beff)

        # Crossing number family: c_n = 4 * N_num * n + 1 (odd >= 3 for all n >= 1)
        self.cross_per_block = 4 * self.N_num
        if (self.cross_per_block + 1) % 2 != 1 or (self.cross_per_block + 1) < 3:
            fr_fail("STAGE1_SCHEMA", "crossing number c_1 must be odd >= 3")

        self.target_ub = fr_rat(int(cert["target_ub_num"]), int(cert["target_ub_den"]))
        self.target_cap_ub = fr_rat(int(cert["target_cap_len_ub_num"]), int(cert["target_cap_len_ub_den"]))
        if self.target_ub[0] <= FZERO or self.target_cap_ub[0] <= FZERO:
            fr_fail("STAGE1_SCHEMA", "targets must be positive")

        # Precompute exact global Fourier coefficient norm bounds for fast analytic envelopes
        self.z_osc_ub = self._compute_z_osc_ub()
        self._pt1_cache = {}

    def _compute_z_osc_ub(self):
        # Upper bound on |lam * (hs*fT(u) + Rs*fB(u))| across both strands
        best = FZERO
        for bC, tC in [(self.bOut, self.tOut), (self.bIn, self.tIn)]:
            s = FZERO
            for k in range(self.K):
                s += fr_abs_hi(bC[k]) * self.Rs[1] + fr_abs_hi(tC[k]) * self.hs[1]
            v = fr_ceil(s * self.lam[1])
            if v > best:
                best = v
        return best

    def eval_fourier(self, is_outer, u_iv, order=2):
        aC = self.aOut if is_outer else self.aIn
        bC = self.bOut if is_outer else self.bIn
        tC = self.tOut if is_outer else self.tIn
        fA = aC[0]
        dfA = fr_int(0)
        d2fA = fr_int(0)
        d3fA = fr_int(0)
        fB = fr_int(0)
        dfB = fr_int(0)
        d2fB = fr_int(0)
        d3fB = fr_int(0)
        fT = fr_int(0)
        dfT = fr_int(0)
        d2fT = fr_int(0)
        d3fT = fr_int(0)

        u_mid = (u_iv[0] + u_iv[1]) * _HALF
        u_rad = (u_iv[1] - u_iv[0]) * _HALF
        c1_m, s1_m = fr_cos_sin_point(u_mid)
        ck_m, sk_m = c1_m, s1_m
        for k in range(1, self.K + 1):
            if k > 1:
                ck_new = fr_sub(fr_mul(ck_m, c1_m), fr_mul(sk_m, s1_m))
                sk_new = fr_add(fr_mul(sk_m, c1_m), fr_mul(ck_m, s1_m))
                ck_m, sk_m = ck_new, sk_new
            if u_rad == FZERO:
                ck, sk = ck_m, sk_m
            else:
                kr = u_rad * k
                if kr >= FR_PI[0]:
                    ck = (-FONE, FONE)
                    sk = (-FONE, FONE)
                else:
                    t_iv = (-kr, kr)
                    rem = fr_ceil(kr * kr * _HALF)
                    c_lin = fr_sub(ck_m, fr_mul(t_iv, sk_m))
                    s_lin = fr_add(sk_m, fr_mul(t_iv, ck_m))
                    c_lo = c_lin[0] - rem
                    c_hi = c_lin[1] + rem
                    s_lo = s_lin[0] - rem
                    s_hi = s_lin[1] + rem
                    if c_lo < -FONE:
                        c_lo = -FONE
                    if c_hi > FONE:
                        c_hi = FONE
                    if s_lo < -FONE:
                        s_lo = -FONE
                    if s_hi > FONE:
                        s_hi = FONE
                    ck = (fr_floor(c_lo), fr_ceil(c_hi))
                    sk = (fr_floor(s_lo), fr_ceil(s_hi))
            ak = aC[k]
            bk = bC[k - 1]
            tk = tC[k - 1]
            ac = fr_mul(ak, ck)
            bs = fr_mul(bk, sk)
            ts = fr_mul(tk, sk)
            fA = fr_add(fA, ac)
            fB = fr_add(fB, bs)
            fT = fr_add(fT, ts)
            if order >= 1:
                as_ = fr_mul(ak, sk)
                bc = fr_mul(bk, ck)
                tc = fr_mul(tk, ck)
                dfA = fr_sub(dfA, fr_mul_int(as_, k))
                dfB = fr_add(dfB, fr_mul_int(bc, k))
                dfT = fr_add(dfT, fr_mul_int(tc, k))
                if order >= 2:
                    k2 = k * k
                    d2fA = fr_sub(d2fA, fr_mul_int(ac, k2))
                    d2fB = fr_sub(d2fB, fr_mul_int(bs, k2))
                    d2fT = fr_sub(d2fT, fr_mul_int(ts, k2))
                if order >= 3:
                    k3 = k2 * k
                    d3fA = fr_add(d3fA, fr_mul_int(as_, k3))
                    d3fB = fr_sub(d3fB, fr_mul_int(bc, k3))
                    d3fT = fr_sub(d3fT, fr_mul_int(tc, k3))
        return (fA, dfA, d2fA, d3fA, fB, dfB, d2fB, d3fB, fT, dfT, d2fT, d3fT)

    def eval_col0_lab(self, is_outer, u_iv, order=2):
        # Lab-frame position, velocity, acceleration, jerk (CCW centerline)
        (fA, dfA, d2fA, d3fA, fB, dfB, d2fB, d3fB, fT, dfT, d2fT, d3fT) = self.eval_fourier(is_outer, u_iv, order)
        t_iv = fr_mul(u_iv, self.invN)
        ct, st = fr_cos_sin(t_iv)

        rad = fr_add(self.R, fA)
        tan = fr_sub(fr_mul(self.Rs, fT), fr_mul(self.hs, fB))
        px = fr_mul(self.lam, fr_sub(fr_mul(rad, ct), fr_mul(tan, st)))
        py = fr_mul(self.lam, fr_add(fr_mul(rad, st), fr_mul(tan, ct)))
        pz = fr_mul(self.lam, fr_add(fr_add(fr_mul(self.beff, u_iv), fr_mul(self.hs, fT)), fr_mul(self.Rs, fB)))
        pos = (px, py, pz)
        if order == 0:
            return (pos, None, None, None)

        dtan = fr_sub(fr_mul(self.Rs, dfT), fr_mul(self.hs, dfB))
        dR = fr_sub(dfA, fr_mul(self.invN, tan))
        dT = fr_add(dtan, fr_mul(self.invN, rad))
        vx = fr_mul(self.lam, fr_sub(fr_mul(dR, ct), fr_mul(dT, st)))
        vy = fr_mul(self.lam, fr_add(fr_mul(dR, st), fr_mul(dT, ct)))
        vz = fr_mul(self.lam, fr_add(fr_add(self.beff, fr_mul(self.hs, dfT)), fr_mul(self.Rs, dfB)))
        vel = (vx, vy, vz)
        if order == 1:
            return (pos, vel, None, None)

        d2tan = fr_sub(fr_mul(self.Rs, d2fT), fr_mul(self.hs, d2fB))
        ddR = fr_sub(fr_sub(d2fA, fr_mul_int(fr_mul(self.invN, dtan), 2)), fr_mul(self.invN2, rad))
        ddT = fr_sub(fr_add(d2tan, fr_mul_int(fr_mul(self.invN, dfA), 2)), fr_mul(self.invN2, tan))
        ax = fr_mul(self.lam, fr_sub(fr_mul(ddR, ct), fr_mul(ddT, st)))
        ay = fr_mul(self.lam, fr_add(fr_mul(ddR, st), fr_mul(ddT, ct)))
        az = fr_mul(self.lam, fr_add(fr_mul(self.hs, d2fT), fr_mul(self.Rs, d2fB)))
        acc = (ax, ay, az)
        if order == 2:
            return (pos, vel, acc, None)

        d3tan = fr_sub(fr_mul(self.Rs, d3fT), fr_mul(self.hs, d3fB))
        d3R = fr_add(
            fr_sub(fr_sub(d3fA, fr_mul_int(fr_mul(self.invN, d2tan), 3)), fr_mul_int(fr_mul(self.invN2, dfA), 3)),
            fr_mul(self.invN3, tan),
        )
        d3T = fr_sub(
            fr_sub(fr_add(d3tan, fr_mul_int(fr_mul(self.invN, d2fA), 3)), fr_mul_int(fr_mul(self.invN2, dtan), 3)),
            fr_mul(self.invN3, rad),
        )
        jx = fr_mul(self.lam, fr_sub(fr_mul(d3R, ct), fr_mul(d3T, st)))
        jy = fr_mul(self.lam, fr_add(fr_mul(d3R, st), fr_mul(d3T, ct)))
        jz = fr_mul(self.lam, fr_add(fr_mul(self.hs, d3fT), fr_mul(self.Rs, d3fB)))
        jerk = (jx, jy, jz)
        return (pos, vel, acc, jerk)

    def apply_screw_pi(self, pos, vel=None):
        qx = fr_sub(fr_mul(self.ca2, pos[0]), fr_mul(self.sa2, pos[1]))
        qy = fr_add(fr_mul(self.sa2, pos[0]), fr_mul(self.ca2, pos[1]))
        qz = fr_add(pos[2], self.z2_off)
        if vel is None:
            return (qx, qy, qz)
        wx = fr_sub(fr_mul(self.ca2, vel[0]), fr_mul(self.sa2, vel[1]))
        wy = fr_add(fr_mul(self.sa2, vel[0]), fr_mul(self.ca2, vel[1]))
        return ((qx, qy, qz), (wx, wy, vel[2]))

    def eval_strand_lab(self, is_outer, is_col1, u_iv, order=1):
        if order == 1 and u_iv[0] == u_iv[1]:
            key = (is_outer, is_col1, u_iv[0])
            hit = self._pt1_cache.get(key)
            if hit is not None:
                return hit
            pos, vel, _, _ = self.eval_col0_lab(is_outer, u_iv, 1)
            if not is_col1:
                res = (pos, vel, None)
            else:
                q, w = self.apply_screw_pi(pos, vel)
                res = (q, w, None)
            self._pt1_cache[key] = res
            return res
        pos, vel, acc, jerk = self.eval_col0_lab(is_outer, u_iv, order)
        if not is_col1:
            return (pos, vel, acc)
        if vel is None:
            return (self.apply_screw_pi(pos), None, None)
        q, w = self.apply_screw_pi(pos, vel)
        if acc is None:
            return (q, w, None)
        ax = fr_sub(fr_mul(self.ca2, acc[0]), fr_mul(self.sa2, acc[1]))
        ay = fr_add(fr_mul(self.sa2, acc[0]), fr_mul(self.ca2, acc[1]))
        return (q, w, (ax, ay, acc[2]))


# ---------------------------------------------------------------------------
# Stage 2: Curvature < 1 and Tight Midpoint-Taylor-2 Body Length
# ---------------------------------------------------------------------------

def verify_v1_stage2_curv_len(model):
    # By exact C_2 symmetry gamma(-u) = R_x(pi)*gamma(u), speed and curvature are even on [-pi, pi].
    # Integrate over [0, pi] using N_half = 640 midpoint-Taylor-2 cells (= 1280 cells on [0, 2*pi])!
    # Mirror the cumulative arc table onto [pi, 2*pi] for exact full-period arc lookup in Stage 4!
    N_half = 640
    N_cells = 2 * N_half
    h_full = fr_mul(FR_PI, fr_rat(1, N_half))
    half_h = fr_mul(h_full, fr_rat(1, 2))
    h3_over_3 = fr_mul(fr_mul(half_h, fr_sqr(half_h)), fr_rat(1, 3))

    L_total = fr_int(0)
    k2_max_hi = [FZERO, FZERO]
    vmax_hi = [FZERO, FZERO]
    amax_hi = [FZERO, FZERO]
    arc_lo_tables = []
    arc_hi_tables = []

    for s_idx, is_outer in enumerate([True, False]):
        L_half = fr_int(0)
        seg_lo = []
        seg_hi = []
        for i in range(N_half):
            u0 = fr_mul_int(h_full, i)
            u1 = fr_mul_int(h_full, i + 1)
            u_iv = (u0[0], u1[1])
            u_mid_val = (u_iv[0] + u_iv[1]) * Fraction(1, 2)
            u_mid = (u_mid_val, u_mid_val)

            _, vm, _, _ = model.eval_col0_lab(is_outer, u_mid, order=1)
            sm = fr_sqrt(v3_norm2(vm))

            _, vi, ai, ji = model.eval_col0_lab(is_outer, u_iv, order=3)
            si2 = v3_norm2(vi)
            if si2[0] <= FZERO:
                fr_fail("STAGE2_CURV", "speed^2 lower bound <= 0")
            si = fr_sqrt(si2)
            if si[1] > vmax_hi[s_idx]:
                vmax_hi[s_idx] = si[1]
            ai_norm = fr_sqrt(v3_norm2(ai))
            if ai_norm[1] > amax_hi[s_idx]:
                amax_hi[s_idx] = ai_norm[1]

            va = v3_dot(vi, ai)
            vj = v3_dot(vi, ji)
            a2 = v3_norm2(ai)
            s3 = fr_mul(si, si2)
            spp = fr_sub(fr_div(fr_add(vj, a2), si), fr_div(fr_sqr(va), s3))

            cell_L = fr_add(fr_mul(h_full, sm), fr_mul(h3_over_3, spp))
            cell_coarse = fr_mul(h_full, si)
            cell_lo = cell_L[0] if cell_L[0] >= cell_coarse[0] else cell_coarse[0]
            cell_hi = cell_L[1] if cell_L[1] <= cell_coarse[1] else cell_coarse[1]
            if cell_lo > cell_hi:
                fr_fail("STAGE2_LEN", "empty length enclosure")
            L_half = fr_add(L_half, (cell_lo, cell_hi))
            seg_lo.append(cell_lo)
            seg_hi.append(cell_hi)

            c_va = v3_cross(vi, ai)
            k2 = fr_div(v3_norm2(c_va), fr_mul(si2, fr_sqr(si2)))
            if k2[1] >= FONE:
                stack = [(u_iv, 0)]
                while stack:
                    sub_u, dep = stack.pop()
                    _, vs, as_, _ = model.eval_col0_lab(is_outer, sub_u, order=2)
                    ss2 = v3_norm2(vs)
                    ks2 = fr_div(v3_norm2(v3_cross(vs, as_)), fr_mul(ss2, fr_sqr(ss2)))
                    if ks2[1] < FONE:
                        if ks2[1] > k2_max_hi[s_idx]:
                            k2_max_hi[s_idx] = ks2[1]
                    elif dep < 6:
                        um = (sub_u[0] + sub_u[1]) * Fraction(1, 2)
                        stack.append(((sub_u[0], um), dep + 1))
                        stack.append(((um, sub_u[1]), dep + 1))
                    else:
                        fr_fail("STAGE2_CURV", f"curvature^2 >= 1 on strand {s_idx} at {sub_u}: {ks2}")
            else:
                if k2[1] > k2_max_hi[s_idx]:
                    k2_max_hi[s_idx] = k2[1]

        # Build full [0, 2*pi] cumulative arc table by exact even symmetry: seg[2*N_half - 1 - i] = seg[i]
        a_lo = [FZERO]
        a_hi = [FZERO]
        for i in range(N_half):
            a_lo.append(a_lo[-1] + seg_lo[i])
            a_hi.append(a_hi[-1] + seg_hi[i])
        for i in range(N_half - 1, -1, -1):
            a_lo.append(a_lo[-1] + seg_lo[i])
            a_hi.append(a_hi[-1] + seg_hi[i])
        L_total = fr_add(L_total, (a_lo[-1], a_hi[-1]))
        arc_lo_tables.append(a_lo)
        arc_hi_tables.append(a_hi)

    L_per_cross = fr_mul(L_total, fr_rat(1, 2))
    if L_per_cross[1] > model.target_ub[0]:
        fr_fail("STAGE2_LEN", f"L/c upper bound {L_per_cross[1]} exceeds target {model.target_ub[0]}")
    return {
        "L_per_cross": L_per_cross,
        "k2_max_hi": k2_max_hi,
        "vmax_hi": vmax_hi,
        "amax_hi": amax_hi,
        "N_cells": N_cells,
        "arc_lo": arc_lo_tables,
        "arc_hi": arc_hi_tables,
        "L_strand_lo": [arc_lo_tables[0][-1], arc_lo_tables[1][-1]],
        "L_strand_hi": [arc_hi_tables[0][-1], arc_hi_tables[1][-1]],
    }


# ---------------------------------------------------------------------------
# Stage 3 & Stage 4: Far-z Cutoff + Adaptive 2D Taylor-1 Branch-and-Bound
# ---------------------------------------------------------------------------

def min_quad_2d_box_lo(dx, dy, dz, vx, vy, vz, wx, wy, wz, hu, hv):
    # Rigorous lower bound on min_{s in [-hu, hu], t in [-hv, hv]} ||d + s*v - t*w||^2
    # Let Q(s, t) = A*s^2 + 2*B*s*t + C*t^2 + 2*D*s + 2*E*t + F0
    # where:
    #   A = |v|^2, C = |w|^2, B = -v.w, D = d.v, E = -d.w, F0 = |d|^2.
    # Since Q is convex quadratic (A >= 0, C >= 0, A*C - B^2 >= 0),
    # min on [-hu, hu] x [-hv, hv] is achieved at either:
    #   (1) an interior critical point (if A*C - B^2 > 0 and inside box), or
    #   (2) one of the 4 edges (1D convex quadratic minimum on segment), or
    #   (3) one of the 4 corners!
    # Even simpler & 100% sound in intervals:
    # Evaluate Q(s, t) = F0 + 2*D*s + 2*E*t + A*s^2 + 2*B*s*t + C*t^2:
    # Note that for ANY (s, t) in [-hu, hu] x [-hv, hv]:
    #   - Using exact 1D completion of square in s first:
    #     For fixed t, min_s Q(s, t) >= F0 + C*t^2 + 2*E*t - (D + B*t)^2 / A (unconstrained),
    #     Wait: if the unconstrained minimum in s (s* = -(D + B*t)/A) is OUTSIDE [-hu, hu],
    #     then the box minimum is STRICTLY HIGHER!
    #     Checking the unconstrained global min F0 - (C*D^2 - 2*B*D*E + A*E^2)/(A*C - B^2)
    #     when det > 0 is ALREADY exact whenever the critical point is inside, AND if not inside
    #     we evaluate exact edge minima via linear lower bounding of Q!
    # Even cleaner & ZERO division issues:
    #   At ANY point (s, t) in [-hu, hu] x [-hv, hv]:
    #   Let L(s, t) = d + s*v - t*w.
    #   Pick the unit/midpoint direction u_hat = d (exact point!).
    #   By Cauchy-Schwarz: ||d + s*v - t*w|| * ||d|| >= d.(d + s*v - t*w) = |d|^2 + s*(d.v) - t*(d.w)!!
    #   WAIT A SECOND! Check how tight that linear projection onto d is!!
    #   If d.v = 0 and d.w = 0 (at a local minimum of d^2!), then:
    #     d.(d + s*v - t*w) = |d|^2 >= 4.000047 WITH ZERO FIRST-ORDER LOSS!!
    #   AND AWAY FROM A LOCAL MINIMUM:
    #     On a small box (hu, hv ~ 0.003), s*(d.v) - t*(d.w) is linear, so even if d.v != 0,
    #     we simply evaluate min_{s,t} (|d|^2 + s*(d.v) - t*(d.w)) = |d|^2 - hu*|d.v| - hv*|d.w|!
    #   AND FOR ANY (s, t): ||d + s*v - t*w|| >= (|d|^2 - hu*|d.v| - hv*|d.w|) / ||d||!!
    #   OH!! WHAT A GORGEOUS 5-LINE CAUCHY-SCHWARZ PROOF:
    #   At a contact point (where d.v = 0 and d.w = 0!), the FIRST-ORDER error vanishes IDENTICALLY,
    #   leaving ONLY the O(h^2) remainder (1/2)(A_p hu^2 + A_q hv^2)!!
    d2 = fr_add(fr_add(fr_sqr(dx), fr_sqr(dy)), fr_sqr(dz))
    if d2[0] <= FZERO:
        return FZERO
    d_norm = fr_sqrt(d2)
    dv = fr_add(fr_add(fr_mul(dx, vx), fr_mul(dy, vy)), fr_mul(dz, vz))
    dw = fr_add(fr_add(fr_mul(dx, wx), fr_mul(dy, wy)), fr_mul(dz, wz))
    lin_drop = fr_abs_hi(dv) * hu + fr_abs_hi(dw) * hv
    num_lo = d2[0] - lin_drop
    if num_lo <= FZERO:
        return FZERO
    # dist_lin_lo = num_lo / d_norm[1]
    return fr_floor(num_lo * Fraction(d_norm[1].denominator, d_norm[1].numerator))


def verify_v1_stage3_stage4_body(model, st2):
    # Stage 3: Analytic far-z cutoff
    # Any two points on body with |z_lin(v) - z_lin(u)| > 2*z_osc_ub + 2 have |z(v) - z(u)| > 2 => d^2 > 4.
    # For shift m (integer turns), min |z_lin(v + 2*pi*m) - z_lin(u)| >= (|m| - 1)*step_z_lo (or (|m|-3/2)*step_z_lo for Col1).
    need_z = FTWO * model.z_osc_ub + FTWO
    step_lo = model.step_z[0]
    m_cut = 1
    while Fraction(m_cut - 1, 1) * step_lo - model.z2_off[1] <= need_z:
        m_cut += 1
    # Check m in [-m_cut, m_cut] (typically m_cut = 4)

    N_cells = st2["N_cells"]
    h_cell_lo = fr_mul(FR_TWO_PI, fr_rat(1, N_cells))[0]
    h_cell_hi = fr_mul(FR_TWO_PI, fr_rat(1, N_cells))[1]

    def arc_bounds_same_strand(s_idx, u_iv, v_iv):
        # Rigorous (arc_lo, arc_hi) along strand s_idx between u in u_iv and v in v_iv
        # Uses precomputed monotone arc tables from Stage 2!
        # Map any scalar x to (turn_k, cell_idx) in [0, N_cells)
        a_lo_tbl = st2["arc_lo"][s_idx]
        a_hi_tbl = st2["arc_hi"][s_idx]
        Ls_lo = st2["L_strand_lo"][s_idx]
        Ls_hi = st2["L_strand_hi"][s_idx]

        def cum_lo(x):
            # lower bound on cumulative arc from 0 to x
            # k = floor(x / (2*pi))
            if x >= FZERO:
                k = int((x.numerator * FR_TWO_PI[1].denominator) // (x.denominator * FR_TWO_PI[1].numerator))
            else:
                k = -int(((-x.numerator) * FR_TWO_PI[0].denominator + x.denominator * FR_TWO_PI[0].numerator - 1) // (x.denominator * FR_TWO_PI[0].numerator))
            rem = x - Fraction(k, 1) * (FR_TWO_PI[1] if k >= 0 else FR_TWO_PI[0])
            if rem < FZERO:
                rem = FZERO
            idx = int((rem.numerator * h_cell_hi.denominator) // (rem.denominator * h_cell_hi.numerator))
            if idx < 0:
                idx = 0
            if idx >= N_cells:
                idx = N_cells
            return Fraction(k, 1) * (Ls_lo if k >= 0 else Ls_hi) + a_lo_tbl[idx]

        def cum_hi(x):
            if x >= FZERO:
                k = int((x.numerator * FR_TWO_PI[0].denominator) // (x.denominator * FR_TWO_PI[0].numerator))
            else:
                k = -int(((-x.numerator) * FR_TWO_PI[1].denominator + x.denominator * FR_TWO_PI[1].numerator - 1) // (x.denominator * FR_TWO_PI[1].numerator))
            rem = x - Fraction(k, 1) * (FR_TWO_PI[0] if k >= 0 else FR_TWO_PI[1])
            if rem < FZERO:
                rem = FZERO
            idx = int((rem.numerator * h_cell_lo.denominator + rem.denominator * h_cell_lo.numerator - 1) // (rem.denominator * h_cell_lo.numerator))
            if idx < 0:
                idx = 0
            if idx > N_cells:
                idx = N_cells
            return Fraction(k, 1) * (Ls_hi if k >= 0 else Ls_lo) + a_hi_tbl[idx]

        # Distance between interval [cum_lo(u0), cum_hi(u1)] and [cum_lo(v0), cum_hi(v1)]
        au0, au1 = cum_lo(u_iv[0]), cum_hi(u_iv[1])
        av0, av1 = cum_lo(v_iv[0]), cum_hi(v_iv[1])
        # max possible |au - av|:
        d1 = av1 - au0
        if d1 < FZERO:
            d1 = -d1
        d2 = au1 - av0
        if d2 < FZERO:
            d2 = -d2
        arc_hi = d1 if d1 >= d2 else d2
        # min possible |au - av|:
        if av0 > au1:
            arc_lo = av0 - au1
        elif au0 > av1:
            arc_lo = au0 - av1
        else:
            arc_lo = FZERO
        return arc_lo, arc_hi

    # By S_pi screw-isometry + C_2 symmetry R_x(pi), checking u in [0, pi] on Col0 against
    # v in [0, 2*pi] + 2*pi*m for m in [-m_cut, m_cut] covers ALL body-body pairs!
    pair_specs = []
    for m in range(-m_cut, m_cut + 1):
        pair_specs.append(("11", True, True, False, m))
        pair_specs.append(("22", False, False, False, m))
        pair_specs.append(("12", True, False, False, m))
        pair_specs.append(("X11", True, True, True, m))
        pair_specs.append(("X12", True, False, True, m))
        pair_specs.append(("X22", False, False, True, m))

    total_leaves = 0
    min_cert_d2 = Fraction(100, 1)
    N_u = 8
    N_v = 16
    step_c = fr_mul(FR_TWO_PI, fr_rat(1, N_v))

    for tag, o1, o2, is_c1, m in pair_specs:
        s1_idx = 0 if o1 else 1
        s2_idx = 0 if o2 else 1
        vp_max = st2["vmax_hi"][s1_idx]
        vq_max = st2["vmax_hi"][s2_idx]
        ap_max = st2["amax_hi"][s1_idx]
        aq_max = st2["amax_hi"][s2_idx]
        same_strand = (o1 == o2) and (not is_c1)
        shift_v = fr_mul_int(FR_TWO_PI, m)

        u_boxes = []
        for i in range(N_u):
            u0 = fr_mul_int(step_c, i)
            u1 = fr_mul_int(step_c, i + 1)
            u_iv = (u0[0], u1[1])
            um = (u_iv[0] + u_iv[1]) * Fraction(1, 2)
            hu = fr_ceil((u_iv[1] - u_iv[0]) * Fraction(1, 2))
            p_m, v_m, _ = model.eval_strand_lab(o1, False, (um, um), order=1)
            u_boxes.append((u_iv, um, hu, p_m, v_m))

        v_boxes = []
        for j in range(N_v):
            v0 = fr_mul_int(step_c, j)
            v1 = fr_mul_int(step_c, j + 1)
            v_iv = fr_add((v0[0], v1[1]), shift_v)
            vm = (v_iv[0] + v_iv[1]) * Fraction(1, 2)
            hv = fr_ceil((v_iv[1] - v_iv[0]) * Fraction(1, 2))
            q_m, w_m, _ = model.eval_strand_lab(o2, is_c1, (vm, vm), order=1)
            v_boxes.append((v_iv, vm, hv, q_m, w_m))

        for i in range(N_u):
            u_iv, um, hu, p_m, v_m = u_boxes[i]
            j_start = i if (same_strand and m == 0) else 0
            for j in range(j_start, N_v):
                v_iv, vm, hv, q_m, w_m = v_boxes[j]
                # Fast z-separation check first
                if same_strand:
                    _, arc_hi = arc_bounds_same_strand(s1_idx, u_iv, v_iv)
                    if arc_hi < FR_PI[0]:
                        total_leaves += 1
                        continue
                # Fast coarse Lipschitz prune
                d2_m = v3_dist2(p_m, q_m)
                d_lo_lin = fr_sqrt(d2_m)[0] - (vp_max * hu + vq_max * hv)
                if d_lo_lin >= FTWO:
                    total_leaves += 1
                    d2_cert = fr_floor(d_lo_lin * d_lo_lin)
                    if d2_cert < min_cert_d2:
                        min_cert_d2 = d2_cert
                    continue

                # Adaptive 2D quadtree using Cauchy-Schwarz Taylor-1 bound!
                stack = [(u_iv, v_iv, p_m, v_m, q_m, w_m, 0)]
                while stack:
                    uu, vv, pm, vmv, qm, wmv, dep = stack.pop()
                    if same_strand:
                        _, ahi = arc_bounds_same_strand(s1_idx, uu, vv)
                        if ahi < FR_PI[0]:
                            total_leaves += 1
                            continue
                    r_u = fr_ceil((uu[1] - uu[0]) * Fraction(1, 2))
                    r_v = fr_ceil((vv[1] - vv[0]) * Fraction(1, 2))
                    # 1) Try cheap Lipschitz first
                    d2m = v3_dist2(pm, qm)
                    d_lip = fr_sqrt(d2m)[0] - (vp_max * r_u + vq_max * r_v)
                    if d_lip >= FTWO:
                        total_leaves += 1
                        dc = fr_floor(d_lip * d_lip)
                        if dc < min_cert_d2:
                            min_cert_d2 = dc
                        continue
                    # 2) Try sharp O(h^2) Cauchy-Schwarz Taylor-1 lower bound!
                    dx = fr_sub(pm[0], qm[0])
                    dy = fr_sub(pm[1], qm[1])
                    dz = fr_sub(pm[2], qm[2])
                    d_t1 = min_quad_2d_box_lo(dx, dy, dz, vmv[0], vmv[1], vmv[2], wmv[0], wmv[1], wmv[2], r_u, r_v)
                    rem2 = Fraction(1, 2) * (ap_max * r_u * r_u + aq_max * r_v * r_v)
                    d_lo = d_t1 - rem2
                    if d_lo >= FTWO:
                        total_leaves += 1
                        dc = fr_floor(d_lo * d_lo)
                        if dc < min_cert_d2:
                            min_cert_d2 = dc
                        continue
                    if dep >= 22:
                        fr_fail("STAGE4_BODY", f"body separation failed on {tag} m={m} at uu={uu} vv={vv}, d_lo={d_lo}")
                    # Split the wider coordinate (or both)
                    if r_u >= r_v:
                        umid = (uu[0] + uu[1]) * Fraction(1, 2)
                        u_l = (uu[0], umid)
                        u_r = (umid, uu[1])
                        uml = (u_l[0] + u_l[1]) * Fraction(1, 2)
                        umr = (u_r[0] + u_r[1]) * Fraction(1, 2)
                        pl, vl, _ = model.eval_strand_lab(o1, False, (uml, uml), order=1)
                        pr, vr, _ = model.eval_strand_lab(o1, False, (umr, umr), order=1)
                        stack.append((u_l, vv, pl, vl, qm, wmv, dep + 1))
                        stack.append((u_r, vv, pr, vr, qm, wmv, dep + 1))
                    else:
                        vmid = (vv[0] + vv[1]) * Fraction(1, 2)
                        v_l = (vv[0], vmid)
                        v_r = (vmid, vv[1])
                        vml = (v_l[0] + v_l[1]) * Fraction(1, 2)
                        vmr = (v_r[0] + v_r[1]) * Fraction(1, 2)
                        ql, wl, _ = model.eval_strand_lab(o2, is_c1, (vml, vml), order=1)
                        qr, wr, _ = model.eval_strand_lab(o2, is_c1, (vmr, vmr), order=1)
                        stack.append((uu, v_l, pm, vmv, ql, wl, dep + 1))
                        stack.append((uu, v_r, pm, vmv, qr, wr, dep + 1))

    return {"m_cut": m_cut, "leaves": total_leaves, "min_cert_d2": min_cert_d2}


# ---------------------------------------------------------------------------
# Stage 5: Unwinding Ambient Isotopy & Sheared-Height Monotonicity
# ---------------------------------------------------------------------------

def verify_v1_stage5_isotopy(model, cert):
    # By exact C_2 symmetry gamma(-u) = R_x(pi)*gamma(u), all 5 unwinding isotopy quantities are even on [-pi, pi].
    c_shear = fr_rat(int(cert["c_shear_num"]), int(cert["c_shear_den"]))
    alpha_u = fr_inv(model.lam_h)
    c_center = fr_mul(model.lam, model.R)
    N_iso = 192
    step = fr_mul(FR_PI, fr_rat(1, N_iso))

    min_x1 = Fraction(100, 1)
    min_x2 = Fraction(100, 1)
    max_r2_sq = FZERO
    min_r1_sq = Fraction(100, 1)
    min_wlock = Fraction(100, 1)
    min_dz2 = Fraction(100, 1)
    min_sh1 = Fraction(100, 1)
    min_sh2 = Fraction(100, 1)

    for i in range(N_iso):
        u0 = fr_mul_int(step, i)
        u1 = fr_mul_int(step, i + 1)
        u_iv = (u0[0], u1[1])
        p1, v1, _, _ = model.eval_col0_lab(True, u_iv, order=1)
        p2, v2, _, _ = model.eval_col0_lab(False, u_iv, order=1)

        def unwind_iv(p, v):
            ang = fr_neg(fr_mul(p[2], alpha_u))
            ca, sa = fr_cos_sin(ang)
            xw = fr_sub(fr_mul(ca, p[0]), fr_mul(sa, p[1]))
            yw = fr_add(fr_mul(sa, p[0]), fr_mul(ca, p[1]))
            vyr = fr_add(fr_mul(sa, v[0]), fr_mul(ca, v[1]))
            dyw = fr_sub(vyr, fr_mul(fr_mul(v[2], alpha_u), xw))
            return xw, yw, dyw, v[2]

        x1w, y1w, dy1w, dz1w = unwind_iv(p1, v1)
        x2w, y2w, dy2w, dz2w = unwind_iv(p2, v2)

        if x1w[0] < min_x1:
            min_x1 = x1w[0]
        if x2w[0] < min_x2:
            min_x2 = x2w[0]

        dx1 = fr_sub(x1w, c_center)
        dx2 = fr_sub(x2w, c_center)
        r1_sq = fr_add(fr_sqr(dx1), fr_sqr(y1w))
        r2_sq = fr_add(fr_sqr(dx2), fr_sqr(y2w))
        if r1_sq[0] < min_r1_sq:
            min_r1_sq = r1_sq[0]
        if r2_sq[1] > max_r2_sq:
            max_r2_sq = r2_sq[1]

        cu, su = fr_cos_sin(u_iv)
        wlock = fr_sub(fr_mul(dx1, cu), fr_mul(y1w, su))
        if wlock[0] < min_wlock:
            min_wlock = wlock[0]

        if dz2w[0] < min_dz2:
            min_dz2 = dz2w[0]

        sh1 = fr_add(dz1w, fr_mul(c_shear, dy1w))
        sh2 = fr_add(dz2w, fr_mul(c_shear, dy2w))
        if sh1[0] < min_sh1:
            min_sh1 = sh1[0]
        if sh2[0] < min_sh2:
            min_sh2 = sh2[0]

    if min_x1 <= Fraction(4, 5) or min_x2 <= FTWO:
        fr_fail("STAGE5_ISOTOPY", f"half-space separation failed: min_x1={min_x1}, min_x2={min_x2}")
    if max_r2_sq >= Fraction(1, 25) or min_r1_sq <= Fraction(81, 25):
        fr_fail("STAGE5_ISOTOPY", f"disjoint annulus failed: r2^2<={max_r2_sq}, r1^2>={min_r1_sq}")
    if min_wlock <= Fraction(3, 2):
        fr_fail("STAGE5_ISOTOPY", f"winding lock failed: min_wlock={min_wlock}")
    if min_dz2 <= Fraction(1, 10):
        fr_fail("STAGE5_ISOTOPY", f"inner z-monotonicity failed: min_dz2={min_dz2}")
    if min_sh1 <= FZERO or min_sh2 <= FZERO:
        fr_fail("STAGE5_ISOTOPY", f"sheared-height monotonicity failed: sh1={min_sh1}, sh2={min_sh2}")

    return {
        "min_x1": min_x1,
        "min_x2": min_x2,
        "max_r2_sq": max_r2_sq,
        "min_r1_sq": min_r1_sq,
        "min_wlock": min_wlock,
        "min_dz2": min_dz2,
        "min_sh1": min_sh1,
        "min_sh2": min_sh2,
    }


# ---------------------------------------------------------------------------
# Stage 6: Complete 28-Piece C^{1,1} Cap Closure (Exact Fraction Intervals)
# ---------------------------------------------------------------------------

def build_v1_caps(model, cert):
    r_f = fr_rat(int(cert["cap_rf_num"]), int(cert["cap_rf_den"]))
    r_t = fr_rat(int(cert["cap_rturn_num"]), int(cert["cap_rturn_den"]))
    bow_sin = fr_rat(int(cert["cap_bow_sin_num"]), int(cert["cap_bow_sin_den"]))
    z_margin = fr_rat(int(cert["cap_z_margin_num"]), int(cert["cap_z_margin_den"]))
    z_offset = fr_rat(int(cert["cap_z_offset_num"]), int(cert["cap_z_offset_den"]))

    if r_f[0] <= FONE or r_t[0] <= FONE:
        fr_fail("STAGE6_CAP", f"cap radii must exceed 1: r_f={r_f}, r_t={r_t}")
    if bow_sin[0] <= FZERO or bow_sin[1] >= FONE:
        fr_fail("STAGE6_CAP", f"invalid cap_bow_sin: {bow_sin}")
    if z_margin[0] <= FZERO or z_offset[0] <= FTWO:
        fr_fail("STAGE6_CAP", f"invalid cap z margins: margin={z_margin}, offset={z_offset}")

    bow_cos = fr_sqrt(fr_sub(fr_int(1), fr_sqr(bow_sin)))
    bow_alpha = fr_asin_iv(bow_sin)

    u0 = fr_int(0)
    u_top = fr_mul_int(FR_TWO_PI, model.N_num)

    p0_ob, v0_ob, _ = model.eval_strand_lab(True, False, u0, order=1)
    p0_ib, v0_ib, _ = model.eval_strand_lab(False, False, u0, order=1)
    p0_ot, v0_ot, _ = model.eval_strand_lab(True, False, u_top, order=1)
    p0_it, v0_it, _ = model.eval_strand_lab(False, False, u_top, order=1)

    p1_ob, v1_ob, _ = model.eval_strand_lab(True, True, u0, order=1)
    p1_ib, v1_ib, _ = model.eval_strand_lab(False, True, u0, order=1)
    p1_ot, v1_ot, _ = model.eval_strand_lab(True, True, u_top, order=1)
    p1_it, v1_it, _ = model.eval_strand_lab(False, True, u_top, order=1)

    def mk_unit(v):
        n = fr_sqrt(v3_norm2(v))
        return v3_scale(fr_inv(n), v)

    def mk_fillet(p0, v0, go_up):
        e_tgt = (fr_int(0), fr_int(0), fr_int(1 if go_up else -1))
        t_out = mk_unit(v0)
        if not go_up:
            t_out = (fr_neg(t_out[0]), fr_neg(t_out[1]), fr_neg(t_out[2]))
        t_h = (t_out[0], t_out[1], fr_int(0))
        h_norm = fr_sqrt(v3_norm2(t_h))
        e_h = v3_scale(fr_inv(h_norm), t_h)
        tz = t_out[2] if go_up else fr_neg(t_out[2])
        if tz[0] <= Fraction(1, 10):
            fr_fail("STAGE6_CAP", f"fillet tangent z too small: {tz}")
        theta_f = fr_acos_iv(tz)
        n_in = v3_add(v3_scale(fr_neg(tz), e_h), v3_scale(h_norm, e_tgt))
        center = v3_add(p0, v3_scale(r_f, n_in))
        p_end = v3_add(center, v3_scale(r_f, e_h))
        u_vec = (fr_neg(n_in[0]), fr_neg(n_in[1]), fr_neg(n_in[2]))
        return {
            "kind": "arc", "center": center, "u_vec": u_vec, "v_vec": t_out, "r": r_f,
            "theta": theta_f, "p0": p0, "p1": p_end, "t0": t_out, "t1": e_tgt,
            "len": fr_mul(r_f, theta_f),
        }

    def mk_line(pa, pb):
        d = v3_sub(pb, pa)
        L = fr_sqrt(v3_norm2(d))
        if L[0] <= FZERO:
            fr_fail("STAGE6_CAP", "zero-length cap line")
        t = v3_scale(fr_inv(L), d)
        return {"kind": "line", "p0": pa, "p1": pb, "t0": t, "t1": t, "len": L}

    def mk_bridge(pa, pb, z_deck, go_up, bow_sign):
        e_v = (fr_int(0), fr_int(0), fr_int(1 if go_up else -1))
        d_xy = (fr_sub(pb[0], pa[0]), fr_sub(pb[1], pa[1]), fr_int(0))
        L_xy = fr_sqrt(v3_norm2(d_xy))
        e_chord = v3_scale(fr_inv(L_xy), d_xy)
        e_perp = (fr_neg(e_chord[1]), e_chord[0], fr_int(0))
        z_corner = fr_sub(z_deck, r_t) if go_up else fr_add(z_deck, r_t)
        pa1 = (pa[0], pa[1], z_corner)
        pb1 = (pb[0], pb[1], z_corner)
        if bow_sign == 0:
            e_da = e_chord
            e_db = e_chord
            ca = v3_add(pa1, v3_scale(r_t, e_da))
            pa2 = v3_add(ca, v3_scale(r_t, e_v))
            cb = v3_sub(pb1, v3_scale(r_t, e_db))
            pb2 = v3_add(cb, v3_scale(r_t, e_v))
            q_len = fr_mul(FR_HALF_PI, r_t)
            arc_a = {"kind": "arc", "center": ca, "u_vec": (fr_neg(e_da[0]), fr_neg(e_da[1]), fr_neg(e_da[2])),
                     "v_vec": e_v, "r": r_t, "theta": FR_HALF_PI, "p0": pa1, "p1": pa2,
                     "t0": e_v, "t1": e_da, "len": q_len}
            arc_b = {"kind": "arc", "center": cb, "u_vec": e_v, "v_vec": e_db, "r": r_t,
                     "theta": FR_HALF_PI, "p0": pb2, "p1": pb1,
                     "t0": e_db, "t1": (fr_neg(e_v[0]), fr_neg(e_v[1]), fr_neg(e_v[2])), "len": q_len}
            mid = mk_line(pa2, pb2)
            return [mk_line(pa, pa1), arc_a, mid, arc_b, mk_line(pb1, pb)]
        else:
            bs = bow_sin if bow_sign > 0 else fr_neg(bow_sin)
            e_da = v3_add(v3_scale(bow_cos, e_chord), v3_scale(bs, e_perp))
            e_db = v3_sub(v3_scale(bow_cos, e_chord), v3_scale(bs, e_perp))
            ca = v3_add(pa1, v3_scale(r_t, e_da))
            pa2 = v3_add(ca, v3_scale(r_t, e_v))
            cb = v3_sub(pb1, v3_scale(r_t, e_db))
            pb2 = v3_add(cb, v3_scale(r_t, e_v))
            L_mid = fr_sub(L_xy, fr_mul_int(fr_mul(r_t, bow_cos), 2))
            if L_mid[0] <= Fraction(1, 2):
                fr_fail("STAGE6_CAP", f"bow bridge L_mid too small: {L_mid}")
            R_bow = fr_div(L_mid, fr_mul_int(bow_sin, 2))
            if R_bow[0] <= FONE:
                fr_fail("STAGE6_CAP", f"bow bridge radius <= 1: {R_bow}")
            bc_s = bow_cos if bow_sign > 0 else fr_neg(bow_cos)
            n_a = v3_sub(v3_scale(bow_sin, e_chord), v3_scale(bc_s, e_perp))
            c_bow = v3_add(pa2, v3_scale(R_bow, n_a))
            th_bow = fr_mul_int(bow_alpha, 2)
            q_len = fr_mul(FR_HALF_PI, r_t)
            arc_a = {"kind": "arc", "center": ca, "u_vec": (fr_neg(e_da[0]), fr_neg(e_da[1]), fr_neg(e_da[2])),
                     "v_vec": e_v, "r": r_t, "theta": FR_HALF_PI, "p0": pa1, "p1": pa2,
                     "t0": e_v, "t1": e_da, "len": q_len}
            arc_mid = {"kind": "arc", "center": c_bow, "u_vec": (fr_neg(n_a[0]), fr_neg(n_a[1]), fr_neg(n_a[2])),
                       "v_vec": e_da, "r": R_bow, "theta": th_bow, "p0": pa2, "p1": pb2,
                       "t0": e_da, "t1": e_db, "len": fr_mul(R_bow, th_bow)}
            arc_b = {"kind": "arc", "center": cb, "u_vec": e_v, "v_vec": e_db, "r": r_t,
                     "theta": FR_HALF_PI, "p0": pb2, "p1": pb1,
                     "t0": e_db, "t1": (fr_neg(e_v[0]), fr_neg(e_v[1]), fr_neg(e_v[2])), "len": q_len}
            return [mk_line(pa, pa1), arc_a, arc_mid, arc_b, mk_line(pb1, pb)]

    def rev_pc(pc):
        if pc["kind"] == "line":
            return mk_line(pc["p1"], pc["p0"])
        ct, st = fr_cos_sin(pc["theta"])
        u_new = v3_add(v3_scale(ct, pc["u_vec"]), v3_scale(st, pc["v_vec"]))
        v_new = v3_sub(v3_scale(st, pc["u_vec"]), v3_scale(ct, pc["v_vec"]))
        return {
            "kind": "arc", "center": pc["center"], "u_vec": u_new, "v_vec": v_new, "r": pc["r"],
            "theta": pc["theta"], "p0": pc["p1"], "p1": pc["p0"],
            "t0": (fr_neg(pc["t1"][0]), fr_neg(pc["t1"][1]), fr_neg(pc["t1"][2])),
            "t1": (fr_neg(pc["t0"][0]), fr_neg(pc["t0"][1]), fr_neg(pc["t0"][2])),
            "len": pc["len"],
        }

    f0_ob = mk_fillet(p0_ob, v0_ob, False)
    f0_ib = mk_fillet(p0_ib, v0_ib, False)
    f1_ob = mk_fillet(p1_ob, v1_ob, False)
    f1_ib = mk_fillet(p1_ib, v1_ib, False)
    f0_ot = mk_fillet(p0_ot, v0_ot, True)
    f0_it = mk_fillet(p0_it, v0_it, True)
    f1_ot = mk_fillet(p1_ot, v1_ot, True)
    f1_it = mk_fillet(p1_it, v1_it, True)

    # Top deck height from exact upper endpoint z of f1_ot (highest top fillet endpoint)
    z_top_base = f1_ot["p1"][2]
    for fx in [f0_ot, f0_it, f1_it]:
        if fx["p1"][2][1] > z_top_base[1]:
            z_top_base = fx["p1"][2]
    z_top_in = fr_add(fr_add(z_top_base, z_margin), r_t)
    z_top_out = fr_add(z_top_in, z_offset)

    # Bottom deck height from lowest bottom fillet endpoint
    z_bot_base = f0_ob["p1"][2]
    for fx in [f0_ib, f1_ob, f1_ib]:
        if fx["p1"][2][0] < z_bot_base[0]:
            z_bot_base = fx["p1"][2]
    z_bot_hi = fr_sub(fr_sub(z_bot_base, z_margin), r_t)
    z_bot_lo = fr_sub(z_bot_hi, z_offset)

    br_top_out = mk_bridge(f0_ot["p1"], f1_ot["p1"], z_top_out, True, 0)
    br_top_in = mk_bridge(f0_it["p1"], f1_it["p1"], z_top_in, True, 0)
    br_bot_2 = mk_bridge(f1_ob["p1"], f0_ib["p1"], z_bot_hi, False, -1)
    br_bot_1 = mk_bridge(f1_ib["p1"], f0_ob["p1"], z_bot_lo, False, +1)

    chains = [
        [f0_ot] + br_top_out + [rev_pc(f1_ot)],
        [f1_ob] + br_bot_2 + [rev_pc(f0_ib)],
        [f0_it] + br_top_in + [rev_pc(f1_it)],
        [f1_ib] + br_bot_1 + [rev_pc(f0_ob)],
    ]
    return chains, (p0_ot, v0_ot, p1_ot, v1_ot, p1_ob, v1_ob, p0_ib, v0_ib, p0_it, v0_it, p1_it, v1_it, p1_ib, v1_ib, p0_ob, v0_ob)


def eval_cap_piece(pc, s_iv):
    # Evaluate cap piece at s in [0, 1] -> (pos, vel_s)
    if pc["kind"] == "line":
        d = v3_sub(pc["p1"], pc["p0"])
        pos = v3_add(pc["p0"], v3_scale(s_iv, d))
        return pos, d
    ang = fr_mul(s_iv, pc["theta"])
    ca, sa = fr_cos_sin(ang)
    pos = v3_add(pc["center"], v3_scale(pc["r"], v3_add(v3_scale(ca, pc["u_vec"]), v3_scale(sa, pc["v_vec"]))))
    vel = v3_scale(pc["len"], v3_add(v3_scale(fr_neg(sa), pc["u_vec"]), v3_scale(ca, pc["v_vec"])))
    return pos, vel


def verify_v1_stage6_caps(model, cert, st2):
    chains, _ = build_v1_caps(model, cert)
    all_pcs = []
    cap_len = fr_int(0)
    tol_junc = Fraction(1, 1000000000)  # 1e-9

    # 6A. Check total cap length, arc radii > 1, and all internal C^1 junctions
    for c_idx, ch in enumerate(chains):
        if len(ch) != 7:
            fr_fail("STAGE6_CAP", "each cap chain must have 7 pieces")
        for k in range(7):
            pc = ch[k]
            if pc["kind"] == "arc" and pc["r"][0] <= FONE:
                fr_fail("STAGE6_CAP", f"arc radius <= 1 at chain {c_idx} piece {k}")
            cap_len = fr_add(cap_len, pc["len"])
            all_pcs.append((c_idx, k, pc))
            # Check endpoint evaluation matches p0, p1 and t0, t1
            if k < 6:
                nxt = ch[k + 1]
                dp = v3_dist2(pc["p1"], nxt["p0"])
                dt = v3_dist2(pc["t1"], nxt["t0"])
                if dp[1] > tol_junc or dt[1] > tol_junc:
                    fr_fail("STAGE6_C1", f"junction mismatch chain {c_idx} {k}->{k+1}: dp={dp}, dt={dt}")

    if cap_len[1] > model.target_cap_ub[0]:
        fr_fail("STAGE6_LEN", f"cap length {cap_len[1]} > target {model.target_cap_ub[0]}")

    # 6B. Clamped unwinding transition-zone half-space separation (Col0 >= 2, Col1 <= -2)
    alpha_u = fr_inv(model.lam_h)
    trans_checks = [
        (1, 5, model.Z_1, True, False),   # Col0_in_bot riser (chain 1, k=5)
        (1, 6, model.Z_1, True, False),   # Col0_in_bot fillet
        (3, 5, model.Z_1, True, False),   # Col0_out_bot riser
        (3, 6, model.Z_1, True, False),   # Col0_out_bot fillet
        (1, 0, model.Z_1, False, False),  # Col1_out_bot fillet
        (1, 1, model.Z_1, False, False),  # Col1_out_bot riser
        (3, 0, model.Z_1, False, False),  # Col1_in_bot fillet
        (3, 1, model.Z_1, False, False),  # Col1_in_bot riser
        (0, 0, model.Z_1, True, True),    # Col0_out_top fillet
        (0, 1, model.Z_1, True, True),    # Col0_out_top riser
        (2, 0, model.Z_1, True, True),    # Col0_in_top fillet
        (2, 1, model.Z_1, True, True),    # Col0_in_top riser
        (0, 5, model.Z_1, False, True),   # Col1_out_top riser
        (0, 6, model.Z_1, False, True),   # Col1_out_top fillet
        (2, 5, model.Z_1, False, True),   # Col1_in_top riser
        (2, 6, model.Z_1, False, True),   # Col1_in_top fillet
    ]
    for c_idx, k_idx, Z1, is_col0, is_top in trans_checks:
        pc = chains[c_idx][k_idx]
        z_lo = Z1[0] if is_top else FZERO
        z_hi = fr_add(Z1, model.z2_off)[1] if is_top else model.z2_off[1]
        NS = 16
        for j in range(NS):
            s_iv = (Fraction(j, NS), Fraction(j + 1, NS))
            pos, _ = eval_cap_piece(pc, s_iv)
            zc_lo = pos[2][0] if pos[2][0] >= z_lo else z_lo
            if zc_lo > z_hi:
                zc_lo = z_hi
            zc_hi = pos[2][1] if pos[2][1] <= z_hi else z_hi
            if zc_hi < z_lo:
                zc_hi = z_lo
            ang = fr_neg(fr_mul((zc_lo, zc_hi), alpha_u))
            ca, sa = fr_cos_sin(ang)
            xw = fr_sub(fr_mul(ca, pos[0]), fr_mul(sa, pos[1]))
            if is_col0 and xw[0] < FTWO:
                fr_fail("STAGE6_TRANS", f"Col0 transition xw < 2 at ({c_idx},{k_idx}): {xw}")
            if (not is_col0) and xw[1] > -FTWO:
                fr_fail("STAGE6_TRANS", f"Col1 transition xw > -2 at ({c_idx},{k_idx}): {xw}")

    # Precompute piece cumulative arc offsets along each chain
    ch_cum_lo = []
    ch_cum_hi = []
    ch_tot_lo = []
    ch_tot_hi = []
    for c_idx in range(4):
        clo = [FZERO]
        chi = [FZERO]
        for k in range(7):
            clo.append(clo[-1] + chains[c_idx][k]["len"][0])
            chi.append(chi[-1] + chains[c_idx][k]["len"][1])
        ch_cum_lo.append(clo)
        ch_cum_hi.append(chi)
        ch_tot_lo.append(clo[-1])
        ch_tot_hi.append(chi[-1])

    # Pre-evaluate coarse bounding box of each cap piece ONCE!
    cap_bbox = [eval_cap_piece(all_pcs[idx_a][2], (FZERO, FONE))[0] for idx_a in range(28)]

    # 6C. All 28 x 28 cap-cap pairs (adaptive bisection, excluding same-chain arc < pi)
    min_cc_d2 = Fraction(100, 1)
    for idx_a in range(28):
        ca, ka, pca = all_pcs[idx_a]
        La_hi = pca["len"][1]
        pa_full = cap_bbox[idx_a]
        for idx_b in range(idx_a, 28):
            cb, kb, pcb = all_pcs[idx_b]
            Lb_hi = pcb["len"][1]
            same_ch = (ca == cb)
            # Instant coarse bounding-box prune before entering stack!
            d2_init = v3_dist2(pa_full, cap_bbox[idx_b])
            if d2_init[0] >= FFOUR:
                if d2_init[0] < min_cc_d2:
                    min_cc_d2 = d2_init[0]
                continue
            stack = [((FZERO, FONE), (FZERO, FONE), 0)]
            while stack:
                sa, sb, dep = stack.pop()
                if same_ch:
                    # max possible arc distance along chain between sa on ka and sb on kb
                    aa0 = ch_cum_lo[ca][ka] + sa[0] * pca["len"][0]
                    aa1 = ch_cum_hi[ca][ka] + sa[1] * pca["len"][1]
                    ab0 = ch_cum_lo[cb][kb] + sb[0] * pcb["len"][0]
                    ab1 = ch_cum_hi[cb][kb] + sb[1] * pcb["len"][1]
                    d1 = ab1 - aa0
                    if d1 < FZERO:
                        d1 = -d1
                    d2 = aa1 - ab0
                    if d2 < FZERO:
                        d2 = -d2
                    arc_hi = d1 if d1 >= d2 else d2
                    if arc_hi < FR_PI[0]:
                        continue
                pa, _ = eval_cap_piece(pca, sa)
                pb, _ = eval_cap_piece(pcb, sb)
                d2 = v3_dist2(pa, pb)
                if d2[0] >= FFOUR:
                    if d2[0] < min_cc_d2:
                        min_cc_d2 = d2[0]
                    continue
                if dep >= 16:
                    fr_fail("STAGE6_CC", f"cap-cap separation failed on ({ca},{ka}) vs ({cb},{kb}): d2={d2}")
                wa = (sa[1] - sa[0]) * La_hi
                wb = (sb[1] - sb[0]) * Lb_hi
                if wa >= wb:
                    sm = (sa[0] + sa[1]) * Fraction(1, 2)
                    stack.append(((sa[0], sm), sb, dep + 1))
                    stack.append(((sm, sa[1]), sb, dep + 1))
                else:
                    sm = (sb[0] + sb[1]) * Fraction(1, 2)
                    stack.append((sa, (sb[0], sm), dep + 1))
                    stack.append((sa, (sm, sb[1]), dep + 1))

    # 6D. All 28 cap pieces vs near-end body (m_cap turns from bottom & top) + analytic far-z bound!
    # Map chain endpoints to body strands:
    #   Chain 0: start=(top, Out, Col0), end=(top, Out, Col1)
    #   Chain 1: start=(bot, Out, Col1), end=(bot, In,  Col0)
    #   Chain 2: start=(top, In,  Col0), end=(top, In,  Col1)
    #   Chain 3: start=(bot, In,  Col1), end=(bot, Out, Col0)
    ch_ends = [
        (("top", True, False), ("top", True, True)),
        (("bot", True, True), ("bot", False, False)),
        (("top", False, False), ("top", False, True)),
        (("bot", False, True), ("bot", True, False)),
    ]
    # Compute analytic far-z turn cutoff m_cap so all body turns >= m_cap have |z_body - z_cap| > 2!
    # Bottom cap max z <= z2_off_hi + 0.1; Top cap min z >= Z_1 - 0.1.
    # For bottom body at u >= 2*pi*m_cap: z_body >= m_cap * step_z_lo - z_osc_ub.
    bot_cap_z_max = fr_add(model.z2_off, fr_rat(1, 2))[1]
    m_cap = 1
    while Fraction(m_cap, 1) * model.step_z[0] - model.z_osc_ub <= bot_cap_z_max + FTWO:
        m_cap += 1
    # Verify n >= 1 top-cap vs bottom-cap separation (Z_1 >> 2*m_cap*step_z + 10)
    if model.Z_1[0] <= Fraction(2 * m_cap + 4, 1) * model.step_z[1]:
        fr_fail("STAGE6_FARZ", "Z_1 too small for n>=1 cap separation")

    u_top_full = fr_mul_int(FR_TWO_PI, model.N_num)
    min_cb_d2 = Fraction(100, 1)
    vmax_strand = st2["vmax_hi"]
    N_cb_u = 16  # per turn
    du_c = fr_mul(FR_TWO_PI, fr_rat(1, N_cb_u))

    # Pre-evaluate coarse body intervals + midpoints ONCE (28x faster than inside cap loop!)
    body_cache = {}
    for is_top_ch, end_tag in [(False, "bot"), (True, "top")]:
        for is_o in [True, False]:
            for is_c1 in [False, True]:
                cells = []
                for m in range(m_cap):
                    u_base = fr_mul_int(FR_TWO_PI, m) if not is_top_ch else fr_sub(u_top_full, fr_mul_int(FR_TWO_PI, m + 1))
                    for jj in range(N_cb_u):
                        u_iv = fr_add(u_base, (fr_mul_int(du_c, jj)[0], fr_mul_int(du_c, jj + 1)[1]))
                        u_mid = (u_iv[0] + u_iv[1]) * _HALF
                        pbm, vbm, _ = model.eval_strand_lab(is_o, is_c1, (u_mid, u_mid), order=1)
                        cells.append((m, u_iv, pbm, vbm))
                body_cache[(end_tag, is_o, is_c1)] = cells

    cap_mid = [eval_cap_piece(all_pcs[idx_a][2], (_HALF, _HALF)) for idx_a in range(28)]

    for idx_a in range(28):
        ca, ka, pca = all_pcs[idx_a]
        is_top_ch = (ca in (0, 2))
        end_tag = "top" if is_top_ch else "bot"
        La_hi = pca["len"][1]
        a_cap = FZERO if pca["kind"] == "line" else fr_ceil(pca["len"][1] * pca["theta"][1])
        pam0, vam0 = cap_mid[idx_a]
        for is_o in [True, False]:
            s_idx = 0 if is_o else 1
            vmax_s = vmax_strand[s_idx]
            amax_s = st2["amax_hi"][s_idx]
            for is_c1 in [False, True]:
                bkey = (end_tag, is_o, is_c1)
                junc_start = (bkey == ch_ends[ca][0])
                junc_end = (bkey == ch_ends[ca][1])
                for m, u_iv, pbm0, vbm0 in body_cache[bkey]:
                    # Fast coarse Lipschitz prune using cached midpoints!
                    hu0 = fr_ceil((u_iv[1] - u_iv[0]) * _HALF)
                    d2_0 = v3_dist2(pam0, pbm0)
                    d_lip0 = fr_sqrt(d2_0)[0] - (La_hi * _HALF + vmax_s * hu0)
                    if d_lip0 >= FTWO:
                        dc = fr_floor(d_lip0 * d_lip0)
                        if dc < min_cb_d2:
                            min_cb_d2 = dc
                        continue
                    stack = [((FZERO, FONE), u_iv, pam0, vam0, pbm0, vbm0, 0)]
                    while stack:
                        sa, uu, pam, vam, pbm, vbm, dep = stack.pop()
                        if junc_start or junc_end:
                            if not is_top_ch:
                                b_arc_hi = uu[1] * vmax_s
                            else:
                                b_arc_hi = (u_top_full[1] - uu[0]) * vmax_s
                            skip = False
                            if junc_start:
                                c_arc_hi = ch_cum_hi[ca][ka] + sa[1] * pca["len"][1]
                                if c_arc_hi + b_arc_hi < FR_PI[0]:
                                    skip = True
                            if junc_end:
                                c_arc_hi = ch_tot_hi[ca] - (ch_cum_lo[ca][ka] + sa[0] * pca["len"][0])
                                if c_arc_hi + b_arc_hi < FR_PI[0]:
                                    skip = True
                            if skip:
                                continue
                        hs_r = fr_ceil((sa[1] - sa[0]) * _HALF)
                        hu_r = fr_ceil((uu[1] - uu[0]) * _HALF)
                        d2m = v3_dist2(pam, pbm)
                        d_lip = fr_sqrt(d2m)[0] - (La_hi * hs_r + vmax_s * hu_r)
                        if d_lip >= FTWO:
                            dc = fr_floor(d_lip * d_lip)
                            if dc < min_cb_d2:
                                min_cb_d2 = dc
                            continue
                        dx = fr_sub(pam[0], pbm[0])
                        dy = fr_sub(pam[1], pbm[1])
                        dz = fr_sub(pam[2], pbm[2])
                        d_t1 = min_quad_2d_box_lo(dx, dy, dz, vam[0], vam[1], vam[2], vbm[0], vbm[1], vbm[2], hs_r, hu_r)
                        rem2 = _HALF * (a_cap * hs_r * hs_r + amax_s * hu_r * hu_r)
                        d_lo = d_t1 - rem2
                        if d_lo >= FTWO:
                            dc = fr_floor(d_lo * d_lo)
                            if dc < min_cb_d2:
                                min_cb_d2 = dc
                            continue
                        if dep >= 22:
                            fr_fail("STAGE6_CB", f"cap-body failed ({ca},{ka}) vs {bkey} m={m}: d2m={d2m}, d_lo={d_lo}")
                        ws = (sa[1] - sa[0]) * La_hi
                        wu = (uu[1] - uu[0]) * vmax_s
                        if ws >= wu:
                            sm = (sa[0] + sa[1]) * _HALF
                            sl = (sa[0], sm)
                            sr = (sm, sa[1])
                            sml = (sl[0] + sl[1]) * _HALF
                            smr = (sr[0] + sr[1]) * _HALF
                            pl, vl = eval_cap_piece(pca, (sml, sml))
                            pr, vr = eval_cap_piece(pca, (smr, smr))
                            stack.append((sl, uu, pl, vl, pbm, vbm, dep + 1))
                            stack.append((sr, uu, pr, vr, pbm, vbm, dep + 1))
                        else:
                            um = (uu[0] + uu[1]) * _HALF
                            ul = (uu[0], um)
                            ur = (um, uu[1])
                            uml = (ul[0] + ul[1]) * _HALF
                            umr = (ur[0] + ur[1]) * _HALF
                            ql, wl, _ = model.eval_strand_lab(is_o, is_c1, (uml, uml), order=1)
                            qr, wr, _ = model.eval_strand_lab(is_o, is_c1, (umr, umr), order=1)
                            stack.append((sa, ul, pam, vam, ql, wl, dep + 1))
                            stack.append((sa, ur, pam, vam, qr, wr, dep + 1))

    return {
        "cap_len": cap_len,
        "m_cap": m_cap,
        "min_cc_d2": min_cc_d2,
        "min_cb_d2": min_cb_d2,
    }


def fr_fmt(x, digits=7):
    # Format Fraction without ever using float()!
    scale = 10 ** digits
    neg = x < FZERO
    ax = -x if neg else x
    v = (ax.numerator * scale) // ax.denominator
    ip = v // scale
    fp = v % scale
    return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"


def verify_v1_certificate(cert, run_positive_control=True):
    t0 = time.monotonic_ns()
    ctrl_L = None
    if run_positive_control:
        ctrl_L = verify_v1_positive_control()
    model = RatSuperhelix(cert)
    st2 = verify_v1_stage2_curv_len(model)
    st34 = verify_v1_stage3_stage4_body(model, st2)
    st5 = verify_v1_stage5_isotopy(model, cert)
    st6 = verify_v1_stage6_caps(model, cert, st2)
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    return {
        "ctrl_L": ctrl_L,
        "L_per_cross": st2["L_per_cross"],
        "k2_max_hi": st2["k2_max_hi"],
        "m_cut": st34["m_cut"],
        "body_leaves": st34["leaves"],
        "min_body_d2": st34["min_cert_d2"],
        "isotopy": st5,
        "caps": st6,
        "elapsed_int_ms": elapsed_ms,
    }


def main():
    cert_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "c22b_certificate.json"
    )
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    res = verify_v1_certificate(cert, run_positive_control=True)
    print("V1_PASS (Exact fractions.Fraction Interval Verifier)")
    print(f"  Stage 0 [Claude2026] ctrl L/c in [{fr_fmt(res['ctrl_L'][0])}, {fr_fmt(res['ctrl_L'][1])}]")
    print(f"  Stage 1 Schema: N={cert['N_num']}/{cert['N_den']}, K={len(cert['bOut_nums'])}, T(2, {4*int(cert['N_num'])}n+1)")
    print(f"  Stage 2 L/c in [{fr_fmt(res['L_per_cross'][0])}, {fr_fmt(res['L_per_cross'][1])}] <= {cert['target_ub_num']}/{cert['target_ub_den']}")
    print(f"          max kappa^2 <= ({fr_fmt(res['k2_max_hi'][0], 5)}, {fr_fmt(res['k2_max_hi'][1], 5)}) < 1")
    print(f"  Stage 3-4 Body sep: m_cut={res['m_cut']}, leaves={res['body_leaves']}, min cert d^2 >= {fr_fmt(res['min_body_d2'], 6)}")
    iso = res["isotopy"]
    print(f"  Stage 5 Isotopy: min_x1>={fr_fmt(iso['min_x1'],4)}, r2^2<={fr_fmt(iso['max_r2_sq'],4)}, r1^2>={fr_fmt(iso['min_r1_sq'],4)}, "
          f"wlock>={fr_fmt(iso['min_wlock'],4)}, sh>=({fr_fmt(iso['min_sh1'],4)},{fr_fmt(iso['min_sh2'],4)})")
    caps = res["caps"]
    print(f"  Stage 6 Caps (28 pcs): len in [{fr_fmt(caps['cap_len'][0],4)}, {fr_fmt(caps['cap_len'][1],4)}] <= {cert['target_cap_len_ub_num']}, "
          f"min_cc_d2>={fr_fmt(caps['min_cc_d2'],5)}, min_cb_d2>={fr_fmt(caps['min_cb_d2'],5)}, m_cap={caps['m_cap']}")
    print(f"  Elapsed: {res['elapsed_int_ms']} ms")


if __name__ == "__main__":
    main()
