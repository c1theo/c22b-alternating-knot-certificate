# Exact Dual-Verified Upper Bound for the Tight Alternating Knot Constant: $C_{22b} \le 696197/100000 = 6.96197$

Author: Theo Coleman  
Date: 2026-12-29

This repository contains the exact rational certificate, mathematical proof, and two algorithmically orthogonal, zero-float, pure Python 3 standard-library interval verifiers proving the unconditional upper bound:
$$C_{22b} \le \frac{696197}{100000} = 6.96197$$
on the tight alternating knot constant $C_{22b}$ (unit-tube-radius ropelength per crossing), improving the previous unrefereed bound $6.961982326570$ (`[Schoen2026-22b]`) by $-0.00001233$, `[Tir2026-22b-v3]` ($696234/100000 = 6.96234$) by $-37/100000 = -0.00037$, and the Palomar-verified Lean bound $69688/10000 = 6.9688$ (`[Du2026-22b-v2]`) by $-683/100000 = -0.00683$.

## Construction Summary

- **Family:** 24-harmonic ($K = 24$) half-pitch screw-interleaved ($\phi = \pi$) four-strand superhelix at rational twist $N = 46/3$ ($\gcd(46, 3) = 1$), producing explicit $C^{1,1}$ simple closed curves $\Gamma_n \subset \mathbb{R}^3$ of unit thickness ($\tau(\Gamma_n) \ge 1$) ambient isotopic to the alternating $(2, 184n + 1)$-torus knot $T(2, 184n + 1)$ for every integer $n \ge 1$.
- **Exact rational parameters (`c22b_certificate.json`, zero JSON floats, denominator $D = 10^9$):**
  - $N = 46/3$, $K = 24$, $\phi = \pi$, $R = 2846729000 / 10^9$, $b_{\mathrm{eff}} = 315300287 / 10^9$, $\lambda = 999998000 / 10^9$, $c_{\mathrm{shear}} = 9/20$.
- **28-piece $C^{1,1}$ cap closure (strictly $n$-independent):**
  - Four 7-piece chains ($r_f = 21/20 > 1$, $r_{\mathrm{turn}} = 13/10 > 1$), with exact $(3, 4, 5)$-Pythagorean horizontal circular bow bridges ($\sin\alpha = 4/5$, $\cos\alpha = 3/5$, $R_{\mathrm{bow}} > 3 > 1$) on the bottom swap chains, yielding total cap length $\in [76.2295, 76.2295] \le 77$.
- **Ropelength bound:** For every integer $n \ge 1$,
  $$L(\Gamma_n) \le \frac{696197}{100000}(184n) + 77 < \frac{696197}{100000}(184n + 1) + 77.$$
  Since $\mathrm{cr}(T(2, 184n + 1)) = 184n + 1$ (Murasugi, 1987, Theorems A and B), dividing by $184n + 1$ and letting $n \to \infty$ gives $C_{22b} \le 696197/100000 = 6.96197$.

## Dual Independent Zero-Float Verification

Two separately written, AST-audited, zero-float, zero-`/` (`ast.Div`), zero-`assert` pure Python 3 stdlib verifiers (`0` shared non-`main` definitions) independently verify the entire certificate under `python3 -B -O -I -S -W error`:

| Check | Verifier V1 (`verify_c22b_v1.py`) | Verifier V2 (`verify_c22b_v2.py`) | 100-digit `mpmath` Cross-Check |
| ----- | --------------------------------- | --------------------------------- | ------------------------------ |
| Arithmetic engine | Exact `fractions.Fraction` ($2^{56}$ dyadic) | Pure Python `int` ($2^{64}$ fixed-point, `fractions` banned) | 100-digit `mpmath` |
| $\pi$ & trig | 2-term Machin $\pi$, Taylor-18 | 3-term Takano $\pi$, Taylor-3 + table | Native 100-digit |
| Body quadrature | Lab-frame midpoint-Taylor-2 ($640$ half-period cells) | Rotation-invariant Frenet trapezoid-Peano ($1024$ half-period cells) | 2048-pt Gauss/trapezoid |
| Stage 0 `[Claude2026]` control | $L/c \in [7.2012585, 7.2012585]$ | $L/c \in [7.2012585, 7.2012585]$ | $7.2012585385\ldots$ |
| Stage 2 body $L/c$ | $[6.9619597, 6.9619660] \le 696197/100000$ | $[6.9619614, 6.9619643] \le 696197/100000$ | $6.9619628937\ldots$ |
| Stage 2 $\max \kappa^2$ (out, in) | $(0.32504, 0.99860) < 1$ | $(0.31419, 0.99757) < 1$ | $(0.30621, 0.94001) < 1$ |
| Stage 3-4 body separation | $m_{\mathrm{cut}} = 4$, $24{,}037$ leaves, $d^2 \ge 4.000000$ | $m_{\mathrm{cut}} = 4$, $33{,}430$ leaves, $d^2 \ge 4.000000$ | $\min d^2 = 4.000011 > 4$ |
| Stage 5 unwinding isotopy | $\min x_1 \ge 0.9284$, $r_2^2 \le 0.0173$, $r_1^2 \ge 3.6167$, wlock $\ge 1.8964$, sh $\ge (0.1227, 0.2925)$ | $\min x_1 \ge 0.9302$, $r_2^2 \le 0.0171$, $r_1^2 \ge 3.6213$, wlock $\ge 1.8999$, sh $\ge (0.1266, 0.2939)$ | Confirmed |
| Stage 6 caps (28 pieces) | len $\in [76.2295, 76.2295] \le 77$, $d_{\mathrm{cc}}^2 \ge 4.00028$, $d_{\mathrm{cb}}^2 \ge 4.00000$, $m_{\mathrm{cap}} = 3$ | len $\in [76.2295, 76.2295] \le 77$, $d_{\mathrm{cc}}^2 \ge 4.00112$, $d_{\mathrm{cb}}^2 \ge 4.00000$, $m_{\mathrm{cap}} = 3$ | $d_{\mathrm{cc}}^2 = 4.0289$, $d_{\mathrm{cb}}^2 = 4.0001$, len $= 76.2295$ |
| Polyak-Viro $v_2$ sanity check | N/A | N/A | $n=1$: $4278 = (185^2-1)/8$; $n=2$: $17020 = (369^2-1)/8$ |

## Reproduction Commands

Requires only Python 3.10+ standard library for the primary verifiers, AST audit, and hostile negative controls (and `mpmath` optionally for the 100-digit cross-check):

```bash
# 1. Verify file integrity
sha256sum -c SHA256SUMS.txt

# 2. AST structural & zero-float audit (zero shared non-main defs, zero floats/Div/assert, fractions banned in V2)
python3 audit_verifiers_ast.py

# 3. Verifier V1 (exact fractions.Fraction intervals, isolated mode, warnings as errors)
python3 -B -O -I -S -W error verify_c22b_v1.py

# 4. Verifier V2 (pure-integer 2^64 intervals, fractions banned, isolated mode, warnings as errors)
python3 -B -O -I -S -W error verify_c22b_v2.py

# 5. Hostile negative-control suite (28 planted-error mutations rejected by BOTH V1 and V2)
python3 test_negative_controls.py

# 6. Independent 100-digit mpmath + exact Polyak-Viro v_2 invariant cross-check (optional, requires mpmath)
python3 crosscheck_mpmath_100.py
```

## Files

- `c22b_certificate.json`: Exact rational certificate (zero floating-point literals, denominator $10^9$).
- `verify_c22b_v1.py`: Verifier V1 (exact `fractions.Fraction` dyadic intervals).
- `verify_c22b_v2.py`: Verifier V2 (pure Python `int` $2^{64}$ fixed-point intervals, `fractions` banned).
- `audit_verifiers_ast.py`: AST verifier checking zero shared non-`main` definitions, zero floats, zero `ast.Div`, zero `assert`, and `fractions` ban in V2.
- `test_negative_controls.py`: 28-mutation hostile negative-control suite targeting Stages 1 through 6 on both V1 and V2.
- `crosscheck_mpmath_100.py`: 100-digit `mpmath` independent evaluator + exact Polyak-Viro $v_2$ knot invariant check for $n = 1$ ($T(2, 185)$) and $n = 2$ ($T(2, 369)$).
- `PROOF.md`: Self-contained mathematical proof of $C_{22b} \le 696197/100000 = 6.96197$.
- `SHA256SUMS.txt`: SHA-256 manifest of all repository files.
- `CITATION.cff`, `LICENSE`: MIT license and citation metadata.
