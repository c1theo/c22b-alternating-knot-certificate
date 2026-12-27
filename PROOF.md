# Self-Contained Unconditional Proof of $C_{22b} \le 696197/100000 = 6.96197$

Author: Theo Coleman  
Date: 2026-12-29

## Theorem

Let $C_{22b}$ denote the tight alternating knot constant, defined as the largest constant $b_o$ such that $R(K) \ge b_o\,\mathrm{cr}(K)$ for every nontrivial alternating knot or link $K$, where $R(K)$ is the unit-tube-radius ropelength of $K$ (Cantarella, Kusner, and Sullivan, 2002) and $\mathrm{cr}(K)$ is its crossing number. Then:
$$C_{22b} \le \frac{696197}{100000} = 6.96197.$$

More precisely, for every integer $n \ge 1$, there exists an explicit $C^{1,1}$ simple closed curve $\Gamma_n \subset \mathbb{R}^3$ ambient isotopic to the alternating $(2, 184n + 1)$-torus knot $T(2, 184n + 1)$ having global thickness $\tau(\Gamma_n) \ge 1$ and contour length:
$$L(\Gamma_n) \le \frac{696197}{100000}\,(184n) + 77 < \frac{696197}{100000}\,(184n + 1) + 77.$$
Since $184n + 1 \ge 185$ is odd, $T(2, 184n + 1)$ admits a reduced alternating diagram with $184n + 1$ crossings, so $\mathrm{cr}(T(2, 184n + 1)) = 184n + 1$ (Murasugi, 1987, Theorems A and B). Dividing by $184n + 1$ and taking $n \to \infty$ yields $C_{22b} \le 696197/100000 = 6.96197$.

## 1. Exact Rational Four-Strand Superhelix Body

All construction parameters are stored as exact integers over denominator $D = 10^9$ in `c22b_certificate.json` (zero floating-point literals):

- Rational twist ratio: $N = N_{\mathrm{num}} / N_{\mathrm{den}} = 46 / 3$ with $\gcd(46, 3) = 1$.
- Half-pitch screw interleaving: $\phi = \pi$ (`phi_over_pi = 1`).
- Centerline helix parameters: $R = 2846729000 / 10^9$, $b_{\mathrm{eff}} = 315300287 / 10^9$, scale $\lambda = 999998000 / 10^9$.
- Derived geometric constants: $h = N b_{\mathrm{eff}}$, $H = \sqrt{R^2 + h^2}$, $R_s = R / H$, $h_s = h / H$.
- Harmonic order: $K = 24$ Fourier harmonics per strand (`aOut`, `bOut`, `tOut` for the outer strand $i = 1$; `aIn`, `bIn`, `tIn` for the inner strand $i = 2$).

For each strand $i \in \{1, 2\}$ of Column 0 (`Col0`), define the $2\pi$-periodic $C^\infty$ modulation functions:
$$f_A^{(i)}(u) = a_{i,0} + \sum_{k=1}^{24} a_{i,k}\cos(k u), \qquad
  f_B^{(i)}(u) = \sum_{k=1}^{24} b_{i,k}\sin(k u), \qquad
  f_T^{(i)}(u) = \sum_{k=1}^{24} t_{i,k}\sin(k u).$$
With superhelix angle $t(u) = u / N$ and cylindrical frame $e_r(t) = (\cos t, \sin t, 0)$, $e_\theta(t) = (-\sin t, \cos t, 0)$, $e_z = (0, 0, 1)$, the Column 0 strands are:
$$\gamma_{0,i}(u) = \lambda\Big((R + f_A^{(i)}(u))\,e_r(t) + (R_s f_T^{(i)}(u) - h_s f_B^{(i)}(u))\,e_\theta(t) + (b_{\mathrm{eff}} u + h_s f_T^{(i)}(u) + R_s f_B^{(i)}(u))\,e_z\Big).$$
Column 1 (`Col1`) is the image of `Col0` under the rigid half-pitch screw isometry:
$$S_\pi(x, y, z) = \Big(R_z\Big(\pi + \frac{\pi}{N}\Big)(x, y),\; z + \lambda \pi b_{\mathrm{eff}}\Big), \qquad \gamma_{1,i}(u) = S_\pi(\gamma_{0,i}(u)).$$
For block count $n \ge 1$, the finite body consists of all four strands restricted to $u \in [0, 2\pi N_{\mathrm{num}} n] = [0, 92\pi n]$, spanning $N_{\mathrm{den}} n = 3n$ full revolutions of the superhelix centerline and total vertical block height $Z_n = 2\pi N_{\mathrm{den}} n \lambda h$.

### Exact Symmetries of the Infinite Body

1. **One-turn screw periodicity:** $S_\pi^2 = R_z(2\pi/N) + T_z(2\pi \lambda b_{\mathrm{eff}})$ satisfies $\gamma_{j,i}(u + 2\pi) = S_\pi^2(\gamma_{j,i}(u))$ for $j \in \{0, 1\}$ and $i \in \{1, 2\}$.
2. **Column-swap isometry:** $S_\pi$ maps `Col0` rigidly onto `Col1`, and $S_\pi(\text{Col1}) = S_\pi^2(\text{Col0}) = \text{Col0}$ on the infinite periodic body. Thus `Col1` has identical arc length and curvature to `Col0`, and every pairwise distance between points of the infinite body reduces to a pair whose first point lies on `Col0` with $u \in [0, 2\pi)$.
3. **$C_2$ involution symmetry:** Since $f_A^{(i)}$ is even and $f_B^{(i)}, f_T^{(i)}$ are odd, the $180^\circ$ rotation $R_x(\pi)(x, y, z) = (x, -y, -z)$ satisfies $\gamma_{0,i}(-u) = R_x(\pi)\gamma_{0,i}(u)$ and $R_x(\pi) S_\pi(\gamma_{0,i}(v)) = S_\pi(\gamma_{0,i}(-v - 2\pi))$. Consequently:
   - Speed $\|\gamma'_{0,i}(u)\|$ and curvature $\kappa_i(u)^2$ are even functions of $u$, so certification on $[0, \pi]$ implies certification on $[0, 2\pi]$.
   - Every infinite-body pair reduces by $S_\pi$, $S_\pi^2$, and $R_x(\pi)$ to $u \in [0, \pi]$ on `Col0` against $v \in [0, 2\pi] + 2\pi m$ ($m \in \mathbb{Z}$) on all four strands.

## 2. Unit-Thickness Criterion (CKS 2002 / Schur Bow Lemma)

By Cantarella, Kusner, and Sullivan (2002), a $C^{1,1}$ simple closed curve $\Gamma \subset \mathbb{R}^3$ has global thickness $\tau(\Gamma) \ge 1$ if and only if:
1. Its curvature satisfies $\kappa(s) \le 1$ almost everywhere (strictly $\kappa(s)^2 < 1$ on the smooth body and $\kappa = 1/r \le 20/21 < 1$ on every circular arc of the caps, $\kappa = 0$ on straight cap segments), and
2. Every doubly-critical self-distance chord has length $\ge 2$.

By Schur's bow lemma, any two points on a $C^{1,1}$ curve with $\kappa \le 1$ separated by intrinsic arc length $\Delta s \in (0, \pi)$ cannot form a doubly-critical chord (the local radius of curvature prevents self-contact within arc distance $\pi$, as the chord length satisfies $d \ge 2\sin(\Delta s / 2)$ and the tangent angle turns by less than $\pi$). Therefore, certifying:
- $\kappa^2 < 1$ everywhere on the body and all cap pieces, and
- $\|\Gamma(p) - \Gamma(q)\|^2 \ge 4$ for every pair of points $(p, q)$ on $\Gamma_n$ whose shorter intrinsic arc distance is at least $\pi$
unconditionally proves $\tau(\Gamma_n) \ge 1$.

## 3. Body Length, Curvature, and Separation Certification

Both independent zero-float verifiers (`verify_c22b_v1.py` in exact `fractions.Fraction` intervals and `verify_c22b_v2.py` in pure-integer $2^{64}$ fixed-point intervals, zero `fractions` import) certify:

1. **Stage 0 (Prior-Record Positive Control):** Reproduces the straight unequal double-helix parameters of `[Claude2026]` ($a_1 = 1.934060$, $a_2 = 0.075486$, $b = 0.322721$) with per-crossing length in $[7.2012585, 7.2012586]$, curvature $\le 1$, and separation $\ge 4$.
2. **Stage 2 (Curvature & Body Length):**
   - Over $u \in [0, \pi]$ (and hence $[0, 2\pi]$ by $C_2$ symmetry), exact interval enclosures prove $\max \kappa_{\mathrm{out}}^2 \le 0.32504 < 1$ (V1) / $\le 0.31419 < 1$ (V2) and $\max \kappa_{\mathrm{in}}^2 \le 0.99860 < 1$ (V1) / $\le 0.99757 < 1$ (V2) everywhere (100-digit `mpmath`: $0.30621$ and $0.94001$).
   - The per-crossing body length $(L_1 + L_2) / 2$ (since one $n = 1$ block has $4 N_{\mathrm{num}} = 184$ crossings and total length $2 N_{\mathrm{num}}(L_1 + L_2)$) is rigorously enclosed strictly below $696197/100000 = 6.96197$:
     - 100-digit `mpmath`: $6.96196289369103\ldots < 6.96197$.
     - Verifier V1 (`Fraction`, 640 half-period midpoint-Taylor-2 cells): $[6.9619597, 6.9619660] \le 696197/100000$.
     - Verifier V2 (pure-int $2^{64}$, 1024 half-period rotation-invariant trapezoid-Peano cells): $[6.9619614, 6.9619643] \le 696197/100000$.
3. **Stage 3 (Analytic Far-$z$ Body Separation):** Let $M_z$ be the certified upper bound on $|\lambda(h_s f_T(u) + R_s f_B(u))|$ across both strands. For any shift $|m| > m_{\mathrm{cut}} = 4$, $(|m| - 1)\cdot 2\pi\lambda b_{\mathrm{eff}} - \lambda\pi b_{\mathrm{eff}} > 2 M_z + 2$, guaranteeing $|z(v) - z(u)| > 2$ and hence $d^2 > 4$ analytically for all $n \ge 1$.
4. **Stage 4 (Adaptive 2D Branch-and-Bound Body Separation):** For all 6 strand pairs (`11`, `22`, `12`, `X11`, `X12`, `X22`) and all shifts $m \in [-4, 4]$, adaptive 2D branch-and-bound with exact Cauchy-Schwarz Taylor-1 lower bounds certifies $d^2 \ge 4$ on every box not strictly inside the same-strand arc-$<\pi$ neighborhood.

## 4. Explicit 28-Piece $C^{1,1}$ Cap Closure

At $u = 0$ and $u = 2\pi N_{\mathrm{num}} n$, $f_B = f_T = f_A' = 0$, so `Col0`'s two endpoints lie on the $+x$-axis with tangents strictly in the $yz$-plane and positive vertical component ($t_z > 0.67$). By $S_\pi$ rigidity, `Col1`'s endpoints are identical up to rotation by $\pi + \pi/N$ and vertical shift $\lambda \pi b_{\mathrm{eff}}$.

We close the four top ends and four bottom ends with four 7-piece $C^{1,1}$ chains (28 elementary pieces total, geometry strictly independent of $n$):

- **Top outer chain (`Col0 Out top` $\to$ `Col1 Out top`):** vertical-plane fillet arc ($r_f = 21/20$), vertical riser, quarter-circle ($r_t = 13/10$), straight horizontal deck at $z_{\mathrm{top,out}}$, quarter-circle ($r_t = 13/10$), vertical riser, reversed fillet arc ($r_f = 21/20$).
- **Top inner chain (`Col0 In top` $\to$ `Col1 In top`):** identical 7-piece planar arch at lower deck height $z_{\mathrm{top,in}} = z_{\mathrm{top,out}} - 12/5$.
- **Bottom swap chain 1 (`Col1 Out bot` $\to$ `Col0 In bot`):** fillet ($r_f = 21/20$), vertical riser, quarter-circle ($r_t = 13/10$) turning into horizontal tangent deflected by angle $-\arcsin(4/5)$ (exact Pythagorean triple $(3, 4, 5)$: $\cos\alpha = 3/5, \sin\alpha = 4/5$), horizontal circular bow arc of radius $R_{\mathrm{bow}} > 3 > 1$ at $z_{\mathrm{bot,hi}}$, quarter-circle ($r_t = 13/10$), vertical riser, reversed fillet ($r_f = 21/20$).
- **Bottom swap chain 2 (`Col1 In bot` $\to$ `Col0 Out bot`):** symmetric 7-piece horizontal circular bow bridge at $z_{\mathrm{bot,lo}} = z_{\mathrm{bot,hi}} - 12/5$, bowing in the opposite direction $+\arcsin(4/5)$.

Both verifiers rigorously certify:
- Every circular arc has radius $\ge 21/20 > 1$ (so $\kappa \le 20/21 < 1$ everywhere on the caps).
- All 32 $C^1$ position and unit-tangent junctions match within exact interval enclosures ($< 10^{-9}$ squared residual; exact algebraically).
- All $28 \times 28$ cap-cap pairs (excluding same-chain arc $< \pi$) satisfy $d^2 \ge 4$ (certified $\ge 4.00028$ in V1, $\ge 4.00112$ in V2).
- All $28 \times 8$ cap-body pairs over the near-end $m_{\mathrm{cap}} = 3$ turns (excluding junction arc $< \pi$) satisfy $d^2 \ge 4$ (certified $\ge 4.00000$), while all body turns beyond $m_{\mathrm{cap}} = 3$ and top-cap vs bottom-cap for all $n \ge 1$ are separated vertically by $> 2$ analytically.
- Total cap length is strictly $n$-independent and enclosed in $[76.2295, 76.2295] \le 77$.

## 5. Ambient Isotopy to $T(2, 184n + 1)$

Apply the smooth unwinding diffeomorphism $\Psi(x, y, z) = (R_z(-z / (\lambda h))(x, y), z)$ on the body zone $z \in [0, Z_n]$ (clamped continuously to constant rotations for $z \le 0$ and $z \ge Z_n$). Stage 5 and Stage 6B of both verifiers certify:

1. **Half-space separation:** $\Psi_x(\text{Col0}) \ge 0.93 > 4/5 > 0$ on the entire body, and $\ge 2 > 0$ on `Col0`'s transition-zone fillets and risers. By $S_\pi$-symmetry, $\Psi(\text{Col1}) = R_z(\pi)\Psi(\text{Col0})$ lies strictly in $\{x \le -0.93 < 0\}$, so the two unwound columns remain strictly disjoint in opposite half-spaces.
2. **Disjoint annulus:** Around $(\lambda R, 0)$, the unwound inner strand satisfies $r_{\mathrm{in}}^2 \le 0.0172 < 1/25$, while the unwound outer strand satisfies $r_{\mathrm{out}}^2 \ge 3.62 > 81/25$.
3. **Strict winding lock:** $(x_{\mathrm{out}} - \lambda R)\cos u - y_{\mathrm{out}}\sin u \ge 1.89 > 3/2 > 0$ for all $u \in [0, 2\pi]$, locking the winding number of `Col0 Outer` around `Col0 Inner` to exactly $-1$ full turn per $2\pi$ period ($-46n$ turns per column, i.e., $92n$ half-twists per column).
4. **Inner $z$-monotonicity & sheared-height monotonicity:** With $c_{\mathrm{shear}} = 9/20$, $dz_{\mathrm{in}}/du \ge 0.24 > 1/10$ and $d(z + c_{\mathrm{shear}} y_w)/du > 0$ strictly for both outer ($\ge 0.12$) and inner ($\ge 0.29$) strands. Thus the sheared-height projection realizes each unwound column as a monotone 2-strand braid of exactly $92n$ half-twists of identical sign.
5. **Closure to $T(2, 184n + 1)$:** Connecting the top ends by the unlinked nested planar arches (`Out-Out` above `In-In`) and the bottom ends by the single-crossing horizontal-bow swap (`Col1 Out -> Col0 In` above `Col1 In -> Col0 Out`, adding $+1$ half-twist of matching sign) closes the two $92n$-half-twist columns into a single simple closed curve ambient isotopic to the alternating torus knot $T(2, 184n + 1)$.

As an independent topological sanity check, `crosscheck_mpmath_100.py` computes the exact Polyak-Viro second Vassiliev invariant $v_2$ directly from the closed 3D polygonal coordinates of $\Gamma_1$ and $\Gamma_2$, obtaining $v_2(\Gamma_1) = 4278 = (185^2 - 1)/8$ and $v_2(\Gamma_2) = 17020 = (369^2 - 1)/8$ identically.

## References

- Cantarella, J., Kusner, R. B., and Sullivan, J. M. (2002). *On the minimum ropelength of knots and links*. Inventiones Mathematicae, 150(2), 257-286.
- Murasugi, K. (1987). *Jones polynomials and classical conjectures in knot theory*. Topology, 26(2), 187-194.
- Polyak, M., and Viro, O. (1994). *Gauss diagram formulas for Vassiliev invariants*. International Mathematics Research Notices, 1994(11), 445-453.
