#!/usr/bin/env python3
"""
Certified verification script for PC-004206 partial result:
  - Theorem 1: Exact 2/3-rule spherical Galerkin dealiasing energy conservation,
    rigorous per-shell modal dissipation-closure bounds (all retained shells
    incl. shell 43 at N=128) alongside shell-center statistics, conditional
    incomplete-Gamma missed-dissipation model fractions, Gauss-circle
    shell-multiplicity correction (full shell 5 requires K > sqrt(29), N >= 17),
    and Jensen-inequality inflation of sample-averaged k_max * eta_K.
  - Theorem 2: Exact weighted log-log OLS viscous-dissipation bias identity,
    continuum closed-form bias functions Phi_gamma(delta) (uniform-k) and
    Phi_gamma^log(delta) (log-uniform), exact asymptotic limits (O(1)
    inconsistency vs O(1/ln^2(1/delta))), and certified minimum grid sizes
    N_min to separate GS95 (-5/3) from Boldyrev (-3/2) for BOTH continuum
    measures and discrete integer Fourier bins k=4..k2.
  - Theorem 3: Exact one-parameter RMHD rescaling-symmetry family (including
    exact delta > 0 tearing-separation threshold; finite-Rm factor scoped to
    model assumptions), exact pointwise alignment--cross-helicity--residual-
    energy inequalities (incl. collinear equality cases such as a=(2,0,0),
    b=(1,0,0)), exact OU + Alfven-wave detuning Langevin injection theorem
    (continuous and discrete, model assumptions stated), and global-frame
    magnetic-field-line-wandering broadening of k_par_rms.
  - Theorem 4: Audited finite-sample reanalysis of all 7 sanitized 3D MHD DNS
    runs stored in data/dns_runs.json.gz (3 unresolved initial runs, 1
    matched-nu refinement run with common-wavenumber comparison and transient
    caveats, and 3 resolved runs with K_int*eta_K in [1.098, 1.150]), using
    actual recorded precision intervals (6-sig eps_u+eps_b cross-checked for
    overlap/containment against 8-sig ts_eps mean, 8-sig E_tot and E_kz).
  - Negative / tamper self-tests (10/10, unexpected-pass check outside handler).

All analytical bounds and limits are certified using 265-bit (dps=80)
python-flint ball arithmetic (flint.arb) with strict outward decimal rounding.
"""

from __future__ import annotations

import cmath
import contextlib
import copy
import gzip
import hashlib
import io
import json
import math
import pathlib
import random
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, getcontext
from fractions import Fraction

import flint

getcontext().prec = 100
flint.ctx.dps = 80
arb = flint.arb
acb = flint.acb

EXPECTED_GZ_SHA256 = "e21b7191075f74e434884f8802567b2689587fcdc29ae251c36900cf02e0be56"
EXPECTED_RAW_SHA256 = "38c8da6fd5c3c004b16e4e6c15ad3349129ed1f6f0041a9cf35278645517068f"


def arb_bounds_dec(x: arb) -> tuple[Decimal, Decimal]:
    """Return strict outward Decimal (lo, hi) enclosing the arb ball x."""
    lo_f = x.lower()
    hi_f = x.upper()
    lo_d = Decimal(lo_f.str(65, radius=False).replace("[", "").replace("]", "").strip())
    hi_d = Decimal(hi_f.str(65, radius=False).replace("[", "").replace("]", "").strip())
    eps = Decimal("1e-60") * max(Decimal(1), abs(lo_d), abs(hi_d))
    return lo_d - eps, hi_d + eps


def floor_str(x: arb, digits: int = 6) -> str:
    lo, _ = arb_bounds_dec(x)
    q = Decimal(10) ** (-digits)
    return str(lo.quantize(q, rounding=ROUND_FLOOR))


def ceil_str(x: arb, digits: int = 6) -> str:
    _, hi = arb_bounds_dec(x)
    q = Decimal(10) ** (-digits)
    return str(hi.quantize(q, rounding=ROUND_CEILING))


def assert_arb_eq(a: arb, b: arb, tol: str = "1e-50", msg: str = "") -> None:
    diff = abs(a - b)
    assert diff.upper() < arb(tol), f"arb mismatch {msg}: |a-b|={diff}, tol={tol}"


def sig_ulp_ball(x: float, sig_digits: int) -> arb:
    """Outward ball enclosing a float formatted at C++ std::setprecision(sig_digits) (defaultfloat).

    Uses half-ulp = 5 * 10^(floor(log10|x|) - sig_digits) plus a 1e-14*|x| IEEE-754 guard.
    At a power-of-10 rounding boundary this is conservative (at most 10x wider than needed).
    Exact 0.0 returns arb(0) (callers must verify 0.0 is mathematically exact, not underflowed).
    """
    val = arb(repr(x))
    if x == 0.0:
        return val
    d = abs(Decimal(repr(x)))
    mant = f"{d:e}".split("e")[0].replace(".", "").rstrip("0")
    assert len(mant) <= sig_digits, f"value {x!r} has {len(mant)} sig digits > {sig_digits}"
    e = d.adjusted()
    half_ulp = arb(f"5e{e - sig_digits}")
    rad = half_ulp + abs(val) * arb("1e-14")
    return arb(val.mid(), val.rad() + rad)


def legacy_rel_ulp_ball(x: float) -> arb:
    """Deprecated rev-1 1e-6 rel + 1e-12 abs ball (retained solely for negative/tamper test #8)."""
    val = arb(repr(x))
    rad = abs(val) * arb("1e-6") + arb("1e-12")
    return arb(val.mid(), val.rad() + rad)


def exact_shell_stats(N: int) -> dict[int, tuple[int, int, int]]:
    """Exact 2D lattice shell stats {kp: (N_2D, min_kp2, max_kp2)} for 0 < kx^2+ky^2 < (N/3)^2."""
    kmax = N // 3
    N2 = N * N
    raw: dict[int, list[int]] = {}
    for kx in range(-(kmax + 1), kmax + 2):
        for ky in range(-(kmax + 1), kmax + 2):
            kp2 = kx * kx + ky * ky
            if kp2 == 0 or 9 * kp2 >= N2:
                continue
            kp = int(math.floor(math.sqrt(kp2) + 0.5))
            assert abs(kp - math.sqrt(kp2)) < 0.5, f"half-integer rounding ambiguity at kp2={kp2}"
            if kp not in raw:
                raw[kp] = [0, kp2, kp2]
            raw[kp][0] += 1
            if kp2 < raw[kp][1]:
                raw[kp][1] = kp2
            if kp2 > raw[kp][2]:
                raw[kp][2] = kp2
    return {k: (v[0], v[1], v[2]) for k, v in sorted(raw.items())}


def shell_counts(N: int) -> list[int]:
    """Exact 2D lattice counts N_2D(kp) for kp in [0..K_int] inside 9*(kx^2+ky^2) < N^2."""
    kmax = N // 3
    st = exact_shell_stats(N)
    cnt = [0] * (kmax + 1)
    for kp in range(1, kmax + 1):
        cnt[kp] = st[kp][0]
    return cnt


def ols_line(xs: list[float], ys: list[float]) -> tuple[float, float, float, float]:
    """Return (slope, intercept, stderr_slope, r2)."""
    n = len(xs)
    assert n >= 3
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    syy = sum((y - my) ** 2 for y in ys)
    slope = sxy / sxx
    intercept = my - slope * mx
    sse = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
    se = math.sqrt((sse / max(1, n - 2)) / sxx)
    r2 = 1.0 - sse / syy if syy > 0 else 0.0
    return slope, intercept, se, r2


def loglog_fit_window(x: list[float], y: list[float], xmin: float, xmax: float) -> tuple[float, float, float, int]:
    pts = [(math.log(a), math.log(b)) for a, b in zip(x, y) if xmin <= a <= xmax and a > 0 and b > 0]
    s, _, se, r2 = ols_line([p[0] for p in pts], [p[1] for p in pts])
    return s, se, r2, len(pts)


def ols3_exp(ks: list[float], ys: list[float], eta: float, gamma: float) -> tuple[float, float, float, float, float]:
    """Fit ln(y) = a - p*ln(k) - beta*(k*eta)^gamma; return (a, p, beta, r2, rmse)."""
    n = len(ks)
    assert n >= 4
    rows = [(math.log(k), (k * eta) ** gamma, math.log(v)) for k, v in zip(ks, ys)]
    A = [[0.0] * 3 for _ in range(3)]
    b = [0.0] * 3
    for lk, kg, lv in rows:
        vec = [1.0, -lk, -kg]
        for i in range(3):
            b[i] += vec[i] * lv
            for j in range(3):
                A[i][j] += vec[i] * vec[j]
    M = [A[i] + [b[i]] for i in range(3)]
    for i in range(3):
        piv = max(range(i, 3), key=lambda r: abs(M[r][i]))
        M[i], M[piv] = M[piv], M[i]
        for r in range(3):
            if r != i:
                f = M[r][i] / M[i][i]
                for j in range(i, 4):
                    M[r][j] -= f * M[i][j]
    a, p, beta = [M[i][3] / M[i][i] for i in range(3)]
    sse = sum((lv - (a - p * lk - beta * kg)) ** 2 for lk, kg, lv in rows)
    my = sum(lv for _, _, lv in rows) / n
    syy = sum((lv - my) ** 2 for _, _, lv in rows)
    r2 = 1.0 - sse / syy if syy > 0 else 0.0
    rmse = math.sqrt(sse / (n - 3))
    return a, p, beta, r2, rmse


def phi_unif_arb(delta: arb, gamma: arb) -> arb:
    """Exact continuum bias factor Phi_gamma(delta) for uniform-k OLS on [delta, 1]."""
    one = arb(1)
    L = one - delta
    gp1 = gamma + one
    m_u = (one - delta ** gp1) / (gp1 * L)
    m_l = (-one - (delta * delta.log() - delta)) / L
    m_ul = (-one / (gp1 * gp1) - (delta ** gp1 / gp1) * (delta.log() - one / gp1)) / L
    m_l2 = (arb(2) - delta * (delta.log() ** 2 - arb(2) * delta.log() + arb(2))) / L
    cov = m_ul - m_u * m_l
    var = m_l2 - m_l * m_l
    return cov / var


def phi_log_arb(delta: arb, gamma: arb) -> arb:
    """Exact continuum bias factor Phi_gamma^log(delta) for log-uniform OLS on [delta, 1]."""
    one = arb(1)
    T = -delta.log()
    m_t = -T / arb(2)
    var_t = (T * T) / arb(12)
    m_eg = (one - delta ** gamma) / (gamma * T)
    m_teg = (-one / (gamma * gamma) + (delta ** gamma) * (T / gamma + one / (gamma * gamma))) / T
    cov = m_teg - m_t * m_eg
    return cov / var_t


def phi_discrete_arb(k1: int, k2: int, gamma: arb, inv_k_weight: bool = False) -> arb:
    """Exact discrete bias factor Cov_w(ln k, (k/k2)^gamma) / Var_w(ln k) on integer bins k=k1..k2."""
    ks = [arb(k) for k in range(k1, k2 + 1)]
    ws = [arb(1) / k if inv_k_weight else arb(1) for k in ks]
    sw = sum(ws, arb(0))
    ls = [k.log() for k in ks]
    us = [(k / arb(k2)) ** gamma for k in ks]
    ml = sum((w * l for w, l in zip(ws, ls)), arb(0)) / sw
    mu = sum((w * u for w, u in zip(ws, us)), arb(0)) / sw
    cov = sum((w * (l - ml) * (u - mu) for w, l, u in zip(ws, ls, us)), arb(0)) / sw
    var = sum((w * (l - ml) ** 2 for w, l in zip(ws, ls)), arb(0)) / sw
    return cov / var


def f_miss_arb(xK: arb, p: arb, beta: arb, gamma: arb) -> arb:
    """Exact regularized upper incomplete gamma Q((3-p)/gamma, beta * xK^gamma)."""
    s = (arb(3) - p) / gamma
    z = beta * (xK ** gamma)
    return z.gamma_upper(s, 1)


def verify_theorem_1_galerkin() -> dict:
    """Verify 2/3 dealiasing margin, incomplete-Gamma fractions, and Gauss-circle ratios."""
    print("=== THEOREM 1: 2/3-RULE GALERKIN, DISSIPATION CLOSURE & GAUSS-CIRCLE BOUNDS ===")
    # 1a. Exact aliasing exclusion check for sample N values (all k with |k| < N/3)
    for N in (128, 192, 256):
        k_lim = N / 3.0
        # Worst-case |k_j + p_j| < 2*N/3; for |m_j| >= 1, |k_j + p_j + m_j*N| > N - 2*N/3 = N/3.
        max_kp_int = int(math.ceil(k_lim - 1e-12)) - 1
        assert 2 * max_kp_int < 2 * k_lim
        min_alias = N - 2 * max_kp_int
        assert min_alias > k_lim, f"aliasing failed for N={N}"
    # Analytic GS95 & B06/MS17 resolution constants
    gs_coef_lo = floor_str((arb(2) / arb(3)) ** (arb(3) / arb(4)), 6)
    gs_coef_hi = ceil_str((arb(2) / arb(3)) ** (arb(3) / arb(4)), 6)
    b06_coef_lo = floor_str((arb(3) / arb(4)) ** (arb(2) / arb(3)), 6)
    b06_coef_hi = ceil_str((arb(3) / arb(4)) ** (arb(2) / arb(3)), 6)
    print(f"GS95 pure-power-law coeff (2/3)^(3/4) in [{gs_coef_lo}, {gs_coef_hi}]")
    print(f"B06  pure-power-law coeff (3/4)^(2/3) in [{b06_coef_lo}, {b06_coef_hi}]")

    # 1b. Certified Gauss-circle lround counts (k=4 vs k=5 sawtooth), full-shell threshold K > sqrt(29),
    # and exact max retained shell (incl. shell 43 at N=128)
    st16 = exact_shell_stats(16)
    st17 = exact_shell_stats(17)
    st128 = exact_shell_stats(128)
    st192 = exact_shell_stats(192)
    st256 = exact_shell_stats(256)
    # Full-shell verification for shell k=5 under strict |k|_2 < K = N/3:
    # At N=16 (K=16/3 > 5), 9*kp2 < 256 => kp2 <= 28, excluding the 8 sites (+/-5,+/-2), (+/-2,+/-5) at kp2=29.
    shell5_all_r2 = sorted({kx * kx + ky * ky for kx in range(-7, 8) for ky in range(-7, 8) if kx * kx + ky * ky > 0 and int(math.floor(math.sqrt(kx * kx + ky * ky) + 0.5)) == 5})
    assert shell5_all_r2 == [25, 26, 29], f"unexpected shell-5 r^2 values: {shell5_all_r2}"
    assert st16[4] == (32, 13, 20) and st16[5] == (20, 25, 26), f"unexpected N=16 shells: {st16[4]}, {st16[5]}"
    assert st17[5] == (28, 25, 29), f"unexpected N=17 shell 5: {st17[5]}"
    assert max(st128) == 43 and st128[43] == (40, 1808, 1818)
    assert max(st192) == 64 and max(st256) == 85
    assert st128[1][1:] == (1, 2) and st128[2][1:] == (4, 5) and st128[3][1:] == (8, 10)
    c256 = shell_counts(256)
    c128 = shell_counts(128)
    assert c256[4] == 32 and c256[5] == 28 and c128[4] == 32 and c128[5] == 28
    r4 = arb(c256[4]) / (arb(2) * arb.pi() * arb(4))
    r5 = arb(c256[5]) / (arb(2) * arb.pi() * arb(5))
    jump45 = r4 / r5
    assert_arb_eq(jump45, arb(10) / arb(7), tol="1e-55", msg="shell-count factor ratio 10/7")
    print(
        f"Gauss-circle lround counts (full shell 5 requires K > sqrt(29), i.e., N >= 17; N=16 gives N2D(5)={st16[5][0]}): "
        f"N2D(4)={c256[4]} (ratio [{floor_str(r4,4)}, {ceil_str(r4,4)}]), "
        f"N2D(5)={c256[5]} (ratio [{floor_str(r5,4)}, {ceil_str(r5,4)}]), "
        f"geometric factor ratio [N2D(4)/(2*pi*4)]/[N2D(5)/(2*pi*5)] = 10/7 in [{floor_str(jump45,5)}, {ceil_str(jump45,5)}] multiplying E_c(4)/E_c(5)"
    )
    print(
        f"Exact retained max rounded shell (9*(kx^2+ky^2) < N^2): "
        f"N=128 -> K_max={max(st128)} (extra shell 43: N2D={st128[43][0]}, kp2 in [{st128[43][1]}, {st128[43][2]}]), "
        f"N=192 -> K_max={max(st192)}, N=256 -> K_max={max(st256)}"
    )

    # 1c. Incomplete-Gamma missed dissipation Q(s, beta*xK) cross-checked with arb integration
    s_gs = arb(4) / arb(3)
    # Cross-check Q(1, 2) == exp(-2) and Q(4/3, 6*0.4) via direct arb.integral
    assert_arb_eq(arb(2).gamma_upper(arb(1), 1), (-arb(2)).exp(), tol="1e-55", msg="Q(1,2)")
    z_test = arb("2.4")
    q_builtin = z_test.gamma_upper(s_gs, 1)
    # Integrate t^(1/3) * exp(-t) from 0 to z_test via t = u^3 (entire integrand 3*u^3*exp(-u^3))
    u_hi = z_test ** (arb(1) / arb(3))
    lower_int = acb.integral(lambda u, _: arb(3) * (u ** 3) * (-(u ** 3)).exp(), acb(0), acb(u_hi), rel_tol=1e-25).real
    q_quad = arb(1) - lower_int / s_gs.gamma()
    assert_arb_eq(q_builtin, q_quad, tol="1e-20", msg="Q(4/3, 2.4) quadrature")

    # Verify strict monotonicity dQ/dz < 0 by checking representative xK values at beta=6.0
    xKs = ["0.3330", "0.3709", "0.3988", "0.4178", "0.4960", "0.5483", "1.0983", "1.1458", "1.1503", "1.1915"]
    fmiss_table = {}
    prev_q = arb(1)
    for xs in xKs:
        x = arb(xs)
        q_gs = f_miss_arb(x, arb(5) / arb(3), arb(6), arb(1))
        q_b06 = f_miss_arb(x, arb(3) / arb(2), arb(6), arb(1))
        assert q_gs.upper() < prev_q.lower()
        assert q_gs.upper() < q_b06.lower()
        prev_q = q_gs
        fmiss_table[xs] = {
            "gs95_b6_lo": floor_str(q_gs, 5),
            "gs95_b6_hi": ceil_str(q_gs, 5),
            "b06_b6_lo": floor_str(q_b06, 5),
            "b06_b6_hi": ceil_str(q_b06, 5),
        }
    print(
        f"Incomplete-Gamma f_miss (conditional on E=A*k^-p*exp(-beta*(k*eta_K)^gamma), beta=6, gamma=1, p=5/3): "
        f"xK=0.3330 in [{fmiss_table['0.3330']['gs95_b6_lo']}, {fmiss_table['0.3330']['gs95_b6_hi']}], "
        f"xK=0.4178 in [{fmiss_table['0.4178']['gs95_b6_lo']}, {fmiss_table['0.4178']['gs95_b6_hi']}], "
        f"xK=1.1503 in [{fmiss_table['1.1503']['gs95_b6_lo']}, {fmiss_table['1.1503']['gs95_b6_hi']}]"
    )
    return {
        "gs95_powerlaw_const": [gs_coef_lo, gs_coef_hi],
        "b06_powerlaw_const": [b06_coef_lo, b06_coef_hi],
        "gauss_circle_n4": c256[4],
        "gauss_circle_n5": c256[5],
        "gauss_circle_n5_at_N16": st16[5][0],
        "gauss_circle_n5_full_threshold": "K > sqrt(29) (N >= 17)",
        "gauss_circle_shell_factor_ratio_4_over_5": [floor_str(jump45, 5), ceil_str(jump45, 5)],
        "max_retained_shell": {"128": max(st128), "192": max(st192), "256": max(st256)},
        "n128_shell43": {"N2D": st128[43][0], "min_kp2": st128[43][1], "max_kp2": st128[43][2]},
        "f_miss_table_conditional_model": fmiss_table,
    }


def verify_theorem_2_ols_bias() -> dict:
    """Verify exact OLS viscous-dissipation bias formulas, limits, and N_min bounds."""
    print("\n=== THEOREM 2: VISCOUS-DISSIPATION OLS BIAS & ASYMPTOTIC INCONSISTENCY ===")
    # 2a. Verify closed-form Phi_gamma(delta) vs high-precision arb numerical quadrature
    for gs in ("0.75", "1", "1.5", "2"):
        g = arb(gs)
        d = arb("0.1")
        pu = phi_unif_arb(d, g)
        # Quadrature for uniform measure on [d, 1] via u = e^t (entire integrands, no branch point at u=0)
        L = arb(1) - d
        T = -d.log()
        mu = acb.integral(lambda t, _: (acb(g + 1) * t).exp(), acb(-T), acb(0), rel_tol=1e-22).real / L
        ml = acb.integral(lambda t, _: t * t.exp(), acb(-T), acb(0), rel_tol=1e-22).real / L
        mul = acb.integral(lambda t, _: t * (acb(g + 1) * t).exp(), acb(-T), acb(0), rel_tol=1e-22).real / L
        ml2 = acb.integral(lambda t, _: (t * t) * t.exp(), acb(-T), acb(0), rel_tol=1e-22).real / L
        pu_q = (mul - mu * ml) / (ml2 - ml * ml)
        assert_arb_eq(pu, pu_q, tol="1e-18", msg=f"Phi_unif g={gs}")

        pl = phi_log_arb(d, g)
        # Quadrature for log-uniform measure dt/T on [-T, 0] (entire integrands)
        meg = acb.integral(lambda t, _: (acb(g) * t).exp(), acb(-T), acb(0), rel_tol=1e-22).real / T
        mteg = acb.integral(lambda t, _: t * (acb(g) * t).exp(), acb(-T), acb(0), rel_tol=1e-22).real / T
        pl_q = (mteg - (-T / arb(2)) * meg) / (T * T / arb(12))
        assert_arb_eq(pl, pl_q, tol="1e-18", msg=f"Phi_log g={gs}")

    # 2b. Verify exact asymptotic limits as delta -> 0+
    asymp = {}
    for label, g in [("0.75", arb(3) / 4), ("1", arb(1)), ("4/3", arb(4) / 3), ("1.5", arb(3) / 2), ("2", arb(2))]:
        lim_u = g / ((g + arb(1)) ** 2)
        lim_l = arb(6) / g
        pu_tiny = phi_unif_arb(arb("1e-30"), g)
        d_tiny = arb("1e-30")
        T_tiny = -d_tiny.log()
        pl_scaled = T_tiny * T_tiny * phi_log_arb(d_tiny, g)
        # Check asymptotic convergence errors: O(delta * ln^2(delta)) and O(1/T)
        assert abs(pu_tiny - lim_u).upper() < arb("1e-25")
        assert abs(pl_scaled - (lim_l - arb(12) / (g * g * T_tiny))).upper() < arb("1e-15")
        asymp[label] = {
            "unif_limit": [floor_str(lim_u, 6), ceil_str(lim_u, 6)],
            "log_T2_limit": [floor_str(lim_l, 6), ceil_str(lim_l, 6)],
        }
    # At gamma=1, asymptotic bias for beta=6.0, rho=0.5, xK=1.15 is exact -69/80 = -0.8625
    asymp_bias_g1 = -(arb(1) / arb(4)) * arb(6) * arb("0.5") * arb("1.15")
    assert_arb_eq(asymp_bias_g1, arb(-69) / arb(80), tol="1e-55", msg="asymp_bias_g1")
    print(f"Verified Phi_unif(0+) = gamma/(gamma+1)^2 (1/4 at g=1) and T^2*Phi_log(0+) = 6/gamma (6 at g=1)")
    print("Asymptotic uniform-k bias (beta=6, rho=0.5, K*eta_K=1.15, gamma=1): -69/80 = -0.8625 (NEVER vanishes as N -> inf)")

    # 2c. Discrete OLS identity check on weighted synthetic vector for gamma != 1 as well
    ks = list(range(4, 43))
    eta = 0.0135
    p_true, beta_true = 1.56, 5.71
    ws = [1.0 + 0.1 * (k % 3) for k in ks]
    lks = [math.log(k) for k in ks]
    sw = sum(ws)
    mlk = sum(w * x for w, x in zip(ws, lks)) / sw
    denom_lk = sum(w * (x - mlk) ** 2 for w, x in zip(ws, lks))
    for g_true in (0.75, 1.0, 1.5):
        kes = [(k * eta) ** g_true for k in ks]
        lEs = [1.0 - p_true * lk - beta_true * ke for lk, ke in zip(lks, kes)]
        mke = sum(w * x for w, x in zip(ws, kes)) / sw
        mlE = sum(w * x for w, x in zip(ws, lEs)) / sw
        s_ols = sum(w * (x - mlk) * (y - mlE) for w, x, y in zip(ws, lks, lEs)) / denom_lk
        bias_exact = -beta_true * (sum(w * (x - mlk) * (z - mke) for w, x, z in zip(ws, lks, kes)) / denom_lk)
        assert abs(s_ols - (-p_true + bias_exact)) < 1e-13, f"OLS identity failed at g={g_true}"

    # 2d. Certified resolution bounds N_min to keep |bias| < tol (1/12 half-gap, 1/24 quarter-gap)
    # for beta=6.0, gamma=1.0, k1=4, K*eta_K=1.15, N=3*K:
    # BOTH continuum measures (uniform-in-k du/(1-delta) and log-uniform du/(u*T))
    # AND exact discrete integer Fourier bins k=4..40 (delta=0.1) and k=4..400 (delta=0.01).
    phi_conv = phi_discrete_arb(4000, 40000, arb(1), inv_k_weight=False)
    assert abs(phi_conv - phi_unif_arb(arb("0.1"), arb(1))).upper() < arb("1e-4"), "discrete->continuum limit mismatch"

    print("Continuum measures [du/(1-delta) and du/(u*ln(1/delta))]:")
    nmin_cont = {}
    nmin_disc = {}
    for tol_name, tol_val in [("half_gap_1_12", arb(1) / arb(12)), ("quarter_gap_1_24", arb(1) / arb(24))]:
        for d_str, k2_int in [("0.1", 40), ("0.01", 400)]:
            d = arb(d_str)
            pu = phi_unif_arb(d, arb(1))
            pl = phi_log_arb(d, arb(1))
            x2_u = tol_val / (arb(6) * pu)
            x2_l = tol_val / (arb(6) * pl)
            k2 = arb(4) / d
            N_u = arb(3) * arb("1.15") * k2 / x2_u
            N_l = arb(3) * arb("1.15") * k2 / x2_l
            key = f"{tol_name}_delta_{d_str}"
            nmin_cont[key] = {
                "phi_unif": [floor_str(pu, 6), ceil_str(pu, 6)],
                "phi_log": [floor_str(pl, 6), ceil_str(pl, 6)],
                "x2_max_unif": ceil_str(x2_u, 5),
                "x2_max_log": ceil_str(x2_l, 5),
                "N_min_unif": int(arb_bounds_dec(N_u)[1].to_integral_value(rounding=ROUND_CEILING)),
                "N_min_unif_cert_lb": floor_str(N_u, 1),
                "N_min_log": int(arb_bounds_dec(N_l)[1].to_integral_value(rounding=ROUND_CEILING)),
                "N_min_log_cert_lb": floor_str(N_l, 1),
            }
            print(
                f"  {key:28s}: Phi_u>={floor_str(pu,5)} x2_u<={ceil_str(x2_u,5)} N_min_u>={floor_str(N_u,1)} (int {nmin_cont[key]['N_min_unif']}) "
                f"| Phi_l>={floor_str(pl,5)} x2_l<={ceil_str(x2_l,5)} N_min_l>={floor_str(N_l,1)} (int {nmin_cont[key]['N_min_log']})"
            )

    print("Discrete integer Fourier bins k=4..k2 [equal-weight w_k=1 and weighted w_k=1/k]:")
    disc_bias_4140_str = ""
    disc_bias_4139_str = ""
    for tol_name, tol_val in [("half_gap_1_12", arb(1) / arb(12)), ("quarter_gap_1_24", arb(1) / arb(24))]:
        for d_str, k2_int in [("0.1", 40), ("0.01", 400)]:
            pd1 = phi_discrete_arb(4, k2_int, arb(1), inv_k_weight=False)
            pdk = phi_discrete_arb(4, k2_int, arb(1), inv_k_weight=True)
            x2_d1 = tol_val / (arb(6) * pd1)
            x2_dk = tol_val / (arb(6) * pdk)
            N_d1 = arb(3) * arb("1.15") * arb(k2_int) / x2_d1
            N_dk = arb(3) * arb("1.15") * arb(k2_int) / x2_dk
            N_d1_int = int(arb_bounds_dec(N_d1)[1].to_integral_value(rounding=ROUND_CEILING))
            N_dk_int = int(arb_bounds_dec(N_dk)[1].to_integral_value(rounding=ROUND_CEILING))
            # Verify exact integer threshold transition: |bias(N-1)| >= tol and |bias(N)| < tol
            def _disc_bias(N_val: int, phi_val: arb, k2_v: int) -> arb:
                return arb(6) * phi_val * (arb(k2_v) * arb("1.15") / (arb(N_val) / arb(3)))
            assert _disc_bias(N_d1_int - 1, pd1, k2_int).lower() >= tol_val.upper()
            assert _disc_bias(N_d1_int, pd1, k2_int).upper() < tol_val.lower()
            assert _disc_bias(N_dk_int - 1, pdk, k2_int).lower() >= tol_val.upper()
            assert _disc_bias(N_dk_int, pdk, k2_int).upper() < tol_val.lower()
            key = f"{tol_name}_k_4_{k2_int}"
            nmin_disc[key] = {
                "phi_eq": [floor_str(pd1, 6), ceil_str(pd1, 6)],
                "phi_invk": [floor_str(pdk, 6), ceil_str(pdk, 6)],
                "x2_max_eq": ceil_str(x2_d1, 5),
                "x2_max_invk": ceil_str(x2_dk, 5),
                "N_min_eq": N_d1_int,
                "N_min_eq_cert_lb": floor_str(N_d1, 1),
                "N_min_invk": N_dk_int,
                "N_min_invk_cert_lb": floor_str(N_dk, 1),
            }
            if tol_name == "half_gap_1_12" and k2_int == 40:
                b4139 = _disc_bias(4139, pd1, 40)
                b4140 = _disc_bias(4140, pd1, 40)
                assert N_d1_int == 4140
                disc_bias_4139_str = f"[{floor_str(b4139, 10)}, {ceil_str(b4139, 10)}]"
                disc_bias_4140_str = f"[{floor_str(b4140, 10)}, {ceil_str(b4140, 10)}]"
            print(
                f"  {key:28s}: Phi_eq>={floor_str(pd1,5)} x2_eq<={ceil_str(x2_d1,5)} N_min_eq>={floor_str(N_d1,1)} (int {N_d1_int}) "
                f"| Phi_1/k>={floor_str(pdk,5)} x2_1/k<={ceil_str(x2_dk,5)} N_min_1/k>={floor_str(N_dk,1)} (int {N_dk_int})"
            )
    print(f"  Check k=4..40, w=1, tol=1/12: |bias(4139)| in {disc_bias_4139_str} >= 1/12, |bias(4140)| in {disc_bias_4140_str} < 1/12 (vs continuum 4231)")
    return {
        "asymptotic_limits": asymp,
        "asymptotic_bias_g1_b6_rho05_xK115": "-0.8625",
        "discrete_k_4_40_bias_4139": disc_bias_4139_str,
        "discrete_k_4_40_bias_4140": disc_bias_4140_str,
        "nmin_table_continuum": nmin_cont,
        "nmin_table_discrete": nmin_disc,
    }


def verify_theorem_3_rmhd_alignment_forcing() -> dict:
    """Verify RMHD symmetry family, alignment identities, and OU+Alfven forcing theorem."""
    print("\n=== THEOREM 3: RMHD SYMMETRY, ALIGNMENT INEQUALITIES & OU+ALFVEN FORCING ===")
    # 3a. RMHD rescaling family parameterized by delta
    rmhd = {}
    for name, d_val in [("WT", arb(-1) / 4), ("GS95", arb(0)), ("C15", arb("0.108")), ("B06_MS17", arb(1) / 8)]:
        p = (arb(5) - arb(4) * d_val) / arb(3)
        apar = arb(2) * (arb(1) - arb(2) * d_val) / arb(3)
        galign = arb(2) * d_val
        zres = arb(3) / (arb(4) * (arb(1) + d_val))
        zD = arb(3) / (arb(2) * (arb(2) + arb(5) * d_val))
        zgap = zres - zD
        # Exact identity: z_res - z_D == 9*delta / (4*(1+delta)*(2+5*delta))
        zgap_id = arb(9) * d_val / (arb(4) * (arb(1) + d_val) * (arb(2) + arb(5) * d_val))
        assert_arb_eq(zgap, zgap_id, tol="1e-55", msg=f"zgap {name}")
        rmhd[name] = {
            "delta": floor_str(d_val, 3),
            "p": [floor_str(p, 5), ceil_str(p, 5)],
            "alpha_par": [floor_str(apar, 5), ceil_str(apar, 5)],
            "gamma_align": [floor_str(galign, 5), ceil_str(galign, 5)],
            "zeta_res": [floor_str(zres, 5), ceil_str(zres, 5)],
            "zeta_D": [floor_str(zD, 5), ceil_str(zD, 5)],
            "zeta_gap": [floor_str(zgap, 5), ceil_str(zgap, 5)],
        }
    # Check exact rational values for GS95 and B06/MS17
    assert_arb_eq(arb(rmhd["GS95"]["p"][0]), arb(5) / 3, tol="1e-4")
    assert_arb_eq(arb(rmhd["B06_MS17"]["zeta_gap"][0]), arb(2) / 21, tol="1e-4")
    # Tearing separation factor at Rm = 4331.14, Pm = 1: Rm^(2/21) * (1+Pm)^(-2/7)
    Rm_max_res = arb("4331.14")
    tear_raw = Rm_max_res ** (arb(2) / arb(21))
    tear_pm1 = tear_raw * (arb(2) ** (arb(-2) / arb(7)))
    print(
        f"RMHD family verified (GS95 gap=0, B06/MS17 gap=2/21). Model scaling factor at Rm=4331.14, Pm=1 (omitting O(1) prefactors & l_CB): "
        f"Rm^(2/21) in [{floor_str(tear_raw,4)}, {ceil_str(tear_raw,4)}], "
        f"with (1+Pm)^(-2/7) in [{floor_str(tear_pm1,4)}, {ceil_str(tear_pm1,4)}]"
    )

    # 3b. Pointwise alignment--cross-helicity--residual-energy identities (exact edge cases + 2000 random 3D pairs)
    def check_prop32_exact(a: tuple[int, int, int], b: tuple[int, int, int]) -> tuple[Fraction, Fraction, Fraction, Fraction]:
        zp = tuple(a[i] + b[i] for i in range(3))
        zm = tuple(a[i] - b[i] for i in range(3))
        a2 = Fraction(sum(x * x for x in a))
        b2 = Fraction(sum(x * x for x in b))
        zp2 = Fraction(sum(x * x for x in zp))
        zm2 = Fraction(sum(x * x for x in zm))
        assert a2 > 0 and b2 > 0 and zp2 > 0 and zm2 > 0
        cx = a[1] * b[2] - a[2] * b[1]
        cy = a[2] * b[0] - a[0] * b[2]
        cz = a[0] * b[1] - a[1] * b[0]
        c2 = Fraction(cx * cx + cy * cy + cz * cz)
        sc = (zp2 - zm2) / (zp2 + zm2)
        sr = (a2 - b2) / (a2 + b2)
        s2_ub = c2 / (a2 * b2)
        s2_z = (4 * c2) / (zp2 * zm2)
        assert sc * sc + sr * sr == 1 - 4 * c2 / ((a2 + b2) ** 2) <= 1
        assert s2_ub == (1 - sc * sc - sr * sr) / (1 - sr * sr)
        assert s2_z == (1 - sc * sc - sr * sr) / (1 - sc * sc)
        noncol = (c2 > 0)
        # Corrected equivalence for all nonzero pairs with |z^pm| > 0:
        assert (s2_ub >= s2_z) == ((abs(sr) >= abs(sc)) or (not noncol))
        assert (s2_ub == s2_z) == ((abs(sr) == abs(sc)) or (not noncol))
        assert (s2_ub > s2_z) == (noncol and (abs(sr) > abs(sc)))
        if noncol:
            assert (s2_ub >= s2_z) == (abs(sr) >= abs(sc))
        return sc, sr, s2_ub, s2_z

    # Explicit collinear pair requested by review: a=(2,0,0), b=(1,0,0)
    sc_ex, sr_ex, s2ub_ex, s2z_ex = check_prop32_exact((2, 0, 0), (1, 0, 0))
    assert sc_ex == Fraction(4, 5) and sr_ex == Fraction(3, 5)
    assert abs(sr_ex) < abs(sc_ex) and s2ub_ex == 0 and s2z_ex == 0
    # Additional collinear and noncollinear exact edge cases
    check_prop32_exact((4, 0, 0), (1, 0, 0))   # collinear, |sr|=15/17 > 8/17=|sc|, sin=0
    check_prop32_exact((2, 0, 0), (-1, 0, 0))  # antiparallel, |sr|=3/5 < 4/5=|sc|, sin=0
    check_prop32_exact((2, 1, 0), (1, 0, 0))   # noncollinear equality |sr|=|sc|=2/3, sin^2=1/5
    check_prop32_exact((2, 0, 0), (0, 2, 0))   # orthogonal equality |sr|=|sc|=0, sin^2=1
    check_prop32_exact((1, 1, 0), (1, 0, 0))   # noncollinear |sr|=1/3 < 2/3=|sc|, sin^2_ub=1/2 < 4/5=sin^2_z
    check_prop32_exact((3, 1, 0), (1, 0, 0))   # noncollinear |sr|=9/11 > 6/11=|sc|, sin^2_ub=1/10 > 4/85=sin^2_z

    rng = random.Random(4206)
    max_err = 0.0
    for _ in range(2000):
        a = [rng.gauss(0, 1) for _ in range(3)]
        b = [rng.gauss(0, 1) for _ in range(3)]
        zp = [a[i] + b[i] for i in range(3)]
        zm = [a[i] - b[i] for i in range(3)]
        a2 = sum(x * x for x in a)
        b2 = sum(x * x for x in b)
        zp2 = sum(x * x for x in zp)
        zm2 = sum(x * x for x in zm)
        cx = a[1] * b[2] - a[2] * b[1]
        cy = a[2] * b[0] - a[0] * b[2]
        cz = a[0] * b[1] - a[1] * b[0]
        c2 = cx * cx + cy * cy + cz * cz
        sc = (zp2 - zm2) / (zp2 + zm2)
        sr = (a2 - b2) / (a2 + b2)
        assert sc * sc + sr * sr <= 1.0 + 1e-14
        sin2_ub = c2 / (a2 * b2)
        sin2_z = (4.0 * c2) / (zp2 * zm2)
        err1 = abs(sin2_ub - (1.0 - sc * sc - sr * sr) / (1.0 - sr * sr))
        err2 = abs(sin2_z - (1.0 - sc * sc - sr * sr) / (1.0 - sc * sc))
        err3 = abs(math.sqrt(sin2_ub) - math.sqrt(sin2_z) * math.sqrt((1.0 - sc * sc) / (1.0 - sr * sr)))
        RE = zp2 / zm2
        RA = a2 / b2
        if abs(RE - 1.0) > 1e-12:
            assert math.sqrt(sin2_ub) <= min(1.0, 2.0 * math.sqrt(RE) / abs(1.0 - RE) * math.sqrt(sin2_z)) + 1e-12
        if abs(RA - 1.0) > 1e-12:
            assert math.sqrt(sin2_z) <= min(1.0, 2.0 * math.sqrt(RA) / abs(1.0 - RA) * math.sqrt(sin2_ub)) + 1e-12
        if c2 > 1e-24:
            if abs(sc) > abs(sr) + 1e-12:
                assert sin2_ub < sin2_z + 1e-12
            elif abs(sr) > abs(sc) + 1e-12:
                assert sin2_ub > sin2_z - 1e-12
        max_err = max(max_err, err1, err2, err3)
    assert max_err < 1e-13
    print(
        f"Prop 3.2 verified: exact collinear a=(2,0,0), b=(1,0,0) -> sigma_c={sc_ex}, sigma_r={sr_ex}, "
        f"sin(theta^ub)=sin(theta)=0; + 6 exact edge cases + 2000 random 3D tests (max_err={max_err:.2e})"
    )

    # 3c. Exact OU forcing + Alfven-wave detuning Langevin injection theorem
    nf = sum(1 for kx in range(-2, 3) for ky in range(-2, 3) if 0.9 <= math.sqrt(kx * kx + ky * ky) <= 2.1)
    assert nf == 12
    eps_nom = arb("0.4")
    tau_f = arb("0.5")
    B0 = arb(5)
    # Naive B0=0, gamma->0+ injection (factor-of-8 excess from 2 pol x 2 real/imag x 2 fields x 2 in d(u^2)/dt / 2 in f_sigma^2)
    P_b0_zero = arb(8) * eps_nom
    assert_arb_eq(P_b0_zero, arb(16) / arb(5), tol="1e-55", msg="P_b0_zero")
    # Exact continuous Langevin with Alfven detuning B0*kz=5, limit gamma -> 0+
    denom_0 = (arb(1) / tau_f) ** 2 + B0 ** 2
    P_alfven_g0 = arb(8) * eps_nom * (arb(1) / tau_f) / (tau_f * denom_0)
    # Check exact rational value 64/145 = 0.44137931...
    assert_arb_eq(P_alfven_g0, arb(64) / arb(145), tol="1e-55", msg="P_alfven_g0")
    detune_fac = (arb(1) / tau_f) ** 2 / denom_0
    assert_arb_eq(detune_fac, arb(4) / arb(29), tol="1e-55", msg="detune_fac")
    assert_arb_eq(P_b0_zero * detune_fac, P_alfven_g0, tol="1e-55", msg="factorization")
    # Also evaluate at empirical 7-run outer-scale damping gamma_eff = eps_bar / (2 * E_bar) = 0.072275
    g_emp = arb("0.429713") / (arb(2) * arb("2.972749"))
    P_alfven_gemp = arb(8) * eps_nom * (g_emp + arb(1) / tau_f) / (tau_f * ((g_emp + arb(1) / tau_f) ** 2 + B0 ** 2))
    # Discrete check at gamma=0.05, dt=0.0015 (typical adaptive CFL step)
    dt = 0.0015
    sig2 = 0.4 / (2.0 * nf * 0.5)
    lam = cmath.exp((1j * 5.0 - 0.05) * dt)
    rho = math.exp(-dt / 0.5)
    ezf = 2.0 * dt * sig2 / (1.0 - lam.conjugate() * rho)
    P_disc = 4 * nf * (2.0 * (lam.conjugate() * rho * ezf).real + 2.0 * dt * sig2)
    P_cont_005 = 8.0 * 0.4 / 0.5 * (0.05 + 2.0) / ((0.05 + 2.0) ** 2 + 25.0)
    assert abs(P_disc - P_cont_005) < 1e-4
    print(
        f"Linearized OU+Alfven model: nf={nf}, P(B0=0,g->0+)=8*eps_nom=16/5=3.2, "
        f"detuning=4/29=[{floor_str(detune_fac,5)}, {ceil_str(detune_fac,5)}], "
        f"P(g->0+)=64/145=[{floor_str(P_alfven_g0,6)}, {ceil_str(P_alfven_g0,6)}], "
        f"P(g=0.07228) in [{floor_str(P_alfven_gemp,5)}, {ceil_str(P_alfven_gemp,5)}], "
        f"discrete(g=0.05,dt=0.0015)={P_disc:.6f}"
    )
    return {
        "rmhd_family": rmhd,
        "tear_sep_Rm4331_raw_model_factor": [floor_str(tear_raw, 4), ceil_str(tear_raw, 4)],
        "tear_sep_Rm4331_Pm1_model_factor": [floor_str(tear_pm1, 4), ceil_str(tear_pm1, 4)],
        "prop32_collinear_example": {
            "a": [2, 0, 0],
            "b": [1, 0, 0],
            "sigma_c": str(sc_ex),
            "sigma_r": str(sr_ex),
            "sin_theta_ub": "0",
            "sin_theta": "0",
        },
        "align_random_max_err": max_err,
        "ou_nf": nf,
        "ou_P_B0_zero": "3.2",
        "ou_detuning_factor": [floor_str(detune_fac, 6), ceil_str(detune_fac, 6)],
        "ou_P_alfven_g0": [floor_str(P_alfven_g0, 6), ceil_str(P_alfven_g0, 6)],
        "ou_P_alfven_g_emp": [floor_str(P_alfven_gemp, 5), ceil_str(P_alfven_gemp, 5)],
        "ou_P_disc_g005_dt0015": round(P_disc, 6),
    }


def verify_theorem_4_dns_audit(data: dict) -> dict:
    """Audit all 7 DNS runs: fits, modal vs shell-center ceilings, Jensen inflation, tail stats, cutoff sensitivity, wandering, budget proxies."""
    print("\n=== THEOREM 4: AUDITED 7-RUN FINITE-SAMPLE DNS REANALYSIS ===")
    runs = data["runs"]
    assert len(runs) == 7, f"expected 7 runs, got {len(runs)}"
    results = {}
    eps_tots = []
    pins_ols = []
    pins_end = []
    run_map = {}
    for r in runs:
        rid = r["run_id"]
        run_map[rid] = r
        N = r["N"]
        K = N // 3
        kd = N / 3.0
        nu = r["nu"]
        assert r["eta"] == nu, f"Pm != 1 in {rid}"
        d = r["diagnostics"]
        eps_ub_sum = d["eps_u"] + d["eps_b"]

        # Check time series mean, actual-precision interval overlap, & Jensen inequality on k_max * eta_K
        ts_t = r["ts_t"]
        ts_eps = r["ts_eps"]
        avg_idx = [j for j, tv in enumerate(ts_t) if tv >= r["t_avg_start"] - 1e-9]
        assert len(avg_idx) == r["n_samples"], f"sample count mismatch {rid}"
        for j in avg_idx:
            assert ts_eps[j] > 0.0, f"nonpositive ts_eps sample in {rid}"
        eps_ts_mean = sum(ts_eps[j] for j in avg_idx) / len(avg_idx)
        # Actual recorded precision intervals: 6-sig eps_u + 6-sig eps_b vs 8-sig ts_eps mean
        eps_ub6_a = sig_ulp_ball(d["eps_u"], 6) + sig_ulp_ball(d["eps_b"], 6)
        eps_ts8_a = sum((sig_ulp_ball(ts_eps[j], 8) for j in avg_idx), arb(0)) / arb(len(avg_idx))
        assert eps_ub6_a.overlaps(eps_ts8_a), f"dissipation interval disjoint in {rid}: {eps_ub6_a} vs {eps_ts8_a}"
        assert eps_ub6_a.lower() <= eps_ts8_a.lower() and eps_ts8_a.upper() <= eps_ub6_a.upper(), (
            f"8-sig ts_eps mean not contained in 6-sig eps_u+eps_b in {rid}"
        )
        # Use tighter 8-sig-digit ts_eps mean enclosure as primary dissipation input
        eps_tot = eps_ts_mean
        eps_tots.append(eps_tot)
        eta_mean = (nu ** 3 / eps_tot) ** 0.25
        assert abs(eps_ts_mean - eps_ub_sum) < 1.05e-6, f"eps_tot mismatch {rid}"
        k_eta_jensen_lhs = sum(kd * ((nu ** 3 / ts_eps[j]) ** 0.25) for j in avg_idx) / len(avg_idx)
        k_eta_jensen_rhs = kd * ((nu ** 3 / eps_mean_safe(eps_ts_mean)) ** 0.25)
        assert k_eta_jensen_lhs > k_eta_jensen_rhs, f"Jensen inequality failed {rid}"
        assert abs(k_eta_jensen_lhs - d["k_max_eta_K"]) < 1e-5, f"k_eta mismatch {rid}"
        jensen_pct = (k_eta_jensen_lhs / k_eta_jensen_rhs - 1.0) * 100.0
        xK_int = K * eta_mean

        # Check exact fit reproduction against archived JSON fits
        kp = r["k_perp"]
        Et = r["E_tot"]
        fw = loglog_fit_window(kp, Et, 4.0, max(6.0, 0.50 * K))
        fm = loglog_fit_window(kp, Et, 5.0, max(6.0, 0.35 * K))
        assert fw[3] == r["fits"]["E_perp_wide"]["n_pts"], f"E_perp_wide n_pts mismatch {rid}"
        assert fm[3] == r["fits"]["E_perp_mid"]["n_pts"], f"E_perp_mid n_pts mismatch {rid}"
        assert abs(fw[0] - r["fits"]["E_perp_wide"]["slope"]) < 1e-5, f"E_perp_wide slope mismatch {rid}"
        assert abs(fm[0] - r["fits"]["E_perp_mid"]["slope"]) < 1e-5, f"E_perp_mid slope mismatch {rid}"
        f_cb = loglog_fit_window(kp, r["k_par_rms"], 4.0, max(6.0, 0.50 * K))
        assert abs(f_cb[0] - r["fits"]["critical_balance_kpar"]["slope"]) < 1e-5, f"kpar slope mismatch {rid}"
        dx = 2.0 * math.pi / N
        r_lo = max(2.0 * dx, 0.05) - 1e-7  # accounts for 8-digit JSON print of r_perp = 2*dx at N=128
        r_hi = math.pi * 0.5
        f_ap = loglog_fit_window(r["r_perp"], r["sin_theta_perp"], r_lo, r_hi)
        assert f_ap[3] == r["fits"]["align_perp"]["n_pts"], f"align_perp n_pts mismatch {rid}"
        assert abs(f_ap[0] - r["fits"]["align_perp"]["slope"]) < 1e-5, f"align_perp slope mismatch {rid}"

        # Confirm all integer |k_z| bins are retained in E_kz
        E_diag = d["Eu"] + d["Eb"]
        assert abs(sum(r["E_kz"]) - E_diag) < 1e-5, f"E_kz sum mismatch {rid}: {sum(r['E_kz'])} vs {E_diag}"

        # Exact S2 Elsasser identity check across all lags: 0.5*(S2+ + S2-) == S2u + S2b
        max_s2_err = 0.0
        for s2u, s2b, s2p, s2m in zip(r["S2_u"], r["S2_b"], r["S2_p"], r["S2_m"]):
            err = abs(0.5 * (s2p + s2m) - (s2u + s2b)) / max(1e-12, s2u + s2b)
            max_s2_err = max(max_s2_err, err)
        assert max_s2_err < 1e-6, f"S2 identity err {rid}: {max_s2_err}"

        # Exact lattice shell stats (incl. shell 43 at N=128) & Gauss-circle corrected spectrum
        st = exact_shell_stats(N)
        max_shell = max(st)
        c2 = {k: v[0] for k, v in st.items()}
        Ec = [e * (2.0 * math.pi * k) / c2[int(k)] for k, e in zip(kp, Et)]
        fw_c = loglog_fit_window(kp, Ec, 4.0, max(6.0, 0.50 * K))
        fm_c = loglog_fit_window(kp, Ec, 5.0, max(6.0, 0.35 * K))

        # (A) Shell-center statistics over stored JSON bins [1..K_int] (omits shell 43 at N=128)
        eps_perp_sc = sum(2.0 * nu * k * k * e for k, e in zip(kp, Et))
        eps_perp_ge4_sc = sum(2.0 * nu * k * k * e for k, e in zip(kp, Et) if k >= 4)
        eps_par_tot = sum(2.0 * nu * z * z * e for z, e in zip(r["kz"], r["E_kz"]))
        C_K_36 = sum(Ec[k - 1] * (k ** (5.0 / 3.0)) for k in (3, 4, 5, 6)) / 4.0 / (eps_tot ** (2.0 / 3.0))

        def diss_ratio_sc(E_anchor: float, alpha: float) -> float:
            return sum(
                2.0 * nu * k * k * E_anchor * ((k / 4.0) ** (-alpha)) * (c2[int(k)] / (2.0 * math.pi * k))
                for k in kp
                if k >= 4
            ) / eps_tot

        lo_a, hi_a = -2.0, 5.0
        target_sc = eps_perp_ge4_sc / eps_tot
        for _ in range(80):
            mid_a = 0.5 * (lo_a + hi_a)
            if diss_ratio_sc(Ec[3], mid_a) >= target_sc:
                lo_a = mid_a
            else:
                hi_a = mid_a
        alpha_max_k4_sc = lo_a

        # (B) Rigorous per-shell modal bounds in arb (actual printed precision: 8-sig ts_eps mean, E_kz, E_tot;
        # cross-checked overlapping 6-sig eps_u + eps_b above) over ALL retained shells [4..max_shell]
        nu_a = arb(repr(nu))
        eps_a = eps_ts8_a
        eps_par_a = arb(0)
        for z, ez in zip(r["kz"], r["E_kz"]):
            if ez == 0.0:
                assert 9 * int(z) * int(z) >= N * N, f"unexpected zero E_kz at z={z}, N={N} in {rid}"
            eps_par_a += arb(2) * nu_a * arb(int(z) * int(z)) * sig_ulp_ball(ez, 8)
        f_perp_phys_a = (eps_a - eps_par_a) / eps_a
        eps_13_lb = arb(0)
        eps_13_ub = arb(0)
        eps_ge4_bins_lb = arb(0)
        for k, e in zip(kp, Et):
            ki = int(k)
            eb = sig_ulp_ball(e, 8)
            if ki <= 3:
                eps_13_lb += arb(2) * nu_a * arb(st[ki][1]) * eb
                eps_13_ub += arb(2) * nu_a * arb(st[ki][2]) * eb
            else:
                eps_ge4_bins_lb += arb(2) * nu_a * arb(st[ki][1]) * eb
        f_ge4_phys_lb_a = (eps_a - eps_par_a - eps_13_ub) / eps_a
        f_ge4_phys_ub_a = (eps_a - eps_par_a - eps_13_lb) / eps_a
        f_ge4_bins_lb_a = eps_ge4_bins_lb / eps_a
        f_lb_dec = max(arb_bounds_dec(f_ge4_phys_lb_a)[0], arb_bounds_dec(f_ge4_bins_lb_a)[0])
        f_ub_dec = arb_bounds_dec(f_ge4_phys_ub_a)[1]
        assert f_lb_dec <= f_ub_dec, f"modal f_ge4 bound inversion {rid}: {f_lb_dec} > {f_ub_dec}"

        Ec4_a = sig_ulp_ball(Et[3], 8) * (arb(2) * arb.pi() * arb(4)) / arb(st[4][0])
        Ec4_hi = arb(str(arb_bounds_dec(Ec4_a)[1]))
        eps_lo = arb(str(arb_bounds_dec(eps_a)[0]))
        f_lb_arb = arb(str(f_lb_dec))

        def diss_ratio_modal_ub(alpha_arb: arb) -> arb:
            tot = arb(0)
            for k in range(4, max_shell + 1):
                tot += (
                    arb(2)
                    * nu_a
                    * arb(st[k][2])
                    * Ec4_hi
                    * ((arb(k) / arb(4)) ** (-alpha_arb))
                    * (arb(st[k][0]) / (arb(2) * arb.pi() * arb(k)))
                )
            return tot / eps_lo

        assert diss_ratio_modal_ub(arb(-2)).lower() > f_lb_arb.upper(), f"modal ceiling bracket low fail {rid}"
        assert diss_ratio_modal_ub(arb(5)).upper() < f_lb_arb.lower(), f"modal ceiling bracket high fail {rid}"
        lo_m, hi_m = arb(-2), arb(5)
        for _ in range(90):
            mid_m = (lo_m + hi_m) / arb(2)
            if diss_ratio_modal_ub(mid_m).upper() >= f_lb_arb.lower():
                lo_m = mid_m
            else:
                hi_m = mid_m
        alpha_max_modal_hi_f = float(arb_bounds_dec(hi_m)[1])

        # Check where actual stored Ec(k) exceeds the anchored extrapolation E_c(4)*(k/4)^(-alpha_max_modal_hi)
        excess_ratios = [(int(k), Ec[int(k) - 1] / (Ec[3] * ((k / 4.0) ** (-alpha_max_modal_hi_f)))) for k in kp if k >= 5]
        max_excess_k, max_excess_ratio = max(excess_ratios, key=lambda t: t[1])

        # High-k tail diagnostics: D(K-5)/D(K//2) where D(k) = k^2 * Ec(k), and ratio vs k^-5/3
        D = [k * k * e for k, e in zip(kp, Ec)]
        tail_ratio_D = D[K - 6] / D[K // 2 - 1]
        ref10 = Ec[9] * (10.0 ** (5.0 / 3.0))
        pileup_ratio_k5 = (Ec[K - 6] * ((K - 5) ** (5.0 / 3.0))) / ref10

        # Exponential fit E_c(k) = A k^-p exp(-beta (k*eta)^gamma) on [4, floor(0.9*K)]
        hi_fit = int(0.9 * K)
        ks_fit = [k for k in kp if 4 <= k <= hi_fit]
        ys_fit = [Ec[int(k) - 1] for k in ks_fit]
        _, p_g1, beta_g1, r2_g1, rmse_g1 = ols3_exp(ks_fit, ys_fit, eta_mean, 1.0)
        gamma_scan = {}
        for gv in (0.75, 1.0, 4.0 / 3.0, 1.5, 2.0):
            _, pg, bg, r2g, rmseg = ols3_exp(ks_fit, ys_fit, eta_mean, gv)
            gamma_scan[f"{gv:.2f}"] = {"p": round(pg, 4), "beta": round(bg, 4), "r2": round(r2g, 5), "rmse": round(rmseg, 4)}

        # Algebraic OLS bias identity check on wide window [4, floor(0.5*K)] using fitted (p_g1, beta_g1)
        ks_w = [k for k in kp if 4 <= k <= int(0.5 * K)]
        lks_w = [math.log(k) for k in ks_w]
        kes_w = [k * eta_mean for k in ks_w]
        mlk_w = sum(lks_w) / len(ks_w)
        mke_w = sum(kes_w) / len(ks_w)
        cov_w = sum((a - mlk_w) * (b - mke_w) for a, b in zip(lks_w, kes_w)) / len(ks_w)
        var_w = sum((a - mlk_w) ** 2 for a in lks_w) / len(ks_w)
        bias_w = -beta_g1 * cov_w / var_w
        resid_w = fw_c[0] - (-p_g1 + bias_w)

        # Global-frame field-line wandering ratio at k_perp = 30
        kpar_over_k_30 = r["k_par_rms"][29] / 30.0
        b_over_B0 = d["b_rms"] / r["B0"]
        wand_ratio_30 = kpar_over_k_30 / b_over_B0

        # Peak local alignment exponent & S2^u local slope
        rp = r["r_perp"]
        stp = r["sin_theta_perp"]
        loc_gam = [math.log(stp[i + 1] / stp[i]) / math.log(rp[i + 1] / rp[i]) for i in range(len(rp) - 1)]
        s2u = r["S2_u"]
        loc_z2u = [math.log(s2u[i + 1] / s2u[i]) / math.log(rp[i + 1] / rp[i]) for i in range(len(rp) - 1)]

        # Conditional incomplete-gamma model fraction in arb (from 8-sig ts_eps mean enclosure)
        xK_int_a = arb(K) * ((nu_a ** 3 / eps_a) ** (arb(1) / arb(4)))
        xK_exact_a = (arb(N) / arb(3)) * ((nu_a ** 3 / eps_a) ** (arb(1) / arb(4)))
        q_miss_int_a = f_miss_arb(xK_int_a, arb(5) / 3, arb(6), arb(1))
        q_miss_exact_a = f_miss_arb(xK_exact_a, arb(5) / 3, arb(6), arb(1))
        q_miss_int_lo = floor_str(q_miss_int_a, 5)
        q_miss_int_hi = ceil_str(q_miss_int_a, 5)
        q_miss_exact_lo = floor_str(q_miss_exact_a, 5)
        q_miss_exact_hi = ceil_str(q_miss_exact_a, 5)

        # Stationarity drift and energy-budget proxy P_in = eps_bar + dE/dt over averaging window
        eu_ts = r["ts_Eu"]
        eb_ts = r["ts_Eb"]
        t_vals = [ts_t[j] for j in avg_idx]
        e_vals = [eu_ts[j] + eb_ts[j] for j in avg_idx]
        eps_vals = [ts_eps[j] for j in avg_idx]
        eps_std = math.sqrt(sum((x - eps_ts_mean) ** 2 for x in eps_vals) / max(1, len(eps_vals) - 1))
        mt = sum(t_vals) / len(t_vals)
        me = sum(e_vals) / len(e_vals)
        dEdt_ols = sum((t - mt) * (e - me) for t, e in zip(t_vals, e_vals)) / sum((t - mt) ** 2 for t in t_vals)
        dEdt_end = (e_vals[-1] - e_vals[0]) / (t_vals[-1] - t_vals[0])
        P_in_ols = eps_tot + dEdt_ols
        P_in_end = eps_tot + dEdt_end
        pins_ols.append(P_in_ols)
        pins_end.append(P_in_end)
        h = len(avg_idx) // 2
        e1 = sum(e_vals[:h]) / h
        e2 = sum(e_vals[h:]) / (len(avg_idx) - h)
        p1 = sum(eps_vals[:h]) / h
        p2 = sum(eps_vals[h:]) / (len(avg_idx) - h)

        # Assert key finite-sample diagnostics
        if r["group"] == "resolution_followup":
            assert beta_g1 > 5.5, f"expected strong viscous roll-off fit in {rid}"
            assert tail_ratio_D < 0.25, f"expected decaying tail in {rid}"
            assert abs(resid_w) < 0.025, f"expected tight algebraic OLS residual in {rid}"
        elif r["group"] == "initial_sweep":
            assert tail_ratio_D > 1.0, f"expected rising dissipation tail in {rid}"
            assert fw_c[0] < -alpha_max_modal_hi_f, f"expected slope steeper than modal ceiling in {rid}"
            assert max_excess_ratio > 1.0, f"expected excess above anchored extrapolation in {rid}"

        results[rid] = {
            "N": N,
            "K_int": K,
            "max_retained_shell": max_shell,
            "nu": nu,
            "n_samples": r["n_samples"],
            "Re_eff": d["Re_eff"],
            "Rm_eff": d["Rm_eff"],
            "S_L": d["S_L"],
            "eps_tot": round(eps_tot, 6),
            "eps_ub6_bounds": [floor_str(eps_ub6_a, 7), ceil_str(eps_ub6_a, 7)],
            "eps_ts8_bounds": [floor_str(eps_ts8_a, 9), ceil_str(eps_ts8_a, 9)],
            "eps_ts8_mid": float(eps_ts8_a.mid().str(14, radius=False)),
            "eps_ts8_rad": float(eps_ts8_a.rad().str(6, radius=False)),
            "eps_intervals_overlap": True,
            "eps_std": round(eps_std, 4),
            "dEdt_ols": round(dEdt_ols, 4),
            "dEdt_end": round(dEdt_end, 4),
            "P_in_ols": round(P_in_ols, 4),
            "P_in_end": round(P_in_end, 4),
            "k_eta_reported": d["k_max_eta_K"],
            "k_eta_mean_eps": round(k_eta_jensen_rhs, 5),
            "xK_int_mean_eps": round(xK_int, 5),
            "wide_k_eta_range": [round(4.0 * eta_mean, 4), round(int(0.5 * K) * eta_mean, 4)],
            "jensen_infl_pct": round(jensen_pct, 2),
            "eps_perp_sc_frac": round(eps_perp_sc / eps_tot, 4),
            "eps_perp_phys_frac_bounds": [floor_str(f_perp_phys_a, 5), ceil_str(f_perp_phys_a, 5)],
            "eps_par_frac": round(eps_par_tot / eps_tot, 4),
            "f_ge4_sc": round(target_sc, 5),
            "f_ge4_phys_bounds": [str(f_lb_dec.quantize(Decimal("0.00001"), rounding=ROUND_FLOOR)), str(f_ub_dec.quantize(Decimal("0.00001"), rounding=ROUND_CEILING))],
            "C_K_36": round(C_K_36, 4),
            "alpha_max_k4_sc": round(alpha_max_k4_sc, 4),
            "alpha_max_k4_modal_bounds": [floor_str(lo_m, 4), ceil_str(hi_m, 4)],
            "max_excess_ratio_modal": round(max_excess_ratio, 4),
            "max_excess_k_modal": max_excess_k,
            "slope_wide_raw": round(fw[0], 5),
            "slope_wide_raw_se": round(fw[1], 5),
            "slope_wide_raw_r2": round(fw[2], 5),
            "slope_mid_raw": round(fm[0], 5),
            "slope_mid_raw_se": round(fm[1], 5),
            "slope_wide_corr": round(fw_c[0], 5),
            "slope_wide_corr_se": round(fw_c[1], 5),
            "slope_wide_corr_r2": round(fw_c[2], 5),
            "slope_mid_corr": round(fm_c[0], 5),
            "tail_ratio_D": round(tail_ratio_D, 4),
            "pileup_ratio_Km5": round(pileup_ratio_k5, 4),
            "q_miss_cond_beta6_p53_Kint_bounds": [q_miss_int_lo, q_miss_int_hi],
            "q_miss_cond_beta6_p53_Kint_hi": q_miss_int_hi,
            "q_miss_cond_beta6_p53_Kexact_bounds": [q_miss_exact_lo, q_miss_exact_hi],
            "q_miss_cond_beta6_p53_Kexact_hi": q_miss_exact_hi,
            "expfit_g1": {"p": round(p_g1, 4), "beta": round(beta_g1, 4), "r2": round(r2_g1, 5), "rmse": round(rmse_g1, 4)},
            "expfit_gamma_scan": gamma_scan,
            "ols_bias_wide_g1": round(bias_w, 4),
            "ols_bias_resid_wide": round(resid_w, 4),
            "align_perp_slope": round(f_ap[0], 5),
            "align_perp_se": round(f_ap[1], 5),
            "align_perp_loc_max": round(max(loc_gam), 4),
            "s2u_loc_min": round(min(loc_z2u), 4),
            "kpar_slope": round(f_cb[0], 5),
            "kpar_over_k_30": round(kpar_over_k_30, 4),
            "b_rms_over_B0": round(b_over_B0, 4),
            "wandering_coeff_30": round(wand_ratio_30, 4),
            "sigma_c": d["sigma_c"],
            "sigma_r": round((d["Eu"] - d["Eb"]) / (d["Eu"] + d["Eb"]), 5),
            "eps_half1": round(p1, 4),
            "eps_half2": round(p2, 4),
            "E_half1": round(e1, 4),
            "E_half2": round(e2, 4),
            "max_s2_identity_err": max_s2_err,
        }
        print(
            f"  {rid:27s} K_max={max_shell:2d} eps_ov=ok(rad={eps_ts8_a.rad().str(3, radius=False)}) xK_int={xK_int:.4f} (jensen+{jensen_pct:4.2f}%) "
            f"s_w_c={fw_c[0]:+.4f} a_sc={alpha_max_k4_sc:.3f} a_mod<={ceil_str(hi_m,4)} "
            f"exc={max_excess_ratio:.3f}@k={max_excess_k:2d} D_tail={tail_ratio_D:.3f} "
            f"p_g1={p_g1:.3f} beta_g1={beta_g1:+.3f} P_ols={P_in_ols:.3f}"
        )

    eps_mean_7 = sum(eps_tots) / len(eps_tots)
    p_in_ols_mean_7 = sum(pins_ols) / len(pins_ols)
    p_in_end_mean_7 = sum(pins_end) / len(pins_end)
    p_g0 = float(arb(64) / arb(145))
    rel_err = abs(eps_mean_7 - p_g0) / p_g0
    assert rel_err < 0.04, f"7-run mean eps {eps_mean_7} far from 64/145={p_g0}"
    print(
        f"7-run mean eps_tot = {eps_mean_7:.5f}, budget proxy mean P_in_ols = {p_in_ols_mean_7:.5f} "
        f"(range [{min(pins_ols):.4f}, {max(pins_ols):.4f}]), P_in_end = {p_in_end_mean_7:.5f} "
        f"(range [{min(pins_end):.4f}, {max(pins_end):.4f}]); linearized OU+Alfven(gamma=0) = {p_g0:.5f} (eps rel diff = {rel_err*100:.2f}%)"
    )

    # Verify matched-nu=8e-4 default-window AND common-physical-wavenumber comparison (within-fit OLS SEs only)
    s_192 = results["unresolved_N192_nu8.0e-4"]["slope_wide_raw"]
    s_256 = results["matched_nu_N256_nu8.0e-4"]["slope_wide_raw"]
    assert s_256 < s_192 - 0.10, "matched_nu default-window slope shift failed"
    d_192 = results["unresolved_N192_nu8.0e-4"]["tail_ratio_D"]
    d_256 = results["matched_nu_N256_nu8.0e-4"]["tail_ratio_D"]
    assert d_256 < d_192, "matched_nu tail_ratio_D failed"
    r192 = run_map["unresolved_N192_nu8.0e-4"]
    r256 = run_map["matched_nu_N256_nu8.0e-4"]
    c192 = shell_counts(192)
    c256 = shell_counts(256)
    Ec192 = [e * 2.0 * math.pi * k / c192[int(k)] for k, e in zip(r192["k_perp"], r192["E_tot"])]
    Ec256 = [e * 2.0 * math.pi * k / c256[int(k)] for k, e in zip(r256["k_perp"], r256["E_tot"])]
    common_windows = {}
    for wname, lo, hi in [("[4,32]", 4, 32), ("[5,22]", 5, 22), ("[4,42]", 4, 42), ("[5,29]", 5, 29), ("[4,60]", 4, 60)]:
        r1 = loglog_fit_window(r192["k_perp"], r192["E_tot"], lo, hi)
        r2 = loglog_fit_window(r256["k_perp"], r256["E_tot"], lo, hi)
        c1 = loglog_fit_window(r192["k_perp"], Ec192, lo, hi)
        c2w = loglog_fit_window(r256["k_perp"], Ec256, lo, hi)
        common_windows[wname] = {
            "raw_192": round(r1[0], 4), "raw_192_se": round(r1[1], 4),
            "raw_256": round(r2[0], 4), "raw_256_se": round(r2[1], 4),
            "raw_delta": round(r2[0] - r1[0], 4),
            "corr_192": round(c1[0], 4), "corr_192_se": round(c1[1], 4),
            "corr_256": round(c2w[0], 4), "corr_256_se": round(c2w[1], 4),
            "corr_delta": round(c2w[0] - c1[0], 4),
        }
    print(
        f"Matched-nu=8e-4 default-window: slope_wide {s_192:+.4f} -> {s_256:+.4f} (delta={s_256-s_192:+.4f}), D_tail {d_192:.3f} -> {d_256:.3f} | "
        f"common [4,32] corr: {common_windows['[4,32]']['corr_192']:+.4f}+/-{common_windows['[4,32]']['corr_192_se']:.4f} -> "
        f"{common_windows['[4,32]']['corr_256']:+.4f}+/-{common_windows['[4,32]']['corr_256_se']:.4f} (delta={common_windows['[4,32]']['corr_delta']:+.4f}) | "
        f"common [5,22] corr: delta={common_windows['[5,22]']['corr_delta']:+.4f}"
    )

    # Verify (p, gamma) cutoff-model sensitivity on resolved N256_nu2.5e-3
    gs = results["resolved_N256_nu2.5e-3"]["expfit_gamma_scan"]
    assert gs["0.75"]["p"] < 1.0 < 1.5 < gs["1.00"]["p"] < 5.0 / 3.0 < gs["1.33"]["p"] < gs["2.00"]["p"], "gamma scan p ordering failed"
    assert gs["0.75"]["rmse"] < gs["1.00"]["rmse"] < gs["1.33"]["rmse"] < gs["2.00"]["rmse"], "gamma scan rmse ordering failed"
    print(
        f"(p, gamma) finite-sample fit sensitivity on resolved_N256_nu2.5e-3: "
        f"p(0.75)={gs['0.75']['p']} (rmse={gs['0.75']['rmse']}), "
        f"p(1.00)={gs['1.00']['p']} (rmse={gs['1.00']['rmse']}), "
        f"p(1.33)={gs['1.33']['p']} (rmse={gs['1.33']['rmse']}), "
        f"p(2.00)={gs['2.00']['p']} (rmse={gs['2.00']['rmse']})"
    )

    return {
        "eps_mean_7": round(eps_mean_7, 6),
        "P_in_ols_mean_7": round(p_in_ols_mean_7, 6),
        "P_in_end_mean_7": round(p_in_end_mean_7, 6),
        "ou_g0_rel_diff_pct_vs_eps": round(rel_err * 100.0, 2),
        "matched_nu_delta_slope_wide_raw": round(s_256 - s_192, 5),
        "matched_nu_common_windows": common_windows,
        "runs": results,
    }


def eps_mean_safe(v: float) -> float:
    assert v > 0.0
    return v


def _expect_rejection(name: str, fn, expected_substr: str) -> None:
    """Run fn and require AssertionError containing expected_substr; unexpected-pass check is OUTSIDE the handler."""
    caught = False
    err_msg = ""
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            fn()
    except AssertionError as exc:
        caught = True
        err_msg = str(exc)
    if not caught:
        raise AssertionError(f"tamper test '{name}' NOT caught: corrupted input unexpectedly passed")
    if expected_substr not in err_msg:
        raise AssertionError(f"tamper test '{name}' failed for wrong reason: expected {expected_substr!r} in {err_msg!r}")


def run_tamper_tests(data: dict) -> int:
    """Confirm internal checks catch corrupted inputs; unexpected-pass assertions live strictly outside try/except."""
    # Meta-check: verify _expect_rejection genuinely fails when given a no-op that passes.
    meta_failed_as_expected = False
    try:
        _expect_rejection("meta_noop", lambda: None, "never")
    except AssertionError as exc:
        if "NOT caught" in str(exc):
            meta_failed_as_expected = True
    if not meta_failed_as_expected:
        raise RuntimeError("_expect_rejection meta-check failed: unexpected pass did not raise")

    passed = 0

    # 1. Corrupt slope_wide fit
    bad1 = copy.deepcopy(data)
    bad1["runs"][0]["fits"]["E_perp_wide"]["slope"] += 0.05
    _expect_rejection("slope_wide_corrupt", lambda: verify_theorem_4_dns_audit(bad1), "E_perp_wide slope mismatch")
    passed += 1

    # 2. Corrupt S2 Elsasser parallelogram identity
    bad2 = copy.deepcopy(data)
    bad2["runs"][3]["S2_p"][0] *= 1.05
    _expect_rejection("s2_identity_corrupt", lambda: verify_theorem_4_dns_audit(bad2), "S2 identity err")
    passed += 1

    # 3. Corrupt reported k_max * eta_K below sample-averaged Jensen LHS
    bad3 = copy.deepcopy(data)
    bad3["runs"][4]["diagnostics"]["k_max_eta_K"] *= 0.80
    _expect_rejection("k_eta_corrupt", lambda: verify_theorem_4_dns_audit(bad3), "k_eta mismatch")
    passed += 1

    # 4. Corrupt incomplete-gamma monotonicity test
    def _bad_fmiss() -> None:
        assert f_miss_arb(arb("1.2"), arb(5) / 3, arb(6), arb(1)).upper() < f_miss_arb(arb("1.5"), arb(5) / 3, arb(6), arb(1)).lower(), "f_miss monotonicity"
    _expect_rejection("f_miss_monotonicity_flipped", _bad_fmiss, "f_miss monotonicity")
    passed += 1

    # 5. Flip sign of asymptotic uniform-k bias factor
    def _bad_phi() -> None:
        assert phi_unif_arb(arb("0.1"), arb(1)).upper() < arb(0), "Phi_unif sign"
    _expect_rejection("phi_unif_sign_flipped", _bad_phi, "Phi_unif sign")
    passed += 1

    # 6. Corrupt E_kz bin sum (breaks retained-mode consistency for physical eps_perp)
    bad6 = copy.deepcopy(data)
    bad6["runs"][0]["E_kz"][0] *= 1.05
    _expect_rejection("ekz_sum_corrupt", lambda: verify_theorem_4_dns_audit(bad6), "E_kz sum mismatch")
    passed += 1

    # 7. Old unrestricted Prop. 3.2(2) equivalence tested on collinear a=(2,0,0), b=(1,0,0)
    def _old_prop32_claim() -> None:
        sc = Fraction(4, 5)
        sr = Fraction(3, 5)
        sin_ub, sin_z = Fraction(0), Fraction(0)
        assert (sin_ub >= sin_z) == (abs(sr) >= abs(sc)), "Prop 3.2(2) unrestricted claim"
    _expect_rejection("prop32_old_collinear_claim", _old_prop32_claim, "Prop 3.2(2) unrestricted claim")
    passed += 1

    # 8. Old rev-1 1e-6 relative margin on 6-sig eps_u + eps_b is disjoint from 8-sig ts_eps mean at N=256
    def _old_eps_overlap() -> None:
        checked = 0
        for r in data["runs"]:
            if r["N"] == 256:
                d = r["diagnostics"]
                idx = [j for j, tv in enumerate(r["ts_t"]) if tv >= r["t_avg_start"] - 1e-9]
                old_b = legacy_rel_ulp_ball(d["eps_u"]) + legacy_rel_ulp_ball(d["eps_b"])
                ts8_b = sum((sig_ulp_ball(r["ts_eps"][j], 8) for j in idx), arb(0)) / arb(len(idx))
                assert old_b.overlaps(ts8_b), f"legacy eps ball disjoint in {r['run_id']}"
                checked += 1
        assert checked == 3
    _expect_rejection("legacy_eps_ball_disjoint_N256", _old_eps_overlap, "legacy eps ball disjoint")
    passed += 1

    # 9. Claiming full shell-5 count N2D(5)=28 under strict |k|_2 < K = N/3 at N=16 (K=16/3 > 5)
    def _bad_shell5_N16() -> None:
        assert exact_shell_stats(16)[5][0] == 28, "shell-5 incomplete at N=16"
    _expect_rejection("shell5_full_count_at_N16", _bad_shell5_N16, "shell-5 incomplete at N=16")
    passed += 1

    # 10. Claiming |bias(N=4139)| < 1/12 on discrete bins k=4..40 (fails; threshold is 4140, continuum is 4231)
    def _bad_disc_4139() -> None:
        pd = phi_discrete_arb(4, 40, arb(1), inv_k_weight=False)
        bias_4139 = arb(6) * pd * (arb(40) * arb("1.15") / (arb(4139) / arb(3)))
        assert bias_4139.upper() < (arb(1) / arb(12)).lower(), "discrete N=4139 exceeds 1/12"
    _expect_rejection("discrete_N4139_bias_check", _bad_disc_4139, "discrete N=4139 exceeds 1/12")
    passed += 1

    print(f"\n=== TAMPER TESTS: {passed}/10 PASSED (meta-check ok) ===")
    return passed


def main() -> None:
    root = pathlib.Path(__file__).resolve().parent
    gz_path = root / "data" / "dns_runs.json.gz"
    gz_bytes = gz_path.read_bytes()
    gz_sha = hashlib.sha256(gz_bytes).hexdigest()
    assert gz_sha == EXPECTED_GZ_SHA256, f"gz sha mismatch: {gz_sha}"
    raw_bytes = gzip.decompress(gz_bytes)
    raw_sha = hashlib.sha256(raw_bytes).hexdigest()
    assert raw_sha == EXPECTED_RAW_SHA256, f"raw sha mismatch: {raw_sha}"
    data = json.loads(raw_bytes.decode("utf-8"))

    t1 = verify_theorem_1_galerkin()
    t2 = verify_theorem_2_ols_bias()
    t3 = verify_theorem_3_rmhd_alignment_forcing()
    t4 = verify_theorem_4_dns_audit(data)
    tamper_ok = run_tamper_tests(data)

    summary = {
        "problem": "PC-004206",
        "claim_type": "partial_result",
        "status": "PASS",
        "data_gz_sha256": gz_sha,
        "data_raw_sha256": raw_sha,
        "flint_dps": flint.ctx.dps,
        "theorem_1": t1,
        "theorem_2": t2,
        "theorem_3": t3,
        "theorem_4": t4,
        "tamper_tests_passed": tamper_ok,
    }
    print("\nSUMMARY_JSON " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
