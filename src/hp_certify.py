#!/usr/bin/env python3
"""
Layer 2: High-Precision & Outward-Rounded Interval Certifier
for Cycle #50 (Killing-Cartan Classification of Osterwalder-Seiler Reflection Positivity).

Explicitly distinguishes:
  (A) Rigorous outward-rounded mpmath.iv interval enclosures (computed at 65-digit
      working precision, with explicit analytic truncation-tail bounds and scalar
      decimal lo/hi strings):
        - Cubic constant c_3 (c_3^3 + 3 c_3 = 1) for the SO(5) constructive cone theorem;
        - Exact SO(5) fundamental-zero boundary beta_F^fund(beta_A) across
          beta_A in {0.25, 0.5, 1.0, 1.5, 2.0, 3.0};
        - Rigorous negative-mode certificates (hi < 0) for:
            * U(1) negative-adjoint Bhanot-Creutz: (a1=2, a2=-1/10) at n=6;
              (a1=5, a2=-1/10) at n=22;
            * SU(2) negative-adjoint Bhanot-Creutz: (bF=2, bA=-1/20) at first negative j;
            * 3-harmonic U(1) negative-a2 obstruction: (a1=2, a2=-1/2, a3=1) at n=92;
            * Manton geodesic action on U(1) (beta=1 at n=4; beta=2 at n=8)
              and SU(2) (beta=1 at first negative j).
  (B) Non-interval 65-digit mpmath.mp evaluations (explicitly separated):
        - All 325 SO(5) irreps (m1 <= 24) strictly positive at beta_F^fund(beta_A) + 0.01;
        - 2D SO(5) confinement-wall table: fundamental string tension sigma_F -> +inf
          vs. smooth finite adjoint string tension sigma_A.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import mpmath as mp

mp.mp.dps = 65
mp.iv.dps = 65

# Exact B_2 = SO(5) Weyl shifts for character coefficients
B2_SHIFTS = [
    (0, 0, 1),
    (0, 1, -1),
    (3, 0, -1),
    (3, 1, 1),
    (1, -1, -1),
    (1, 2, 1),
    (2, -1, 1),
    (2, 2, -1),
]


def iv_lo_hi(x: mp.iv.mpf, digits: int = 35) -> dict:
    return {"lo": mp.nstr(mp.mpf(x.a), digits), "hi": mp.nstr(mp.mpf(x.b), digits)}


def iv_abs_hi(x: mp.iv.mpf) -> mp.mpf:
    return max(abs(mp.mpf(x.a)), abs(mp.mpf(x.b)))


def iv_besseli_signed(k: int, x: mp.iv.mpf, tol: mp.mpf = mp.mpf("1e-56")) -> mp.iv.mpf:
    """
    Rigorous outward-rounded interval enclosure of I_k(x) for integer k >= 0 and real interval x
    (handling both x >= 0 and x < 0 via I_k(-y) = (-1)^k I_k(y)) from the exact power series
      I_k(y) = sum_{m=0}^{M-1} (y/2)^{k+2m} / (m! (k+m)!) + R_M,
    stopping once q = (y/2)^2 / (M*(k+M)) < 1/2 and the rigorous geometric tail bound
      0 <= R_M <= T_M / (1 - q)
    is below `tol` (still enclosed rigorously in [0, tail_hi]).
    """
    k = abs(int(k))
    neg = x.b < 0
    if neg:
        y = -x
    else:
        assert x.a >= 0, "Sign-crossing argument not supported"
        y = x
    if y.b == 0:
        return mp.iv.mpf(1) if k == 0 else mp.iv.mpf(0)

    half = y / 2
    half2 = half * half
    h2_hi = mp.mpf(half2.b)
    term = (half**k) / mp.iv.mpf(mp.factorial(k))
    s = term
    m = 1
    while True:
        denom = mp.iv.mpf(m * (k + m))
        next_term = term * half2 / denom
        q_hi = h2_hi / (m * (k + m))
        if q_hi < mp.mpf("0.5"):
            tail_hi = mp.mpf(next_term.b) / (1 - q_hi)
            if tail_hi <= tol:
                res = s + mp.iv.mpf([0, tail_hi])
                break
        term = next_term
        s += term
        m += 1
        if m > 300:
            raise RuntimeError(f"Bessel series did not converge for k={k}, y={y}")
    if neg and (k % 2 == 1):
        res = -res
    return res


def iv_besseli_tail_bound(M: int, x_max: mp.mpf) -> mp.mpf:
    """Upper bound on sum_{k >= M} |I_k(x)| for |x| <= x_max: |I_k(x)| <= (x/2)^k/k! * exp(x^2/4)."""
    if x_max == 0:
        return mp.mpf(0) if M >= 1 else mp.mpf(1)
    h = x_max / 2
    if h / M >= mp.mpf("0.5"):
        return mp.mpf("inf")
    first = (h**M) / mp.factorial(M) * mp.exp(h * h)
    return first / (1 - h / M)


def choose_tail_M(x_max: mp.mpf, prefactor: mp.mpf, target: mp.mpf, min_M: int = 12) -> int:
    M = max(min_M, int(float(x_max)) + 3)
    while prefactor * iv_besseli_tail_bound(M + 1, x_max) > target:
        M += 2
    return M


def iv_u1_2harm(a1: mp.iv.mpf, a2: mp.iv.mpf, n: int) -> mp.iv.mpf:
    """
    Rigorous mpmath.iv enclosure of c_n = (1/2pi) int exp(a1 cos t + a2 cos 2t) cos(nt) dt
    = sum_{k in Z} I_k(a2) I_{n - 2k}(a1).
    """
    a1_max = iv_abs_hi(a1)
    a2_max = iv_abs_hi(a2)
    M = choose_tail_M(a2_max, 2 * mp.exp(a1_max), mp.mpf("1e-50"), min_M=abs(n) // 2 + 10)
    s = mp.iv.mpf(0)
    for k in range(-M, M + 1):
        s += iv_besseli_signed(k, a2) * iv_besseli_signed(abs(n - 2 * k), a1)
    tail = 2 * mp.exp(a1_max) * iv_besseli_tail_bound(M + 1, a2_max)
    return s + mp.iv.mpf([-tail, tail])


def iv_u1_3harm(a1: mp.iv.mpf, a2: mp.iv.mpf, a3: mp.iv.mpf, n: int) -> mp.iv.mpf:
    """
    Rigorous mpmath.iv enclosure of c_n = sum_{k, l in Z} I_k(a2) I_l(a3) I_{n - 2k - 3l}(a1)
    with explicit truncation-tail enclosure.
    """
    a1_max = iv_abs_hi(a1)
    a2_max = iv_abs_hi(a2)
    a3_max = iv_abs_hi(a3)
    M2 = choose_tail_M(a2_max, 2 * mp.exp(a1_max + a3_max), mp.mpf("1e-51"), min_M=16)
    M3 = choose_tail_M(a3_max, 2 * mp.exp(a1_max + a2_max), mp.mpf("1e-51"), min_M=22)

    I2 = {k: iv_besseli_signed(k, a2) for k in range(-M2, M2 + 1)}
    I3 = {l: iv_besseli_signed(l, a3) for l in range(-M3, M3 + 1)}
    I1_cache: dict[int, mp.iv.mpf] = {}

    def get_I1(m: int) -> mp.iv.mpf:
        m = abs(m)
        if m not in I1_cache:
            I1_cache[m] = iv_besseli_signed(m, a1)
        return I1_cache[m]

    s = mp.iv.mpf(0)
    for l in range(-M3, M3 + 1):
        il = I3[l]
        for k in range(-M2, M2 + 1):
            s += il * I2[k] * get_I1(n - 2 * k - 3 * l)

    tail = mp.exp(a1_max) * (
        2 * mp.exp(a3_max) * iv_besseli_tail_bound(M2 + 1, a2_max)
        + 2 * mp.exp(a2_max) * iv_besseli_tail_bound(M3 + 1, a3_max)
    )
    return s + mp.iv.mpf([-tail, tail])


def iv_manton_u1_cos(beta: mp.iv.mpf, n: int) -> mp.iv.mpf:
    """
    Rigorous zero-wrapping mpmath.iv enclosure of
      c_n = (1/pi) int_0^pi exp(-(beta/2)*t^2) cos(n*t) dt
    via the exact absolutely convergent series
      c_n = (1/pi) sum_{k=0}^{K-1} ((-1)^k n^{2k} / (2k)!) * M_k(beta) + E_K,
      M_k(beta) = int_0^pi t^{2k} exp(-(beta/2)*t^2) dt
                = sum_{m=0}^{M-1} ((-beta/2)^m / m!) * pi^{2k+2m+1} / (2k+2m+1) + R_{k,M},
    with rigorous elementary remainder bounds:
      |R_{k,M}| <= (beta_max/2)^M / M! * pi^{2k+2M+1} / (2k+2M+1),
      |E_K|     <= (n * pi)^{2K} / ((2K)! * (2K+1)).
    """
    assert n >= 1
    b_max = mp.mpf(beta.b)
    pi_mp = mp.pi
    pi_iv = mp.iv.pi
    pi2_iv = pi_iv * pi_iv

    # Choose K so |E_K| < 1e-50
    K = max(25, int(2.2 * n * 3.1416) + 20)
    while ((n * pi_mp) ** (2 * K)) / (mp.factorial(2 * K) * (2 * K + 1)) > mp.mpf("1e-50"):
        K += 5

    # Choose M so sum_k (n^{2k}/(2k)!) |R_{k,M}| / pi <= exp(n*pi) * (b_max*pi^2/2)^M / M! < 1e-50
    M = max(35, int(3.0 * float(b_max) * 5.0) + 30)
    exp_npi = mp.exp(n * pi_mp)
    while exp_npi * ((b_max * pi_mp * pi_mp / 2) ** M) / mp.factorial(M) > mp.mpf("1e-50"):
        M += 5

    # Precompute c_m = ((-beta/2)^m / m!) * pi^{2m} for m = 0..M-1
    c_m = []
    cur = mp.iv.mpf(1)
    step = (-beta / 2) * pi2_iv
    for m in range(M):
        c_m.append(cur)
        cur = cur * step / mp.iv.mpf(m + 1)

    rem_m_factor = ((b_max * pi_mp * pi_mp / 2) ** M) / mp.factorial(M)

    # Sum over k = 0..K-1 using scaled variable:
    # (1/pi) * ((-1)^k n^{2k} / (2k)!) * pi^{2k+1} = (-1)^k (n*pi)^{2k} / (2k)!
    npi2_iv = mp.iv.mpf(n * n) * pi2_iv
    w_k = mp.iv.mpf(1)  # (-1)^k (n*pi)^{2k} / (2k)!
    total = mp.iv.mpf(0)
    tail_r_total = mp.mpf(0)
    npi_mp = n * pi_mp
    for k in range(K):
        # Inner sum S_k = sum_{m=0}^{M-1} c_m / (2k + 2m + 1)
        sk = mp.iv.mpf(0)
        base = 2 * k + 1
        for m in range(M):
            sk += c_m[m] / mp.iv.mpf(base + 2 * m)
        total += w_k * sk
        tail_r_total += (npi_mp ** (2 * k)) / mp.factorial(2 * k) * rem_m_factor / (base + 2 * M)
        w_k = -w_k * npi2_iv / mp.iv.mpf((2 * k + 1) * (2 * k + 2))

    tail_e = ((npi_mp) ** (2 * K)) / (mp.factorial(2 * K) * (2 * K + 1))
    tot_tail = tail_r_total + tail_e
    return total + mp.iv.mpf([-tot_tail, tot_tail])


def iv_so5_c10_unscaled(bF: mp.iv.mpf, bA: mp.iv.mpf) -> mp.iv.mpf:
    """
    Rigorous mpmath.iv enclosure of e^{-(bF + 2*bA)} c_{(1,0)}(bF, bA) on SO(5),
    where alpha = bF + bA >= 0 and gamma = bA > 0:
      a_{r, s} = sum_{p, q in Z} I_p(2g) I_q(2g) I_{r-p-q}(2a) I_{s-p+q}(2a),
      c_{(1,0)} * e^{-(bF+2bA)} = sum_{(dr, ds, det)} det * a_{1+dr, ds}.
    """
    alpha = bF + bA
    gamma = bA
    two_a = 2 * alpha
    two_g = 2 * gamma
    g_max = iv_abs_hi(two_g)
    a_max = iv_abs_hi(two_a)
    Mg = choose_tail_M(g_max, 4 * mp.exp(2 * a_max + g_max), mp.mpf("1e-44"), min_M=14)

    Ig = {k: iv_besseli_signed(k, two_g, tol=mp.mpf("1e-54")) for k in range(Mg + 1)}
    Ia_max = 2 * Mg + 6
    Ia = {k: iv_besseli_signed(k, two_a, tol=mp.mpf("1e-54")) for k in range(Ia_max + 1)}

    rs_needed = sorted({(1 + dr, ds) for dr, ds, _ in B2_SHIFTS})
    s_needed = sorted({s for _, s in rs_needed})

    # Precompute H[P, s] = sum_{Q == P mod 2} Ig[|P+Q|/2] Ig[|P-Q|/2] Ia[|s - Q|]
    H: dict[tuple[int, int], mp.iv.mpf] = {}
    for P in range(-2 * Mg, 2 * Mg + 1):
        par = P & 1
        # |P+Q| <= 2*Mg and |P-Q| <= 2*Mg  <=>  |Q| <= 2*Mg - |P|
        Q_lim = 2 * Mg - abs(P)
        q_start = -Q_lim if ((-Q_lim) & 1) == par else -Q_lim + 1
        wQ = []
        for Q in range(q_start, Q_lim + 1, 2):
            p_idx = abs(P + Q) // 2
            q_idx = abs(P - Q) // 2
            wQ.append((Q, Ig[p_idx] * Ig[q_idx]))
        for s in s_needed:
            val = mp.iv.mpf(0)
            for Q, wq in wQ:
                val += wq * Ia[abs(s - Q)]
            H[(P, s)] = val

    tail_each = 4 * mp.exp(2 * a_max + g_max) * iv_besseli_tail_bound(Mg + 1, g_max)

    total = mp.iv.mpf(0)
    for dr, ds, det in B2_SHIFTS:
        r_idx, s_idx = 1 + dr, ds
        val = mp.iv.mpf(0)
        for P in range(-2 * Mg, 2 * Mg + 1):
            val += Ia[abs(r_idx - P)] * H[(P, s_idx)]
        val = val + mp.iv.mpf([-tail_each, tail_each])
        total += mp.iv.mpf(det) * val
    return total


def mp_so5_c10_fast(bF: mp.mpf, bA: mp.mpf, Ig_cache: dict[int, mp.mpf], Mg: int) -> mp.mpf:
    """Fast 65-digit mpmath.mp evaluation of unscaled c_{(1,0)}(bF, bA) for root-finding."""
    two_a = 2 * (bF + bA)
    Ia_max = 2 * Mg + 6
    Ia = {k: mp.besseli(k, two_a) for k in range(Ia_max + 1)}
    s_needed = (-1, 0, 1, 2)
    H: dict[tuple[int, int], mp.mpf] = {}
    for P in range(-2 * Mg, 2 * Mg + 1):
        par = P & 1
        Q_lim = 2 * Mg - abs(P)
        q_start = -Q_lim if ((-Q_lim) & 1) == par else -Q_lim + 1
        wQ = [(Q, Ig_cache[abs(P + Q) // 2] * Ig_cache[abs(P - Q) // 2]) for Q in range(q_start, Q_lim + 1, 2)]
        for s in s_needed:
            val = mp.mpf(0)
            for Q, wq in wQ:
                val += wq * Ia[abs(s - Q)]
            H[(P, s)] = val
    total = mp.mpf(0)
    for dr, ds, det in B2_SHIFTS:
        r_idx, s_idx = 1 + dr, ds
        val = mp.mpf(0)
        for P in range(-2 * Mg, 2 * Mg + 1):
            val += Ia[abs(r_idx - P)] * H[(P, s_idx)]
        total += det * val
    return total


def mp_so5_all_coeffs(bF: mp.mpf, bA: mp.mpf, R_max: int = 25) -> dict[tuple[int, int], mp.mpf]:
    """65-digit non-interval mpmath.mp computation of all SO(5) character coeffs m1 < R_max."""
    alpha = bF + bA
    gamma = bA
    L = R_max + 45
    Ig = {k: mp.besseli(k, 2 * gamma) for k in range(L + 1)}
    Ia = {k: mp.besseli(k, 2 * alpha) for k in range(L + 1)}
    Mg = max([k for k in range(L + 1) if abs(Ig[k]) > mp.mpf("1e-58")] + [1])
    Ma = max([k for k in range(L + 1) if abs(Ia[k]) > mp.mpf("1e-58")] + [1])
    H = {}
    s_range = range(-2, R_max + 5)
    for P in range(-2 * Mg, 2 * Mg + 1):
        par = P & 1
        Q_lim = 2 * Mg - abs(P)
        q_start = -Q_lim if ((-Q_lim) & 1) == par else -Q_lim + 1
        wQ = [(Q, Ig[abs(P + Q) // 2] * Ig[abs(P - Q) // 2]) for Q in range(q_start, Q_lim + 1, 2)]
        for s in s_range:
            val = mp.mpf(0)
            for Q, wq in wQ:
                d = abs(s - Q)
                if d <= Ma:
                    val += wq * Ia[d]
            H[(P, s)] = val
    a = {}
    for r in range(-2, R_max + 5):
        for s in s_range:
            val = mp.mpf(0)
            for P in range(max(-2 * Mg, r - Ma), min(2 * Mg, r + Ma) + 1):
                val += Ia[abs(r - P)] * H[(P, s)]
            a[(r, s)] = val
    pref = mp.exp(bF + 2 * bA)
    out = {}
    for m1 in range(R_max):
        for m2 in range(m1 + 1):
            c = mp.mpf(0)
            for dr, ds, det in B2_SHIFTS:
                c += det * a[(m1 + dr, m2 + ds)]
            out[(m1, m2)] = c * pref
    return out


def certify_c3_interval() -> dict:
    """Outward-rounded 40-digit interval enclosure of c_3 (c_3^3 + 3 c_3 = 1)."""
    lo = mp.mpf("0.3")
    hi = mp.mpf("0.35")
    for _ in range(160):
        mid = (lo + hi) / 2
        if mid**3 + 3 * mid - 1 < 0:
            lo = mid
        else:
            hi = mid
    f_lo = mp.iv.mpf(lo) ** 3 + 3 * mp.iv.mpf(lo) - 1
    f_hi = mp.iv.mpf(hi) ** 3 + 3 * mp.iv.mpf(hi) - 1
    assert f_lo.b < 0 and f_hi.a > 0
    return {"lo": mp.nstr(lo, 40), "hi": mp.nstr(hi, 40)}


def certify_so5_boundary_intervals(c3_lo: mp.mpf) -> list[dict]:
    """Outward-rounded 25-digit-certified mpmath.iv enclosures of beta_F^fund(beta_A) on SO(5)."""
    rows = []
    for bA_str in ["0.25", "0.5", "1.0", "1.5", "2.0", "3.0"]:
        bA = mp.mpf(bA_str)
        # Fast bracketed secant/bisection at 38 dps (pure hint; proof is 65-dps mpmath.iv below!)
        with mp.workdps(38):
            bA_h = mp.mpf(bA_str)
            two_g_h = 2 * bA_h
            Mg_h = max([k for k in range(55) if abs(mp.besseli(k, two_g_h)) > mp.mpf("1e-34")] + [6])
            Ig_cache = {k: mp.besseli(k, two_g_h) for k in range(Mg_h + 1)}
            x0 = -bA_h + mp.mpf("1e-6")
            x1 = mp.mpf(0)
            f0 = mp_so5_c10_fast(x0, bA_h, Ig_cache, Mg_h)
            f1 = mp_so5_c10_fast(x1, bA_h, Ig_cache, Mg_h)
            assert f0 < 0 and f1 > 0
            for it in range(60):
                if abs(x1 - x0) < mp.mpf("1e-30"):
                    break
                # Alternate safeguarded secant with pure bisection every 2nd step -> guaranteed >1e-30 in <=22 evals
                if it % 2 == 0:
                    sec = x0 - f0 * (x1 - x0) / (f1 - f0)
                    margin = (x1 - x0) / 100
                    mid = sec if (x0 + margin <= sec <= x1 - margin) else (x0 + x1) / 2
                else:
                    mid = (x0 + x1) / 2
                fm = mp_so5_c10_fast(mid, bA_h, Ig_cache, Mg_h)
                if fm < 0:
                    x0, f0 = mid, fm
                else:
                    x1, f1 = mid, fm
            x0_s, x1_s = mp.nstr(x0, 34), mp.nstr(x1, 34)
        x0, x1 = mp.mpf(x0_s), mp.mpf(x1_s)

        # Certified 25-digit outward-rounded bracket [r_lo, r_hi] verified in mpmath.iv
        half_w = mp.mpf("1e-25")
        r_lo = x0 - half_w
        r_hi = x1 + half_w
        iv_lo = iv_so5_c10_unscaled(mp.iv.mpf(r_lo), mp.iv.mpf(bA))
        iv_hi = iv_so5_c10_unscaled(mp.iv.mpf(r_hi), mp.iv.mpf(bA))
        assert iv_lo.b < 0 and iv_hi.a > 0, f"IV bracket failed at bA={bA_str}: {iv_lo}, {iv_hi}"
        cone_lb = -min(bA * bA / (2 * (1 + bA)), c3_lo * bA)
        rows.append(
            {
                "beta_A": bA_str,
                "beta_F_fund_lo": mp.nstr(r_lo, 30),
                "beta_F_fund_hi": mp.nstr(r_hi, 30),
                "ratio_over_beta_A": mp.nstr(x1 / bA, 12),
                "small_bA_asymp": mp.nstr(-bA * bA / 2, 12),
                "constructive_cone_bound": mp.nstr(cone_lb, 12),
                "iv_sign_certified": True,
            }
        )
    return rows


def certify_negative_witnesses() -> dict:
    """Outward-rounded mpmath.iv certificates proving strict negativity (hi < 0) of specific character modes."""
    res = {}

    # 1. U(1) negative-adjoint Bhanot-Creutz
    c_u1_6 = iv_u1_2harm(mp.iv.mpf(2), mp.iv.mpf(-1) / mp.iv.mpf(10), 6)
    assert c_u1_6.b < 0
    c_u1_22 = iv_u1_2harm(mp.iv.mpf(5), mp.iv.mpf(-1) / mp.iv.mpf(10), 22)
    assert c_u1_22.b < 0
    res["u1_neg_adjoint"] = [
        {"a1": "2", "a2": "-1/10", "n": 6, **iv_lo_hi(c_u1_6, 20), "strictly_negative": True},
        {"a1": "5", "a2": "-1/10", "n": 22, **iv_lo_hi(c_u1_22, 20), "strictly_negative": True},
    ]

    # 2. SU(2) negative-adjoint Bhanot-Creutz: (bF=2, bA=-1/20)
    bF_iv = mp.iv.mpf(2)
    bA_iv = mp.iv.mpf(-1) / mp.iv.mpf(20)
    found_su2 = None
    for two_j in range(1, 35):
        cj = mp.iv.exp(bA_iv) * (
            iv_u1_2harm(2 * bF_iv, 2 * bA_iv, two_j) - iv_u1_2harm(2 * bF_iv, 2 * bA_iv, two_j + 2)
        )
        if cj.b < 0:
            found_su2 = {
                "beta_F": "2",
                "beta_A": "-1/20",
                "two_j": two_j,
                **iv_lo_hi(cj, 20),
                "strictly_negative": True,
            }
            break
    assert found_su2 is not None
    res["su2_neg_adjoint"] = found_su2

    # 3. 3-harmonic U(1) negative-a2 obstruction: (a1=2, a2=-1/2, a3=1) at n=92
    c_u1_92 = iv_u1_3harm(mp.iv.mpf(2), mp.iv.mpf(-1) / mp.iv.mpf(2), mp.iv.mpf(1), 92)
    assert c_u1_92.b < 0
    res["u1_3harmonic_neg_a2"] = {
        "a1": "2",
        "a2": "-1/2",
        "a3": "1",
        "n": 92,
        **iv_lo_hi(c_u1_92, 20),
        "strictly_negative": True,
    }

    # 4. Manton geodesic action: U(1) beta=1 (n=4), beta=2 (n=8), and SU(2) beta=1
    m_u1_b1 = iv_manton_u1_cos(mp.iv.mpf(1), 4)
    assert m_u1_b1.b < 0
    m_u1_b2 = iv_manton_u1_cos(mp.iv.mpf(2), 8)
    assert m_u1_b2.b < 0
    found_m_su2 = None
    for two_j in range(1, 20):
        cj = iv_manton_u1_cos(mp.iv.mpf(1), two_j) - iv_manton_u1_cos(mp.iv.mpf(1), two_j + 2)
        if cj.b < 0:
            found_m_su2 = {"beta": "1", "two_j": two_j, **iv_lo_hi(cj, 20), "strictly_negative": True}
            break
    assert found_m_su2 is not None
    res["manton_cut_locus"] = {
        "u1_beta1_n4": {"beta": "1", "n": 4, **iv_lo_hi(m_u1_b1, 20), "strictly_negative": True},
        "u1_beta2_n8": {"beta": "2", "n": 8, **iv_lo_hi(m_u1_b2, 20), "strictly_negative": True},
        "su2_beta1": found_m_su2,
    }
    return res


def mp_so5_diagnostics_and_confinement_wall(boundary_rows: list[dict]) -> dict:
    """Non-interval 65-digit mpmath.mp diagnostics: 325-irrep check + 2D confinement wall table."""
    irrep_checks = []
    b_map = {r["beta_A"]: mp.mpf(r["beta_F_fund_hi"]) for r in boundary_rows}
    for bA_str in ["0.5", "1.0", "2.0", "3.0"]:
        bA = mp.mpf(bA_str)
        bF = b_map[bA_str] + mp.mpf("0.01")
        tbl = mp_so5_all_coeffs(bF, bA, R_max=25)
        assert len(tbl) == 325
        min_m, min_v = min(tbl.items(), key=lambda kv: kv[1])
        assert min_v > 0
        irrep_checks.append(
            {
                "beta_A": bA_str,
                "beta_F": mp.nstr(bF, 12),
                "num_irreps_checked": len(tbl),
                "min_coeff": mp.nstr(min_v, 10),
                "min_irrep": list(min_m),
            }
        )

    # 2D SO(5) confinement wall at beta_A = 1.0 as beta_F -> beta_F^fund(1.0)^+
    bA = mp.mpf("1.0")
    bF_star = b_map["1.0"]
    wall_rows = []
    for delta_str in ["0.0_origin", "0.2", "0.1", "0.01", "0.001", "0.0001"]:
        bF = mp.mpf("0.0") if delta_str == "0.0_origin" else bF_star + mp.mpf(delta_str)
        tbl = mp_so5_all_coeffs(bF, bA, R_max=3)
        c0 = tbl[(0, 0)]
        cF = tbl[(1, 0)]
        cA = tbl[(1, 1)]
        assert c0 > 0 and cF > 0 and cA > 0
        sig_F = -mp.log(cF / (5 * c0))
        sig_A = -mp.log(cA / (10 * c0))
        wall_rows.append(
            {
                "beta_F": mp.nstr(bF, 10),
                "delta_above_wall": mp.nstr(bF - bF_star, 8),
                "sigma_F": mp.nstr(sig_F, 10),
                "sigma_A": mp.nstr(sig_A, 10),
            }
        )
    return {"so5_325_irrep_positivity_checks": irrep_checks, "so5_2d_confinement_wall_bA1": wall_rows}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=Path("certificates/hp_interval_certificates.json"))
    args = parser.parse_args()

    c3_iv = certify_c3_interval()
    so5_bnd = certify_so5_boundary_intervals(mp.mpf(c3_iv["lo"]))
    neg_wit = certify_negative_witnesses()
    mp_diag = mp_so5_diagnostics_and_confinement_wall(so5_bnd)

    payload = {
        "interval_working_precision_dps": 65,
        "mp_working_precision_dps": 65,
        "outward_rounded_mpmath_iv": {
            "so5_cubic_constant_c3": c3_iv,
            "so5_fundamental_zero_boundary": so5_bnd,
            "negative_mode_witnesses": neg_wit,
        },
        "non_interval_65digit_mp": mp_diag,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    payload_sha = hashlib.sha256(canon).hexdigest()
    wrapper = {"payload_sha256": payload_sha, "payload": payload}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(wrapper, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    file_sha = hashlib.sha256(args.out.read_bytes()).hexdigest()
    print(f"LAYER2_OK PAYLOAD_SHA256={payload_sha} FILE_SHA256={file_sha}")


if __name__ == "__main__":
    main()
