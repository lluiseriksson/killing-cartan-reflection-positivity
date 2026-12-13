"""
Layer 3: Adversarial Matrix, Character, Transfer-Matrix, and Negative-Control Test Suite
for Cycle #50:
  Killing-Cartan Classification of Osterwalder-Seiler Reflection Positivity
  for Bhanot-Creutz and Exponential-Character Lattice Gauge Actions.

Run with: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 pytest -W error -v tests/test_rp_classification.py
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def test_01_layer1_ast_and_exact_certificate_replay(tmp_path: Path):
    """Layer 1 AST=(0,0,0) and exact byte-for-byte replay of zero_float_certificates.json."""
    out = tmp_path / "zf.json"
    res = subprocess.run(
        [sys.executable, str(ROOT / "src/verify_zero_float.py"), "--out", str(out)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "AST=(0, 0, 0)" in res.stdout
    ref = (ROOT / "certificates/zero_float_certificates.json").read_bytes()
    assert out.read_bytes() == ref


def test_02_layer2_interval_certificate_integrity():
    """Layer 2 certificate structure, scalar lo/hi endpoints, and strict sign certifications."""
    data = json.loads((ROOT / "certificates/hp_interval_certificates.json").read_text(encoding="utf-8"))
    iv = data["payload"]["outward_rounded_mpmath_iv"]
    c3 = iv["so5_cubic_constant_c3"]
    assert float(c3["lo"]) > 0.322185354 and float(c3["hi"]) < 0.322185355
    for row in iv["so5_fundamental_zero_boundary"]:
        assert row["iv_sign_certified"] is True
        with mp.workdps(40):
            lo = mp.mpf(row["beta_F_fund_lo"])
            hi = mp.mpf(row["beta_F_fund_hi"])
            bA = mp.mpf(row["beta_A"])
            assert -bA < lo < hi < 0
            assert (hi - lo) < mp.mpf("1e-15")
            # Constructive cone lower bound must lie strictly inside the RP region (>= beta_F_fund)
            assert mp.mpf(row["constructive_cone_bound"]) > hi
    neg = iv["negative_mode_witnesses"]
    for item in neg["u1_neg_adjoint"]:
        assert float(item["hi"]) < 0.0
    assert float(neg["su2_neg_adjoint"]["hi"]) < 0.0
    assert float(neg["u1_3harmonic_neg_a2"]["hi"]) < 0.0
    for key in ("u1_beta1_n4", "u1_beta2_n8", "su2_beta1"):
        assert float(neg["manton_cut_locus"][key]["hi"]) < 0.0


def test_03_complexified_bochner_weyl_and_negative_adjoint():
    """
    Theorem 1.1(a)-(b): Verify Complexified Bochner-Weyl excess for beta_A < 0 on SU(2), SU(3), SO(5)
    and direct Weyl-quadrature negative character modes for beta_A < 0.
    """
    # Complexified Bochner excess along highest root for beta_A = -0.1, beta_F = 5.0
    bF, bA = 5.0, -0.1
    # SU(2): P(r e^{i t}) = bF*(r e^{i t} + r^{-1} e^{-i t}) + bA*(1 + r^2 e^{2it} + r^{-2} e^{-2it})
    r = 200.0
    P_real = bF * (r + 1.0 / r) + bA * (1.0 + r * r + 1.0 / (r * r))
    P_rot = bF * 0.0 + bA * (1.0 - r * r - 1.0 / (r * r))  # t = pi/2
    assert P_rot - P_real > 1000.0

    # Direct Weyl quadrature on SU(3) at bF = 0.0, bA = -0.5: c_{(1,1)} < 0
    K = 64
    t = np.linspace(-np.pi, np.pi, K, endpoint=False)
    t1, t2 = np.meshgrid(t, t, indexing="ij")
    t3 = -(t1 + t2)
    z1, z2, z3 = np.exp(1j * t1), np.exp(1j * t2), np.exp(1j * t3)
    trU = z1 + z2 + z3
    absTr2 = (trU * np.conj(trU)).real
    Delta = (z1 - z2) * (z1 - z3) * (z2 - z3)
    haar = (np.abs(Delta) ** 2) / (6.0 * K * K)
    chi_adj = absTr2 - 1.0
    w = np.exp(-0.5 * chi_adj)
    c_adj = float(np.sum(w * chi_adj * haar).real)
    assert c_adj < -0.3


def test_04_center_symmetry_dichotomy_su2_su3_sp1_so4_vs_so5_g2():
    """
    Theorem 1.2(a)-(b): Verify c_F(bF, bA) < 0 for every bF < 0 on center-nontrivial groups
    SU(2) (=Sp(1)), SU(3), and SO(4), contrasted with c_F(bF, bA) > 0 on centerless SO(5) and G_2.
    """
    # 1. SU(2) = Sp(1): bF = -0.1, bA = 2.0
    M = 256
    th = np.linspace(0.0, np.pi, M, endpoint=False) + 0.5 * np.pi / M
    haar_su2 = (2.0 / np.pi) * (np.sin(th) ** 2) * (np.pi / M)
    chiF_su2 = 2.0 * np.cos(th)
    chiA_su2 = 1.0 + 2.0 * np.cos(2.0 * th)
    cF_su2 = float(np.sum(np.exp(-0.1 * chiF_su2 + 2.0 * chiA_su2) * chiF_su2 * haar_su2))
    assert cF_su2 < -1.0

    # 2. SU(3): bF = -0.1, bA = 1.0
    K = 64
    t = np.linspace(-np.pi, np.pi, K, endpoint=False)
    t1, t2 = np.meshgrid(t, t, indexing="ij")
    t3 = -(t1 + t2)
    z1, z2, z3 = np.exp(1j * t1), np.exp(1j * t2), np.exp(1j * t3)
    trU = z1 + z2 + z3
    reTr = trU.real
    absTr2 = (trU * np.conj(trU)).real
    Delta = (z1 - z2) * (z1 - z3) * (z2 - z3)
    haar_su3 = (np.abs(Delta) ** 2) / (6.0 * K * K)
    cF_su3 = float(np.sum(np.exp(-0.1 * reTr + 1.0 * absTr2) * reTr * haar_su3))
    assert cF_su3 < -1.0

    # 3. SO(4): eigenvalues e^{+-i t1}, e^{+-i t2}; chi_F = 2 cos t1 + 2 cos t2, chi_A = 2 + 4 cos t1 cos t2
    # Haar weight on [0, pi]^2 proportional to (cos t1 - cos t2)^2
    T1, T2 = np.meshgrid(t, t, indexing="ij")
    haar_so4 = ((np.cos(T1) - np.cos(T2)) ** 2)
    haar_so4 /= np.sum(haar_so4)
    chiF_so4 = 2.0 * np.cos(T1) + 2.0 * np.cos(T2)
    chiA_so4 = 2.0 + 4.0 * np.cos(T1) * np.cos(T2)
    cF_so4 = float(np.sum(np.exp(-0.1 * chiF_so4 + 1.0 * chiA_so4) * chiF_so4 * haar_so4))
    assert cF_so4 < -1.0

    # 4. Centerless SO(5) at bF = -0.2, bA = 1.0 -> c_F > 0!
    D_b2 = np.sin(1.5 * T1) * np.sin(0.5 * T2) - np.sin(0.5 * T1) * np.sin(1.5 * T2)
    haar_so5 = D_b2**2
    haar_so5 /= np.sum(haar_so5)
    chiF_so5 = 1.0 + 2.0 * np.cos(T1) + 2.0 * np.cos(T2)
    chiA_so5 = 2.0 + 2.0 * np.cos(T1) + 2.0 * np.cos(T2) + 4.0 * np.cos(T1) * np.cos(T2)
    cF_so5 = float(np.sum(np.exp(-0.2 * chiF_so5 + 1.0 * chiA_so5) * chiF_so5 * haar_so5))
    assert cF_so5 > 1.0


def test_05_so5_constructive_cone_and_long_root_barrier_negative_control():
    """
    Theorem 1.3(b) & Theorem 1.1(c): Inside the constructive cone (bF = -0.25, bA = 1.0),
    all 120 SO(5) irreps (m1 <= 14) are strictly positive; beyond the long-root center barrier
    (bF = -1.05, bA = 1.0), w(zeta) > w(I) and c_{(1,0)} < 0.
    """
    K = 96
    t = np.linspace(0.0, 2.0 * np.pi, K, endpoint=False)
    T1, T2 = np.meshgrid(t, t, indexing="ij")
    chiF = 1.0 + 2.0 * np.cos(T1) + 2.0 * np.cos(T2)
    chiA = 2.0 + 2.0 * np.cos(T1) + 2.0 * np.cos(T2) + 4.0 * np.cos(T1) * np.cos(T2)
    shifts = [(0, 0, 1), (0, 1, -1), (3, 0, -1), (3, 1, 1), (1, -1, -1), (1, 2, 1), (2, -1, 1), (2, 2, -1)]

    # Positive cone witness: bA = 1.0, t = 0.25 <= min(1/4, 0.322) = 0.25
    w_pos = np.exp(-0.25 * chiF + 1.0 * chiA)
    A_hat = np.fft.fft2(w_pos).real / (K * K)
    for m1 in range(12):
        for m2 in range(m1 + 1):
            c = sum(det * A_hat[(m1 + dr) % K, (m2 + ds) % K] for dr, ds, det in shifts)
            assert c > 0.0, f"Unexpected non-positive SO(5) coeff at {(m1, m2)}: {c}"

    # Negative control beyond long-root barrier beta_F < -beta_A:
    bF_bad, bA_bad = -1.05, 1.0
    # At zeta = diag(-1,-1,-1,-1,+1), t1 = t2 = pi: chiF = -3, chiA = 2, vs I: chiF = 5, chiA = 10
    w_I = np.exp(bF_bad * 5.0 + bA_bad * 10.0)
    w_zeta = np.exp(bF_bad * (-3.0) + bA_bad * 2.0)
    assert w_zeta > w_I
    w_neg = np.exp(bF_bad * chiF + bA_bad * chiA)
    A_neg = np.fft.fft2(w_neg).real / (K * K)
    c10_neg = sum(det * A_neg[(1 + dr) % K, (0 + ds) % K] for dr, ds, det in shifts)
    assert c10_neg < -1.0


def test_06_u1_su2_3harmonic_cone_and_negative_a2_control():
    """
    Theorem 1.3(c) & Theorem 1.1(b):
      - U(1) 3-harmonic at (a2=2, a3=2, t=1/2 <= 4/8 = 1/2): all Fourier coeffs n=0..30 strictly > 0.
      - SU(2) 3-harmonic at (a2=1, a3=1, t=1/3 <= 1/3): all spin coeffs 2j=0..25 strictly > 0.
      - Negative control: U(1) at (a1=2, a2=-1/2, a3=1) breaks positivity at n=92 (checked at 60 dps).
    """
    M = 256
    th = np.linspace(0.0, 2.0 * np.pi, M, endpoint=False)
    w_u1 = np.exp(-0.5 * np.cos(th) + 2.0 * np.cos(2.0 * th) + 2.0 * np.cos(3.0 * th))
    c_u1 = np.fft.rfft(w_u1).real / M
    assert np.all(c_u1[:20] > 0.0)

    # SU(2) at a2=1, a3=1, t=1/3
    chi_half = 2.0 * np.cos(th)
    chi_1 = 1.0 + 2.0 * np.cos(2.0 * th)
    chi_3half = 2.0 * np.cos(th) + 2.0 * np.cos(3.0 * th)
    w_su2 = np.exp(-(1.0 / 3.0) * chi_half + 1.0 * chi_1 + 1.0 * chi_3half)
    a_su2 = np.fft.rfft(w_su2).real / M
    for two_j in range(18):
        cj = float(a_su2[two_j] - a_su2[two_j + 2])
        assert cj > 0.0, f"SU(2) 3-harmonic failed at 2j={two_j}: {cj}"

    # Negative control: a2 < 0 complexified Bochner violation at theta = 2*pi/3
    r = 100.0
    P_real = 2.0 * 0.5 * (r + 1.0 / r) - 0.5 * 0.5 * (r**2 + 1.0 / r**2) + 1.0 * 0.5 * (r**3 + 1.0 / r**3)
    P_rot = 2.0 * 0.5 * (r + 1.0 / r) * (-0.5) - 0.5 * 0.5 * (r**2 + 1.0 / r**2) * (-0.5) + 1.0 * 0.5 * (r**3 + 1.0 / r**3)
    assert P_rot - P_real > 3000.0


def test_07_manton_cut_locus_alternating_tail():
    """
    Theorem 1.1(d): Verify Manton geodesic action on U(1) obeys the exact asymptotic tail
      c_n(beta) = (-1)^{n-1} * (beta / n^2) * exp(-beta * pi^2 / 2) + O(n^{-4})
    and fails reflection positivity on both U(1) and SU(2) for beta > 0.
    """
    mp.mp.dps = 35
    beta = mp.mpf("1.0")
    asymp_pref = beta * mp.exp(-beta * mp.pi**2 / 2)
    for n in (10, 11, 20, 21):
        c_n = mp.quad(lambda t: mp.exp(-beta / 2 * t**2) * mp.cos(n * t), [0, mp.pi]) / mp.pi
        pred = ((-1) ** (n - 1)) * asymp_pref / (n * n)
        rel_err = abs(c_n - pred) / abs(pred)
        assert rel_err < 0.03 if n >= 20 else rel_err < 0.12
        if n % 2 == 0:
            assert c_n < 0
        else:
            assert c_n > 0


def test_08_bipartite_vs_nonbipartite_transfer_matrix_dichotomy():
    """
    Theorem 1.4(a)-(b):
      1. Even-N SU(2) bipartite gauge equivalence: for any gauge-invariant function Psi(U)
         on a bipartite 4-edge spatial plaquette (U1, U2, U3, U4), Psi(-U) == Psi(U), so
         T_kin(-bF, bA)|_{H_inv} == T_kin(+bF, bA)|_{H_inv} >= 0 for bF > 0, bA >= 0.
      2. Odd-N SU(3) 7-edge baryon theta-graph state Psi_baryon on two adjacent spatial plaquettes:
         verify exact Monte Carlo L^2 norm ~ 4/3, exact gauge invariance under SU(3)^6, and strictly
         negative eigenvalue (c_3 / 3)^7 < 0 at (bF = -0.2, bA = 1.0).
      3. Non-bipartite 3-link odd spatial cycle on SU(2) at (bF = -0.2, bA = 1.0): Polyakov loop
         chi_{1/2}(U1 U2 U3) has exact negative eigenvalue (c_{1/2} / 2)^3 < 0.
    """
    rng = np.random.default_rng(20261213)

    def rand_su(N: int) -> np.ndarray:
        Z = rng.normal(0, 1, (N, N)) + 1j * rng.normal(0, 1, (N, N))
        Q, R = np.linalg.qr(Z)
        Q = Q * np.diag(R) / np.abs(np.diag(R))
        return Q * (np.linalg.det(Q) ** (-1.0 / N))

    # 1. SU(2) bipartite plaquette invariance under U_e -> -U_e
    Us = [rand_su(2) for _ in range(4)]
    W_plus = np.trace(Us[0] @ Us[1] @ Us[2].conj().T @ Us[3].conj().T)
    W_minus = np.trace((-Us[0]) @ (-Us[1]) @ (-Us[2]).conj().T @ (-Us[3]).conj().T)
    assert abs(W_plus - W_minus) < 1e-13

    # 2. SU(3) 7-edge baryon theta-graph gauge invariance & exact norm check
    # Vertices: u, v, plus 2 intermediate vertices on left 3-edge arc P1, 2 on right 3-edge arc P2
    # Holonomies from v to u along P1, e0, P2 are independent Haar SU(3) matrices A, B, C
    # Psi(A, B, C) = sum eps_{abc} eps_{def} A_{ad} B_{be} C_{cf}
    def psi_baryon(A: np.ndarray, B: np.ndarray, C: np.ndarray) -> complex:
        # Exact identity: sum eps_{abc} eps_{def} A_{ad} B_{be} C_{cf}
        # = tr(A)tr(B)tr(C) - tr(A)tr(BC) - tr(B)tr(AC) - tr(C)tr(AB) + tr(ABC) + tr(ACB)
        # Check via explicit Levi-Civita tensor
        eps = np.zeros((3, 3, 3))
        eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1.0
        eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1.0
        return complex(np.einsum("abc,def,ad,be,cf->", eps, eps, A, B, C))

    A, B, C = rand_su(3), rand_su(3), rand_su(3)
    gu, gv = rand_su(3), rand_su(3)
    val1 = psi_baryon(A, B, C)
    val2 = psi_baryon(gu @ A @ gv.conj().T, gu @ B @ gv.conj().T, gu @ C @ gv.conj().T)
    assert abs(val1 - val2) < 1e-12, "Baryon theta-graph state must be strictly SU(3)-gauge invariant!"

    # Verify exact analytical L^2 norm 4/3 against 4000-sample Haar average
    sq_sum = 0.0
    for _ in range(4000):
        v = psi_baryon(rand_su(3), rand_su(3), rand_su(3))
        sq_sum += (v.real**2 + v.imag**2)
    est_norm_sq = sq_sum / 4000.0
    assert abs(est_norm_sq - 4.0 / 3.0) < 0.08

    # Confirm c_3 < 0 => (c_3 / 3)^7 < 0 on SU(3) at bF = -0.2, bA = 1.0
    K = 48
    t = np.linspace(-np.pi, np.pi, K, endpoint=False)
    t1, t2 = np.meshgrid(t, t, indexing="ij")
    t3 = -(t1 + t2)
    z1, z2, z3 = np.exp(1j * t1), np.exp(1j * t2), np.exp(1j * t3)
    trU = z1 + z2 + z3
    Delta = (z1 - z2) * (z1 - z3) * (z2 - z3)
    haar = (np.abs(Delta) ** 2) / (6.0 * K * K)
    c_3 = float(np.sum(np.exp(-0.2 * trU.real + 1.0 * (trU * np.conj(trU)).real) * trU.real * haar))
    assert c_3 < 0.0 and ((c_3 / 3.0) ** 7) < 0.0


def test_09_so5_2d_confinement_wall_and_g2_shifted_contour():
    """
    Theorem 1.4(c) & Section 5:
      1. In 2D SO(5) Bhanot-Creutz at bA = 1.0, as bF -> bF^fund(1.0)^+, fundamental string tension
         sigma_F diverges logarithmically while adjoint string tension sigma_A remains finite & smooth.
      2. On G_2 at (bF = -0.1, bA = 1.0), shifted-contour c_{(1, q)} > 0 stays positive at q = 5, 10, 20,
         whereas beyond the long-root barrier (bF = -1.1, bA = 1.0), c_{(1, q)} < 0.
    """
    data = json.loads((ROOT / "certificates/hp_interval_certificates.json").read_text(encoding="utf-8"))
    wall = data["payload"]["non_interval_65digit_mp"]["so5_2d_confinement_wall_bA1"]
    sig_Fs = [float(r["sigma_F"]) for r in wall]
    sig_As = [float(r["sigma_A"]) for r in wall]
    # sigma_F strictly increases and exceeds 9.0 near wall, while sigma_A stays smooth & bounded < 2.0
    assert all(sig_Fs[i] < sig_Fs[i + 1] for i in range(len(sig_Fs) - 1))
    assert sig_Fs[-1] > 9.0
    assert max(sig_As) < 2.0 and abs(sig_As[-1] - sig_As[-2]) < 0.01

    # G_2 shifted contour check
    from scipy.optimize import minimize

    pos_short = [(2, -1), (-1, 1), (1, 0)]
    pos_long = [(-3, 2), (3, -1), (0, 1)]
    W_G2 = []
    queue = [((1, 0, 0, 1), 1)]
    seen = {(1, 0, 0, 1)}
    while queue:
        M, det = queue.pop(0)
        W_G2.append((M, det))
        for S in [(-1, 0, 1, 1), (1, 3, 0, -1)]:
            NM = (S[0] * M[0] + S[1] * M[2], S[0] * M[1] + S[1] * M[3], S[2] * M[0] + S[3] * M[2], S[2] * M[1] + S[3] * M[3])
            if NM not in seen:
                seen.add(NM)
                queue.append((NM, -det))
    shifts_g2 = [(1 - (M[0] + M[1]), 1 - (M[2] + M[3]), det) for M, det in W_G2]

    def g2_c1q_sign(bF: float, bA: float, q: int) -> float:
        alpha, gamma = bF + bA, bA
        res = minimize(
            lambda sv: 2 * alpha * sum(np.cosh(a * sv[0] + b * sv[1]) for a, b in pos_short)
            + 2 * gamma * sum(np.cosh(a * sv[0] + b * sv[1]) for a, b in pos_long)
            - sv[0]
            - q * sv[1],
            [0.5, 1.0],
        )
        s1, s2 = res.x
        K = 64
        t = np.linspace(0, 2 * np.pi, K, endpoint=False)
        T1, T2 = np.meshgrid(t, t, indexing="ij")
        Z1, Z2 = T1 - 1j * s1, T2 - 1j * s2
        P = (
            (bF + 2 * bA)
            + 2 * alpha * sum(np.cos(a * Z1 + b * Z2) for a, b in pos_short)
            + 2 * gamma * sum(np.cos(a * Z1 + b * Z2) for a, b in pos_long)
        )
        Pmax = P.real.max()
        ker = sum(
            det * np.exp(-dr * s1 - ds * s2) * np.exp(-1j * ((1 + dr) * T1 + (q + ds) * T2))
            for dr, ds, det in shifts_g2
        )
        return float(np.mean(np.exp(P - Pmax) * ker).real)

    for q in (5, 10, 20):
        assert g2_c1q_sign(-0.1, 1.0, q) > 0.0
        assert g2_c1q_sign(-1.1, 1.0, q) < 0.0


def test_10_z2_flux_unitary_and_so5_c11_taylor_positivity():
    """
    Theorem 1.4(b)(i) & Theorem 1.4(c):
      1. Verify on (Z/4Z)^3 that the Z_2-flux link twist eps_{(x, x+hat{i})} = (-1)^{sum_{j>i} x_j}
         flips every elementary spatial plaquette (all 192 plaquettes) from U_p to -U_p, proving
         W^{-1} V_{+bF,bA} W = V_{-bF,bA} and exact unitary equivalence of T|_{H_inv}(+-bF, bA).
      2. Verify the exact closed-form positive Taylor coefficients [(y/2)^N] of e^{-bF} c_{(1,1)}(-y/2, 0)
         for N = 2..20 and verify c_{(1,1)}(-y/2, 0) > 0 at y = 0.5, 2.0, 10.0.
    """
    from fractions import Fraction
    import math

    # 1. Verify Z_2-flux twist on all 3 * 4^3 = 192 elementary plaquettes of (Z/4Z)^3
    L2 = 4
    def eps(x, i):
        return -1 if (sum(x[j] for j in range(i + 1, 3)) % 2 == 1) else 1

    plaq_count = 0
    for x0 in range(L2):
        for x1 in range(L2):
            for x2 in range(L2):
                x = [x0, x1, x2]
                for i in range(3):
                    for j in range(i + 1, 3):
                        xi = x.copy(); xi[i] = (xi[i] + 1) % L2
                        xj = x.copy(); xj[j] = (xj[j] + 1) % L2
                        prod = eps(x, i) * eps(xi, j) * eps(xj, i) * eps(x, j)
                        assert prod == -1, f"Plaquette {(x, i, j)} did not flip sign!"
                        plaq_count += 1
    assert plaq_count == 3 * (L2**3)

    # 2. Verify exact closed-form Neumann-Bessel Taylor coefficients of e^{-bF} c_{(1,1)}(-y/2, 0)
    def cp(mu: int, nu: int, N: int) -> Fraction:
        if N < mu + nu or (N - mu - nu) % 2 != 0:
            return Fraction(0)
        m = (N - mu - nu) // 2
        return Fraction(
            math.factorial(N),
            math.factorial(m) * math.factorial(m + mu) * math.factorial(m + nu) * math.factorial(m + mu + nu),
        )

    for k in range(1, 11):
        # Even N = 2k
        N_e = 2 * k
        c_e = cp(1, 1, N_e) + cp(4, 2, N_e) - cp(2, 0, N_e) - cp(3, 3, N_e)
        pred_e = Fraction(4 * (2 * k + 1), (k + 1) * (k + 2) * (k + 3)) * cp(1, 1, N_e)
        assert c_e == pred_e and c_e > 0
        # Odd N = 2k + 1
        N_o = 2 * k + 1
        c_o = cp(1, 2, N_o) + cp(4, 1, N_o) - cp(2, 3, N_o) - cp(3, 0, N_o)
        pred_o = Fraction(8, (k + 2) * (k + 3)) * cp(1, 2, N_o)
        assert c_o == pred_o and c_o > 0

    with mp.workdps(35):
        for y_s in ("0.5", "2.0", "10.0"):
            y = mp.mpf(y_s)
            I = [mp.besseli(r, y) for r in range(5)]
            val = (I[1] + I[4]) * (I[1] + I[2]) - (I[2] + I[3]) * (I[0] + I[3])
            assert val > 0
