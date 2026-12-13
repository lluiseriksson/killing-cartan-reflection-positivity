# Killing-Cartan Structure of Osterwalder-Seiler Reflection Positivity for Bhanot-Creutz and Exponential-Character Lattice Gauge Actions

**Author:** Lluis Eriksson (Independent Researcher, Ostersund, Sweden; `editor@airr.science`)
**License:** MIT (code, tests, certificates, Lean 4 formalization)

This repository provides the full four-layer machine-verified proof, exact rational/Weyl certificates, outward-rounded 65-digit interval enclosures, adversarial matrix/character test suite, pure-`Init` Lean 4.36.0 core formalization, and LaTeX manuscript for the Killing-Cartan structure of single-plaquette Osterwalder-Seiler character-positivity (`w in C(G)`) and physical transfer-matrix positivity (`T|_{H_inv} >= 0`) across compact connected Lie groups.

## Main Results

1. **Complexified Bochner-Weyl Obstruction & Universal Negative-Adjoint No-Go (Theorem 1.1(a)-(b)):**
   If `w = exp(P) in C(G)`, then `P(e^h) in R` and `Re P(e^{h + i theta}) <= P(e^h)` for all `h, theta in t`, forcing strictly positive coefficients at every nonzero extreme point of the Newton polytope of `P`. Because `max_{mu in wt(F) U wt(Fbar)} <mu, theta_max> = 1 < 2 = <theta_max, theta_max>` across every compact simple Lie group with `F != A` (for all defining representations and for spinor representations of `Spin(N)`, `N >= 5`) as well as `U(N)` (`N >= 2`), `SO(4)`, and `Spin(4)`, the entire negative-adjoint half-plane `beta_A < 0` violates `C(G)` for every `beta_F in R`. Likewise, 3-harmonic `U(1)` forces `a_2 >= 0` for all `a_1, a_3 in R`.
2. **Universal Long-Root Subsystem Center Barrier & Manton Cut-Locus Tail (Theorem 1.1(c)-(d)):**
   For every centerless non-simply-laced simple group (`B_n = SO(2n+1)` [`n >= 2`], `G_2`, `F_4`), evaluating `w(zeta) <= w(I)` at a nontrivial center element `zeta in Z(G_long)` (`SO(2n) subset SO(2n+1)` drop `4n`, `SU(3) subset G_2` drop `9`, `Spin(8) subset F_4` drop `32`) proves `beta_F >= -beta_A`. For the Manton geodesic action, exact cut-locus asymptotics `(-1)^{n-1} (beta/n^2) exp(-beta pi^2/2)` on `U(1)` and `(-1)^{2j-1} (4 beta/(2j+1)^3) exp(-beta pi^2/2)` on `SU(2)` certify RP failure for all `beta > 0`.
3. **Center-Symmetry Rigidity, Exact Fusion-Index Law, & Levi Finite-Truncation Dichotomy (Theorem 1.2):**
   - Whenever `Z(G)` acts nontrivially on `F` (`SU(N), U(N), Sp(n), SO(2n), Spin(N)` with spinor `F`, `E_6, E_7`), `R_RP(G) = {beta_F >= 0, beta_A >= 0}` completely.
   - For `SO(2n+1)` (`n >= 2`), `G_2`, and `F_4`, the fusion index `m_G = min{k >= 1 : <chi_A^k, chi_F> > 0}` satisfies `m_{SO(2n+1)} = n`, `m_{G_2} = 3`, `m_{F_4} = 4` with universal multiplicity `mu_G = 1`, yielding a unique real-analytic fundamental zero curve `beta_F^fund(beta_A) = -(1/m_G!) beta_A^{m_G} + O(beta_A^{m_G+1})`. On `SO(5)`, `e^{-beta_A} c_{(1,0)}(-beta_A, beta_A) = -(1/beta_A) I_1(2 beta_A)(I_1(2 beta_A) - I_2(2 beta_A)) < 0` proves `beta_F^fund(beta_A) in (-beta_A, 0)` for all `beta_A > 0`.
   - A 5-grading Levi reduction proves `<chi_A^k, lambda_k> = k - 1` on `SO(5)` vs. `0` on every `SO(2n+1)` (`n >= 3`), `G_2`, and `F_4`, ruling out finite Taylor truncations in `C(G)` for `t > 0` beyond `SO(5)`.
4. **Shifted Frobenius-Semigroup Cone Theorem & Unconditional Negative-Fundamental RP Phases (Theorem 1.3):**
   Unconditional all-irrep strict character positivity at negative fundamental coupling for `SO(5)` (`-min(beta_A^2/(2(1+beta_A)), c_3 beta_A) <= beta_F < 0`, `c_3^3 + 3 c_3 = 1`), 3-harmonic `U(1)` (`0 <= t <= m^2/(2 + 3m)`), and 3-harmonic `SU(2)` (`0 <= t <= a^2/(1 + 2a)`).
5. **D-Dimensional Physical Transfer-Matrix Dichotomy & 2D Confinement Wall (Theorem 1.4):**
   Exact characterization on odd-cycle graphs; even-vs-odd bipartite torus dichotomy on `(Z/2LZ)^{D-1}` (`T_kin|_{H_inv}(-beta_F, beta_A) = T_kin|_{H_inv}(+beta_F, beta_A) >= 0` and exact `Z_2`-flux unitary equivalence `W^{-1} T|_{H_inv}(+beta_F, beta_A) W = T|_{H_inv}(-beta_F, beta_A) >= 0` when `-I in Z(G)`, versus the 7-edge pure-gauge `SU(3)` Theta-graph state of squared norm `4/3` and eigenvalue `(c_3/3)^7 < 0` for every `beta_F < 0`); and universal adjoint positivity `c_{(1,1)}(beta_F, beta_A) > 0` on `SO(5)` across `beta_A > 0, beta_F in R` (via exact Neumann-Bessel power-series factorization), proving that `sigma_A` stays real-analytic and finite across the 2D logarithmic fundamental confinement wall `sigma_F -> +inf`.

## Four-Layer Verification Stack

| Layer | Artifact | Scope & Verification |
|---|---|---|
| **Layer 1** | `src/verify_zero_float.py` -> `certificates/zero_float_certificates.json` | AST `(0, 0, 0)` (0 float literals, 0 `/`, 0 `float()`). Exact `Q/Z` certificates for Killing-Cartan norm gaps, long-root center barriers, `SO(5)` Clebsch-Gordan dominance, Weyl-group fusion indices (`|W(F_4)| = 1152`), 3-harmonic Bernstein positivity, and 7-edge Theta-graph norm `4/3`. Payload SHA-256: `cbd3038934c5f497d9a147c44a90be1b743afd18c7154ef8511af732cd21f9e1`. |
| **Layer 2** | `src/hp_certify.py` -> `certificates/hp_interval_certificates.json` | Outward-rounded 65-digit `mpmath.iv` brackets for `c_3`, `beta_F^fund(beta_A)` (16 certified digits across 6 couplings), and 7 negative-mode witnesses (`hi < 0`), explicitly separated from non-interval 65-digit `mpmath.mp` 325-irrep `SO(5)` and 2D confinement-wall diagnostics. Payload SHA-256: `ff459d2f41f015346fee58b05f2515f753bb16607d78fa0704e1f73949a60a31`. |
| **Layer 3** | `tests/test_rp_classification.py` | 10 adversarial `pytest -W error` tests covering bit-exact Layer 1/2 replay, direct Weyl quadrature, negative controls beyond `beta_F = -beta_A`, Manton `O(n^{-2})` asymptotics, 7-edge `SU(3)` Theta-graph gauge invariance & Haar norm, `Z_2`-flux plaquette flip on `(Z/4Z)^3`, exact `SO(5)` `c_{(1,1)}` Taylor positivity, and `G_2` shifted-contour checks. |
| **Layer 4** | `lean/RpClassification.lean` & `lean/AuditAxioms.lean` | Pure-`Init` Lean 4.36.0 (`-DwarningAsError=true`): 32/32 audited integer/combinatorial core lemmas (10 axiom-free, 3 `[propext]`, 19 `[propext, Quot.sound]`, 0 `sorry`, 0 `Classical.choice`, 0 `native_decide`). |

## Reproducing Locally

```bash
# Layer 1: Exact Q/Z certifier + bit-exact diff
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python src/verify_zero_float.py --out /tmp/zf.json
diff -u certificates/zero_float_certificates.json /tmp/zf.json

# Layer 2: Outward-rounded 65-digit interval certifier + bit-exact diff
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python src/hp_certify.py --out /tmp/hp.json
diff -u certificates/hp_interval_certificates.json /tmp/hp.json

# Layer 3: Adversarial pytest suite
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 pytest -W error -v tests/test_rp_classification.py

# Layer 4: Pure-Init Lean 4.36.0 build + axiom audit
cd lean
lake build RpClassification
lake env lean AuditAxioms.lean > /tmp/axioms.txt
diff -u axioms.txt /tmp/axioms.txt
```
