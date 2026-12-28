# Primary Sources and Equation Audit — PC-1424

All equation numbers below are **PDF-printed** equation numbers checked directly against the downloaded arXiv PDFs (no third-party PDFs or `.tex` sources are redistributed in this repository).

## Primary References Opened

1. **E. T. Campbell and D. E. Browne**, *Bound States for Magic State Distillation in Fault-Tolerant Quantum Computation*, Phys. Rev. Lett. **104**, 030503 (2010), https://arxiv.org/abs/0908.0836 (PDF + LaTeX source of `arXiv:0908.0836v3` opened).
   - PDF p. 1, Eqs. `(1)`–`(2)`: single-qubit density matrix $\rho(f, \mathbf{a})$ and stabilizer octahedron inequality $|2f-1|(|a_X|+|a_Y|+|a_Z|) \le 1$.
   - PDF p. 2, Definition 1, Theorems 1–2, Lemma 1, Fig. 1 & Fig. 2: finite-$n$ bound magic states above octahedron faces; Steane code tight on edge (Fig. 2a), 5-qubit code non-tight on face (Fig. 2b).
   - PDF pp. 3–4, Eqs. `(3)`–`(9)`, Lemma 2: octahedron-surface ensemble, canonical stabilizer-code generators, logical operator $Z_L$, and sign identity for $-s_{n-1} Z_L$.
   - PDF p. 4, right col. & fn. `[18]`: noisy Clifford-gate conjecture motivating PC-1424; $T$-gate convention $TXT^\dagger = Y, TYT^\dagger = Z$.
2. **E. T. Campbell and D. E. Browne**, *On the Structure of Protocols for Magic State Distillation*, LNCS **5906**, 20–32 (2009), https://arxiv.org/abs/0908.0838 (LaTeX source opened).
   - Secs. 2–5 & Appendix A: Clifford reductions, Kraus canonical form, branch expansion/reduction, stabilizer-code reduction upper bound (`Theorem 1`).
3. **M. Howard and E. Campbell**, *Application of a Resource Theory for Magic States to Fault-Tolerant Quantum Computing*, Phys. Rev. Lett. **118**, 090501 (2017), https://arxiv.org/abs/1609.07488 (PDF p. 2 inspected + LaTeX source opened).
   - PDF p. 2, Eqs. `(1)`–`(4)`: Robustness of Magic (RoM) definition, LP form $Ax = b$, strong duality, submultiplicativity, and `Numerical results` values for $\mathcal{R}(|H\rangle^{\otimes m})$.
4. **J. R. Seddon and E. T. Campbell**, *Quantifying Magic for Multi-Qubit Operations*, Proc. R. Soc. A **475**, 20190251 (2019), https://arxiv.org/abs/1901.03322 (PDF p. 5 inspected + LaTeX source opened).
   - PDF p. 5, Theorem 3.1 & Eqs. `(3)`–`(6)`: completely stabilizer-preserving (CSP) channels characterized by Choi state $\Phi_{\mathcal{E}}^{AB} \in \mathrm{STAB}_{2n}$, channel robustness $\mathcal{R}_*(\mathcal{E})$, and monotonicity under stabilizer compositions.
5. **L. Leone, S. F. E. Oliviero, and A. Hamma**, *Stabilizer Rényi Entropy*, Phys. Rev. Lett. **128**, 050402 (2022), https://arxiv.org/abs/2106.12587 (PDF p. 2 inspected + LaTeX source opened).
   - PDF p. 2, Eqs. `(1)`–`(5)`: stabilizer $\alpha$-Rényi entropy $M_\alpha(|\psi\rangle)$, stabilizer linear entropy $M_{\mathrm{lin}}$, stabilizer nullity bound, upper bound $M_2(|\psi\rangle) < \log(d+1)-\log 2$, and Example $M_\alpha(|H^{\otimes n}\rangle)$.
6. **J. Kitzinger, J. Eisert, and R. Kunjwal**, *Bound magic in multi-qubit systems*, https://arxiv.org/abs/2611.34872 (2026; abstract read for context only — not used in any proof).
7. **Physics Commons Issue #6748** (accepted, `QingyunQian`, commit `3049b2fe`, including its 25 December 2026 supplement `revision.md`): https://github.com/OpenRSI-Foundation/physics-commons/issues/6748 (read in full, including `proof.md`, `revision.md`, and `revision_check.py`; **Theorem 3.1 directly builds on #6748's facet center $R_0$, witness gap $12^{-l}$, and tying-branch rigidity classification**).

## Audit Split (Computed Dynamically by `scripts/compute_all.py`)

Zero hardcoded `verified`/`confirmed` booleans appear anywhere in the verification pipeline; `data/certificates.json["theorem5"]` computes `agrees` and `discrepancy` live for every `checked_by_calculation` item and separates pure reading checks under `manual_reading_only`.

### `checked_by_calculation` (11 checks; 4 discrepancies/ambiguities caught)

1. `0908.0836_eq9_sign` — `arXiv:0908.0836v3` PDF p. 4 Eq. `(9)`: sign identity matches for all $(\alpha_{n-1}, \gamma_{n-1}) \in \{0,1\}^2$.
2. `0908.0836_fn18_T_is_not_pi8_gate` — `arXiv:0908.0836v3` PDF p. 1 & p. 4 fn. `[18]`: **discrepancy/notational catch** — $TXT^\dagger=Y, TYT^\dagger=Z$ is the order-3 Clifford $HS^\dagger$ (with $(SH) = T_{\mathrm{CB}}^\dagger$ its inverse), whereas the standard $\pi/8$ gate maps $X \mapsto (X+Y)/\sqrt{2}$.
3. `0908.0836_fig2b_5q_face_interior` — `arXiv:0908.0836v3` PDF p. 2 Fig. 2b: exact `[[5,1,3]]` output at octahedron face $u=1/3$ has $\|b\|_1 = 7/8 = 0.875 < 1$.
4. `0908.0838_sec3_steane_T_vs_H_swap` — `arXiv:0908.0838` Sec. 3: **discrepancy caught** — text describes preparing $\rho(f, \sigma_T)^{\otimes 7}$ and fidelity w.r.t. $|T\rangle$ for Reichardt's Steane protocol, which is actually tight on the $|H\rangle$-edge ($\|b\|_1 = 1$ at $u=1/2$) and strictly interior on the $|T\rangle$-face.
5. `0908.0838_sec5_anticomm_proj_id` — `arXiv:0908.0838` Sec. 5: exact check of $P_i P_{i+1} = C' P_{i+1}/\sqrt{2}$ with unitary $C' = (X+Z)/\sqrt{2}$.
6. `1609.07488_p2_R_H_exact` — `arXiv:1609.07488` PDF p. 2 Eq. `(2)`: exact $\mathcal{R}(|H\rangle) = \sqrt{2}$.
7. `1609.07488_p2_R_H2_rounding_vs_exact` — `arXiv:1609.07488` Numerical results: exact $(1+3\sqrt{2})/3 = 1.7475468957\dots$ (text rounds to `1.7476`, Table to `1.74755`).
8. `1901.03322_p5_R_star_T_gate` — `arXiv:1901.03322` PDF p. 5 Eq. `(5)`: exact $\mathcal{R}_*(T) = \sqrt{2}$ verified via primal-dual certificate.
9. `2106.12587_p2_M2_strict_bound_d2` — `arXiv:2106.12587` PDF p. 2 left col. bottom: **discrepancy caught** — strict inequality $M_2(|\psi\rangle) < \log(d+1) - \log 2$ fails at $d=2$ because the pure qubit state $|T\rangle$ attains exact equality $M_2(|T\rangle) = \log_2(3/2)$.
10. `2106.12587_p2_Xi_missing_square_dinv` — `arXiv:2106.12587` PDF p. 2 left col. bottom: **discrepancy caught** — writes $\Xi_{\mathbb{1}}(\rho) := \mathrm{tr}(\rho) = d^{-1}$ and $\Xi_P(\rho) := \mathrm{tr}(P\rho) = d^{-1}(d+1)^{-1}$, omitting the normalization $d^{-1}$ and square in $\Xi_P(\rho) = d^{-1}\mathrm{tr}(P\rho)^2$.
11. `2106.12587_p2_M2_H_example` — `arXiv:2106.12587` PDF p. 2 right col. Example: exact match $M_2(|H\rangle) = \log_2(4/3)$.

### `manual_reading_only` (8 entries)

Recorded verbatim in `data/certificates.json["theorem5"]["manual_reading_only"]` covering `0908.0836v3` Eqs. `(1)`–`(2)`, Eq. `(3)` strict-positivity convention, Theorems 1–2, Eqs. `(7)`–`(8)`, `0908.0838` Sec. 4 Theorem 1, `1609.07488` Eqs. `(1)`–`(4)`, `1901.03322` Theorem 3.1 & Eqs. `(3)`–`(6)`, and `2611.34872` abstract context.
