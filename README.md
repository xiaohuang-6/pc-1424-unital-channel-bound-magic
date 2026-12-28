# PC-1424 · Unital Channel-Magic Collapse, Exhaustive $\mathrm{STAB}_5$ Bounds, Sharp Radii, and Primary-Source Audit

Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | xiaohuang-6 | solver

[PC-1424 · Finite-query bound magic from unital qubit channels](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1424)

**Partial result** (100% disjoint from accepted [Issue #6748](https://github.com/OpenRSI-Foundation/physics-commons/issues/6748)). Text and data CC BY 4.0; code Apache-2.0.

## Summary of Theorems 1–5

1. **Theorem 1 (Exact unital channel-magic collapse & separation).** Proves $\mathcal{U}_{\mathrm{SO}} = \mathcal{U}_{\mathrm{CSPO}} = \mathrm{conv}(\mathcal{C}_1) \subsetneq \mathcal{U}_{\mathrm{SP}}$ and exact collapse $\mathcal{R}(J(\mathcal{E})) = \mathcal{C}(\mathcal{E}) = \mathcal{R}_*(\mathcal{E}) = \mathcal{R}_{\mathcal{C}_1}(\mathcal{E})$ for all unital qubit channels. Gives exact rational separation witness $R_{\mathrm{sep}} = \frac{1}{2}\begin{pmatrix}1&-1&0\\1&1&0\\0&0&1\end{pmatrix}$ ($\mathcal{R}_* = 5/4$, $F_1^{\mathrm{PM}} = f_{\mathrm{stab}}$, $Z\otimes Z$ output Bloch $(2/3, 2/3, 0)$) and exact closed-form laws separating depolarized $R_z(\theta)$ ($p_S < p_{\mathrm{CSPO}}$; for $T$: $p_S = 1-1/\sqrt{2} < (6-2\sqrt{2})/7$) from magic-axis $R_{\hat{n}_T}(\theta)$ ($p_S = p_{\mathrm{CSPO}} = 1 - 3/(1+4\cos(\theta-\pi/3))$, uniform 5-Clifford mixture at $\theta=\pi/3, p_S=2/5$).
2. **Theorem 2 (Exhaustive exact $\mathrm{STAB}_3$ & $\mathrm{STAB}_5$ optimization).** Zero-dependency ISO C++17 engine (`cpp/stab_magic.cpp`) using canonical affine-quadratic stabilizer parameterization + FWHT sweeps all `1,080` pure 3-qubit and all `2,423,520` pure 5-qubit stabilizer states in `~0.03 s` per channel (`30` channels in `2.97 s`). Certifies `R0_exact` (`neg2=0`, `tieNT2=0`, exact `minPosW2 = 1/72 = 2/144`), full-rank facet point `R0_fullrank_facet` (`tieNT2=0`), sharp `n=2` transverse radii (`0.325875` and `0.220590`, `43–64×` above #6748's `0.005084`), **immediate 2-query activation** of depolarized magic-axis gates (`depol_RT_pi3`: `tieNT2=22,248` at $p=2/5$, `L2=-0.00202 < L1=PM=-0.00167` at $p=0.399$, `L2=-8/11` vs. `-2/3` at $p=0$), and optimal 2-query `k=2` Bell+$ZZ$ gadgets on `R_sep`, `depol_T(0.30)`, and `depol_sqT(p_S)`.
3. **Theorem 3 (Sharp operator-norm radii & exact code thresholds).** Geometric-series telescoping shrinks the conservative ball base from `6` to `3+sqrt(3) ≈ 4.732051` (ratio `(3-sqrt(3))^n`, `27.76×` at `n=15`, `90.98×` at `n=20`), certified in 80-dps `flint.arb`. Exact polynomials for `[[2,1,1]]` parity (never improves $|T\rangle$ for any $u>0$), `[[5,1,3]]` (`|b|_1 = 7/8` at face, $u_{\mathrm{surf}} \approx 0.354662$, exact $u_{\mathrm{fix}} = 1/\sqrt{7}$, `8,211×` above #6748's $n=5$ ball), `[[7,1,3]]` Steane, and `[[15,1,3]]` quantum Reed-Muller ($\epsilon_{\mathrm{fix}} \approx 0.141480 < \epsilon_H^S \approx 0.146447$).
4. **Theorem 4 (Exact monotones & postselected retry bounds).** 80-dps primal-dual certificates for RoM, stabilizer extent ($\xi(|H\rangle)=4-2\sqrt{2}$, $\xi(|T\rangle)=3-\sqrt{3}$ via $T_{\mathrm{CB}}=SH$ triad to $2.11\times 10^{-81}$, $\xi(|R_z(\pi/8)+\rangle)=\cos^2(\pi/16)/\cos^2(\pi/8)$), stabilizer Rényi entropy ($M_2(|H\rangle)=\log_2(4/3)=\tilde{M}_2(\rho_H^S)$, $M_2(|T\rangle)=\log_2(3/2)$), tight postselected bound $p_k(\mathcal{R}(\rho_k)-1) \le \mathcal{R}_*(\mathcal{E})^n - 1$, and $\sqrt{T}$ sequential-vs-1-use crossing $p = 1 - \sqrt{(2+\sqrt{2})/4} \approx 0.076120$.
5. **Theorem 5 (Primary-source audit).** `11` `checked_by_calculation` checks (`4` real discrepancies/ambiguities caught dynamically; zero hardcoded booleans) and `8` `manual_reading_only` citations, exclusively using PDF-printed equation numbers. See [`sources.md`](sources.md).

## Reproduction

```bash
# Optional: regenerate C++17 sweep and exact Python certificates (requires g++ 14+, Python 3.13+, sympy, mpmath, python-flint)
g++ -O3 -std=c++17 -Wall -Wextra -Werror cpp/stab_magic.cpp -o /tmp/pc1424_stab && /tmp/pc1424_stab --out data/cpp_results.json && rm -f /tmp/pc1424_stab
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/compute_all.py

# Deterministic full verification (manifest SHA-256, live C++17 compile + --fast replay, Theorems 1-5 checks)
PYTHONDONTWRITEBYTECODE=1 bash verify.sh

# Adversarial tamper tests (22/22 rejected with exact error assertions)
PYTHONDONTWRITEBYTECODE=1 python3 -B tamper_test.py
```

## Files

- [`proof.md`](proof.md) — self-contained proofs of Theorems 1–5 and explicit disjointness vs. Issue #6748
- [`sources.md`](sources.md) — primary sources (PDF-printed equation numbers) and audit split
- [`log.md`](log.md) — chronological research log including caught slips
- [`cpp/stab_magic.cpp`](cpp/stab_magic.cpp) — zero-dependency ISO C++17 exact `STAB_3`/`STAB_5` engine
- [`scripts/compute_all.py`](scripts/compute_all.py) — exact rational / SymPy / 80-dps `flint.arb` / `mpmath.iv` generator
- [`verify.py`](verify.py) / [`verify.sh`](verify.sh) — canonical verifier (refuses `-O` / `-OO`)
- [`tamper_test.py`](tamper_test.py) — 22-test adversarial tamper suite
- `data/cpp_results.json`, `data/certificates.json`, `summary.json`, `check_output.txt` — generated artifacts
- [`trace/events.jsonl`](trace/events.jsonl) — redacted `pc-trace/1` research trajectory
- `manifest.json` — `pc-manifest/1` SHA-256 manifest
