# Finite-Query Bound Magic, Channel-Robustness Collapse, and Exhaustive $\mathrm{STAB}_5$ Bounds for Unital Qubit Channels

**Claim:** `partial result` toward **PC-1424** (`PC-001424`, `arXiv:0908.0836`).

## Scope and 100% Disjointness from Accepted Issue #6748

This work does **not** settle whether there exists a single open neighborhood of unital qubit channels with $F_n^{\mathrm{adapt}}(\mathcal{E}) = F_1(\mathcal{E})$ uniformly for **all** $n \ge 1$, nor does it extend the analysis to multi-qubit unital channels.

Accepted [Issue #6748](https://github.com/OpenRSI-Foundation/physics-commons/issues/6748) (`QingyunQian`, commit `3049b2fe`) proves that around the measure-and-prepare barycenter $R_0 = \frac{1}{3}(e_1+e_2+e_3)e_3^T$ of the single-column Clifford facet $s(R) = R_{13}+R_{23}+R_{33} = 1$, exact equality $F_n^{\mathrm{adapt}}(\mathcal{E}) = F_1(\mathcal{E})$ (w.r.t. $|T\rangle$) holds on the exterior side inside the normalized Choi trace-norm ball $\delta = \|J - J_0\|_1 < \frac{1}{(1+\sqrt{3}) n 6^n}$.

**Our Theorems 1–5 are 100% disjoint from Issue #6748:** we do not reprove #6748's facet-barycenter rigidity lemma. Instead we establish (1) the exact unital channel-magic polytope and robustness collapse $\mathcal{R}(J(\mathcal{E})) = \mathcal{C}(\mathcal{E}) = \mathcal{R}_*(\mathcal{E}) = \mathcal{R}_{\mathcal{C}_1}(\mathcal{E})$ plus exact closed-form laws for the $R_z(\theta)$ and magic-axis $R_{\hat{n}_T}(\theta)$ depolarized-gate families, (2) exhaustive exact optimization over **all** `1,080` pure 3-qubit ($\mathrm{STAB}_3$) and **all** `2,423,520` pure 5-qubit ($\mathrm{STAB}_5$) stabilizer states in zero-dependency ISO C++17 — proving immediate 2-query activation of depolarized magic-axis gates at $p_S(\theta) = p_{\mathrm{CSPO}}(\theta)$ and stark contrast with $R_0$, (3) an exponentially tighter operator-norm radius base $3+\sqrt{3}$ vs. $6$ plus exact stabilizer-code bound-magic thresholds (`[[2,1,1]]`, `[[5,1,3]]`, `[[7,1,3]]`, `[[15,1,3]]`), (4) exact RoM, stabilizer extent, stabilizer Rényi entropy $M_\alpha$, and sharp postselected retry-overhead bounds, and (5) a dynamically computed primary-source audit using exclusively PDF-printed equation numbers.

---

## Theorem 1 — Exact Unital Channel-Magic Collapse and Separation $\mathcal{U}_{\mathrm{CSPO}} = \mathrm{conv}(\mathcal{C}_1) \subsetneq \mathcal{U}_{\mathrm{SP}}$

Let $\mathcal{E}$ be a unital qubit CPTP channel with $3\times 3$ real Bloch matrix $R_{ij} = \frac{1}{2}\mathrm{tr}(\sigma_i \mathcal{E}(\sigma_j))$ and normalized Choi state (reference first, output second)
$$J(\mathcal{E}) = \frac{1}{4}\left(I\otimes I + \sum_{i,j=1}^3 R_{ij}\, (\sigma_j^T \otimes \sigma_i)\right).$$
Let $\mathcal{C}_1$ be the 24 single-qubit Clifford unitaries (proper signed $3\times 3$ permutation matrices, $\det R_C = +1$), $\mathcal{U}_{\mathrm{CSPO}}$ the set of unital qubit channels whose Choi state lies in the 2-qubit stabilizer polytope $\mathrm{STAB}_2 = \mathrm{conv}\{\sigma_a\}_{a=1}^{60}$ (`arXiv:1901.03322` PDF p. 5 Theorem 3.1), and $\mathcal{U}_{\mathrm{SP}} = \{\mathcal{E} \text{ unital CPTP} : \max_j \|R_{:,j}\|_1 \le 1\}$ the set of unital channels mapping the single-qubit stabilizer octahedron (`arXiv:0908.0836v3` PDF p. 1 Eq. `(2)`) into itself.

1. **Exact polytope & robustness collapse.** Every unital qubit channel satisfies
   $$\mathcal{U}_{\mathrm{SO}} = \mathcal{U}_{\mathrm{CSPO}} = \mathrm{conv}(\mathcal{C}_1) \qquad\text{and}\qquad \mathcal{R}(J(\mathcal{E})) = \mathcal{C}(\mathcal{E}) = \mathcal{R}_*(\mathcal{E}) = \mathcal{R}_{\mathcal{C}_1}(\mathcal{E}),$$
   where $\mathcal{R}(J(\mathcal{E}))$ is the Choi robustness (`arXiv:1609.07488` PDF p. 2 Eq. `(1)`), $\mathcal{C}(\mathcal{E})$ the magic capacity, $\mathcal{R}_*(\mathcal{E})$ the channel robustness (`arXiv:1901.03322` PDF p. 5 Eqs. `(4)`–`(5)`), and $\mathcal{R}_{\mathcal{C}_1}(\mathcal{E}) = \min\{\sum_C |x_C| : R = \sum_C x_C R_C,\, \sum_C x_C = 1\}$.

   *Proof.* Note that $+e_3 e_3^T = \frac{1}{2}(R_I + R_Z)$ and $-e_3 e_3^T = \frac{1}{2}(R_X + R_Y)$ lie in $\mathrm{conv}(\mathcal{C}_1)$; left/right multiplication by $\mathcal{C}_1 \times \mathcal{C}_1$ hits all 18 signed matrix units $\pm e_i e_j^T \in \mathrm{conv}(\mathcal{C}_1)$, and $\mathbf{0} = \frac{1}{4}(R_I + R_X + R_Y + R_Z) \in \mathrm{conv}(\mathcal{C}_1)$. Given any quasiprobability decomposition $J(\mathcal{E}) = \sum_{C\in\mathcal{C}_1} p_C J(C) + \sum_{u,v} w_{uv} |u\rangle\langle u| \otimes |v\rangle\langle v|$ over the 24 entangled Clifford vertices and 36 product stabilizer vertices ($\sum p_C + \sum w_{uv} = 1$), split $w = w^+ - w^-$ with $w^\pm \ge 0$ and $Q^\pm = \sum_{u,v} w^\pm_{uv}$. The corresponding Bloch matrices $M^\pm_{ij} = \sum_{s,t\in\{\pm 1\}} st\, w^\pm_{(se_i),(te_j)}$ satisfy $\sum_{i,j} |M^\pm_{ij}| \le Q^\pm$, so
   $$M^\pm = \sum_{i,j} |M^\pm_{ij}|\bigl(\mathrm{sgn}(M^\pm_{ij}) e_i e_j^T\bigr) + \Bigl(Q^\pm - \sum_{i,j}|M^\pm_{ij}|\Bigr)\mathbf{0}$$
   expresses $M^\pm$ as a nonnegative combination of elements of $\mathrm{conv}(\mathcal{C}_1)$ with exact weight sum $Q^\pm$ and $\ell_1$-norm $Q^\pm$. Substituting into $R = \sum_C p_C R_C + M^+ - M^-$ preserves $\sum x_C = 1$ and never increases $\sum |x_C|$, proving $\mathcal{R}_{\mathcal{C}_1}(\mathcal{E}) \le \mathcal{R}(J(\mathcal{E}))$ (and $\mathcal{U}_{\mathrm{CSPO}} \subseteq \mathrm{conv}(\mathcal{C}_1)$ when $p_C \ge 0, w^- = 0$). Since $\mathcal{C}_1 \subset \mathrm{CSPO}$ and $\Lambda \in \mathrm{CSPO} \implies J(\Lambda) \in \mathrm{STAB}_2$, the sandwich $\mathcal{R}(J(\mathcal{E})) \le \mathcal{C}(\mathcal{E}) \le \mathcal{R}_*(\mathcal{E}) \le \mathcal{R}_{\mathcal{C}_1}(\mathcal{E}) \le \mathcal{R}(J(\mathcal{E}))$ forces exact equality throughout. Moreover, every Pauli channel lies in $\mathrm{conv}\{I,X,Y,Z\} \subset \mathcal{U}_{\mathrm{CSPO}}$ and has zero magic for all $n$. $\square$

2. **Strict separation $\mathcal{U}_{\mathrm{CSPO}} \subsetneq \mathcal{U}_{\mathrm{SP}}$ (rational witness).** The full-rank unital CPTP channel
   $$R_{\mathrm{sep}} = \frac{1}{2}\begin{pmatrix} 1 & -1 & 0 \\ 1 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix}, \qquad \mathrm{spec}(J(R_{\mathrm{sep}})) = \left\{\frac{3-2\sqrt{2}}{8},\; \frac{1}{8},\; \frac{1}{8},\; \frac{3+2\sqrt{2}}{8}\right\} > 0,$$
   satisfies $\max_j \|R_{:,j}\|_1 = \max_i \|R_{i,:}\|_1 = 1$ (so $R_{\mathrm{sep}} \in \mathcal{U}_{\mathrm{SP}}$ and $F_1^{\mathrm{PM}} = f_{\mathrm{stab}}$), yet
   $$R_{\mathrm{sep}} = \frac{7}{16}(R_I + R_S) + \frac{1}{8}(R_X + R_Y) - \frac{1}{16}(R_Z + R_{SZ})$$
   and the dual witness $Y = \frac{1}{2}\bigl(I\otimes I + X\otimes X - X\otimes Y + Y\otimes X + Y\otimes Y - Z\otimes Z\bigr)$ (which satisfies $|\mathrm{tr}(Y\sigma)| \le 1$ across all 60 pure $\mathrm{STAB}_2$ vertices: $\{-1,0,1\}$ on the 24 Cliffords and $\{0,1/2,1\}$ on the 36 product states) certify exact $\mathcal{R}_*(R_{\mathrm{sep}}) = 5/4$. Projecting $J(R_{\mathrm{sep}})$ onto the $+1$ eigenspace of $Z\otimes Z$ produces a single-qubit state with Bloch vector $(2/3, 2/3, 0)$ ($\|b\|_1 = 4/3 > 1$), achieving entanglement-assisted magic generation in 1 use.

3. **Exact phase-rotation family $R_z(\theta)$ vs. magic-axis family $R_{\hat{n}_T}(\theta)$.**
   - For depolarized $Z$-rotations $\mathcal{E}_{p,R_z(\theta)}(\rho) = (1-p) R_z(\theta)\rho R_z(\theta)^\dagger + p\frac{I}{2}$ with $\theta \in (0, \pi/2]$: the same witness $Y$ and exact primal decomposition over $\{I, S, Z, SZ, X, Y\}$ prove
     $$\mathcal{R}_*(\mathcal{E}_{p,R_z(\theta)}) = \max\!\left(1,\; (1-p)(\cos\theta + \sin\theta) + \frac{p}{2}\right),$$
     yielding a strictly positive PM-to-EA gap $p_S(\theta) = 1 - \frac{1}{\cos\theta+\sin\theta} < p_{\mathrm{CSPO}}(\theta) = \frac{2(\cos\theta+\sin\theta-1)}{2(\cos\theta+\sin\theta)-1}$. For the $T = R_z(\pi/4)$ gate, $p_S = 1 - 1/\sqrt{2} \approx 0.29289322 < p_{\mathrm{CSPO}} = (6 - 2\sqrt{2})/7 \approx 0.45308184$. Furthermore, $Z\otimes Z = +1$ error detection succeeds with probability $p_{\mathrm{succ}} = 1 - p/2$ and outputs a state with RoM $\frac{(1-p)(\cos\theta+\sin\theta)}{1-p/2}$ (while the $-1$ outcome outputs $I/2$, RoM $1$), **tightly saturating** $p_{\mathrm{succ}}\mathcal{R}(\rho_{\mathrm{succ}}) + (1-p_{\mathrm{succ}})\mathcal{R}(\rho_{\mathrm{fail}}) = \mathcal{R}_*(\mathcal{E}_{p,R_z(\theta)})$.
   - For depolarized magic-axis rotations $\mathcal{E}_{p,\theta}(\rho) = (1-p) U_{\hat{n}_T,\theta}\rho U_{\hat{n}_T,\theta}^\dagger + p\frac{I}{2}$ ($\hat{n}_T = (1,1,1)/\sqrt{3}$, $\theta \in [0, 2\pi/3]$): $R_{\hat{n}_T}(\theta) = c_1 I + c_2 T_{\mathrm{CB}} + c_3 T_{\mathrm{CB}}^2$ with $c_1 = \frac{1+2\cos\theta}{3}$, $c_2 = \frac{1-\cos\theta+\sqrt{3}\sin\theta}{3}$, $c_3 = \frac{1-\cos\theta-\sqrt{3}\sin\theta}{3} \le 0$. Exact primal-dual sandwiching proves zero PM-to-EA gap at threshold:
     $$p_S(\theta) = p_{\mathrm{CSPO}}(\theta) = 1 - \frac{3}{1+4\cos(\theta-\pi/3)}, \qquad \mathcal{R}_*(\mathcal{E}_{p,\theta}) = \max\!\left(1,\; (1-p)\frac{1+4\cos(\theta-\pi/3)}{3}\right),$$
     with explicit 5-Clifford convex decomposition $a(\theta) R_I + b(\theta) R_{T_{\mathrm{CB}}} + s(\theta)(R_{S_x} + R_{S_y} + R_S)$ at $p = p_S(\theta)$. At $\theta = \pi/3$ ($U_{\hat{n}_T,\pi/3} = \sqrt{T_{\mathrm{CB}}}$), $p_S = 2/5$, $a = b = s = 1/5$, and $\mathrm{spec}(J) = \{1/10\,(\times 3),\, 7/10\,(\times 1)\}$.

---

## Theorem 2 — Exhaustive Exact $\mathrm{STAB}_3$ (`1,080`) and $\mathrm{STAB}_5$ (`2,423,520`) Finite-Query Optimization

Every refined branch of any $l$-query adaptive, sequential, parallel, or even postselected indefinite-causal-order stabilizer protocol acts as $J^{\otimes l} \mapsto K J^{\otimes l} K^\dagger$ where the normalized vectorization $|\phi_K\rangle$ is a pure stabilizer state on $2l+1$ qubits. Conversely, because postselection on four Bell outcomes $|\Phi^+\rangle$ is a free stabilizer operation, **every** $|\phi_K\rangle \in \mathrm{STAB}_{2l+1}$ is physically realizable as a **strictly parallel** $l$-query postselected protocol preparing $J^{\otimes l}$ and $|\phi_K\rangle$. Thus $\min_{\phi\in\mathrm{STAB}_{2l+1}} \langle\phi|W\otimes (J^T)^{\otimes l}|\phi\rangle / \langle\phi|I\otimes(J^T)^{\otimes l}|\phi\rangle$ (with $W = I - X - Y - Z$) equals the exact global optimum over all $l$-query adaptive and parallel stabilizer protocols.

Using the canonical affine-quadratic parameterization $|\phi\rangle = 2^{-k/2} \sum_{u\in\mathbb{F}_2^k} i^{\sum_j (\alpha_j + 2\beta_j) u_j + 2\sum_{a<b} Q_{ab} u_a u_b} |v_0 \oplus Bu\rangle$ and the exact identity $v_j - u_j = d_j - 2 u_j d_j$ ($d = u\oplus v$), the expectation over all $\beta \in \mathbb{F}_2^k$ reduces to a single length-$2^k$ Fast Walsh-Hadamard Transform (`cpp/stab_magic.cpp`, zero-dependency ISO C++17, `2,451` subspaces for $n=5$, `~0.03 s` per full `2,423,520`-state sweep).

| Channel | $\lambda_{\min}(J)$ | $\|J-J_0\|_1$ | $\mathrm{PM}_{\min W}$ | $L_1$ ($\mathrm{STAB}_3$) | $L_2$ ($\mathrm{STAB}_5$) | `neg2` | `tieNT2` | $\min W^+_2$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `R0_exact` | $+0.10566$ | $0.0000$ | $0.00000$ | $0.00000$ | $0.00000$ | `0` | `0` | `1.3889e-2` (`1/72`) |
| `R0_eta_0.05` | $+0.09845$ | $0.0289$ | $-0.05000$ | $-0.05000$ | $-0.05000$ | `720` | `0` | `1.1094e-2` |
| `R0_eta_0.20` | $+0.07679$ | $0.1155$ | $-0.20000$ | $-0.20000$ | $-0.20000$ | `720` | `0` | `2.5000e-3` |
| `R0_eta_0.50` | $+0.03349$ | $0.2887$ | $-0.50000$ | $-0.50000$ | $-0.50000$ | `7416` | `0` | `1.5625e-2` |
| `R0_trans_e0.10` | $+0.07994$ | $0.1508$ | $-0.10500$ | $-0.10500$ | $-0.10500$ | `720` | `0` | `4.6109e-3` |
| `R0_trans_e0.20` | $+0.05494$ | $0.3008$ | $-0.20500$ | $-0.20500$ | $-0.20500$ | `3096` | `0` | `1.1109e-3` |
| `R0_fullrank_facet` | $+0.08583$ | $0.1225$ | $0.00000$ | $0.00000$ | $0.00000$ | `0` | `0` | `5.9201e-3` |
| `R0_fullrank_ext` | $+0.08299$ | $0.1225$ | $-0.02000$ | $-0.02000$ | $-0.02000$ | `720` | `0` | `5.4187e-3` |
| `R_sep` | $+0.02145$ | $0.8550$ | $0.00000$ | $-0.33333$ | $-0.55556$ | `12672` | `0` | `1.5625e-2` |
| `depol_T_p0.46` | $+0.11500$ | $0.7302$ | $+0.23632$ | $0.00000$ | $0.00000$ | `0` | `0` | `3.6367e-4` |
| `depol_T_p0.453` | $+0.11325$ | $0.7361$ | $+0.22643$ | $-0.00010$ | $-0.00015$ | `768` | `0` | `6.4019e-3` |
| `depol_T_p0.40` | $+0.10000$ | $0.7933$ | $+0.15147$ | $-0.06066$ | $-0.09283$ | `2304` | `0` | `1.4719e-4` |
| `depol_T_p0.30` | $+0.07500$ | $0.9331$ | $+0.01005$ | $-0.16465$ | $-0.26052$ | `13440` | `0` | `1.8845e-4` |
| `depol_T_p0.25` | $+0.06250$ | $1.0042$ | $-0.06066$ | $-0.21218$ | $-0.34079$ | `91968` | `0` | `1.6517e-3` |
| `depol_sqT_at_pS` | $+0.05866$ | $1.0261$ | $0.00000$ | $-0.13291$ | $-0.23938$ | `17298` | `68544` | `8.5436e-4` |
| `depol_RT_pi3_p0.40` | $+0.10000$ | $0.7933$ | $0.00000$ | $0.00000$ | $0.00000$ | `0` | `22248` | `5.0000e-3` |
| `depol_RT_pi3_p0.399` | $+0.09975$ | $0.7947$ | $-0.00167$ | $-0.00167$ | $-0.00202$ | `24408` | `0` | `4.8499e-3` |
| `depol_RT_pi3_p0.39` | $+0.09750$ | $0.8071$ | $-0.01667$ | $-0.01667$ | $-0.02016$ | `24408` | `0` | `3.4910e-3` |
| `depol_RT_pi3_p0.25` | $+0.06250$ | $1.0042$ | $-0.25000$ | $-0.25000$ | $-0.29167$ | `119448` | `0` | `3.9062e-3` |
| `depol_RT_pi3_p0.00` | $0.00000$ | $1.3660$ | $-0.66667$ | $-0.66667$ | $-0.72727$ | `300960` | `0` | `1.3889e-2` |
| `depol_RT_pi4_at_pS` | $+0.09580$ | $0.8165$ | $0.00000$ | $0.00000$ | $0.00000$ | `0` | `22248` | `1.8132e-3` |
| `depol_RT_pi4_pS-0.02` | $+0.09080$ | $0.8443$ | $-0.03242$ | $-0.03242$ | $-0.04169$ | `24624` | `0` | `3.9513e-4` |
| `depol_RT_pi6_at_pS` | $+0.08199$ | $0.8936$ | $0.00000$ | $0.00000$ | $0.00000$ | `0` | `22248` | `4.5035e-4` |
| `depol_RT_pi6_pS-0.02` | $+0.07699$ | $0.9218$ | $-0.02976$ | $-0.02976$ | $-0.04148$ | `30240` | `0` | `2.1811e-4` |
| `depol_Rgen_at_pS` | $+0.09897$ | $0.7389$ | $0.00000$ | $-0.04125$ | $-0.06557$ | `3066` | `0` | `3.2784e-6` |

(All 30 evaluated channels, including `depol_sqT_p0.35/0.20/0.08` and `depol_Rgen_pS-0.02`, are stored in `data/cpp_results.json`; total runtime `2.97 s`.)

**Three sharp findings from the exhaustive `STAB_5` certificate:**
1. **Immediate 2-query activation of depolarized magic-axis gates (no-go for 2-query bound magic):** Although $\mathcal{E}_{p,\theta}$ ($\theta = \pi/6, \pi/4, \pi/3$) exhibits zero 1-use PM-to-EA gap at threshold ($p_S = p_{\mathrm{CSPO}}$), at threshold it carries **`22,248` non-trivial (`NT`) tying branches** in $\mathrm{STAB}_5$. Immediately inside the exterior ($\theta = \pi/3, p = 0.399$), 2-query optimization achieves $L_2 = -0.00201983 < L_1 = \mathrm{PM} = -0.00166667$ (`+21.2%` stronger witness violation; at $p=0.39$, $L_2 = -0.02016398$ vs. $-0.01666667$; at $p=0$, $L_2 = -8/11$ vs. $-2/3$, `b = (7/11, 6/11, 6/11)`). Thus `depol_RT` is fundamentally unlike the measure-and-prepare barycenter `R0`.
2. **Full-rank interior facet point and large sharp $l=2$ radii around `R0`:** Both `R0_fullrank_facet` ($\mathrm{rank}(R)=3$, $\|J-J_0\|_1 = 0.1225$) and `R0_fullrank_ext` have `tieNT2 = 0` and exact `L2 = L1 = PM`. Exact 20-step bisection at $\eta = 0.005$ certifies sharp transverse 2-query bound-magic radii $\delta^*_{xy} \approx 0.325875$ ($\epsilon^* = 0.325037$) and $\delta^*_{\mathrm{iso}} \approx 0.220590$ ($\epsilon^* = 0.146501$) — `64×` and `43×` larger than #6748's conservative $n=2$ bound `0.005084`.
3. **Explicit optimal 2-query stabilizer gadgets:** For `R_sep`, `depol_T_p0.30`, and `depol_sqT_at_pS`, the exact global optimum over all `2,423,520` pure 5-qubit stabilizer states is attained by the same `k=2` stabilizer code (`piv_mask=20`, `basis=[25, 6]`, `Q=1`, stored verbatim in `best_spec2` of `data/cpp_results.json`), giving exact `R_sep` output $b = (4/9, 4/9, 2/3)$ ($L_2 = -5/9$, $p_2 = 9/64$), `depol_T(0.30)` output $L_2 = -0.260524$ ($p_2 = 0.180625$, vs. $\mathrm{PM} = +0.010051$), and `depol_sqT(p_S)` output $L_2 = -0.239381$.

---

## Theorem 3 — Exponentially Tighter Operator-Norm Radii and Exact Stabilizer-Code Thresholds

1. **Geometric-series telescoping sharpening over #6748.** At any tying-rigid facet center $J_0$ with spectral norm $a_0 = \|J_0\|_\infty = \frac{1+1/\sqrt{3}}{4} = \frac{3+\sqrt{3}}{12}$, Pauli-lattice gap $12^{-l}$, and $\|J - J_0\|_\infty \le \delta/2$ ($\delta = \|J - J_0\|_1$), the exact telescoping bound
   $$\|(J^T)^{\otimes l} - (J_0^T)^{\otimes l}\|_\infty \le \sum_{m=0}^{l-1} \left(a_0 + \frac{\delta}{2}\right)^m \frac{\delta}{2}\, a_0^{l-1-m} = \left(a_0 + \frac{\delta}{2}\right)^l - a_0^l$$
   yields $(1+\sqrt{3})[(a_0+\delta/2)^l - a_0^l] < 12^{-l}$ for all $1 \le l \le n$, solved in closed form by
   $$\delta_n^{\mathrm{sharp}} = \frac{1}{6}\left[\left((3+\sqrt{3})^n + \frac{\sqrt{3}-1}{2}\right)^{1/n} - (3+\sqrt{3})\right] \sim \frac{1}{6(1+\sqrt{3})\, n\, (3+\sqrt{3})^{n-1}}.$$
   This improves the exponential base from `6` (`arXiv` #6748) to `3 + \sqrt{3} \approx 4.7320508`, an asymptotic ratio $(3-\sqrt{3})^n \approx (1.267949)^n$ (`27.76×` at $n=15$, certified in 80-dps `flint.arb` for $n = 1..20$). At $l = 2$, Theorem 2 further certifies that the actual minimum positive unnormalized witness at $J_0$ is `2/144 = 1/72` (`2×` larger than `12^{-2}`).

2. **Exact stabilizer-code bound-magic thresholds.** For $\rho = \frac{1}{2}(I + u(X+Y+Z))$ ($u = (1+\eta)/3$ on the measure-and-prepare ray $R_0(\eta)$):
   - **2-qubit parity (`S_1 = {X_1 X_2}`):** $p_{\mathrm{succ}}(u) = \frac{1+u^2}{2}$, $(b_x, b_y, b_z) = \frac{(2u, 2u^2, 0)}{1+u^2}$, crossing the octahedron at $u = \sqrt{2}-1$. Moreover $\frac{2u(1+u)}{1+u^2} - 3u = -\frac{u(3u^2-2u+1)}{1+u^2} < 0$ for all $u > 0$ (discriminant $-8$), proving 2-qubit parity **never** improves $|T\rangle$ fidelity at any noise level.
   - **5-qubit code (`[[5,1,3]]`):** $p_{\mathrm{succ}}(u) = \frac{1+15u^4}{16}$, $b_x(u) = b_y(u) = b_z(u) = \frac{3u^5-5u^3}{8 p_{\mathrm{succ}}}$. At the octahedron face $u = 1/3$, $p_{\mathrm{succ}} = 2/27$ and $\|b\|_1 = 7/8 < 1$. It exits the octahedron at the root of $18u^5 + 15u^4 - 30u^3 + 1 = 0$ ($u_{\mathrm{surf}} \approx 0.3546617177$, bracketed in 80-dps `mpmath.iv`), and satisfies $-b_x(u) - u p_{\mathrm{succ}}(u) = -\frac{u(3u^2-1)(7u^2-1)}{16}$, giving exact fixed-point threshold $u_{\mathrm{fix}} = 1/\sqrt{7} \approx 0.3779644730$ ($f_5^{\mathrm{fix}} = \frac{1+\sqrt{3/7}}{2} \approx 0.8273268354$, Choi distance $\delta_{\mathrm{fix}} = \frac{3/\sqrt{7}-1}{\sqrt{3}} \approx 0.0773034025$, over `8,211×` larger than #6748's $n=5$ ball `9.414e-6`).
   - **7-qubit Steane (`[[7,1,3]]`):** on the $|H\rangle$-edge ($u(X+Z)$), $p_{\mathrm{succ}} = \frac{1+14u^4}{64}$, $b_x = b_z = \frac{7u^3+8u^7}{64 p_{\mathrm{succ}}}$, tightly hitting $u = 1/2$; on the $|T\rangle$-face, strictly interior at $u = 1/3$.
   - **15-qubit quantum Reed-Muller (`[[15,1,3]]`):** MacWilliams transform of punctured `RM(1,4)` yields $p_{\mathrm{succ}}(\epsilon) = \frac{1+15(1-2\epsilon)^8}{16}$, $\epsilon_{\mathrm{out}}(\epsilon) = 35\epsilon^3 + 105\epsilon^4 + 378\epsilon^5 + O(\epsilon^6)$, and exact fixed-point threshold $\epsilon_{\mathrm{fix}} \approx 0.1414802927 < \epsilon_H^S = \frac{1-1/\sqrt{2}}{2} \approx 0.1464466094$ (gap `0.0049663168`).

---

## Theorem 4 — Exact Magic Monotones and Postselected Distillation Retry Bounds

1. **Exact single-qubit monotones (80-dps `flint.arb` and `mpmath` primal-dual certificates).**
   - $|H\rangle = (|0\rangle + e^{i\pi/4}|1\rangle)/\sqrt{2}$: $\mathcal{R} = \sqrt{2}$, $\xi = 4 - 2\sqrt{2} = 1/f_H^S$, $M_2 = \log_2(4/3)$.
   - $|T\rangle$: $\mathcal{R} = \sqrt{3}$, $\xi = 3 - \sqrt{3} = 1/f_T^S$ (exact primal triad via the order-3 Clifford $T_{\mathrm{CB}} = SH$ with eigenvalue $\lambda = e^{i\pi/12}$: $|T\rangle = (|0\rangle + \lambda^{-1}|+i\rangle + \lambda^{-2}|+\rangle)/(3\langle T|0\rangle)$, reconstruction residual $< 10^{-75}$), $M_2 = \log_2(3/2)$.
   - $|R_z(\pi/8)+\rangle$: $\mathcal{R} = \cos(\pi/8) + \sin(\pi/8)$, $\xi = \cos^2(\pi/16)/\cos^2(\pi/8)$ (matching primal and $|H\rangle$-dual bounds to $< 10^{-75}$).
   - Stabilizer-octahedron surface states carry $\mathcal{R} = 1$ yet strictly positive mixed-state stabilizer Rényi entropy $\tilde{M}_2 = -\log_2\frac{\sum_P (\mathrm{tr} P\rho)^4}{\sum_P (\mathrm{tr} P\rho)^2} > 0$. Strikingly, the mixed stabilizer edge state $\rho_H^S$ ($b = (1/2, 1/2, 0)$, $\mathcal{R} = 1$) gives $\tilde{M}_2(\rho_H^S) = \log_2(4/3) = M_2(|H\rangle)$, matching the **pure** magic state $|H\rangle$ identically and illustrating non-faithfulness of $\tilde{M}_2$ for mixed states.

2. **Exact postselected RoM retry-overhead bound.** For any $n$-query adaptive stabilizer instrument $\{\mathcal{M}_k\}_k$ acting on $\mathcal{E}$, expanding each use of $\mathcal{E} = \sum_a q_a \Lambda_a$ ($\Lambda_a \in \mathrm{CSPO}$, $\sum |q_a| = \mathcal{R}_*(\mathcal{E})$) writes $p_k \rho_k = \sum_{\vec{a}} q_{\vec{a}} r_{k,\vec{a}} \sigma_{k,\vec{a}}$ with $\sum_k r_{k,\vec{a}} = 1$ and $\sigma_{k,\vec{a}} \in \mathrm{STAB}$. Applying optimal dual witnesses $Y_k$ and summing over $k$ gives $\sum_k p_k \mathcal{R}(\rho_k) \le \mathcal{R}_*(\mathcal{E})^n$, and since $\mathcal{R}(\rho_j) \ge 1$ for $j \ne k$,
   $$p_k\bigl(\mathcal{R}(\rho_k) - 1\bigr) \le \mathcal{R}_*(\mathcal{E})^n - 1,$$
   which is **exactly saturated** by 1-use $Z\otimes Z$ error detection on $\mathcal{E}_{p,R_z(\theta)}$ for all $p \in [0, p_{\mathrm{CSPO}}(\theta)]$.

3. **Sequential vs. single-use crossing for $\mathcal{E}_{p,R_z(\pi/8)}$ ($\sqrt{T}$ gate).** Two sequential uses yield $\mathcal{E}_{1-(1-p)^2, T}$, whose $\ell_1$-norm $(1-p)^2\sqrt{2}$ beats 1 use $(1-p)(\cos\frac{\pi}{8}+\sin\frac{\pi}{8})$ strictly below $p = 1 - \sqrt{(2+\sqrt{2})/4} \approx 0.0761204675$, well inside the EA-distillable regime $p_{\mathrm{CSPO}} \approx 0.3800855606$.

---

## Theorem 5 — Primary-Source Audit

Full dynamically computed table in [`sources.md`](sources.md) and `data/certificates.json["theorem5"]`: `11` `checked_by_calculation` checks (`4` discrepancies/ambiguities caught dynamically; zero hardcoded `verified`/`confirmed` booleans) and `8` `manual_reading_only` citations, exclusively using PDF-printed equation numbers.
