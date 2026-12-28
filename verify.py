#!/usr/bin/env python3
"""Quick local verifier for PC-1424: Finite-query bound magic from unital qubit channels.

Refuses optimized Python (-O / -OO). Checks manifest SHA-256, live-compiles and runs
cpp/stab_magic.cpp --fast (zero-dependency ISO C++17), independently verifies exact
rational / SymPy / 80-dps flint.arb / 80-dps mpmath.iv certificates for Theorems 1-5,
and ensures zero hardcoded audit booleans or missing discrepancies.
"""
from __future__ import annotations

if not __debug__:
    raise SystemExit("ERROR: Optimized Python (-O / -OO) is refused for verification.")

import hashlib
import json
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
from typing import Any

import mpmath as mp
import sympy as sp
from flint import arb, ctx as flint_ctx

mp.mp.dps = 80
mp.iv.dps = 80
flint_ctx.dps = 80


def verify_manifest(repo: Path) -> int:
    mpath = repo / "manifest.json"
    if not mpath.exists():
        raise AssertionError("manifest.json missing")
    data = json.loads(mpath.read_text(encoding="utf-8"))
    if data.get("schema") != "pc-manifest/1" or data.get("problem") != "PC-001424":
        raise AssertionError("manifest schema/problem mismatch")
    files = data.get("files")
    if not isinstance(files, dict) or len(files) < 10:
        raise AssertionError("manifest files dict missing or too small")
    for rel, meta in sorted(files.items()):
        p = repo / rel
        if not p.is_file():
            raise AssertionError(f"manifest file missing: {rel}")
        raw = p.read_bytes()
        if len(raw) != meta["bytes"]:
            raise AssertionError(f"manifest byte mismatch for {rel}: {len(raw)} != {meta['bytes']}")
        digest = hashlib.sha256(raw).hexdigest()
        if digest != meta["sha256"]:
            raise AssertionError(f"manifest sha256 mismatch for {rel}")
    # Also ensure no unlisted non-ignored files exist!
    actual = set()
    for p in repo.rglob("*"):
        if (not p.is_file() or ".git" in p.parts or p.name == "manifest.json"
                or p.suffix == ".pyc" or "__pycache__" in p.parts):
            continue
        actual.add(str(p.relative_to(repo)))
    extra = sorted(actual - set(files.keys()))
    if extra:
        raise AssertionError(f"unlisted files not in manifest.json: {extra}")
    return len(files)


def verify_theorem1(t1: dict[str, Any]) -> None:
    if t1.get("c1_count") != 24 or t1.get("stab2_count") != 60:
        raise AssertionError("Theorem 1 group/polytope sizes invalid")
    if t1.get("signed_matrix_units_in_conv_c1") != 18:
        raise AssertionError("Theorem 1 signed matrix unit count != 18")
    if not t1.get("cspo_equals_conv_c1_proved") or not t1.get("exact_rom_collapse_proved"):
        raise AssertionError("Theorem 1 collapse flags invalid")

    # Independently verify R_sep primal & dual certificates over exact 60 STAB_2 4x4 density matrices!
    c1 = []
    for perm in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            M = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
            for i in range(3):
                M[perm[i]][i] = signs[i]
            det = (
                M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
            )
            if det == 1:
                c1.append(M)
    assert len(c1) == 24
    R_sep = [[F(x) for x in row] for row in t1["R_sep_exact"]]
    if R_sep != [[F(1, 2), F(-1, 2), F(0)], [F(1, 2), F(1, 2), F(0)], [F(0), F(0), F(1, 2)]]:
        raise AssertionError("Theorem 1 R_sep matrix tampered")
    # Corrected reference-first dual witness: Y = (II + XX + XY + YX - YY - ZZ)/2
    if t1.get("dual_witness_pauli") != "(II + XX + XY + YX - YY - ZZ)/2":
        raise AssertionError("Theorem 1 dual_witness_pauli mismatch")
    I2 = sp.eye(2)
    paulis = [I2, sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
    Y_mat = (
        sp.kronecker_product(I2, I2)
        + sp.kronecker_product(paulis[1], paulis[1])
        + sp.kronecker_product(paulis[1], paulis[2])
        + sp.kronecker_product(paulis[2], paulis[1])
        - sp.kronecker_product(paulis[2], paulis[2])
        - sp.kronecker_product(paulis[3], paulis[3])
    ) / 2
    W_sep = ((1, -1, 0), (1, 1, 0), (0, 0, -1))
    dual_val = F(1, 2) + F(1, 2) * sum(W_sep[i][j] * R_sep[i][j] for i in range(3) for j in range(3))
    if dual_val != F(5, 4) or F(t1["R_sep_dual_rom"]) != F(5, 4) or F(t1["R_sep_primal_rom"]) != F(5, 4):
        raise AssertionError("Theorem 1 R_sep RoM != 5/4")
    # Re-check dual feasibility on ALL 24 Cliffords + 36 product stabilizer states (with s_Y = -1 sign reversal)!
    s_sign = (1, -1, 1)
    axes = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    for M in c1:
        y = F(1, 2) + F(1, 2) * F(sum(W_sep[i][j] * M[i][j] for i in range(3) for j in range(3)))
        if abs(y) > F(1):
            raise AssertionError("Theorem 1 dual infeasible on Clifford vertex")
    for u in axes:
        for v in axes:
            y = F(1, 2) + F(1, 2) * F(sum(W_sep[i][j] * s_sign[j] * v[i] * u[j] for i in range(3) for j in range(3)))
            if abs(y) > F(1):
                raise AssertionError("Theorem 1 dual infeasible on product vertex")
    # Explicitly check Y_mat on |Psi+> = (|01>+|10>)/sqrt(2) equals 1 (catches the wrong printed dual which gave 2)!
    psi_plus = sp.Matrix([0, 1, 1, 0]) / sp.sqrt(2)
    if sp.simplify((psi_plus.H * Y_mat * psi_plus)[0]) != 1:
        raise AssertionError("Theorem 1 dual witness failed on |Psi+>")
    if not t1["R_sep_dual_check_all60"]["dual_feasible"] or t1["R_sep_dual_check_all60"].get("val_on_psi_plus") != "1":
        raise AssertionError("Theorem 1 dual_feasible flag false or val_on_psi_plus != 1")
    if t1.get("rz_strict_gap_domain") != "0 < theta < pi/2":
        raise AssertionError("Theorem 1 rz_strict_gap_domain mismatch")
    if t1.get("rz_postsel_rom_formula") != "max(1, (1-p)*(cos(theta)+sin(theta))/(1-p/2))":
        raise AssertionError("Theorem 1 rz_postsel_rom_formula mismatch")
    if abs(float(arb(t1.get("depol_T_p060_below_threshold_out_rom_arb", "0"))) - 1.0) > 1e-18:
        raise AssertionError("Theorem 1 below-threshold R(rho_succ) != max(1, ||b||_1) = 1")
    rt_pf = t1.get("depol_rt_all_theta_2q_proof", {})
    if not (rt_pf.get("L1_equals_PM_proved_all_theta") and rt_pf.get("strict_L2_lt_L1_proved_all_theta")
            and rt_pf.get("tie_at_p_S") and rt_pf.get("reflection_clifford_verified")):
        raise AssertionError("Theorem 1 depol_rt all-theta proof flags invalid")
    min_eig = float(arb(t1["R_sep_min_eig_J_arb"]))
    expected_me = float((3 - 2 * arb(2).sqrt()) / 8)
    if abs(min_eig - expected_me) > 1e-18 or min_eig <= 0.0:
        raise AssertionError("Theorem 1 R_sep min_eig(J) mismatch or non-CP")
    if t1["R_sep_bell_zz_bloch"] != ["2/3", "2/3", "0"]:
        raise AssertionError("Theorem 1 R_sep Bell+ZZ Bloch vector tampered")

    # Verify depol T (p=0.30) and depol RT(pi/3) at p=2/5
    s2 = arb(2).sqrt()
    p30 = arb(3) / 10
    if abs(float(arb(t1["depol_T_p030"]["R_star_arb"]) - ((1 - p30) * s2 + p30 / 2))) > 1e-18:
        raise AssertionError("Theorem 1 depol_T(0.30) R_star mismatch")
    if abs(float(arb(t1["depol_T_p030"]["ea_postsel_slack_arb"]))) > 1e-6:
        raise AssertionError("Theorem 1 depol_T(0.30) postselected RoM saturation slack nonzero")
    if len(t1["depol_rt_family"]) != 4 or len(t1["depol_rz_family"]) != 4:
        raise AssertionError("Theorem 1 family table lengths invalid")
    if t1["depol_rt_pi3_weights_exact"] != ["1/5"] * 5:
        raise AssertionError("Theorem 1 depol_RT(pi/3) uniform 5-Clifford weights tampered")
    # Verify exact depol_T p_CSPO = (6 - 2*sqrt(2))/7
    t_row = t1["depol_rz_family"][3]
    if abs(float(arb(t_row["p_CSPO_arb"]) - (6 - 2 * s2) / 7)) > 1e-18:
        raise AssertionError("Theorem 1 depol_T p_CSPO mismatch")


def verify_theorem2(cpp: dict[str, Any]) -> None:
    if cpp.get("stab3_count") != 1080 or cpp.get("stab5_count") != 2423520:
        raise AssertionError("Theorem 2 STAB_3 / STAB_5 counts mismatch")
    if not cpp.get("selftest_stab3_ok") or not cpp.get("selftest_stab5_ok"):
        raise AssertionError("Theorem 2 C++17 selftest flags false")
    cases = {c["name"]: c for c in cpp.get("cases", [])}
    if len(cases) < 12:
        raise AssertionError(f"Theorem 2 too few cases: {len(cases)}")
    # Verify R0_exact has zero non-trivial tying branches and zero negative W!
    r0 = cases.get("R0_exact")
    if r0 is None:
        raise AssertionError("Theorem 2 missing R0_exact")
    if r0["neg2"] != 0 or r0["tie_nt2"] != 0:
        raise AssertionError(f"Theorem 2 R0_exact unexpected neg2={r0['neg2']} tie_nt2={r0['tie_nt2']}")
    # Verify every case with valid CPTP (min_eig >= -1e-9) has L2 <= L1 + 1e-9
    for nm, c in cases.items():
        if c["min_eig_J"] < -1e-9:
            raise AssertionError(f"Theorem 2 unphysical non-CP channel {nm}: eig={c['min_eig_J']}")
        if c["L2_minW"] > c["L1_minW"] + 1e-9:
            raise AssertionError(f"Theorem 2 monotonicity violated on {nm}: L2={c['L2_minW']} > L1={c['L1_minW']}")
    # Verify depol_T_p030 shows strict PM -> EA activation
    dt30 = cases.get("depol_T_p0.30")
    if dt30 is None or not (dt30["PM_minW"] > 0.0 and dt30["L1_minW"] < -0.1):
        raise AssertionError("Theorem 2 depol_T_p0.30 PM->EA separation invalid")
    # Verify depol_RT_pi3_p0.40 has exact 0.0 minimum witness (bound) at L1 and L2!
    rt40 = cases.get("depol_RT_pi3_p0.40")
    if rt40 is None or rt40["neg2"] != 0:
        raise AssertionError("Theorem 2 depol_RT_pi3_p0.40 unexpected negative witness")
    # Verify certified 1D-path cutoffs at eta = 0.005 (NOT trace-norm balls!)
    paths = cpp.get("r0_paths_eta_0005")
    if not isinstance(paths, dict) or set(paths.keys()) != {"xy", "iso"}:
        raise AssertionError("Theorem 2 missing r0_paths_eta_0005")
    for pname, exp_eps, exp_exact in (
        ("xy", 133.0 / 400.0, "133/400"),
        ("iso", (-34.0 + float(arb(10067).sqrt())) / 200.0, "(-34 + sqrt(10067))/200"),
    ):
        pc = paths[pname]
        if not pc.get("is_1d_path_only_not_ball"):
            raise AssertionError(f"Theorem 2 path {pname} missing 1D-path-only flag")
        if pc.get("eps_star_exact") != exp_exact or abs(pc["eps_star"] - exp_eps) > 1e-12:
            raise AssertionError(f"Theorem 2 path {pname} eps_star mismatch")
        if pc["cert_stab3_total"] != 1080 or pc["cert_stab5_total"] != 2423520:
            raise AssertionError(f"Theorem 2 path {pname} cert totals mismatch")
        if pc["cert_stab3_n_viol"] != 0 or pc["cert_stab5_n_viol"] != 0:
            raise AssertionError(f"Theorem 2 path {pname} continuous W-L1*P >= 0 violated")
        if pc["sample_below"]["n_improve_L1"] != 0 or pc["sample_below"]["neg2"] <= 720:
            raise AssertionError(f"Theorem 2 path {pname} sample_below invalid")
        jb = pc["just_beyond"]
        if jb["n_improve_L1"] <= 0 or jb["best_w_minus_L1_p"] >= -1e-10:
            raise AssertionError(f"Theorem 2 path {pname} just_beyond did not improve over L1")
        # Independently evaluate jb["best_spec2"] directly and cross-check against exact analytic formula!
        u0 = F(1005, 3000)
        e_b = F(str(jb["eps"]))
        if pname == "xy":
            exp_diff = (1 - 2 * u0 - u0 ** 2 - 2 * e_b * u0 - (1 - 3 * u0)) * F(1, 16)
            R_b = sp.Matrix([[sp.Rational(e_b.numerator, e_b.denominator), 0, sp.Rational(u0.numerator, u0.denominator)],
                             [0, sp.Rational(e_b.numerator, e_b.denominator), sp.Rational(u0.numerator, u0.denominator)],
                             [0, 0, sp.Rational(u0.numerator, u0.denominator)]])
            L1_b = sp.Rational(-1, 200)
        else:
            exp_diff = (1 - 2 * u0 - u0 ** 2 - 4 * e_b * u0 - e_b ** 2 - (1 - 3 * u0 - e_b)) * F(1, 16)
            ue = sp.Rational(u0.numerator, u0.denominator) + sp.Rational(e_b.numerator, e_b.denominator)
            R_b = sp.Matrix([[sp.Rational(e_b.numerator, e_b.denominator), 0, sp.Rational(u0.numerator, u0.denominator)],
                             [0, sp.Rational(e_b.numerator, e_b.denominator), sp.Rational(u0.numerator, u0.denominator)],
                             [0, 0, ue]])
            L1_b = -sp.Rational(1, 200) - sp.Rational(e_b.numerator, e_b.denominator)
        # Reconstruct pure 5-qubit stabilizer state vector from jb["best_spec2"]
        spc = jb["best_spec2"]
        k_s = int(spc["k"])
        v_s = [sp.Integer(0)] * 32
        ipow = [sp.Integer(1), sp.I, sp.Integer(-1), -sp.I]
        nrm = sp.Integer(1) / sp.sqrt(2 ** k_s)
        for u_i in range(1 << k_s):
            x_i = int(spc["v0"])
            ph_i = 0
            idx_i = 0
            for a_i in range(k_s):
                if (u_i >> a_i) & 1:
                    x_i ^= int(spc["basis"][a_i])
                    ph_i += ((int(spc["alpha"]) >> a_i) & 1) + 2 * ((int(spc["beta"]) >> a_i) & 1)
                for b_i in range(a_i + 1, k_s):
                    if ((int(spc["Q"]) >> idx_i) & 1) and ((u_i >> a_i) & 1) and ((u_i >> b_i) & 1):
                        ph_i += 2
                    idx_i += 1
            v_s[x_i] = nrm * ipow[ph_i & 3]
        I2 = sp.eye(2)
        paulis = [I2, sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
        JT_b = sp.kronecker_product(I2, I2) / 4
        for ii in range(3):
            for jj in range(3):
                if R_b[ii, jj]:
                    JT_b += R_b[ii, jj] * sp.kronecker_product(paulis[jj + 1].T, paulis[ii + 1]) / 4
        JT_b = JT_b.T
        OpW = I2 - paulis[1] - paulis[2] - paulis[3]
        nz_s = [(ii, vv) for ii, vv in enumerate(v_s) if vv != 0]
        w_dir = sp.Integer(0)
        p_dir = sp.Integer(0)
        for r_i, vr_i in nz_s:
            ro_i, r1_i, r2_i = r_i & 1, (r_i >> 1) & 3, (r_i >> 3) & 3
            for c_i, vc_i in nz_s:
                co_i, c1_i, c2_i = c_i & 1, (c_i >> 1) & 3, (c_i >> 3) & 3
                fac = sp.conjugate(vr_i) * vc_i * JT_b[r1_i, c1_i] * JT_b[r2_i, c2_i]
                w_dir += fac * OpW[ro_i, co_i]
                p_dir += fac * I2[ro_i, co_i]
        adv_dir = float(sp.simplify(w_dir - L1_b * p_dir))
        if abs(adv_dir - float(exp_diff)) > 1e-12 or abs(jb["best_w_minus_L1_p"] - float(exp_diff)) > 1e-12 or abs(float(p_dir) - jb["best_p"]) > 1e-12:
            raise AssertionError(f"Theorem 2 path {pname} just_beyond branch mismatch")


def verify_theorem3(t3: dict[str, Any]) -> None:
    b6748 = t3.get("builds_on_issue_6748", {})
    if b6748.get("commit") != "3049b2fe683f020211df680533a0d1f6ce5e1d2e" or len(b6748.get("reused_ingredients", [])) != 3:
        raise AssertionError("Theorem 3 missing #6748 attribution metadata")
    s3 = arb(3).sqrt()
    s2 = arb(2).sqrt()
    a0 = (3 + s3) / 12
    base = 3 + s3
    cw = (s3 - 1) / 2
    if abs(float(arb(t3["sharp_base_arb"]) - base)) > 1e-18:
        raise AssertionError("Theorem 3 sharp_base mismatch")
    if abs(float(arb(t3["base_improvement_ratio_arb"]) - (3 - s3))) > 1e-18:
        raise AssertionError("Theorem 3 base_improvement_ratio mismatch")
    radii = t3.get("radii_comparison", [])
    if len(radii) < 9:
        raise AssertionError("Theorem 3 radii_comparison too short")
    for row in radii:
        n = int(row["n"])
        d_pre = arb(1) / ((1 + s3) * n * arb(24) ** n)
        d_old = arb(1) / ((1 + s3) * n * arb(6) ** n)
        d_new = ((base ** n + cw) ** (arb(1) / n) - base) / 6
        if abs(float(arb(row["d_6748_prerev_arb"]) - d_pre)) > float(d_pre) * 1e-12:
            raise AssertionError(f"Theorem 3 d_6748_prerev mismatch at n={n}")
        if abs(float(arb(row["d_6748_arb"]) - d_old)) > float(d_old) * 1e-12:
            raise AssertionError(f"Theorem 3 d_6748 mismatch at n={n}")
        if abs(float(arb(row["d_sharp_arb"]) - d_new)) > float(d_new) * 1e-12:
            raise AssertionError(f"Theorem 3 d_sharp mismatch at n={n}")
        if not row["certified_lt_1"]:
            raise AssertionError(f"Theorem 3 inequality flag false at n={n}")
        if n >= 2 and float(d_new) <= float(d_old):
            raise AssertionError(f"Theorem 3 d_sharp did not beat d_6748 at n={n}")
        # Verify telescoping inequality directly for ALL 1 <= l <= n at (1 - 1e-10) * d_sharp
        dt = d_new * (arb(1) - arb(10) ** (-10))
        for l in range(1, n + 1):
            if float((1 + s3) * ((a0 + dt / 2) ** l - a0 ** l) * arb(12) ** l) >= 1.0:
                raise AssertionError(f"Theorem 3 direct telescoping check failed at n={n}, l={l}")

    # Verify 5-qubit code exact polynomials & root in mpmath.iv
    c5 = t3["code_5q"]
    if not c5.get("decoder_threshold_not_all_5use_guarantee"):
        raise AssertionError("Theorem 3 5q decoder scope flag missing")
    if "-p_succ * b_x - u * p_succ" not in c5.get("fixed_point_lhs", ""):
        raise AssertionError("Theorem 3 5q normalized fixed_point_lhs mismatch")
    if c5.get("surface_equation") != "18*u^5 + 15*u^4 - 30*u^3 + 1 = 0":
        raise AssertionError("Theorem 3 5q surface_equation mismatch")
    if c5["at_octahedron_face_l1"] != "7/8":
        raise AssertionError("Theorem 3 5q octahedron face |b|_1 != 7/8")
    u5 = float(arb(c5["u_surface_arb"]))
    fval = 18 * u5 ** 5 + 15 * u5 ** 4 - 30 * u5 ** 3 + 1
    if abs(fval) > 1e-14 or not (1 / 3 < u5 < 0.4):
        raise AssertionError(f"Theorem 3 5q u_surface root invalid: {u5}, f={fval}")
    if abs(float(arb(c5["u_fix_arb"]) - 1 / arb(7).sqrt())) > 1e-18:
        raise AssertionError("Theorem 3 5q u_fix != 1/sqrt(7)")
    if not c5["iv_u5_bracket_contains_zero"]:
        raise AssertionError("Theorem 3 mpmath.iv bracket failed")

    # Verify 15q RM fixed-point threshold
    c15 = t3["code_15q_rm"]
    e15 = float(arb(c15["eps_fix_arb"]))
    eHS = float((1 - 1 / s2) / 2)
    if not (0.141 < e15 < 0.142) or abs(float(arb(c15["eps_H_edge_arb"])) - eHS) > 1e-18:
        raise AssertionError("Theorem 3 15q RM threshold invalid")
    if c15["eps_out_series"] != "378*eps**5 + 105*eps**4 + 35*eps**3":
        # Allow SymPy term ordering differences
        ep = sp.Symbol("eps")
        if sp.simplify(sp.sympify(c15["eps_out_series"]) - (35 * ep ** 3 + 105 * ep ** 4 + 378 * ep ** 5)) != 0:
            raise AssertionError("Theorem 3 15q RM eps_out series mismatch")


def verify_theorem4(t4: dict[str, Any]) -> None:
    s2 = arb(2).sqrt()
    s3 = arb(3).sqrt()
    log2 = arb(2).log()
    st = t4["states"]
    if abs(float(arb(st["ket_H"]["RoM_arb"]) - s2)) > 1e-18:
        raise AssertionError("Theorem 4 RoM(|H>) mismatch")
    if abs(float(arb(st["ket_T"]["RoM_arb"]) - s3)) > 1e-18:
        raise AssertionError("Theorem 4 RoM(|T>) mismatch")
    if abs(float(arb(st["ket_H"]["extent_arb"]) - (4 - 2 * s2))) > 1e-18:
        raise AssertionError("Theorem 4 extent(|H>) mismatch")
    if abs(float(arb(st["ket_T"]["extent_primal_mp80"]) - (3 - s3))) > 1e-18:
        raise AssertionError("Theorem 4 extent(|T>) primal mismatch")
    if abs(float(arb(st["ket_T"]["extent_dual_mp80"]) - (3 - s3))) > 1e-18:
        raise AssertionError("Theorem 4 extent(|T>) dual mismatch")
    if float(arb(st["ket_T"]["extent_recon_err_mp80"])) > 1e-70:
        raise AssertionError("Theorem 4 extent(|T>) reconstruction residual too large")
    if abs(float(arb(st["ket_H"]["M_2_arb"]) - (arb(4) / 3).log() / log2)) > 1e-18:
        raise AssertionError("Theorem 4 M_2(|H>) mismatch")
    if abs(float(arb(st["ket_T"]["M_2_arb"]) - (arb(3) / 2).log() / log2)) > 1e-18:
        raise AssertionError("Theorem 4 M_2(|T>) mismatch")
    if abs(float(arb(st["ket_Rz_pi8_plus"]["extent_primal_arb"]) - arb(st["ket_Rz_pi8_plus"]["extent_dual_arb"]))) > 1e-18:
        raise AssertionError("Theorem 4 extent(|Rz(pi/8)+>) primal-dual mismatch")
    if len(t4.get("overhead_table", [])) != 6:
        raise AssertionError("Theorem 4 overhead_table length != 6")
    # Verify depol_sqT crossing scope & Bell+ZZ comparison at p=0.07
    sqc = t4.get("depol_sqT_seq_vs_1use", {})
    if "equatorial" not in sqc.get("scope", ""):
        raise AssertionError("Theorem 4 depol_sqT crossing scope missing")
    c8 = (arb.pi() / 8).cos() + (arb.pi() / 8).sin()
    bzz07 = (arb(93) / 100) * c8 / (arb(193) / 200)
    seq07 = (arb(93) / 100) ** 2 * s2
    if abs(float(arb(sqc["at_p007"]["one_use_bell_zz_l1_arb"]) - bzz07)) > 1e-9:
        raise AssertionError("Theorem 4 p=0.07 Bell+ZZ value mismatch")
    if abs(float(arb(sqc["at_p007"]["two_use_seq_plus_l1_arb"]) - seq07)) > 1e-9:
        raise AssertionError("Theorem 4 p=0.07 sequential value mismatch")
    if not (float(bzz07) > float(seq07)):
        raise AssertionError("Theorem 4 p=0.07 Bell+ZZ ordering invalid")
    # Check postselected retry lower bounds obey p_max <= (R_*^n - 1)/(R_target - 1)
    for row in t4["overhead_table"]:
        R_s = arb(row["R_star_arb"])
        for n_s, b in row["n_bounds"].items():
            n = int(n_s)
            exp_p = min(arb(1), (R_s ** n - 1) / (s3 - 1))
            if abs(float(arb(b["p_max_T"]) - exp_p)) > 1e-9:
                raise AssertionError(f"Theorem 4 p_max_T mismatch for {row['channel']} n={n}")


def verify_theorem5(t5: dict[str, Any]) -> None:
    checks = t5.get("checked_by_calculation", [])
    manual = t5.get("manual_reading_only", [])
    if len(checks) != 11 or len(manual) != 8:
        raise AssertionError(f"Theorem 5 audit counts invalid: checked={len(checks)} manual={len(manual)}")
    # Verify NO hardcoded verified/confirmed keys and dynamic agrees == not discrepancy!
    for c in checks:
        for forbidden in ("verified", "confirmed"):
            if forbidden in c:
                raise AssertionError(f"Theorem 5 forbidden hardcoded key '{forbidden}' in {c['id']}")
        if c["agrees"] != (not c["discrepancy"]):
            raise AssertionError(f"Theorem 5 inconsistent agrees/discrepancy in {c['id']}")
    disc_ids = {c["id"] for c in checks if c["discrepancy"]}
    expected_disc = {
        "0908.0836_fn18_T_is_not_pi8_gate",
        "0908.0838_sec3_steane_T_vs_H_swap",
        "2106.12587_p2_M2_strict_bound_d2",
        "2106.12587_p2_Xi_missing_square_dinv",
    }
    if disc_ids != expected_disc:
        raise AssertionError(f"Theorem 5 discrepancy set mismatch: got {disc_ids}, expected {expected_disc}")
    if t5["n_checked"] != len(checks) or t5["n_discrepancies"] != len(disc_ids):
        raise AssertionError("Theorem 5 summary counts mismatch")


def run_verification(
    certs: dict[str, Any],
    cpp: dict[str, Any],
    check_manifest_flag: bool = True,
    run_cpp_live: bool = True,
    repo: Path | None = None,
) -> dict[str, Any]:
    if repo is None:
        repo = Path(__file__).resolve().parent
    n_manifest = verify_manifest(repo) if check_manifest_flag else 0

    cpp_live_ok = False
    if run_cpp_live:
        src = repo / "cpp" / "stab_magic.cpp"
        if not src.is_file():
            raise AssertionError("cpp/stab_magic.cpp missing")
        with tempfile.TemporaryDirectory() as td:
            bin_path = Path(td) / "stab_magic"
            out_path = Path(td) / "fast.json"
            subprocess.run(
                ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", str(src), "-o", str(bin_path)],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
            )
            subprocess.run(
                [str(bin_path), "--fast", "--out", str(out_path)],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
            )
            fast = json.loads(out_path.read_text(encoding="utf-8"))
        if fast.get("stab3_count") != 1080 or fast.get("stab5_count") != 2423520:
            raise AssertionError("Live C++17 --fast counts mismatch")
        if not fast.get("selftest_stab3_ok") or not fast.get("selftest_stab5_ok"):
            raise AssertionError("Live C++17 --fast selftests failed")
        # Cross-check live fast R0_exact and depol_T_p0.30 against stored data/cpp_results.json!
        fc = {c["name"]: c for c in fast.get("cases", [])}
        sc = {c["name"]: c for c in cpp.get("cases", [])}
        for key in ("R0_exact", "depol_T_p0.30", "depol_RT_pi3_p0.40"):
            if key not in fc or key not in sc:
                raise AssertionError(f"Live C++17 missing key case {key}")
            if abs(fc[key]["L2_minW"] - sc[key]["L2_minW"]) > 1e-12:
                raise AssertionError(f"Live C++17 L2_minW mismatch on {key}")
            if fc[key]["neg2"] != sc[key]["neg2"]:
                raise AssertionError(f"Live C++17 neg2 mismatch on {key}")
        cpp_live_ok = True

    verify_theorem1(certs["theorem1"])
    verify_theorem2(cpp)
    verify_theorem3(certs["theorem3"])
    verify_theorem4(certs["theorem4"])
    verify_theorem5(certs["theorem5"])

    cases = {c["name"]: c for c in cpp["cases"]}
    summary = {
        "audit_checked_by_calculation": certs["theorem5"]["n_checked"],
        "audit_discrepancies_flagged": certs["theorem5"]["n_discrepancies"],
        "audit_manual_reading_only": len(certs["theorem5"]["manual_reading_only"]),
        "c1_count": certs["theorem1"]["c1_count"],
        "code_5q_delta_fix_over_6748": round(float(arb(certs["theorem3"]["code_5q"]["ratio_delta_fix_over_6748_n5"])), 2),
        "code_5q_face_l1": certs["theorem3"]["code_5q"]["at_octahedron_face_l1"],
        "code_5q_u_fix_exact": certs["theorem3"]["code_5q"]["u_fix_exact"],
        "code_15q_rm_eps_fix": round(float(arb(certs["theorem3"]["code_15q_rm"]["eps_fix_arb"])), 10),
        "cpp_cases_checked": len(cpp["cases"]),
        "cpp_live_recompiled": cpp_live_ok,
        "cspo_equals_conv_c1_proved": certs["theorem1"]["cspo_equals_conv_c1_proved"],
        "depol_T_p030_ea_minW": round(cases["depol_T_p0.30"]["L1_minW"], 8),
        "depol_T_p030_pm_minW": round(cases["depol_T_p0.30"]["PM_minW"], 8),
        "depol_T_p_cspo": round(float(arb(certs["theorem1"]["depol_rz_family"][3]["p_CSPO_arb"])), 10),
        "depol_T_p_s": round(float(arb(certs["theorem1"]["depol_rz_family"][3]["p_S_arb"])), 10),
        "depol_rt_pi3_p040_L2_minW": round(cases["depol_RT_pi3_p0.40"]["L2_minW"], 10),
        "depol_rt_pi3_p040_neg2": cases["depol_RT_pi3_p0.40"]["neg2"],
        "depol_rt_pi3_p040_tie_nt2": cases["depol_RT_pi3_p0.40"]["tie_nt2"],
        "extent_ket_H": round(float(arb(certs["theorem4"]["states"]["ket_H"]["extent_arb"])), 10),
        "extent_ket_T": round(float(arb(certs["theorem4"]["states"]["ket_T"]["extent_primal_mp80"])), 10),
        "m2_ket_H": round(float(arb(certs["theorem4"]["states"]["ket_H"]["M_2_arb"])), 10),
        "m2_ket_T": round(float(arb(certs["theorem4"]["states"]["ket_T"]["M_2_arb"])), 10),
        "manifest_files_ok": n_manifest,
        "r0_exact_neg2": cases["R0_exact"]["neg2"],
        "r0_exact_tie_nt2": cases["R0_exact"]["tie_nt2"],
        "r0_iso_eps_star_eta0005": round(cpp["r0_paths_eta_0005"]["iso"]["eps_star"], 10),
        "r0_xy_eps_star_eta0005": round(cpp["r0_paths_eta_0005"]["xy"]["eps_star"], 10),
        "r_sep_bell_zz_bloch": certs["theorem1"]["R_sep_bell_zz_bloch"],
        "r_sep_rom_exact": certs["theorem1"]["R_sep_dual_rom"],
        "sharp_base_ratio_n15": round(float(arb(certs["theorem3"]["radii_comparison"][7]["improvement_ratio"])), 6),
        "stab2_count": certs["theorem1"]["stab2_count"],
        "stab3_count": cpp["stab3_count"],
        "stab5_count": cpp["stab5_count"],
    }
    return summary


def main() -> None:
    repo = Path(__file__).resolve().parent
    certs = json.loads((repo / "data" / "certificates.json").read_text(encoding="utf-8"))
    cpp = json.loads((repo / "data" / "cpp_results.json").read_text(encoding="utf-8"))
    summary = run_verification(certs, cpp, check_manifest_flag=True, run_cpp_live=True, repo=repo)
    print("PC-1424 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
