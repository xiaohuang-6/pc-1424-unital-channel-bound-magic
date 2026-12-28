#!/usr/bin/env python3
"""Adversarial tamper test suite (28 tests) for PC-1424.

Verifies that verify.py rejects manifest tampering, corrupted primal/dual certificates,
wrong reference-first dual witness / product sign reversal / R_z domain / robustness max,
forged STAB_3/STAB_5 counts, unphysical channels, missing #6748 attribution, weakened
sharp-radius bounds, altered stabilizer-code thresholds / normalized b_x equations,
corrupted extent/SRE constants, wrong Theorem 4 crossing scope, hardcoded audit
booleans, and missing discrepancies — each with its exact expected error substring.
"""
from __future__ import annotations

import copy
import json
import shutil
import tempfile
from pathlib import Path

import verify as V


def expect_fail(name: str, fn, substr: str) -> None:
    try:
        fn()
    except Exception as exc:
        msg = str(exc)
        if substr not in msg:
            raise AssertionError(f"TAMPER [{name}] wrong error: expected {substr!r}, got {msg!r}")
        return
    raise AssertionError(f"TAMPER [{name}] unexpectedly PASSED (expected {substr!r})")


def main() -> None:
    repo = Path(__file__).resolve().parent
    certs0 = json.loads((repo / "data" / "certificates.json").read_text(encoding="utf-8"))
    cpp0 = json.loads((repo / "data" / "cpp_results.json").read_text(encoding="utf-8"))

    # Helper to copy repo without .git into temp dir for manifest tests
    def make_tmp_repo() -> Path:
        td = Path(tempfile.mkdtemp(prefix="pc1424_tamp_"))
        for p in repo.rglob("*"):
            if ".git" in p.parts or "__pycache__" in p.parts or p.suffix == ".pyc":
                continue
            dst = td / p.relative_to(repo)
            if p.is_dir():
                dst.mkdir(parents=True, exist_ok=True)
            else:
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(p, dst)
        return td

    tests = []

    # 1. Manifest byte/sha256 tamper
    def t01() -> None:
        td = make_tmp_repo()
        try:
            f = td / "README.md"
            f.write_text(f.read_text(encoding="utf-8") + "\n", encoding="utf-8")
            V.verify_manifest(td)
        finally:
            shutil.rmtree(td)
    tests.append(("manifest_readme_modified", t01, "manifest byte mismatch"))

    # 2. Manifest same-length byte flip (sha256 mismatch)
    def t02() -> None:
        td = make_tmp_repo()
        try:
            f = td / "sources.md"
            txt = f.read_text(encoding="utf-8")
            f.write_text("X" + txt[1:], encoding="utf-8")
            V.verify_manifest(td)
        finally:
            shutil.rmtree(td)
    tests.append(("manifest_sha256_flip", t02, "manifest sha256 mismatch"))

    # 3. Manifest missing file
    def t03() -> None:
        td = make_tmp_repo()
        try:
            (td / "log.md").unlink()
            V.verify_manifest(td)
        finally:
            shutil.rmtree(td)
    tests.append(("manifest_missing_file", t03, "manifest file missing"))

    # 4. Manifest unlisted extra file
    def t04() -> None:
        td = make_tmp_repo()
        try:
            (td / "sneaky.txt").write_text("extra", encoding="utf-8")
            V.verify_manifest(td)
        finally:
            shutil.rmtree(td)
    tests.append(("manifest_extra_unlisted", t04, "unlisted files not in manifest.json"))

    # 5. Manifest wrong schema
    def t05() -> None:
        td = make_tmp_repo()
        try:
            mp = td / "manifest.json"
            d = json.loads(mp.read_text(encoding="utf-8"))
            d["problem"] = "PC-999999"
            mp.write_text(json.dumps(d), encoding="utf-8")
            V.verify_manifest(td)
        finally:
            shutil.rmtree(td)
    tests.append(("manifest_wrong_problem", t05, "manifest schema/problem mismatch"))

    # 6. Theorem 1 wrong C_1 count
    def t06() -> None:
        c = copy.deepcopy(certs0["theorem1"])
        c["c1_count"] = 23
        V.verify_theorem1(c)
    tests.append(("t1_c1_count", t06, "group/polytope sizes invalid"))

    # 7. Theorem 1 tampered R_sep matrix
    def t07() -> None:
        c = copy.deepcopy(certs0["theorem1"])
        c["R_sep_exact"][0][0] = "1/3"
        V.verify_theorem1(c)
    tests.append(("t1_r_sep_tampered", t07, "R_sep matrix tampered"))

    # 8. Theorem 1 tampered R_sep RoM
    def t08() -> None:
        c = copy.deepcopy(certs0["theorem1"])
        c["R_sep_primal_rom"] = "6/5"
        V.verify_theorem1(c)
    tests.append(("t1_r_sep_rom", t08, "R_sep RoM != 5/4"))

    # 9. Theorem 1 tampered Bell+ZZ Bloch vector
    def t09() -> None:
        c = copy.deepcopy(certs0["theorem1"])
        c["R_sep_bell_zz_bloch"] = ["1/2", "1/2", "0"]
        V.verify_theorem1(c)
    tests.append(("t1_bell_zz_bloch", t09, "Bell+ZZ Bloch vector tampered"))

    # 10. Theorem 1 wrong depol_T p_CSPO
    def t10() -> None:
        c = copy.deepcopy(certs0["theorem1"])
        c["depol_rz_family"][3]["p_CSPO_arb"] = "0.40"
        V.verify_theorem1(c)
    tests.append(("t1_depol_T_p_cspo", t10, "depol_T p_CSPO mismatch"))

    # 11. Theorem 2 wrong STAB_5 count
    def t11() -> None:
        d = copy.deepcopy(cpp0)
        d["stab5_count"] = 2423519
        V.verify_theorem2(d)
    tests.append(("t2_stab5_count", t11, "STAB_3 / STAB_5 counts mismatch"))

    # 12. Theorem 2 unexpected negative branch on R0_exact
    def t12() -> None:
        d = copy.deepcopy(cpp0)
        for cs in d["cases"]:
            if cs["name"] == "R0_exact":
                cs["neg2"] = 1
        V.verify_theorem2(d)
    tests.append(("t2_r0_neg2", t12, "R0_exact unexpected neg2"))

    # 13. Theorem 2 unphysical non-CP channel
    def t13() -> None:
        d = copy.deepcopy(cpp0)
        d["cases"][0]["min_eig_J"] = -0.05
        V.verify_theorem2(d)
    tests.append(("t2_non_cp_channel", t13, "unphysical non-CP channel"))

    # 14. Theorem 2 monotonicity violation L2 > L1
    def t14() -> None:
        d = copy.deepcopy(cpp0)
        for cs in d["cases"]:
            if cs["name"] == "depol_T_p0.30":
                cs["L2_minW"] = cs["L1_minW"] + 0.05
        V.verify_theorem2(d)
    tests.append(("t2_l2_gt_l1", t14, "monotonicity violated"))

    # 15. Theorem 3 wrong sharp base
    def t15() -> None:
        c = copy.deepcopy(certs0["theorem3"])
        c["sharp_base_arb"] = "6.0"
        V.verify_theorem3(c)
    tests.append(("t3_sharp_base", t15, "sharp_base mismatch"))

    # 16. Theorem 3 corrupted d_sharp at n=5
    def t16() -> None:
        c = copy.deepcopy(certs0["theorem3"])
        for row in c["radii_comparison"]:
            if row["n"] == 5:
                row["d_sharp_arb"] = "1.0e-6"
        V.verify_theorem3(c)
    tests.append(("t3_d_sharp_n5", t16, "d_sharp mismatch at n=5"))

    # 17. Theorem 3 corrupted 5q face |b|_1
    def t17() -> None:
        c = copy.deepcopy(certs0["theorem3"])
        c["code_5q"]["at_octahedron_face_l1"] = "1"
        V.verify_theorem3(c)
    tests.append(("t3_5q_face_l1", t17, "5q octahedron face |b|_1 != 7/8"))

    # 18. Theorem 3 corrupted 15q RM threshold
    def t18() -> None:
        c = copy.deepcopy(certs0["theorem3"])
        c["code_15q_rm"]["eps_fix_arb"] = "0.1465"
        V.verify_theorem3(c)
    tests.append(("t3_15q_eps_fix", t18, "15q RM threshold invalid"))

    # 19. Theorem 4 corrupted extent(|T>)
    def t19() -> None:
        c = copy.deepcopy(certs0["theorem4"])
        c["states"]["ket_T"]["extent_primal_mp80"] = "1.3394829876"
        V.verify_theorem4(c)
    tests.append(("t4_extent_T", t19, "extent(|T>) primal mismatch"))

    # 20. Theorem 4 corrupted M_2(|T>)
    def t20() -> None:
        c = copy.deepcopy(certs0["theorem4"])
        c["states"]["ket_T"]["M_2_arb"] = "0.4150374992"
        V.verify_theorem4(c)
    tests.append(("t4_m2_T", t20, "M_2(|T>) mismatch"))

    # 21. Theorem 5 injected hardcoded 'verified' key
    def t21() -> None:
        c = copy.deepcopy(certs0["theorem5"])
        c["checked_by_calculation"][0]["verified"] = True
        V.verify_theorem5(c)
    tests.append(("t5_hardcoded_verified", t21, "forbidden hardcoded key 'verified'"))

    # 22. Theorem 5 hidden discrepancy (flip agrees/discrepancy)
    def t22() -> None:
        c = copy.deepcopy(certs0["theorem5"])
        for item in c["checked_by_calculation"]:
            if item["id"] == "2106.12587_p2_M2_strict_bound_d2":
                item["agrees"] = True
                item["discrepancy"] = False
        V.verify_theorem5(c)
    tests.append(("t5_hidden_discrepancy", t22, "discrepancy set mismatch"))

    # 23. Theorem 1 reverted wrong dual witness string
    def t23() -> None:
        c = copy.deepcopy(certs0["theorem1"])
        c["dual_witness_pauli"] = "(II + XX - XY + YX + YY - ZZ)/2"
        V.verify_theorem1(c)
    tests.append(("t1_wrong_dual_string", t23, "dual_witness_pauli mismatch"))

    # 24. Theorem 1 reverted R_z strict-gap domain including pi/2
    def t24() -> None:
        c = copy.deepcopy(certs0["theorem1"])
        c["rz_strict_gap_domain"] = "0 < theta <= pi/2"
        V.verify_theorem1(c)
    tests.append(("t1_rz_gap_domain", t24, "rz_strict_gap_domain mismatch"))

    # 25. Theorem 1 missing depol_rt all-theta analytical proof flag
    def t25() -> None:
        c = copy.deepcopy(certs0["theorem1"])
        c["depol_rt_all_theta_2q_proof"]["strict_L2_lt_L1_proved_all_theta"] = False
        V.verify_theorem1(c)
    tests.append(("t1_rt_all_theta_flag", t25, "depol_rt all-theta proof flags invalid"))

    # 26. Theorem 3 stripped #6748 attribution
    def t26() -> None:
        c = copy.deepcopy(certs0["theorem3"])
        c["builds_on_issue_6748"]["commit"] = "00000000"
        V.verify_theorem3(c)
    tests.append(("t3_missing_6748_credit", t26, "missing #6748 attribution"))

    # 27. Theorem 3 reverted unnormalized 5q fixed-point LHS
    def t27() -> None:
        c = copy.deepcopy(certs0["theorem3"])
        c["code_5q"]["fixed_point_lhs"] = "-b_x - u*p_succ"
        V.verify_theorem3(c)
    tests.append(("t3_5q_unnorm_bx", t27, "normalized fixed_point_lhs mismatch"))

    # 28. Theorem 4 stripped equatorial crossing scope
    def t28() -> None:
        c = copy.deepcopy(certs0["theorem4"])
        c["depol_sqT_seq_vs_1use"]["scope"] = "all 1-use strategies"
        V.verify_theorem4(c)
    tests.append(("t4_sqT_crossing_scope", t28, "crossing scope missing"))

    # 29. Theorem 2 violated continuous W - L1*P >= 0 certificate on xy path
    def t29() -> None:
        d = copy.deepcopy(cpp0)
        d["r0_paths_eta_0005"]["xy"]["cert_stab5_n_viol"] = 1
        V.verify_theorem2(d)
    tests.append(("t2_xy_cert_viol", t29, "continuous W-L1*P >= 0 violated"))

    # 30. Theorem 2 missing 1D-path-only disclaimer on iso path
    def t30() -> None:
        d = copy.deepcopy(cpp0)
        d["r0_paths_eta_0005"]["iso"]["is_1d_path_only_not_ball"] = False
        V.verify_theorem2(d)
    tests.append(("t2_iso_not_ball_flag", t30, "missing 1D-path-only flag"))

    for name, fn, substr in tests:
        expect_fail(name, fn, substr)
    print(f"TAMPER_TESTS_REJECTED={len(tests)}/{len(tests)}")


if __name__ == "__main__":
    main()
