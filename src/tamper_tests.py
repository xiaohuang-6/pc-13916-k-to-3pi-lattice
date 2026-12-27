#!/usr/bin/env python3
"""20 adversarial tamper tests for PC-013916 verification artifacts.

Copies repo artifacts into a temporary directory, injects one targeted corruption
per test, and asserts that the deterministic validator rejects EVERY tampered copy.
Uses Python stdlib only so it runs deterministically in <0.5s anywhere.
"""
import hashlib
import json
import os
import shutil
import sys
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def validate_repo(root):
    """Strict self-contained consistency check of all PC-013916 artifacts."""
    with open(os.path.join(root, "data", "isospin_dalitz_results.json")) as f:
        iso = json.load(f)
    with open(os.path.join(root, "data", "arb_certifications.json")) as f:
        arb = json.load(f)
    with open(os.path.join(root, "data", "faddeev_ll_results.json")) as f:
        fad = json.load(f)
    with open(os.path.join(root, "data", "errata_ledger.json")) as f:
        err = json.load(f)
    with open(os.path.join(root, "manifest.json")) as f:
        man = json.load(f)

    # 1. Neutral R orthogonality
    assert iso["bases_and_appendix_C"]["neutral_R_orthogonal"] is True, "neutral R orthogonal failed"
    # 2. |1,1>^(3) norm^2 == 16 witness
    assert iso["bases_and_appendix_C"]["eq410_e11_3_published_norm_sq"] == 16, "eq410 norm^2 != 16"
    # 3. G^[I] recoupling matches 2003.10974 Table 1
    assert iso["recoupling_and_nreft_matching"]["c_J_IIp_matches_2003_10974"] is True, "G^[I] match failed"
    # 4. Devlin-Dickey / HRS I=2 linear ratio == -sqrt(6)
    assert iso["devlin_dickey_hrs_cp_mapping"]["HRS_I2_lin_ratio_Kplus_over_KS"] == "-sqrt(6)", "I=2 linear sum rule failed"
    # 5. HRS quadratic doublet exactness + 2401.14293 L1532 non-OPE erratum check
    assert iso["devlin_dickey_hrs_cp_mapping"]["hrs_2101_10246_quadratic_doublet_verified"]["eq335_redundancy_diff"] == "0", "quadratic doublet check failed"
    assert iso["lo_chpt_3pi_scattering"]["M3_000_p0m_erratum_2401_L1532"]["difference"] == "+(P^2 - M^2)", "2401 L1532 erratum check failed"
    assert iso["recoupling_and_nreft_matching"]["X_n2_full_tree_eq_0"] is True, "X_n2 full J=1,2,3 tree check failed"
    # 6. tau_I O(eps) sign check (-2 a_I eps / pi beats +2 a_I eps / pi)
    assert float(arb["chew_mandelstam_and_tau"]["tau_a0_eps1e-8_rel_err_minus_2api"]) < 1e-10, "tau -2api error too large"
    assert float(arb["chew_mandelstam_and_tau"]["tau_a0_eps1e-8_rel_err_plus_2api"]) > 1e-9, "tau +2api not separated"
    # 7. Eq. (3.7) 2-loop exchange log coeff == -2/3
    assert abs(float(arb["two_loop_threshold_S"]["twoloop_exchange_log_coeff"]) - (-2.0 / 3.0)) < 1e-14, "2-loop coeff mismatch"
    # 8. Luscher Madelung c0 benchmark
    assert abs(float(arb["moving_frame_and_luscher_zeta"]["c0_luscher_madelung"]) - (-8.913632917585151)) < 1e-12, "c0 mismatch"
    # 9. LO ChPT 3pi0 threshold T0^chi == -9/8
    assert iso["lo_chpt_3pi_scattering"]["T0_chi_from_2401_LO_table"] == "-9/8", "LO T0^chi mismatch"
    # 10. C++ Faddeev matching residuals
    for row in fad["H_running"]:
        assert row["resid_Tp"] < 1e-8 and row["resid_T0"] < 1e-8, f"H_running resid too large at Lambda={row['Lambda']}"
    # 11. C++ contour-mu invariance
    assert fad["convergence"]["max_contour_mu_diff_06_10_14"] < 5e-3, "contour mu diff too large"
    # 12. C++ shell vs unprojected matrix
    assert fad["convergence"]["shell_vs_unprojected_rq_diff"] < 1e-10, "shell vs full diff too large"
    # 13. C++ LL cutoff independence (12, 13.5, 15), exact root residuals on ALL runs, and neutral-charged I=1 identity
    assert fad["LL_sensitivity_max_rel_spread"]["cutoff_12_13p5_15"] < 0.08, "LL cutoff spread too large"
    for rname, rval in fad["LL_results"].items():
        assert rval["res1"] < 1e-6 and rval["res3"] < 1e-6, f"root residual too large in {rname}"
        assert rval["eig_res1"] < 1e-5 and rval["eig_res3"] < 1e-5, f"eigenvector residual too large in {rname}"
    ln1 = complex(*fad["LL_results"]["Lam15_baseline"]["Ln1"])
    lpm0 = complex(*fad["LL_results"]["Lam15_baseline"]["Lpm0_1"])
    assert abs(ln1 + lpm0) < 1e-10, "L_n1 + L_pm0_1 != 0"
    # Verify C++ Ewald zeta matches 80-digit Arb benchmark to < 1e-7 across all 7 moving-frame cases
    for idx_z, (cv, av) in enumerate(zip(fad["ewald_zeta_benchmark"]["values"], arb["moving_frame_and_luscher_zeta"]["zeta_benchmark"])):
        assert abs(cv - float(av["Z00_d"])) < 1e-7, f"C++ vs Arb zeta mismatch at case {idx_z}"
    # 14. Dalitz-center pure-I=1 ratios (|Xc0/Xn0| == 2, |X000_0/Xpm0_0| == 3) and neutral J=3 (I=3) checks
    dcc = fad["dalitz_center_checks"]
    assert abs(dcc["abs_Xc0_over_Xn0"] - 2.0) < 1e-10, "Xc0/Xn0 center ratio != 2"
    assert abs(dcc["abs_X000_0_over_Xpm0_0"] - 3.0) < 1e-10, "X000/Xpm0 center ratio != 3"
    assert abs(dcc["neutral_J3_combo_rel_err"]) < 1e-10, "neutral J=3 exact combo (X000_2+3*Xpm0_2) != 15/sqrt(10)"
    assert abs(dcc["abs_L000_3_over_Lpm0_3_Lam15_5_5"] - 2.0) < 0.05, "neutral J=3 |L000_3/Lpm0_3| at (5,5) != ~2"
    assert abs(dcc["abs_L000_3_over_Lpm0_3_Lam15_s0"] - 2.0) < 0.05, "neutral J=3 |L000_3/Lpm0_3| at s0 != ~2"
    for rname, rval in fad["LL_results"].items():
        l000_3 = complex(*rval["L000_3"])
        lpm0_3 = complex(*rval["Lpm0_3"])
        tol = 0.20 if rname == "Lam15_aI_0p7_1p3" else 0.05
        assert abs(abs(l000_3 / lpm0_3) - 2.0) < tol, f"neutral J=3 |L000_3/Lpm0_3| off in {rname}"
    # 15. Appendix C (E9) large-L (<1% at L=60) and small-a2 relativistic LO (<0.2%) + rest-frame d=000 (<1% at L=30)
    e9 = fad["appendix_C_E9_checks"]
    r_phys_60 = [r for r in e9["J3_d001_physical_a2"] if abs(r["L"] - 60.0) < 1e-9][0]
    assert abs(r_phys_60["ratio_dP_to_nr_exact"] - 1.0) < 0.005, "E9 L=60 physical ratio != 1"
    for r in e9["J3_d001_small_a2_rel_test"]:
        assert abs(r["ratio_dP_to_rel_LO"] - 1.0) < 0.002, f"E9 relativistic LO mismatch at L={r['L']}"
    r_000_30 = [r for r in e9["J3_d000_physical_a2"] if abs(r["L"] - 30.0) < 1e-9][0]
    assert abs(r_000_30["ratio_dP_to_nr_exact"] - 1.0) < 0.01, "E9 d=000 L=30 ratio != 1"
    # 16. E17 J=2 off-center check (<1e-4 at m12^2=m23^2=5)
    assert fad["e17_J2_off_center_check"]["rel_to_Xc2"] < 1e-4, "E17 J=2 relative size too large"
    # 17. Errata ledger completeness (including published_impact on all 18 entries)
    assert err["count"] == len(err["errata"]) and err["count"] >= 18, "errata ledger incomplete"
    assert all("published_impact" in e and len(e["published_impact"]) > 0 for e in err["errata"]), "errata impact missing"
    # 18. Manifest SHA-256 integrity
    for rel, expected_sha in man["files"].items():
        fp = os.path.join(root, rel)
        assert os.path.isfile(fp), f"missing manifest file: {rel}"
        h = hashlib.sha256()
        with open(fp, "rb") as f:
            for chunk in iter(lambda: f.read(65536), b""):
                h.update(chunk)
        assert h.hexdigest() == expected_sha, f"SHA-256 mismatch on {rel}"


def mutate_json(path, fn):
    with open(path) as f:
        obj = json.load(f)
    fn(obj)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)


def run_tamper_suite():
    validate_repo(REPO)

    tests = [
        ("T01_neutral_R_orthogonality", "data/isospin_dalitz_results.json", lambda d: d["bases_and_appendix_C"].__setitem__("neutral_R_orthogonal", False)),
        ("T02_eq410_norm_sq", "data/isospin_dalitz_results.json", lambda d: d["bases_and_appendix_C"].__setitem__("eq410_e11_3_published_norm_sq", 1)),
        ("T03_G_recoupling_match", "data/isospin_dalitz_results.json", lambda d: d["recoupling_and_nreft_matching"].__setitem__("c_J_IIp_matches_2003_10974", False)),
        ("T04_DD_I2_linear_sum_rule", "data/isospin_dalitz_results.json", lambda d: d["devlin_dickey_hrs_cp_mapping"].__setitem__("HRS_I2_lin_ratio_Kplus_over_KS", "-2*sqrt(2)")),
        ("T05_2401_L1532_nonOPE_erratum", "data/isospin_dalitz_results.json", lambda d: d["lo_chpt_3pi_scattering"]["M3_000_p0m_erratum_2401_L1532"].__setitem__("difference", "0")),
        ("T06_tau_Oeps_sign", "data/arb_certifications.json", lambda d: d["chew_mandelstam_and_tau"].__setitem__("tau_a0_eps1e-8_rel_err_minus_2api", "1e-4")),
        ("T07_twoloop_exchange_coeff", "data/arb_certifications.json", lambda d: d["two_loop_threshold_S"].__setitem__("twoloop_exchange_log_coeff", "-0.333333333333333")),
        ("T08_luscher_madelung_c0", "data/arb_certifications.json", lambda d: d["moving_frame_and_luscher_zeta"].__setitem__("c0_luscher_madelung", "-8.913631917585151")),
        ("T09_LO_ChPT_T0_chi", "data/isospin_dalitz_results.json", lambda d: d["lo_chpt_3pi_scattering"].__setitem__("T0_chi_from_2401_LO_table", "-9/4")),
        ("T10_H_running_residual", "data/faddeev_ll_results.json", lambda d: d["H_running"][0].__setitem__("resid_Tp", 1e-2)),
        ("T11_contour_mu_invariance", "data/faddeev_ll_results.json", lambda d: d["convergence"].__setitem__("max_contour_mu_diff_06_10_14", 1e-2)),
        ("T12_shell_vs_unprojected", "data/faddeev_ll_results.json", lambda d: d["convergence"].__setitem__("shell_vs_unprojected_rq_diff", 1e-2)),
        ("T13_LL_cutoff_spread", "data/faddeev_ll_results.json", lambda d: d["LL_sensitivity_max_rel_spread"].__setitem__("cutoff_12_13p5_15", 0.5)),
        ("T14_LL_spurious_root_residual", "data/faddeev_ll_results.json", lambda d: d["LL_results"]["Lam15_Tchi_p4_p4"].__setitem__("res1", 0.011)),
        ("T15_dalitz_center_ratio", "data/faddeev_ll_results.json", lambda d: d["dalitz_center_checks"].__setitem__("abs_Xc0_over_Xn0", 2.1)),
        ("T16_E9_factor_of_3_ratio", "data/faddeev_ll_results.json", lambda d: d["appendix_C_E9_checks"]["J3_d001_physical_a2"][-1].__setitem__("ratio_dP_to_nr_exact", 0.333)),
        ("T17_errata_ledger_dropped", "data/errata_ledger.json", lambda d: d["errata"].pop()),
        ("T18_manifest_sha_tamper", "proof.md", None),
        ("T19_neutral_J3_combo_1_over_sqrt5", "data/faddeev_ll_results.json", lambda d: d["dalitz_center_checks"].__setitem__("neutral_J3_combo_rel_err", 0.28)),
        ("T20_neutral_J3_Lpm0_3_1_over_sqrt5", "data/faddeev_ll_results.json", lambda d: d["LL_results"]["Lam15_baseline"].__setitem__("Lpm0_3", [131.316833709, -8.34354699056])),
    ]

    rejected = 0
    for name, rel, fn in tests:
        with tempfile.TemporaryDirectory() as td:
            for sub in ["data", "proof.md", "manifest.json"]:
                src = os.path.join(REPO, sub)
                dst = os.path.join(td, sub)
                if os.path.isdir(src):
                    shutil.copytree(src, dst)
                elif os.path.isfile(src):
                    shutil.copy2(src, dst)
            with open(os.path.join(REPO, "manifest.json")) as f:
                man = json.load(f)
            for mf in man["files"]:
                src = os.path.join(REPO, mf)
                dst = os.path.join(td, mf)
                if os.path.isfile(src) and not os.path.exists(dst):
                    os.makedirs(os.path.dirname(dst), exist_ok=True)
                    shutil.copy2(src, dst)
            target = os.path.join(td, rel)
            if fn is not None:
                mutate_json(target, fn)
            else:
                with open(target, "a") as f:
                    f.write("\nTAMPER\n")
            try:
                validate_repo(td)
                print(f"FAIL (NOT REJECTED): {name}")
                sys.exit(1)
            except AssertionError as e:
                rejected += 1
                print(f"REJECTED {name}: {e}")
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")
    if rejected != len(tests):
        sys.exit(1)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--validate-only":
        validate_repo(REPO)
        print("VALIDATE_ONLY_OK")
    else:
        run_tamper_suite()
