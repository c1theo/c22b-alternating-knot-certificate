#!/usr/bin/env python3
"""
Hostile Negative-Control Suite (28 planted-error mutations) for C_22b dual verifiers.
Every single mutation MUST be rejected by BOTH verify_c22b_v1.py (exact Fraction)
AND verify_c22b_v2.py (pure-integer 2^64, fractions banned) through their full
unmodified verification pipelines!
"""

from concurrent.futures import ProcessPoolExecutor
import copy
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import verify_c22b_v1 as v1
import verify_c22b_v2 as v2


def build_mutations(base):
    muts = []

    def add(name, expected_stage_substr, fn):
        c = copy.deepcopy(base)
        fn(c)
        muts.append((name, expected_stage_substr, c))

    # --- Stage 1: Schema & Periodicity (6 controls) ---
    add("NC01_bad_schema", "STAGE1_SCHEMA", lambda c: c.__setitem__("schema", "corrupted_schema"))
    add("NC02_non_coprime_N", "STAGE1_SCHEMA", lambda c: (c.__setitem__("N_num", 46), c.__setitem__("N_den", 2)))
    add("NC03_bad_phi", "STAGE1_SCHEMA", lambda c: c.__setitem__("phi_over_pi", 0))
    add("NC04_N_num_le_N_den", "STAGE1_SCHEMA", lambda c: (c.__setitem__("N_num", 3), c.__setitem__("N_den", 3)))
    add("NC05_truncated_aOut", "STAGE1_SCHEMA", lambda c: c["aOut_nums"].pop())
    add("NC06_nonpos_lam", "STAGE1_SCHEMA", lambda c: c.__setitem__("lam_num", 0))

    # --- Stage 2: Curvature & Length (6 controls) ---
    add("NC07_tighten_target_ub", "STAGE2_LEN", lambda c: (c.__setitem__("target_ub_num", 69619), c.__setitem__("target_ub_den", 10000)))
    add("NC08_inflate_lam_len_breach", "STAGE2_LEN", lambda c: c.__setitem__("lam_num", int(c["lam_num"]) + 50000))
    add("NC09_high_harm_aOut_curv", "STAGE2_CURV", lambda c: c["aOut_nums"].__setitem__(18, c["aOut_nums"][18] + 25000000))
    add("NC10_high_harm_aIn_curv", "STAGE2_CURV", lambda c: c["aIn_nums"].__setitem__(16, c["aIn_nums"][16] + 10000000))
    add("NC11_high_harm_bIn_curv", "STAGE2_CURV", lambda c: c["bIn_nums"].__setitem__(14, c["bIn_nums"][14] + 10000000))
    add("NC12_inflate_R_len_breach", "STAGE2_LEN", lambda c: c.__setitem__("R_num", int(c["R_num"]) + 5000000))

    # --- Stage 4: Body-Body Separation d^2 >= 4 (6 controls) ---
    add("NC13_shrink_lam_body_collision", "STAGE4_BODY", lambda c: c.__setitem__("lam_num", int(c["lam_num"]) - 500000))
    add("NC14_shrink_beff_11_collision", "STAGE4_BODY", lambda c: c.__setitem__("beff_num", int(c["beff_num"]) - 2000000))
    add("NC15_shrink_R_X11_collision", "STAGE4_BODY", lambda c: c.__setitem__("R_num", int(c["R_num"]) - 20000000))
    add("NC16_shrink_aOut1_12_collision", "STAGE4_BODY", lambda c: c["aOut_nums"].__setitem__(1, c["aOut_nums"][1] - 30000000))
    add("NC17_shrink_bOut0_12_collision", "STAGE4_BODY", lambda c: c["bOut_nums"].__setitem__(0, c["bOut_nums"][0] - 30000000))
    add("NC18_shrink_aOut0_11_collision", "STAGE4_BODY", lambda c: c["aOut_nums"].__setitem__(0, c["aOut_nums"][0] - 40000000))

    # --- Stage 5: Unwinding Isotopy & Sheared-Height Monotonicity (4 controls) ---
    add("NC19_bad_c_shear_high", "STAGE5_ISOTOPY", lambda c: (c.__setitem__("c_shear_num", 1), c.__setitem__("c_shear_den", 1)))
    add("NC20_bad_c_shear_zero", "STAGE5_ISOTOPY", lambda c: (c.__setitem__("c_shear_num", 0), c.__setitem__("c_shear_den", 1)))
    add("NC21_neg_c_shear", "STAGE5_ISOTOPY", lambda c: (c.__setitem__("c_shear_num", -1), c.__setitem__("c_shear_den", 2)))
    add("NC22_flip_winding_sign", "STAGE", lambda c: (
        c.__setitem__("bOut_nums", [-x for x in c["bOut_nums"]]),
        c.__setitem__("bIn_nums", [-x for x in c["bIn_nums"]]),
    ))

    # --- Stage 6: 28-Piece C^{1,1} Cap Closure (6 controls) ---
    add("NC23_cap_rf_le_1", "STAGE6_CAP", lambda c: (c.__setitem__("cap_rf_num", 1), c.__setitem__("cap_rf_den", 1)))
    add("NC24_cap_rturn_le_1", "STAGE6_CAP", lambda c: (c.__setitem__("cap_rturn_num", 99), c.__setitem__("cap_rturn_den", 100)))
    add("NC25_cap_len_ub_too_tight", "STAGE6_LEN", lambda c: (c.__setitem__("target_cap_len_ub_num", 70), c.__setitem__("target_cap_len_ub_den", 1)))
    add("NC26_cap_z_offset_too_small", "STAGE6_CAP", lambda c: (c.__setitem__("cap_z_offset_num", 3), c.__setitem__("cap_z_offset_den", 2)))
    add("NC27_cap_bow_too_small_cc_collision", "STAGE6_CC", lambda c: (c.__setitem__("cap_bow_sin_num", 3), c.__setitem__("cap_bow_sin_den", 5)))
    add("NC28_cap_rf_huge_top_fillet_collision", "STAGE6_CC", lambda c: (
        c.__setitem__("cap_rf_num", 10),
        c.__setitem__("cap_rf_den", 1),
        c.__setitem__("target_cap_len_ub_num", 500),
    ))

    return muts


def _run_one(item):
    name, exp_sub, cert = item
    # Run V2 first (faster), then V1! Both MUST reject!
    err2 = None
    try:
        v2.verify_v2_certificate(cert, run_positive_control=False)
    except Exception as exc:
        err2 = str(exc)
    if err2 is None:
        return (name, False, "V2 unexpectedly PASSED!")
    if exp_sub not in err2:
        return (name, False, f"V2 wrong stage: expected {exp_sub}, got {err2}")

    err1 = None
    try:
        v1.verify_v1_certificate(cert, run_positive_control=False)
    except Exception as exc:
        err1 = str(exc)
    if err1 is None:
        return (name, False, "V1 unexpectedly PASSED!")
    if exp_sub not in err1:
        return (name, False, f"V1 wrong stage: expected {exp_sub}, got {err1}")
    return (name, True, f"V1={err1.split(']')[0]}] V2={err2.split(']')[0]}]")


def main():
    t0 = time.monotonic()
    with open(os.path.join(ROOT, "c22b_certificate.json"), "r", encoding="utf-8") as f:
        base = json.load(f)
    muts = build_mutations(base)
    passed = 0
    failed = []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for name, ok, info in ex.map(_run_one, muts):
            status = "REJECTED_OK" if ok else "FAIL"
            print(f"  [{status}] {name}: {info}", flush=True)
            if ok:
                passed += 1
            else:
                failed.append((name, info))
    elapsed = time.monotonic() - t0
    if failed:
        raise SystemExit(f"NEGATIVE_CONTROLS_FAIL: {len(failed)} failures: {failed}")
    print(f"NEGATIVE_CONTROLS_PASS: {passed}/{len(muts)} hostile mutations rejected by BOTH V1 and V2 ({elapsed:.1f}s)")


if __name__ == "__main__":
    main()
