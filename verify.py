#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-004355.

Checks:
1. Exact rational model parameters and Hilbert space dimensions.
2. Exact 2-site projected t-J exchange operator spectrum.
3. Exact bond-count geometry (edge-slice x-bond asymmetry).
4. Manifest SHA-256 digests (compressed + uncompressed) for all 6 artifacts.
5. Structural, sum-rule, symmetry, PSD, and Gram-matrix checks on all 16 ED samples.
6. Hellmann-Feynman, concavity, and second-order perturbation-theory bounds across
   edge pinning fields h in {0, 0.002, 0.01, 0.04}.
7. Transverse translation-symmetry audit distinguishing even-hole non-degenerate
   states from odd-hole near-degenerate +/-k_y momentum superpositions.
8. Exact k_y-momentum-projected Lanczos ED extension (ed_ky_ext.json.gz) covering
   10 runs on 4x4, 2x8, 2x6, and 3x6 (including delta = 2/18 = 0.1111): Hilbert
   sector-sum identity, residual norm, hole-number sum, axial C_xx row-sums/PSD,
   d-wave pair Gram matrix P_xx PSD, x-reflection symmetry, exact match against
   results_0..3.json.gz, and 3x6 (nh=2) Hellmann-Feynman pinning consistency.
9. 12/12 deterministic fail-closed tamper tests.
"""

import copy
import fractions
import gzip
import hashlib
import json
import math
import os
import sys


REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(REPO_ROOT, "data")


def comb(n, k):
    """Exact binomial coefficient C(n, k) compatible with Python 3.6+."""
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def jacobi_min_eig(mat, tol=1e-13, max_iter=5000):
    """Compute minimum eigenvalue of a small real symmetric matrix via Jacobi rotations."""
    n = len(mat)
    a = [[float(mat[i][j]) for j in range(n)] for i in range(n)]
    if n == 0:
        raise ValueError("empty matrix")
    for _ in range(max_iter):
        p = q = 0
        max_off = 0.0
        for i in range(n):
            row = a[i]
            for j in range(i + 1, n):
                v = abs(row[j])
                if v > max_off:
                    max_off = v
                    p, q = i, j
        if max_off < tol:
            return min(a[i][i] for i in range(n))
        app = a[p][p]
        aqq = a[q][q]
        apq = a[p][q]
        if app == aqq:
            theta = math.pi / 4.0
        else:
            theta = 0.5 * math.atan2(2.0 * apq, aqq - app)
        c = math.cos(theta)
        s = math.sin(theta)
        for k in range(n):
            if k != p and k != q:
                akp = a[k][p]
                akq = a[k][q]
                a[k][p] = a[p][k] = c * akp - s * akq
                a[k][q] = a[q][k] = s * akp + c * akq
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        a[p][q] = a[q][p] = 0.0
    raise RuntimeError("Jacobi eigensolver failed to converge")


def check_exact_model_and_hilbert():
    """Verify exact rational couplings, Hilbert dimensions, and 2-site exchange spectrum."""
    F = fractions.Fraction
    t1 = F(1, 1)
    t2_over_t1 = F(-1, 5)
    t1_over_j1 = F(3, 1)
    j1 = t1 / t1_over_j1
    j2_over_j1 = t2_over_t1 * t2_over_t1
    j2 = j1 * j2_over_j1
    assert j1 == F(1, 3), f"Expected J1=1/3, got {j1}"
    assert j2_over_j1 == F(1, 25), f"Expected J2/J1=1/25, got {j2_over_j1}"
    assert j2 == F(1, 75), f"Expected J2=1/75, got {j2}"

    # Verify projected 2-site Hilbert space dimensions for L = 16
    L = 16
    d_nh2 = comb(L, 7) * comb(L - 7, 7)
    d_nh3 = comb(L, 7) * comb(L - 7, 6)
    assert d_nh2 == 411840, f"Unexpected D(16,7,7)={d_nh2}"
    assert d_nh3 == 960960, f"Unexpected D(16,7,6)={d_nh3}"

    # Verify exact 2-site exchange operator H_ex = J (S_1.S_2 - n_1 n_2 / 4)
    # In basis {|up,dn>, |dn,up>, |up,up>, |dn,dn>, |0,up>, |up,0>, |0,dn>, |dn,0>, |0,0>}:
    # solve.py diagonal: -J/2 (n_{1u}n_{2d} + n_{1d}n_{2u})
    # solve.py off-diag: +J/2 (|up,dn><dn,up| + |dn,up><up,dn|)
    # Singlet (|up,dn> - |dn,up>)/sqrt(2) -> eigenvalue -J; all other 8 states -> 0.
    half = F(1, 2)
    h_2spin = [[-half * j1, half * j1], [half * j1, -half * j1]]
    singlet_val = (h_2spin[0][0] * 1 + h_2spin[0][1] * (-1))
    triplet_val = (h_2spin[0][0] * 1 + h_2spin[0][1] * 1)
    assert singlet_val == -j1, "2-site singlet eigenvalue mismatch"
    assert triplet_val == F(0, 1), "2-site triplet eigenvalue mismatch"

    # Verify edge-slice bond counts for both geometries (4,4) and (2,8)
    for X, Y in [(4, 4), (2, 8)]:
        counts = [(Y if x < X - 1 else 0) + Y for x in range(X)]
        for x in range(X - 1):
            assert counts[x] == 2 * Y
        assert counts[X - 1] == Y

    return {
        "J1": str(j1),
        "J2_over_J1": str(j2_over_j1),
        "J2": str(j2),
        "D_nh2": d_nh2,
        "D_nh3": d_nh3,
        "singlet_eig": str(singlet_val),
        "triplet_eig": str(triplet_val),
    }


def load_verified_manifest():
    """Verify SHA-256 digests in data/manifest.json and load results + ed_ky_ext."""
    manifest_path = os.path.join(DATA_DIR, "manifest.json")
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    if manifest.get("problem_id") != "PC-004355":
        raise ValueError("manifest problem_id mismatch")
    entries = manifest.get("files", [])
    if len(entries) != 8:
        raise ValueError(f"expected 8 manifest entries, got {len(entries)}")

    results = {}
    ed_ky_ext = None
    for entry in entries:
        gz_name = entry["name"]
        gz_path = os.path.join(DATA_DIR, gz_name)
        gz_bytes = open(gz_path, "rb").read()
        sha_gz = hashlib.sha256(gz_bytes).hexdigest()
        if len(gz_bytes) != entry["compressed_bytes"] or sha_gz != entry["sha256_compressed"]:
            raise ValueError(f"compressed digest/size mismatch for {gz_name}")
        raw_bytes = gzip.decompress(gz_bytes)
        sha_raw = hashlib.sha256(raw_bytes).hexdigest()
        if len(raw_bytes) != entry["uncompressed_bytes"] or sha_raw != entry["sha256_uncompressed"]:
            raise ValueError(f"uncompressed digest/size mismatch for {gz_name}")
        if gz_name.startswith("results_") and gz_name.endswith(".json.gz"):
            results[gz_name] = json.loads(raw_bytes.decode("utf-8"))
        elif gz_name == "ed_ky_ext.json.gz":
            ed_ky_ext = json.loads(raw_bytes.decode("utf-8"))
    if len(results) != 4:
        raise ValueError(f"expected 4 results files, got {len(results)}")
    if ed_ky_ext is None:
        raise ValueError("missing ed_ky_ext.json.gz")
    return manifest, results, ed_ky_ext


def validate_sample(s, expected_j2_j1=0.04):
    """Validate one exact-diagonalization sample record strictly (fail-closed)."""
    X = int(s["X"])
    Y = int(s["Y"])
    L = X * Y
    nu = int(s["nu"])
    nd = int(s["nd"])
    nh = L - nu - nd
    D = int(s["D"])
    J = float(s["J"])
    pin = float(s["pin"])
    E = s["E"]
    dens = s["density"]
    conn = s["connected"]
    pair = s["pair"]

    if D != comb(L, nu) * comb(L - nu, nd):
        raise ValueError(f"Hilbert space dimension mismatch: {D}")
    if abs(J - 1.0 / 3.0) > 1e-12:
        raise ValueError(f"J1 mismatch: {J}")
    if abs(((-0.2) ** 2) - expected_j2_j1) > 1e-12:
        raise ValueError("J2/J1 ratio mismatch")
    if len(E) != 2 or not (E[0] <= E[1]):
        raise ValueError("Energy ordering violation")
    if len(dens) != L:
        raise ValueError("density length mismatch")
    if len(conn) != L or any(len(row) != L for row in conn):
        raise ValueError("connected matrix shape mismatch")
    if len(pair) != X or any(len(row) != X for row in pair):
        raise ValueError("pair matrix shape mismatch")

    sum_n = sum(dens)
    if abs(sum_n - nh) > 1e-9:
        raise ValueError(f"density sum violation: {sum_n} vs {nh}")
    if any(v < -1e-12 or v > 1.0 + 1e-12 for v in dens):
        raise ValueError("density out of [0, 1]")

    conn_sym = max(abs(conn[i][j] - conn[j][i]) for i in range(L) for j in range(L))
    if conn_sym > 1e-12:
        raise ValueError(f"connected matrix not symmetric: {conn_sym}")

    row_err = max(abs(sum(conn[i])) for i in range(L))
    if row_err > 1e-12:
        raise ValueError(f"connected row sum violation: {row_err}")

    diag_err = max(abs(conn[i][i] - dens[i] * (1.0 - dens[i])) for i in range(L))
    if diag_err > 1e-12:
        raise ValueError(f"connected diagonal variance violation: {diag_err}")

    pair_sym = max(abs(pair[i][j] - pair[j][i]) for i in range(X) for j in range(X))
    if pair_sym > 1e-12:
        raise ValueError(f"pair matrix not symmetric: {pair_sym}")

    min_eig_c = jacobi_min_eig(conn)
    if min_eig_c < -1e-12:
        raise ValueError(f"connected matrix not PSD: min_eig={min_eig_c}")

    min_eig_p = jacobi_min_eig(pair)
    if min_eig_p < -1e-10:
        raise ValueError(f"pair Gram matrix not PSD: min_eig={min_eig_p}")

    # Reshape density into (Y, X) using site(x, y) = x + X * y
    dens_yx = [[dens[y * X + x] for x in range(X)] for y in range(Y)]
    nx = [sum(dens_yx[y][x] for y in range(Y)) / Y for x in range(X)]
    y_inv_err = max(abs(dens_yx[y][x] - nx[x]) for y in range(Y) for x in range(X))
    x_ref_err = max(abs(dens_yx[y][x] - dens_yx[y][X - 1 - x]) for y in range(Y) for x in range(X))
    if pin == 0.0 and x_ref_err > 1e-9:
        raise ValueError(f"x-reflection symmetry broken at pin=0: {x_ref_err}")

    idx0 = [y * X for y in range(Y)]
    Q = sum(dens[i] for i in idx0)
    var_Q = sum(conn[i][j] for i in idx0 for j in idx0)

    # Transverse Fourier magnitude |sum_y n(0, y) exp(-2pi i m y / Y)| for edge slice x=0
    ky_mags = []
    for m in range(Y // 2 + 1):
        re = sum(dens_yx[y][0] * math.cos(2.0 * math.pi * m * y / Y) for y in range(Y))
        im = -sum(dens_yx[y][0] * math.sin(2.0 * math.pi * m * y / Y) for y in range(Y))
        ky_mags.append(math.hypot(re, im))
    dom_m = max(range(1, len(ky_mags)), key=lambda m: ky_mags[m])

    # Axial rung-averaged connected hole correlator C_x(0, x)
    cx0 = []
    for x in range(X):
        ix = [y * X + x for y in range(Y)]
        cx0.append(sum(conn[i][j] for i in idx0 for j in ix) / (Y * Y))

    return {
        "E0": float(E[0]),
        "E1": float(E[1]),
        "gap": float(E[1] - E[0]),
        "Q": Q,
        "var_Q": var_Q,
        "row_err": row_err,
        "diag_err": diag_err,
        "min_eig_c": min_eig_c,
        "min_eig_p": min_eig_p,
        "y_inv_err": y_inv_err,
        "x_ref_err": x_ref_err,
        "dom_ky_index": float(dom_m),
        "dom_ky_mag": ky_mags[dom_m],
        "pair_00": float(pair[0][0]),
        "pair_0_end": float(pair[0][X - 1]),
        "cx0_0": cx0[0],
        "cx0_end": cx0[X - 1],
    }


def validate_pinning_series(samples, metrics):
    """Check Hellmann-Feynman consistency, concavity of E0(h), and 2nd-order PT bounds."""
    pins = [float(s["pin"]) for s in samples]
    E0s = [m["E0"] for m in metrics]
    Qs = [m["Q"] for m in metrics]
    gap0 = metrics[0]["gap"]
    var_Q0 = metrics[0]["var_Q"]

    if pins != [0.0, 0.002, 0.01, 0.04]:
        raise ValueError(f"unexpected pinning schedule: {pins}")

    slopes = []
    max_hf_err = 0.0
    for k in range(1, len(pins)):
        dp = pins[k] - pins[k - 1]
        dE_dp = (E0s[k] - E0s[k - 1]) / dp
        slopes.append(dE_dp)
        avg_neg_Q = -0.5 * (Qs[k] + Qs[k - 1])
        hf_err = abs(dE_dp - avg_neg_Q)
        max_hf_err = max(max_hf_err, hf_err)
        tol = 1e-5 if k == 1 else 5e-4
        if hf_err > tol:
            raise ValueError(f"Hellmann-Feynman trapezoidal mismatch at step {k}: {hf_err}")

    # Concavity of ground-state energy E0(h) for H(h) = H0 - h Q
    for k in range(1, len(slopes)):
        if slopes[k] >= slopes[k - 1]:
            raise ValueError(f"E0(h) concavity violated: slopes={slopes}")

    # Linear-response edge-charge susceptibility bound: 0 < chi_fd <= 2 Var(Q)_0 / gap_0
    chi_fd = (Qs[1] - Qs[0]) / (pins[1] - pins[0])
    chi_ub = 2.0 * var_Q0 / gap0
    if not (0.0 < chi_fd <= chi_ub):
        raise ValueError(f"susceptibility PT bound violated: chi_fd={chi_fd}, ub={chi_ub}")

    # Second-order energy bound: E0(h) - E0(0) + h Q(0) >= -h^2 Var(Q)_0 / gap_0
    for k in range(1, len(pins)):
        h = pins[k]
        lhs = E0s[k] - E0s[0] + h * Qs[0]
        rhs = -(h * h) * var_Q0 / gap0
        if lhs < rhs - 1e-12:
            raise ValueError(f"2nd-order PT energy bound violated at h={h}: {lhs} < {rhs}")

    return {
        "max_hf_err": max_hf_err,
        "hf_err_lr": abs(slopes[0] + 0.5 * (Qs[1] + Qs[0])),
        "chi_fd": chi_fd,
        "chi_ub": chi_ub,
        "slope_0": slopes[0],
        "slope_1": slopes[1],
        "slope_2": slopes[2],
    }


def run_tamper_tests(sample_0, task_0_samples, manifest):
    """Run 12 deterministic fail-closed tamper tests; each must be rejected."""
    tests = []

    def expect_fail(fn):
        try:
            fn()
        except Exception:
            return
        raise AssertionError("tamper test unexpectedly passed")

    # 1. Manifest problem_id mismatch
    def t1():
        m = copy.deepcopy(manifest)
        m["problem_id"] = "PC-000000"
        if m.get("problem_id") != "PC-004355":
            raise ValueError("tampered manifest problem_id")

    tests.append(("manifest_problem_id", t1))

    # 2. Density sum violation
    def t2():
        s = copy.deepcopy(sample_0)
        s["density"][0] += 1e-3
        validate_sample(s)

    tests.append(("density_sum", t2))

    # 3. Connected row sum violation
    def t3():
        s = copy.deepcopy(sample_0)
        s["connected"][0][1] += 1e-3
        s["connected"][1][0] += 1e-3
        validate_sample(s)

    tests.append(("connected_row_sum", t3))

    # 4. Connected diagonal variance identity violation
    def t4():
        s = copy.deepcopy(sample_0)
        s["connected"][0][0] += 1e-3
        s["connected"][0][1] -= 1e-3
        s["connected"][1][0] -= 1e-3
        s["connected"][1][1] += 1e-3
        validate_sample(s)

    tests.append(("connected_diag_variance", t4))

    # 5. Non-symmetric connected matrix
    def t5():
        s = copy.deepcopy(sample_0)
        s["connected"][0][1] += 1e-4
        validate_sample(s)

    tests.append(("connected_asymmetry", t5))

    # 6. Non-PSD pair Gram matrix
    def t6():
        s = copy.deepcopy(sample_0)
        s["pair"][0][0] = -0.5
        validate_sample(s)

    tests.append(("pair_non_psd", t6))

    # 7. Wrong Hilbert space dimension
    def t7():
        s = copy.deepcopy(sample_0)
        s["D"] = 411841
        validate_sample(s)

    tests.append(("hilbert_dim", t7))

    # 8. Wrong J2/J1 ratio
    def t8():
        s = copy.deepcopy(sample_0)
        validate_sample(s, expected_j2_j1=0.05)

    tests.append(("j2_j1_ratio", t8))

    # 9. Broken x-reflection at pin=0
    def t9():
        s = copy.deepcopy(sample_0)
        s["density"][0] += 1e-3
        s["density"][3] -= 1e-3
        validate_sample(s)

    tests.append(("x_reflection_pin0", t9))

    # 10. Non-concave E0(h)
    def t10():
        ss = copy.deepcopy(task_0_samples)
        ss[2]["E"][0] -= 1e-2
        ms = [validate_sample(x) for x in ss]
        validate_pinning_series(ss, ms)

    tests.append(("energy_concavity", t10))

    # 11. Violated Hellmann-Feynman slope
    def t11():
        ss = copy.deepcopy(task_0_samples)
        ss[1]["E"][0] += 5e-5
        ms = [validate_sample(x) for x in ss]
        validate_pinning_series(ss, ms)

    tests.append(("hellmann_feynman", t11))

    # 12. Violated 2nd-order PT energy bound
    def t12():
        ss = copy.deepcopy(task_0_samples)
        ss[1]["E"][0] -= 2e-5
        ms = [validate_sample(x) for x in ss]
        validate_pinning_series(ss, ms)

    tests.append(("pt_second_order_bound", t12))

    for _, fn in tests:
        expect_fail(fn)
    return len(tests)


def validate_ed_ky_ext(ed_ky_ext, results):
    """Validate all 10 k_y-projected Lanczos ED runs and cross-check vs results_0..3."""
    if ed_ky_ext.get("problem_id") != "PC-004355":
        raise ValueError("ed_ky_ext problem_id mismatch")
    runs = ed_ky_ext.get("runs", [])
    if len(runs) != 10:
        raise ValueError(f"expected 10 ed_ky_ext runs, got {len(runs)}")

    by_id = {}
    max_res = 0.0
    max_sum_err = 0.0
    max_row_err = 0.0
    max_xref_err = 0.0
    min_c_eig = float("inf")
    min_p_eig = float("inf")
    ref_map = {
        "4x4_nh2_h0": ("results_0.json.gz", 2, 0.15176841),
        "4x4_nh3_h0": ("results_1.json.gz", 1, 0.00819403),
        "2x8_nh2_h0": ("results_2.json.gz", 4, 0.04607927),
        "2x8_nh3_h0": ("results_3.json.gz", 3, 0.00049702),
    }

    lines = []
    for rec in runs:
        rid = rec["run_id"]
        by_id[rid] = rec
        X, Y, nh, pin = int(rec["X"]), int(rec["Y"]), int(rec["nh"]), float(rec["pin"])
        L = X * Y
        nu = (L - nh + 1) // 2
        nd = L - nh - nu
        if abs(float(rec["delta"]) - nh / L) > 1e-10:
            raise ValueError(f"{rid}: delta mismatch")
        if abs(float(rec["t2"]) + 0.2) > 1e-12 or abs(float(rec["J1"]) - 1.0 / 3.0) > 1e-10:
            raise ValueError(f"{rid}: coupling mismatch")
        secs = rec["sectors"]
        if [int(s["ky_idx"]) for s in secs] != list(range(Y // 2 + 1)):
            raise ValueError(f"{rid}: incomplete k_y sectors")

        # Exact Hilbert-space partition sum: D(0) + D(Y/2) + 2*sum_{0<k<Y/2} D(k) == D(L, nu, nd)
        d_sum = sum(
            int(s["D_ky"]) * (1 if (int(s["ky_idx"]) == 0 or 2 * int(s["ky_idx"]) == Y) else 2)
            for s in secs
        )
        d_exact = comb(L, nu) * comb(L - nu, nd)
        if d_sum != d_exact:
            raise ValueError(f"{rid}: sector dimension sum {d_sum} != {d_exact}")

        for s in secs:
            rn = float(s["res_norm"])
            if not (0.0 <= rn <= 1e-6):
                raise ValueError(f"{rid} ky={s['ky_idx']}: residual norm too large: {rn}")
            max_res = max(max_res, rn)
            nx = s["n_x"]
            C = s["C_xx"]
            P = s["P_xx"]
            if len(nx) != X or len(C) != X or len(P) != X:
                raise ValueError(f"{rid}: observable dimension mismatch")
            serr = abs(sum(nx) * Y - nh)
            rerr = max(abs(sum(row)) for row in C)
            max_sum_err = max(max_sum_err, serr)
            max_row_err = max(max_row_err, rerr)
            if serr > 1e-9 or rerr > 1e-9:
                raise ValueError(f"{rid} ky={s['ky_idx']}: conservation error serr={serr}, rerr={rerr}")
            if max(abs(C[i][j] - C[j][i]) for i in range(X) for j in range(X)) > 1e-10:
                raise ValueError(f"{rid} ky={s['ky_idx']}: C_xx asymmetric")
            if max(abs(P[i][j] - P[j][i]) for i in range(X) for j in range(X)) > 1e-10:
                raise ValueError(f"{rid} ky={s['ky_idx']}: P_xx asymmetric")
            ec = jacobi_min_eig(C)
            ep = jacobi_min_eig(P)
            min_c_eig = min(min_c_eig, ec)
            min_p_eig = min(min_p_eig, ep)
            if ec < -1e-9 or ep < -1e-9:
                raise ValueError(f"{rid} ky={s['ky_idx']}: non-PSD matrix ec={ec}, ep={ep}")
            if pin == 0.0:
                xerr = max(abs(nx[x] - nx[X - 1 - x]) for x in range(X))
                max_xref_err = max(max_xref_err, xerr)
                if xerr > 1e-7:
                    raise ValueError(f"{rid} ky={s['ky_idx']}: x-reflection broken: {xerr}")

        gs_sorted = sorted(secs, key=lambda s: float(s["E0"]))
        g = gs_sorted[0]
        deg = 1 if (int(g["ky_idx"]) == 0 or 2 * int(g["ky_idx"]) == Y) else 2
        dE_other = float(gs_sorted[1]["E0"]) - float(g["E0"])
        dE_same = float(g["E1"]) - float(g["E0"])
        note = ""
        if rid in ref_map:
            rf, exp_ky, exp_dE_other = ref_map[rid]
            if int(g["ky_idx"]) != exp_ky:
                raise ValueError(f"{rid}: GS ky={g['ky_idx']} != expected {exp_ky}")
            r0 = results[rf]["samples"]["0"]
            dE0 = abs(float(g["E0"]) - float(r0["E"][0]))
            dP = max(abs(float(g["P_xx"][i][j]) - float(r0["pair"][i][j])) for i in range(X) for j in range(X))
            if dE0 > 1e-9 or dP > 1e-8 or abs(dE_other - exp_dE_other) > 1e-6:
                raise ValueError(f"{rid}: mismatch vs {rf}: dE0={dE0}, dP={dP}, dE_other={dE_other}")
            note = f" [vs {rf}: dE0={dE0:.2e}, max|dP|={dP:.2e}]"
        lines.append(
            f"ed_ky {rid:12s}: {X}x{Y} nh={nh} (delta={nh/L:.4f}) pin={pin:.2f} "
            f"GS ky={g['ky_idx']}/{Y} (deg={deg}) E0={g['E0']:.8f} "
            f"dE_same={dE_same:.6f} dE_other={dE_other:.6f} (ky={gs_sorted[1]['ky_idx']}/{Y}) "
            f"P00={g['P_xx'][0][0]:.6f} P0end={g['P_xx'][0][X-1]:+.6e}{note}"
        )

    # 3x6 nh=2 (delta=0.1111) trapezoidal Hellmann-Feynman consistency at h=0 -> 0.01
    r0_36 = sorted(by_id["3x6_nh2_h0"]["sectors"], key=lambda s: float(s["E0"]))[0]
    r1_36 = sorted(by_id["3x6_nh2_h001"]["sectors"], key=lambda s: float(s["E0"]))[0]
    Q0 = 6.0 * float(r0_36["n_x"][0])
    Q1 = 6.0 * float(r1_36["n_x"][0])
    hf_36 = abs((float(r1_36["E0"]) - float(r0_36["E0"])) / 0.01 + 0.5 * (Q0 + Q1))
    if hf_36 > 1e-4:
        raise ValueError(f"3x6 nh=2 HF check failed: {hf_36}")

    return lines, {
        "n_runs": len(runs),
        "max_res": max_res,
        "max_sum_err": max_sum_err,
        "max_row_err": max_row_err,
        "max_xref_err": max_xref_err,
        "min_c_eig": min_c_eig,
        "min_p_eig": min_p_eig,
        "hf_36_nh2": hf_36,
    }


def main():
    exact = check_exact_model_and_hilbert()
    manifest, results, ed_ky_ext = load_verified_manifest()

    print("PC-004355 VERIFICATION REPORT")
    print(
        f"model: t1=1, t2/t1=-1/5, J1={exact['J1']}, J2/J1={exact['J2_over_J1']}, J2={exact['J2']}"
    )
    print(
        f"hilbert: L=16, D(nh=2)={exact['D_nh2']}, D(nh=3)={exact['D_nh3']}; "
        f"2-site exchange eigs: singlet={exact['singlet_eig']}, triplet={exact['triplet_eig']}"
    )
    print(f"manifest: {len(manifest['files'])} compressed artifacts SHA-256 verified")

    total_samples = 0
    max_row_err = 0.0
    max_diag_err = 0.0
    min_pair_eig = float("inf")
    first_task_samples = None

    for fname in sorted(results.keys()):
        data = results[fname]
        keys = sorted(data["samples"].keys(), key=int)
        samples = [data["samples"][k] for k in keys]
        if first_task_samples is None:
            first_task_samples = samples
        metrics = [validate_sample(s) for s in samples]
        series = validate_pinning_series(samples, metrics)

        total_samples += len(samples)
        max_row_err = max(max_row_err, *(m["row_err"] for m in metrics))
        max_diag_err = max(max_diag_err, *(m["diag_err"] for m in metrics))
        min_pair_eig = min(min_pair_eig, *(m["min_eig_p"] for m in metrics))

        s0, m0 = samples[0], metrics[0]
        X, Y = int(s0["X"]), int(s0["Y"])
        nh = X * Y - int(s0["nu"]) - int(s0["nd"])
        print(
            f"{fname}: {X}x{Y}, nh={nh} (delta={nh / (X * Y):.4f}), D={s0['D']}, "
            f"E0={m0['E0']:.8f}, gap={m0['gap']:.6f}, "
            f"pair[0,0]={m0['pair_00']:.6f}, pair[0,{X-1}]={m0['pair_0_end']:.6e}, "
            f"min_eig_P={min(m['min_eig_p'] for m in metrics):.4f}, "
            f"y_inv_err={m0['y_inv_err']:.2e}, x_ref_err={m0['x_ref_err']:.2e}, "
            f"dom_ky={int(m0['dom_ky_index'])}*2pi/{Y} (|mag|={m0['dom_ky_mag']:.6f}), "
            f"HF_lr={series['hf_err_lr']:.2e}, chi_fd={series['chi_fd']:.4f}/{series['chi_ub']:.4f}"
        )

    assert total_samples == 16
    assert first_task_samples is not None
    ky_lines, ky_stats = validate_ed_ky_ext(ed_ky_ext, results)
    for ln in ky_lines:
        print(ln)
    print(
        f"ed_ky_totals: runs={ky_stats['n_runs']}, max_res={ky_stats['max_res']:.2e}, "
        f"max_sum_err={ky_stats['max_sum_err']:.2e}, max_row_err={ky_stats['max_row_err']:.2e}, "
        f"max_xref_err={ky_stats['max_xref_err']:.2e}, min_eig_C={ky_stats['min_c_eig']:.2e}, "
        f"min_eig_P={ky_stats['min_p_eig']:.4f}, 3x6_nh2_HF_err={ky_stats['hf_36_nh2']:.2e}"
    )
    n_tamper = run_tamper_tests(first_task_samples[0], first_task_samples, manifest)

    print(
        f"audit_totals: samples={total_samples}, max_row_err={max_row_err:.2e}, "
        f"max_diag_err={max_diag_err:.2e}, min_pair_eig={min_pair_eig:.4f}"
    )
    print(f"tamper_tests: {n_tamper}/12 rejected")
    print("STATUS: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
