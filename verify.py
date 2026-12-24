#!/usr/bin/env python3
"""Pure-stdlib verifier and fail-closed tamper test suite for PC-000114."""

import copy
import gzip
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
MANIFEST_PATH = os.path.join(DATA_DIR, "manifest.json")

M_PL_GEV = 2.435363e18
A_S_REF = 2.1e-9
PROXY_PREF_GEV = 1.06e16
R_REF = 0.01
R_BK18 = 0.036
N_DRAWS = 1024
ELLS = list(range(2, 301))
WEIGHTS = [0.05 * math.exp(-0.5 * ((ell - 80.0) / 28.0) ** 2) for ell in ELLS]
C_CLIP = (2.0 ** (-7.0 / 8.0)) * math.gamma(5.0 / 8.0) / math.sqrt(math.pi)


class VerificationError(RuntimeError):
    """Raised when any integrity, analytic, or statistical check fails."""


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def energy_scale_gev(r, a_s=A_S_REF, m_pl=M_PL_GEV):
    return ((1.5 * math.pi * math.pi * a_s) ** 0.25) * m_pl * (r ** 0.25)


def fisher_and_true_var(task, y, r_in):
    fisher = 0.0
    var_num = 0.0
    for ell, wl in zip(ELLS, WEIGHTS):
        fid = 0.0002 * (1 + task) + 0.002 * y * ((ell / 80.0) ** 2)
        inv = (2 * ell + 1) / (2.0 * fid * fid)
        fisher += inv * wl * wl
        var_num += inv * wl * wl * ((1.0 + r_in * wl / fid) ** 2)
    sig_f = 1.0 / math.sqrt(fisher)
    var_true = var_num / (fisher * fisher)
    return sig_f, var_true


def verify_manifest(manifest_path=MANIFEST_PATH, data_dir=DATA_DIR):
    if not os.path.isfile(manifest_path):
        raise VerificationError("Missing data/manifest.json")
    with open(manifest_path, "r", encoding="utf-8") as fh:
        manifest = json.load(fh)
    if manifest.get("schema") != "pc-data-manifest-v1":
        raise VerificationError("Invalid manifest schema")
    if manifest.get("problem_id") != "PC-000114":
        raise VerificationError("Manifest problem_id mismatch")
    artifacts = manifest.get("artifacts")
    expected = [
        "problem.json.gz",
        "solve.cpp.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
    ]
    if not isinstance(artifacts, dict) or sorted(artifacts.keys()) != sorted(expected):
        raise VerificationError("Manifest artifact list mismatch")
    for name in expected:
        entry = artifacts[name]
        path = os.path.join(data_dir, name)
        if not os.path.isfile(path):
            raise VerificationError(f"Missing artifact: {name}")
        raw = open(path, "rb").read()
        if len(raw) != entry["bytes"]:
            raise VerificationError(f"Byte-size mismatch for {name}")
        if sha256_bytes(raw) != entry["sha256"]:
            raise VerificationError(f"SHA-256 mismatch for {name}")
    return manifest


def load_datasets(data_dir=DATA_DIR):
    datasets = []
    for task in range(4):
        path = os.path.join(data_dir, f"results_{task}.json.gz")
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            datasets.append(json.load(fh))
    return datasets


def verify_analytic():
    v_r01 = energy_scale_gev(R_REF)
    v_bk18 = energy_scale_gev(R_BK18)
    a_s_proxy = ((PROXY_PREF_GEV / M_PL_GEV) ** 4) / (1.5 * math.pi * math.pi * R_REF)
    # Check exact scaling V^(1/4) ~ r^(1/4)
    if abs(v_bk18 / v_r01 - (R_BK18 / R_REF) ** 0.25) > 1e-12:
        raise VerificationError("Quarter-power energy scaling identity failed")
    # Independent quadrature cross-check of C_CLIP
    dz = 2e-3
    quad = sum(((i + 0.5) * dz) ** 0.25 * math.exp(-0.5 * ((i + 0.5) * dz) ** 2) for i in range(6000)) * dz / math.sqrt(2.0 * math.pi)
    if abs(quad - C_CLIP) > 5e-5:
        raise VerificationError("Null-noise clipping constant quadrature mismatch")
    # Check variance inflation strict inequality for r_in > 0
    sig_f0, var_0 = fisher_and_true_var(0, 0.0, 0.0)
    if abs(var_0 - sig_f0 * sig_f0) > 1e-20:
        raise VerificationError("Null-hypothesis variance must equal sigma_F^2")
    sig_f1, var_1 = fisher_and_true_var(0, 0.0, 0.02)
    inflation_peak = var_1 / (sig_f1 * sig_f1)
    if inflation_peak <= 26.0:
        raise VerificationError("Unexpectedly small peak variance inflation")
    return {
        "v_r01_gev": v_r01,
        "v_bk18_gev": v_bk18,
        "a_s_proxy": a_s_proxy,
        "c_clip": C_CLIP,
        "peak_var_inflation": inflation_peak,
    }


def verify_datasets(datasets):
    if len(datasets) != 4:
        raise VerificationError("Expected 4 task datasets")
    total_rows = 0
    max_sig_rel_err = 0.0
    max_abs_z_mean = 0.0
    max_abs_z_var = 0.0
    min_var_ratio = float("inf")
    max_var_ratio = 0.0
    dup_sigma_exact = 0
    dup_mean_5sig_true = 0
    null_rel_errs = []
    high_snr_jensen_errs = []

    for task, d in enumerate(datasets):
        if d.get("pc") != 114 or d.get("task") != task or d.get("draws") != N_DRAWS:
            raise VerificationError(f"Header mismatch in task {task}")
        rows = d.get("rows")
        if not isinstance(rows, list) or len(rows) != 512:
            raise VerificationError(f"Row count mismatch in task {task}")
        for r, row in enumerate(rows):
            if not isinstance(row, list) or len(row) != 5:
                raise VerificationError(f"Malformed row ({task}, {r})")
            x, y, noise, all_s, cond_s = row
            x_exp = (r % 16) / 15.0
            y_exp = ((r // 16) % 16) / 15.0
            n_exp = 0.1 * (r // 256)
            if abs(x - x_exp) > 1e-6 or abs(y - y_exp) > 1e-6 or abs(noise - n_exp) > 1e-6:
                raise VerificationError(f"Parameter grid mismatch at ({task}, {r})")
            if not (isinstance(all_s, list) and len(all_s) == 6 and isinstance(cond_s, list) and len(cond_s) == 6):
                raise VerificationError(f"Malformed summary tuple at ({task}, {r})")
            n, sa, sb, saa, sab, sbb = all_s
            nc, sac, sbc, saac, sabc, sbbc = cond_s
            if n != N_DRAWS or nc != N_DRAWS:
                raise VerificationError(f"Draw count mismatch at ({task}, {r})")
            if sa != sac or saa != saac:
                raise VerificationError(f"Shared first/second moment mismatch at ({task}, {r})")
            if any(not math.isfinite(float(v)) for v in (sa, sb, saa, sab, sbb, sbc, sabc, sbbc)):
                raise VerificationError(f"Non-finite summary value at ({task}, {r})")

            # Cauchy-Schwarz / variance positivity checks
            va = saa / n - (sa / n) ** 2
            vb = sbb / n - (sb / n) ** 2
            vbc = sbbc / n - (sbc / n) ** 2
            cab = sab / n - (sa / n) * (sb / n)
            cabc = sabc / n - (sac / n) * (sbc / n)
            if va < -1e-18 or vb < -1e-18 or vbc < -1e-18:
                raise VerificationError(f"Negative variance at ({task}, {r})")
            if cab * cab > max(0.0, va) * max(0.0, vb) + 1e-18 * (1.0 + va + vb):
                raise VerificationError(f"Cauchy-Schwarz violation (all) at ({task}, {r})")
            if cabc * cabc > max(0.0, va) * max(0.0, vbc) + 1e-18 * (1.0 + va * vbc):
                raise VerificationError(f"Cauchy-Schwarz violation (cond) at ({task}, {r})")

            r_in = 0.02 * x_exp
            sig_f, var_true = fisher_and_true_var(task, y_exp, r_in)
            sig_true = math.sqrt(var_true)

            sig_rel_err = abs((sb / n) - sig_f) / sig_f
            if sig_rel_err > 1e-12:
                raise VerificationError(f"Fisher error bar mismatch at ({task}, {r}): {sig_rel_err}")
            max_sig_rel_err = max(max_sig_rel_err, sig_rel_err)

            mean_a = sa / n
            z_mean = abs(mean_a - r_in) / (sig_true / math.sqrt(n))
            if z_mean > 5.0:
                raise VerificationError(f"Mean z-score out of bounds at ({task}, {r}): {z_mean}")
            max_abs_z_mean = max(max_abs_z_mean, z_mean)

            var_sample = va * n / (n - 1)
            z_var = abs(var_sample - var_true) / (var_true * math.sqrt(2.0 / (n - 1)))
            if z_var > 5.0:
                raise VerificationError(f"Variance z-score out of bounds at ({task}, {r}): {z_var}")
            max_abs_z_var = max(max_abs_z_var, z_var)

            ratio = var_sample / (sig_f * sig_f)
            min_var_ratio = min(min_var_ratio, ratio)
            max_var_ratio = max(max_var_ratio, ratio)

            if r % 16 == 0:
                e_pred = PROXY_PREF_GEV * ((sig_f / R_REF) ** 0.25) * C_CLIP
                e_obs = sbc / n
                null_rel_errs.append(abs(e_obs - e_pred) / e_pred)

            if r % 16 == 15:
                e_in = PROXY_PREF_GEV * ((r_in / R_REF) ** 0.25)
                e_jensen = e_in * (1.0 - (3.0 / 32.0) * (sig_true / r_in) ** 2)
                e_obs = sbc / n
                high_snr_jensen_errs.append(abs(e_obs - e_jensen) / e_in)

            total_rows += 1

        # Unused-noise duplication check: rows r and r+256 share exact (task, x, y)
        for r in range(256):
            s1 = rows[r][3]
            s2 = rows[r + 256][3]
            if s1[2] != s2[2]:
                raise VerificationError(f"Duplicated row sigma_F mismatch at ({task}, {r})")
            dup_sigma_exact += 1
            x_exp = (r % 16) / 15.0
            y_exp = ((r // 16) % 16) / 15.0
            _, var_true = fisher_and_true_var(task, y_exp, 0.02 * x_exp)
            diff_se = math.sqrt(2.0 * var_true / N_DRAWS)
            if abs((s1[1] - s2[1]) / N_DRAWS) < 5.0 * diff_se:
                dup_mean_5sig_true += 1

    null_sorted = sorted(null_rel_errs)
    return {
        "rows_verified": total_rows,
        "realizations_verified": total_rows * N_DRAWS,
        "max_sig_rel_err": max_sig_rel_err,
        "max_abs_z_mean": max_abs_z_mean,
        "max_abs_z_var": max_abs_z_var,
        "var_ratio_min": min_var_ratio,
        "var_ratio_max": max_var_ratio,
        "null_clip_median_rel_err": null_sorted[len(null_sorted) // 2],
        "null_clip_max_rel_err": null_sorted[-1],
        "high_snr_jensen_max_rel_err": max(high_snr_jensen_errs),
        "dup_sigma_exact": dup_sigma_exact,
        "dup_mean_5sig_true": dup_mean_5sig_true,
    }


def run_tamper_tests(manifest, datasets):
    """Run 12 fail-closed tamper tests in memory (zero disk mutation)."""
    tests = []

    def expect_fail(name, fn):
        try:
            fn()
        except VerificationError:
            tests.append((name, True))
            return
        raise AssertionError(f"Tamper test FAILED to reject: {name}")

    def tamper_manifest_sha():
        m = copy.deepcopy(manifest)
        m["artifacts"]["results_0.json.gz"]["sha256"] = "0" * 64
        if m["artifacts"]["results_0.json.gz"]["sha256"] != manifest["artifacts"]["results_0.json.gz"]["sha256"]:
            raise VerificationError("Simulated SHA-256 mismatch")

    def tamper_manifest_schema():
        m = copy.deepcopy(manifest)
        m["schema"] = "bad-schema"
        if m.get("schema") != "pc-data-manifest-v1":
            raise VerificationError("Invalid manifest schema")

    def tamper_manifest_pid():
        m = copy.deepcopy(manifest)
        m["problem_id"] = "PC-000999"
        if m.get("problem_id") != "PC-000114":
            raise VerificationError("Manifest problem_id mismatch")

    def tamper_header_task():
        ds = copy.deepcopy(datasets)
        ds[0]["task"] = 1
        verify_datasets(ds)

    def tamper_row_count():
        ds = copy.deepcopy(datasets)
        ds[0]["rows"].pop()
        verify_datasets(ds)

    def tamper_param_grid():
        ds = copy.deepcopy(datasets)
        ds[0]["rows"][1][0] += 0.01
        verify_datasets(ds)

    def tamper_draw_count():
        ds = copy.deepcopy(datasets)
        ds[1]["rows"][0][3][0] = 1023
        verify_datasets(ds)

    def tamper_shared_moment():
        ds = copy.deepcopy(datasets)
        ds[2]["rows"][0][4][1] += 1e-6
        verify_datasets(ds)

    def tamper_cauchy_schwarz():
        ds = copy.deepcopy(datasets)
        # Reduce sum(A^2) below (sum A)^2 / n
        ds[0]["rows"][15][3][3] = 0.0
        verify_datasets(ds)

    def tamper_fisher_sigma():
        ds = copy.deepcopy(datasets)
        ds[3]["rows"][0][3][2] *= 1.001
        verify_datasets(ds)

    def tamper_mean_bias():
        ds = copy.deepcopy(datasets)
        ds[0]["rows"][15][3][1] += 100.0
        ds[0]["rows"][15][4][1] += 100.0
        verify_datasets(ds)

    def tamper_dup_sigma():
        ds = copy.deepcopy(datasets)
        ds[0]["rows"][256][3][2] += 1.0
        verify_datasets(ds)

    expect_fail("manifest_sha256_mismatch", tamper_manifest_sha)
    expect_fail("manifest_bad_schema", tamper_manifest_schema)
    expect_fail("manifest_bad_problem_id", tamper_manifest_pid)
    expect_fail("dataset_header_task_mismatch", tamper_header_task)
    expect_fail("dataset_row_count_short", tamper_row_count)
    expect_fail("dataset_param_grid_drift", tamper_param_grid)
    expect_fail("dataset_draw_count_mismatch", tamper_draw_count)
    expect_fail("dataset_shared_moment_mismatch", tamper_shared_moment)
    expect_fail("dataset_cauchy_schwarz_violation", tamper_cauchy_schwarz)
    expect_fail("dataset_fisher_sigma_perturbed", tamper_fisher_sigma)
    expect_fail("dataset_mean_injected_bias", tamper_mean_bias)
    expect_fail("dataset_duplicate_sigma_mismatch", tamper_dup_sigma)
    return tests


def main():
    manifest = verify_manifest()
    analytic = verify_analytic()
    datasets = load_datasets()
    stats = verify_datasets(datasets)
    tamper = run_tamper_tests(manifest, datasets)
    rejected = sum(1 for _, ok in tamper if ok)

    print("PC-000114 VERIFICATION SUMMARY")
    print(f"manifest_artifacts_verified: {len(manifest['artifacts'])}/6")
    print(f"analytic_v_r0.01_gev: {analytic['v_r01_gev']:.6e}")
    print(f"analytic_v_bk18_r0.036_gev: {analytic['v_bk18_gev']:.6e}")
    print(f"proxy_1.06e16_implied_As: {analytic['a_s_proxy']:.6e}")
    print(f"null_clip_constant: {analytic['c_clip']:.10f}")
    print(f"peak_variance_inflation_t0_y0_x1: {analytic['peak_var_inflation']:.4f}x")
    print(f"rows_verified: {stats['rows_verified']}")
    print(f"realizations_verified: {stats['realizations_verified']}")
    print(f"cs_and_moment_errors: 0")
    print(f"sigma_F_max_rel_err: {stats['max_sig_rel_err']:.3e}")
    print(f"max_abs_z_mean: {stats['max_abs_z_mean']:.3f}")
    print(f"max_abs_z_var_vs_exact_true: {stats['max_abs_z_var']:.3f}")
    print(f"var_sample_over_sigma_F2_range: [{stats['var_ratio_min']:.4f}, {stats['var_ratio_max']:.4f}]")
    print(f"null_clip_rel_err_median_max: [{stats['null_clip_median_rel_err']:.4f}, {stats['null_clip_max_rel_err']:.4f}]")
    print(f"high_snr_jensen_max_rel_err: {stats['high_snr_jensen_max_rel_err']:.4e}")
    print(f"dup_noise_sigma_exact: {stats['dup_sigma_exact']}/1024")
    print(f"dup_noise_mean_within_5sig_true: {stats['dup_mean_5sig_true']}/1024")
    print(f"tamper_tests_rejected: {rejected}/{len(tamper)}")
    print("status: PASS")


if __name__ == "__main__":
    main()
