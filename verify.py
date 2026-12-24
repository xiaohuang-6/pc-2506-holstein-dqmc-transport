#!/usr/bin/env python3
"""Pure Python 3 stdlib verifier for PC-2506 Holstein DQMC submission."""

import gzip
import hashlib
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")


def fail(msg):
    print("FAIL: " + msg, file=sys.stderr)
    sys.exit(1)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def free_fermion_benchmark(L, beta, mu=-0.5, t=1.0):
    """Independent analytical finite-lattice free-fermion observables."""
    n_free = 0.0
    g0_half = 0.0
    lam_half = 0.0
    two_pi_over_L = 2.0 * math.pi / L
    N = L * L
    for ky in range(L):
        cky = math.cos(two_pi_over_L * ky)
        for kx in range(L):
            pkx = two_pi_over_L * kx
            ek = -2.0 * t * (math.cos(pkx) + cky) - mu
            vkx = 2.0 * t * math.sin(pkx)
            f = 1.0 / (math.exp(beta * ek) + 1.0)
            n_free += 2.0 * f
            ch = math.cosh(0.5 * beta * ek)
            g0_half += 0.5 / ch
            lam_half += 2.0 * (vkx * vkx) / (4.0 * ch * ch)
    return (
        n_free / N,
        g0_half / N,
        (beta * beta / math.pi) * (lam_half / N),
    )


def main():
    # 1. Verify manifest checksums (compressed and decompressed)
    manifest_path = os.path.join(DATA_DIR, "manifest.json")
    if not os.path.isfile(manifest_path):
        fail("Missing data/manifest.json")
    with open(manifest_path, "r") as f:
        manifest = json.load(f)

    expected_files = ["problem.json.gz", "solve.cpp.gz"] + [
        "results_{}.json.gz".format(i) for i in range(8)
    ]
    if sorted(manifest.get("files", {}).keys()) != sorted(expected_files):
        fail("Manifest file list mismatch")

    for fn in expected_files:
        entry = manifest["files"][fn]
        path = os.path.join(DATA_DIR, fn)
        if not os.path.isfile(path):
            fail("Missing data file: {}".format(fn))
        raw_gz = open(path, "rb").read()
        if len(raw_gz) != entry["gz_bytes"]:
            fail("gz_bytes mismatch for {}".format(fn))
        if sha256_bytes(raw_gz) != entry["gz_sha256"]:
            fail("gz_sha256 mismatch for {}".format(fn))
        raw_dec = gzip.decompress(raw_gz)
        if len(raw_dec) != entry["raw_bytes"]:
            fail("raw_bytes mismatch for {}".format(fn))
        if sha256_bytes(raw_dec) != entry["raw_sha256"]:
            fail("raw_sha256 mismatch for {}".format(fn))
    print("[PASS] manifest.json: {} gzipped artifacts verified (gz + raw SHA-256)".format(len(expected_files)))

    # 2. Load and validate all 8 shards
    rows = []
    expected_lambdas = [0.0, 0.15, 0.30, 0.45, 0.60, 0.80, 1.00, 1.25]
    expected_L = {6, 8}
    expected_w0 = {0.5, 1.0}
    expected_beta = {1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0}

    for task_id, lam in enumerate(expected_lambdas):
        fn = "results_{}.json.gz".format(task_id)
        data = json.loads(gzip.decompress(open(os.path.join(DATA_DIR, fn), "rb").read()).decode("utf-8"))
        if data.get("problem") != "PC-002506":
            fail("Wrong problem ID in {}".format(fn))
        if data.get("task_id") != task_id:
            fail("Wrong task_id in {}".format(fn))
        if abs(data.get("lambda_shard", -999) - lam) > 1e-12:
            fail("Wrong lambda_shard in {}".format(fn))
        if data.get("smoke_test") is not False:
            fail("smoke_test must be False in {}".format(fn))
        res = data.get("results", [])
        if len(res) != 28:
            fail("Expected 28 rows in {}, got {}".format(fn, len(res)))
        seen = set()
        for r in res:
            key = (r["L"], r["omega0"], r["beta"])
            if key in seen:
                fail("Duplicate grid point {} in {}".format(key, fn))
            seen.add(key)
            if r["L"] not in expected_L or r["omega0"] not in expected_w0 or r["beta"] not in expected_beta:
                fail("Unexpected grid point {} in {}".format(key, fn))
            if abs(r["lambda"] - lam) > 1e-12:
                fail("Row lambda mismatch in {}".format(fn))
            if abs(r["two_pi_lambda"] - 2.0 * math.pi * lam) > 1e-5:
                fail("two_pi_lambda mismatch in {}".format(fn))
            if abs(r["g"] - math.sqrt(8.0 * lam * r["omega0"])) > 1e-5:
                fail("g coupling mismatch in {}".format(fn))
            if r["n_chains"] != 128:
                fail("Expected 128 chains in {}, got {}".format(fn, r["n_chains"]))
            if r["Ltau"] % 2 != 0 or abs(r["Ltau"] * r["dtau"] - r["beta"]) > 1e-6:
                fail("Bad Trotter grid in {}".format(fn))
            for arr_key in ("G0_tau", "Lambda_tau", "D0_tau", "DQ_tau"):
                if len(r[arr_key]) != r["Ltau"]:
                    fail("Array length mismatch for {} in {}".format(arr_key, fn))
        rows.extend(res)

    if len(rows) != 224:
        fail("Expected 224 total rows, got {}".format(len(rows)))
    print("[PASS] grid & schema: 8 shards x 28 points = 224 rows (128 chains/point)")

    # 3. Independent analytical free-fermion verification at lambda = 0
    max_dn = max_dg = max_ds = max_derr = 0.0
    for r in rows:
        if r["lambda"] == 0.0:
            nf, gf, sf = free_fermion_benchmark(r["L"], r["beta"], r["mu"])
            max_dn = max(max_dn, abs(r["density"] - nf))
            max_dg = max(max_dg, abs(r["G0_beta_half"] - gf))
            max_ds = max(max_ds, abs(r["sigma_dc_proxy"] - sf))
            max_derr = max(max_derr, r["density_err"])
            bm = r["ME_benchmark"]
            if abs(bm["n_free"] - nf) > 1e-6 or abs(bm["G0_half_free"] - gf) > 1e-6 or abs(bm["sigma_free_proxy"] - sf) > 1e-6:
                fail("ME free-fermion benchmark mismatch at L={}, beta={}".format(r["L"], r["beta"]))
    if max(max_dn, max_dg, max_ds) > 1e-6:
        fail("lambda=0 DQMC deviated from exact free-fermion benchmark")
    print(
        "[PASS] free-fermion (lambda=0, 28 pts): max|dn|={:.2e} max|dG0|={:.2e} max|dsigma|={:.2e} max_n_err={:.2e}".format(
            max_dn, max_dg, max_ds, max_derr
        )
    )

    # 4. Clean regime audit (lambda <= 0.80, 168 points)
    clean = [r for r in rows if r["lambda"] <= 0.80]
    if len(clean) != 168:
        fail("Expected 168 clean-regime rows")
    for r in clean:
        if not (0.0 <= r["density"] <= 2.0):
            fail("Unphysical density in clean regime")
        if not (0.0 <= r["double_occ"] <= 1.0):
            fail("Unphysical double_occ in clean regime")
        if r["sigma_dc_proxy"] <= 0.0 or r["G0_beta_half"] <= 0.0:
            fail("Non-positive transport/spectral proxy in clean regime")
        if r["cdw_chi"] < 0.0 or r["pair_s"] > 5.0:
            fail("Unphysical susceptibility in clean regime")
        if any(v < 0.0 for v in r["G0_tau"]) or any(v < 0.0 for v in r["Lambda_tau"]):
            fail("Negative correlator entry in clean regime")
    print("[PASS] clean regime (lambda<=0.80, 168/168 pts): all positivity & boundedness checks passed")

    # 5. Strong-coupling anomaly audit (lambda >= 1.00, 56 points)
    strong = [r for r in rows if r["lambda"] >= 1.00]
    flagged = 0
    for r in strong:
        if (
            r["sigma_dc_proxy"] <= 0.0
            or r["cdw_chi"] < 0.0
            or r["pair_s"] > 5.0
            or r["G0_beta_half"] <= 0.0
            or not (0.0 <= r["density"] <= 2.0)
            or not (0.0 <= r["double_occ"] <= 1.0)
        ):
            flagged += 1
    if flagged != 16:
        fail("Expected exactly 16 flagged ill-conditioned rows at lambda>=1.00, got {}".format(flagged))
    print("[PASS] strong-coupling audit (lambda>=1.00, 56 pts): exactly 16/56 ill-conditioned rows flagged & excluded")

    # 6. Verify key L=8 summary metrics quoted in proof.md / README.md
    def get_pt(L, w0, lam, beta):
        for r in rows:
            if r["L"] == L and r["omega0"] == w0 and abs(r["lambda"] - lam) < 1e-12 and abs(r["beta"] - beta) < 1e-12:
                return r
        fail("Missing point L={} w0={} lam={} beta={}".format(L, w0, lam, beta))

    p05 = get_pt(8, 0.5, 0.45, 2.0)
    p10 = get_pt(8, 1.0, 0.45, 2.0)
    ratio = p10["sigma_dc_proxy"] / p05["sigma_dc_proxy"]
    if not (18.0 < ratio < 19.5):
        fail("Unexpected omega0 conductivity ratio at L=8, beta=2, lambda=0.45: {}".format(ratio))
    print(
        "[PASS] L=8, beta=2.0, lam=0.45: sigma(w0=1.0)/sigma(w0=0.5)={:.2f}x | "
        "Z_ME=({:.3f}, {:.3f}) | kurt=({:.3f}, {:.3f})".format(
            ratio,
            p05["ME_benchmark"]["Z_me"],
            p10["ME_benchmark"]["Z_me"],
            p05["X_kurtosis"],
            p10["X_kurtosis"],
        )
    )

    # Verify metallic-to-insulating crossover brackets on L=8
    assert get_pt(8, 0.5, 0.15, 5.0)["rho_dc_proxy"] < get_pt(8, 0.5, 0.15, 1.0)["rho_dc_proxy"]
    assert get_pt(8, 0.5, 0.30, 5.0)["rho_dc_proxy"] > get_pt(8, 0.5, 0.30, 1.0)["rho_dc_proxy"]
    assert get_pt(8, 1.0, 0.30, 5.0)["rho_dc_proxy"] < get_pt(8, 1.0, 0.30, 1.0)["rho_dc_proxy"]
    assert get_pt(8, 1.0, 0.45, 5.0)["rho_dc_proxy"] > get_pt(8, 1.0, 0.45, 1.0)["rho_dc_proxy"]
    print("[PASS] L=8 crossover brackets: w0=0.5 in lam (0.15, 0.30); w0=1.0 in lam (0.30, 0.45)")
    print("OK: PC-2506 verification passed.")


if __name__ == "__main__":
    main()
