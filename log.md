# Verification and Audit Log (PC-2506)

- Archived `problem.json`, neutralized copy of `solve.cpp` (one comment word changed from cluster name to generic text; zero physics or algorithm changes), and all 8 production shards `results_0.json` through `results_7.json` into `data/` using deterministic `gzip -9 -n`.
- Recorded SHA-256 checksums and byte counts for all compressed and decompressed artifacts in `data/manifest.json`.
- Excluded batch scripts, compiled binaries, and scheduler logs from the submission repository.
- Audited all 224 parameter points (`L in {6,8}`, `omega0 in {0.5, 1.0}`, `beta in {1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0}`, `lambda in {0.0, 0.15, 0.30, 0.45, 0.60, 0.80, 1.00, 1.25}`):
  - All 28 non-interacting (`lambda = 0`) points match independent finite-lattice free-fermion calculations in `verify.py` to printed precision.
  - All 168 points with `lambda <= 0.80` pass strict positivity and boundedness checks (`G0_tau >= 0`, `Lambda_tau >= 0`, `sigma_dc_proxy > 0`, `cdw_chi >= 0`, `pair_s <= 5`).
  - Documented 16 ill-conditioned rows at `lambda >= 1.00` (arising from double-precision Gauss-Jordan inversion inside `solve_displaced_block`) and excluded them from quantitative transport claims.
- Verified all 4 bibliographic references via web search against arXiv/journal metadata.
- Executed `./verify.sh` twice consecutively (byte-identical `check_output.txt`) and verified fail-closed tamper rejection.
