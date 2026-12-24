# PC-2506: Dynamical-Phonon DQMC Study of Transport Near the Polaron Breakdown of Migdal Theory

**Status:** Partial numerical result (does **not** construct a closed-form controlled analytical theory or perform real-frequency analytic continuation of $\sigma(\omega)$ / electron lifetimes).

## Problem Statement (PC-002506)

Standard phonon-limited transport theory applies the Migdal approximation and the Prange-Kadanoff Boltzmann equation, yielding $T$-linear resistivity above the phonon scale $T_\mathrm{ph}$ with scattering rate close to $2\pi\lambda k_B T / \hbar$. However, at intermediate coupling ($2\pi\lambda \sim \mathcal{O}(1)$) and temperatures $T \sim T_\mathrm{ph}$, polaron and bipolaron physics invalidate Migdal-Eliashberg (ME) theory even for slow phonons. The open problem asks for a controlled theory of electrical transport and physical electron lifetimes with **dynamical (quantum) phonons** in this regime.

## What This Submission Establishes

We report a sign-problem-free Determinant Quantum Monte Carlo (DQMC) dataset for the **2D spinful square-lattice Holstein model** at fixed doped chemical potential $\mu = -0.5$ ($t = 1, M = 1, \hbar = k_B = 1$) across:

- Lattice sizes: $L \in \{6, 8\}$
- Dynamical Einstein phonon frequencies: $\omega_0 \in \{0.5, 1.0\}$
- Inverse temperatures: $\beta \in \{1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0\}$ ($T \in [0.2, 1.0]$, bracketing $T \sim T_\mathrm{ph} = \omega_0$)
- Bare couplings $\lambda = g^2/(8t\omega_0) \in \{0.0, 0.15, 0.30, 0.45, 0.60, 0.80, 1.00, 1.25\}$ ($2\pi\lambda \in [0, 7.854]$), 8 shards $\times$ 28 points = **224 parameter points** (128 independent OpenMP Markov chains per point).

Key verified findings in the audited clean regime $\lambda \le 0.80$ (168/168 points free of numerical anomalies):

1. **Exact non-interacting validation ($\lambda = 0$, 28 points):** DQMC reproduces independent analytical finite-lattice free-fermion values to JSON print precision (`max|dn| = 4.41e-09`, `max|dG0| = 3.80e-09`, `max|dsigma| = 4.77e-09`, `density_err <= 2.56e-16`).
2. **Pronounced $\omega_0$-dependent breakdown relative to local ME theory:** At $L=8, \beta=2.0$ ($T=0.5$), $\lambda=0.45$ ($2\pi\lambda = 2.83$, $\lambda_\mathrm{dos} = 1.080$), the local Matsubara ME benchmark is nearly unchanged between $\omega_0 = 0.5$ ($Z_\mathrm{ME} = 0.614, \Gamma_\mathrm{ME} = 0.989$) and $\omega_0 = 1.0$ ($Z_\mathrm{ME} = 0.620, \Gamma_\mathrm{ME} = 0.962$). In contrast, DQMC shows:
   - $\omega_0 = 0.5$: bimodal phonon kurtosis $\kappa_X = 1.426$ (vs. Gaussian `3.0`), enhanced double occupancy $\langle n_\uparrow n_\downarrow \rangle = 0.342$ (vs. free `0.168`), $A_0$ proxy ratio `0.0889`, and $\sigma_\mathrm{dc}^\mathrm{proxy}$ ratio `0.0077` ($\rho_\mathrm{dc}^\mathrm{proxy} = 283.2$).
   - $\omega_0 = 1.0$: $\kappa_X = 1.852$, $\langle n_\uparrow n_\downarrow \rangle = 0.232$, $A_0$ proxy ratio `0.4329`, and $\sigma_\mathrm{dc}^\mathrm{proxy}$ ratio `0.1445` ($\rho_\mathrm{dc}^\mathrm{proxy} = 15.09$, **18.8× larger** conductivity proxy than $\omega_0 = 0.5$).
3. **Quantum phonon shift of the metallic-to-insulating crossover ($L=8$, $\mu = -0.5$):**
   - At $\omega_0 = 0.5$, $\rho_\mathrm{dc}^\mathrm{proxy}(T)$ decreases on cooling at $\lambda = 0.15$ (`8.46 -> 3.13` for $\beta = 1 \to 5$) but increases sharply on cooling at $\lambda = 0.30$ (`19.3 -> 254`), bracketing the crossover in $\lambda \in (0.15, 0.30)$ ($2\pi\lambda \in (0.94, 1.88)$).
   - At $\omega_0 = 1.0$, $\lambda = 0.30$ remains metallic-like on cooling (`9.04 -> 2.88` for $\beta = 1 \to 5$), while $\lambda = 0.45$ turns insulating (`14.5 -> 65.0`), bracketing the crossover in $\lambda \in (0.30, 0.45)$ ($2\pi\lambda \in (1.88, 2.83)$).
4. **Explicit numerical audit limit ($\lambda \ge 1.00$):** In the 56 strong-coupling points with $\lambda \ge 1.00$, 16 rows exhibit double-precision ill-conditioning in the time-displaced Gauss-Jordan block inversion (`solve_displaced_block`), manifesting as unphysical `pair_s > 5`, negative `cdw_chi`, or tiny negative `sigma_dc_proxy`. These 16 rows are explicitly flagged and excluded from quantitative transport claims; they are preserved unmodified in `data/` for full transparency.

## Repository Contents

- `proof.md` — Model definition, exact sign-problem-free proof, algorithmic description, quantitative tables, caveats (fixed $\mu$, imaginary-time proxies vs. real-frequency continuation), and verified references.
- `log.md` — Verification and audit log.
- `candidate.json` — Structured metadata and key verified summary numbers.
- `data/` — Lossless deterministic gzip archives (`problem.json.gz`, `solve.cpp.gz`, `results_0.json.gz`–`results_7.json.gz`) and `manifest.json` with SHA-256 checksums.
- `verify.py` / `verify.sh` — Pure Python 3 standard-library verifier checking manifest checksums, full schema coverage, independent free-fermion benchmarks, clean-regime positivity/boundedness, strong-coupling anomaly audit, and quoted crossover metrics.
- `check_output.txt` — Captured deterministic output of `./verify.sh`.

## Verification

```bash
./verify.sh
```

Pure Python 3 standard library only (compatible with Python 3.6+); no external packages, no network access, no compilation required.
