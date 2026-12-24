# PC-2506: Mathematical Setup, Verified DQMC Results, and Scope Limitations

## 1. Scope and Honest Classification

This contribution is a **partial computational result** toward PC-002506 (*Electron-phonon transport theory near the polaron breakdown of the Migdal approximation*).

**What it provides:**
- Numerically exact (up to controlled Trotter discretization $\Delta\tau \approx 0.125$ and finite-size effects on $L=6,8$) imaginary-time DQMC data for the 2D spinful Holstein model with dynamical quantum phonons at $T \sim T_\mathrm{ph}$ across weak-to-strong coupling.
- Direct side-by-side comparison with a self-consistent local Matsubara Migdal-Eliashberg (ME) solver on the exact same finite lattice, $\mu$, $T$, $\omega_0$, and $\lambda$.
- Explicit identification of an $\omega_0$-dependent crossover from metallic-like to insulating-like imaginary-time conductivity proxy and bimodal polaron/bipolaron lattice statistics, plus a transparent audit of strong-coupling numerical conditioning ($\lambda \ge 1.00$).

**What it does NOT provide:**
- A closed-form controlled analytical transport theory beyond Migdal-Eliashberg / Prange-Kadanoff.
- Real-frequency analytic continuation of $G(\tau)$ or $\Lambda_{xx}(\tau)$ to obtain the true DC conductivity $\sigma(\omega \to 0)$, Drude peak width, or physical real-frequency electron lifetime $\tau(\mathbf{k}, \omega)$.
- Constant-density (fixed $n$) scans: simulations are run in the grand canonical ensemble at fixed chemical potential $\mu = -0.5$, so the filling $n(\lambda, T)$ varies across the grid.
- Thermodynamic-limit ($L \to \infty$) or zero-Trotter-step ($\Delta\tau \to 0$) extrapolations.

## 2. Model Hamiltonian and Exact Positivity

We study the 2D spinful Holstein model on an $L \times L$ square lattice with periodic boundary conditions ($t = 1, M = 1, \hbar = k_B = 1$):

$$H = -t \sum_{\langle i,j\rangle,\sigma} \left(c^\dagger_{i\sigma} c_{j\sigma} + \mathrm{h.c.}\right) - \mu \sum_{i\sigma} n_{i\sigma} + \sum_i \left(\frac{P_i^2}{2} + \frac{1}{2}\omega_0^2 X_i^2\right) + g \sum_i X_i \left(n_{i\uparrow} + n_{i\downarrow} - 1\right).$$

We parameterize the interaction by the bare dimensionless coupling

$$\lambda = \frac{g^2}{8 t \omega_0}, \qquad g = \sqrt{8 t \omega_0 \lambda},$$

and also record $2\pi\lambda$ and the DOS-weighted coupling $\lambda_\mathrm{DOS} = 2 g^2 N_0(\mu)/\omega_0$ (with finite-lattice Lorentzian broadening $\eta = 0.25$).

**Absence of the fermion sign problem:** After Trotter-Suzuki discretization into $L_\tau$ imaginary-time slices ($\beta = L_\tau \Delta\tau$, even $L_\tau$ so $\beta/2$ lies exactly on a time slice) and integrating out the fermions for a fixed spacetime phonon field $\{X_{i,\ell}\}$, the fermion matrices for the two spin species are identical:

$$M_\uparrow[\{X\}] = M_\downarrow[\{X\}] = I + B_{L_\tau-1} \cdots B_0, \qquad B_\ell = e^{-\Delta\tau(g\,\mathrm{diag}(X_\ell) - \mu I)} e^{-\Delta\tau K},$$

where $K$ is the real symmetric nearest-neighbor hopping matrix. Thus the Boltzmann weight factor is

$$W[\{X\}] = e^{-S_b[\{X\}]} \det M_\uparrow[\{X\}] \det M_\downarrow[\{X\}] = e^{-S_b[\{X\}]} \left(\det M[\{X\}]\right)^2 \ge 0$$

for all fillings, chemical potentials $\mu$, couplings $\lambda$, temperatures $\beta$, and phonon frequencies $\omega_0$.

## 3. Numerical Method and Observables

The solver (`data/solve.cpp.gz`) implements:
- Single-site spacetime Metropolis updates via rank-1 Sherman-Morrison Green's-function updates.
- Global uniform-in-$\tau$ phonon shift proposals (`n_global = max(1, N/8)` per sweep) to preserve ergodicity in the slow-phonon polaron/bipolaron regime. Local acceptance lies in `[0.570, 0.576]` and global acceptance in `[0.885, 0.987]` across all 168 points with $\lambda \le 0.80$.
- Column-pivoted modified Gram-Schmidt UDT stabilization (`nwrap = 5`) for equal-time $G(\ell)$ and BSS block factorization (`solve_displaced_block`) for time-displaced $G(\tau,0)$ and $G(0,\tau)$.
- Production parameters per shard: `128` independent OpenMP Markov chains per point; `n_warmup = 1500, n_meas = 4000` for $L=6$; `n_warmup = 800, n_meas = 2000` for $L=8$; target $\Delta\tau = 0.125$.

Recorded imaginary-time proxies:
- Single-particle spectral weight proxy: $\beta G(\mathbf{r}=0, \beta/2)$, compared against the finite-lattice free-fermion value via `A0_ratio_dqmc_over_free`.
- DC conductivity proxy: $\sigma_\mathrm{dc}^\mathrm{proxy} = \frac{\beta^2}{\pi} \Lambda_{xx}(\beta/2)$ and $\rho_\mathrm{dc}^\mathrm{proxy} = 1 / \sigma_\mathrm{dc}^\mathrm{proxy}$, where $\Lambda_{xx}(\tau)$ is the $C_4$-averaged current-current correlator.
  *Important caveat:* At $\lambda = 0$, the exact conductivity of a clean tight-binding lattice is a Drude delta function at $\omega=0$, so $\sigma_\mathrm{dc}^\mathrm{proxy}$ measures a finite-temperature weighted integral over $\mathrm{Re}\,\sigma(\omega)$ rather than a true finite DC conductivity; its temperature trend diagnoses metallic-like ($d\rho^\mathrm{proxy}/dT > 0$) versus insulating-like ($d\rho^\mathrm{proxy}/dT < 0$) behavior rather than a quantitative scattering rate.
- Local Migdal-Eliashberg benchmark: self-consistent solution of $\Sigma(i\omega_n) = \frac{g^2}{\beta} \sum_m D_0(i\omega_n - i\omega_m) G_\mathrm{loc}(i\omega_m)$ on 40 positive Matsubara frequencies with bare Einstein propagator $D_0(i\Omega) = 2\omega_0/(\Omega^2+\omega_0^2)$, reporting $\Gamma_\mathrm{ME} = -\mathrm{Im}\,\Sigma(i\omega_0)$, $m^*/m = \max(1, 1 - \mathrm{Im}\,\Sigma(i\omega_0)/\omega_0)$, and $Z_\mathrm{ME} = (m^*/m)^{-1}$ at the first Matsubara frequency $\omega_0 = \pi/\beta$.

## 4. Verified Quantitative Results

### 4.1 Exact Free-Fermion Benchmark ($\lambda = 0$, 28 points)

Across all $L \in \{6, 8\}$, $\omega_0 \in \{0.5, 1.0\}$, and $\beta \in \{1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0\}$ at $\lambda = 0$, DQMC agrees with the independent analytical finite-lattice formulas verified in `verify.py`:
- $\max |n - n_\mathrm{free}| = 4.41 \times 10^{-9}$ (`density_err <= 2.56e-16`),
- $\max |G_0(\beta/2) - G_{0,\mathrm{free}}(\beta/2)| = 3.80 \times 10^{-9}$,
- $\max |\sigma_\mathrm{dc}^\mathrm{proxy} - \sigma_\mathrm{free}^\mathrm{proxy}| = 4.77 \times 10^{-9}$.

### 4.2 Dynamical-Phonon Breakdown vs. Local ME Theory ($L = 8, \beta = 2.0, T = 0.5$)

| $\omega_0$ | $\lambda$ | $2\pi\lambda$ | $\lambda_\mathrm{DOS}$ | $n$ | $\langle n_\uparrow n_\downarrow\rangle$ | $\kappa_X$ | $A_0^\mathrm{DQMC}/A_0^\mathrm{free}$ | $\sigma^\mathrm{DQMC}/\sigma^\mathrm{free}$ | $\rho_\mathrm{dc}^\mathrm{proxy}$ | $Z_\mathrm{ME}$ | $\Gamma_\mathrm{ME}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.00 | 0.00 | 0.000 | 0.819 | 0.168 | 2.996 | 1.0000 | 1.0000 | 2.180 | 1.000 | 0.000 |
| 0.5 | 0.15 | 0.94 | 0.360 | 0.726 | 0.205 | 2.375 | 0.7207 | 0.4495 | 4.851 | 0.805 | 0.380 |
| 0.5 | 0.30 | 1.88 | 0.720 | 0.704 | 0.291 | 1.699 | 0.3157 | 0.0766 | 28.467 | 0.691 | 0.704 |
| 0.5 | 0.45 | 2.83 | 1.080 | 0.722 | 0.342 | 1.426 | 0.0889 | 0.0077 | 283.225 | 0.614 | 0.989 |
| 0.5 | 0.60 | 3.77 | 1.440 | 0.753 | 0.369 | 1.317 | 0.0245 | 0.0008 | 2598.074 | 0.558 | 1.246 |
| 0.5 | 0.80 | 5.03 | 1.920 | 0.781 | 0.387 | 1.268 | 0.0047 | 0.0000 | 47380.679 | 0.502 | 1.557 |
| 1.0 | 0.00 | 0.00 | 0.000 | 0.819 | 0.168 | 3.002 | 1.0000 | 1.0000 | 2.180 | 1.000 | 0.000 |
| 1.0 | 0.15 | 0.94 | 0.360 | 0.759 | 0.176 | 2.809 | 0.8825 | 0.7366 | 2.960 | 0.810 | 0.368 |
| 1.0 | 0.30 | 1.88 | 0.720 | 0.693 | 0.198 | 2.348 | 0.6922 | 0.4152 | 5.251 | 0.697 | 0.683 |
| 1.0 | 0.45 | 2.83 | 1.080 | 0.631 | 0.232 | 1.852 | 0.4329 | 0.1445 | 15.089 | 0.620 | 0.962 |
| 1.0 | 0.60 | 3.77 | 1.440 | 0.625 | 0.275 | 1.556 | 0.2023 | 0.0291 | 74.960 | 0.564 | 1.215 |
| 1.0 | 0.80 | 5.03 | 1.920 | 0.688 | 0.329 | 1.398 | 0.0662 | 0.0029 | 754.233 | 0.508 | 1.521 |

While the local ME quantities ($Z_\mathrm{ME}$, $\Gamma_\mathrm{ME}$) are almost insensitive to doubling $\omega_0$ from `0.5` to `1.0`, the DQMC conductivity proxy drops by an order of magnitude more at $\omega_0 = 0.5$ (e.g., at $\lambda = 0.45$, ratio `15.089 / 283.225` in resistivity, i.e., **18.8× higher conductivity proxy** at $\omega_0 = 1.0$), accompanied by strong suppression of the phonon kurtosis $\kappa_X = \langle X^4 \rangle / \langle X^2 \rangle^2$ toward the bimodal value (`~1.2–1.4`) and bipolaron-like double occupancy approaching $n/2$.

### 4.3 Temperature Trend Across the Crossover ($L = 8$, $\mu = -0.5$)

| $\omega_0$ | $\lambda$ | $2\pi\lambda$ | $\rho_\mathrm{dc}^\mathrm{proxy}(\beta=1)$ | $\rho_\mathrm{dc}^\mathrm{proxy}(\beta=2)$ | $\rho_\mathrm{dc}^\mathrm{proxy}(\beta=3)$ | $\rho_\mathrm{dc}^\mathrm{proxy}(\beta=5)$ | Trend on cooling |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.5 | 0.15 | 0.94 | 8.46 | 4.85 | 3.92 | 3.13 | Metallic-like |
| 0.5 | 0.30 | 1.88 | 19.3 | 28.5 | 60.1 | 254 | Insulating-like |
| 0.5 | 0.45 | 2.83 | 54.1 | 283 | 1420 | 42800 | Strongly insulating |
| 1.0 | 0.15 | 0.94 | 6.39 | 2.96 | 2.13 | 1.80 | Metallic-like |
| 1.0 | 0.30 | 1.88 | 9.04 | 5.25 | 4.10 | 2.88 | Metallic-like |
| 1.0 | 0.45 | 2.83 | 14.5 | 15.1 | 23.5 | 65.0 | Insulating-like |
| 1.0 | 0.60 | 3.77 | 27.1 | 75.0 | 335 | 8260 | Strongly insulating |

Increasing phonon frequency $\omega_0$ from `0.5` to `1.0` shifts the apparent crossover from metallic-like to insulating-like behavior from $\lambda \in (0.15, 0.30)$ ($2\pi\lambda \in (0.94, 1.88)$) upward to $\lambda \in (0.30, 0.45)$ ($2\pi\lambda \in (1.88, 2.83)$).

## 5. Strong-Coupling Numerical Audit ($\lambda \ge 1.00$)

An automated audit across all 224 points verifies:
- **$\lambda \le 0.80$ (168 rows):** `0` negative `G0_tau` entries, `0` negative `Lambda_tau` entries, `0` negative `sigma_dc_proxy`, `0` negative `cdw_chi`, `0` rows with `pair_s > 5`, `0` unphysical densities or double occupancies.
- **$\lambda \ge 1.00$ (56 rows):** `16` rows exhibit numerical ill-conditioning in the double-precision Gauss-Jordan inversion inside `solve_displaced_block` (`14` rows at $\lambda = 1.25, \omega_0 = 0.5$ across $L=6,8$, `1` row at $\lambda = 1.00, \omega_0 = 0.5, L=6$, and `1` row at $\lambda = 1.00, \omega_0 = 1.0, L=6, \beta=5.0$). These produce spurious large `pair_s`, slightly negative `cdw_chi`, or tiny negative `sigma_dc_proxy` (e.g. `-1.827e-10`). All 16 rows are explicitly detected and reported by `verify.py` and excluded from physical conclusions.

## 6. Verified References

1. S. A. Hartnoll and A. P. Mackenzie, *Planckian Dissipation in Metals*, Rev. Mod. Phys. **94**, 041002 (2022) [arXiv:2107.07802](https://arxiv.org/abs/2107.07802).
2. C. Murthy, A. Pandey, I. Esterlis, and S. A. Kivelson, *A stability bound on the $T$-linear resistivity of conventional metals*, Proc. Natl. Acad. Sci. U.S.A. **120**(3), e2216241120 (2023) [arXiv:2112.06966](https://arxiv.org/abs/2112.06966).
3. N. V. Prokof'ev, I. Esterlis, Ar. Abanov, and A. V. Chubukov, *Limits of Validity for Migdal-Eliashberg Theory: Role of Polarons and Bipolarons*, [arXiv:2604.14293](https://arxiv.org/abs/2604.14293) (2026).
4. J. Neuhaus, B. Cohen-Stead, N. Mannella, and S. Johnston, *A DQMC study of the spectral and conductive properties of the two-dimensional Holstein model*, Phys. Rev. B [arXiv:2608.23379](https://arxiv.org/abs/2608.23379) (2026).
