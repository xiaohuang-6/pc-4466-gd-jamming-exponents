# PC-4466 Technical Report: Forensic Audit, Exact Gradient-Flow Repair, Slow-Mode Spectral Analysis, and Pre-Asymptotic Finite-Dimensional Relaxation Scaling (`d = 3..6`)

## 1. Scope, Context, and Lineage Disclosure

This document presents a self-contained, machine-verified **partial result** for Physics Commons problem **PC-4466** (*Dynamical critical exponents of gradient-descent relaxation approaching jamming from below in infinite dimensions*, posed by Manacorda & Zamponi, *J. Phys. A* **55**, 334001, 2022, `arXiv:2201.01161`).

**Relation to accepted partial result `#3832`:** Physics Commons issue `#3832` (Yu & Qian, accepted 2026-12-21, partial result) proved rigorously from the infinite-dimensional DMFT equations that the terminal decay rate $r_* = -\lim_{t\to\infty} e'(t)/(2e(t)) \ge 0$ exists unconditionally at all positive densities, that $r_* > 0$ (finite $\tau_E = 1/(2r_*)$) holds on $0 < \widehat{\varphi} < 4$ with $e(t) = O(1/t)$ at $\widehat{\varphi} = 4$, that $\tau_E \to \infty$ at any continuous jamming transition, and that $r_*$ corresponds to an eigenvalue outside the bulk Marchenko–Pastur spectrum. Finiteness on the remaining unjammed interval and the exact asymptotic critical exponent in $d \to \infty$ remain open.

**What this submission adds (and does not claim):** This work does **not** solve the open $d \to \infty$ DMFT interval $4 < \widehat{\varphi} < \widehat{\varphi}_J$ or prove the exact $d \to \infty$ critical exponent. Instead, it contributes:

1. A complete forensic audit of the archived finite-dimensional (`d = 3, 4, 5, 6`) `PC-4466` `fam11` simulation (`512` replicas, `data/results_0..3.json.gz`), identifying **four substantive defects** (critical-window Euler timeouts, explicit-Euler basin-switching / trajectory divergence with single-step displacements exceeding the neighbor-list guard, mismatched density grids relative to $\widehat{\varphi}_J(d)$, and missing spectral/crystallinity/rigidity diagnostics).
2. A repaired C++17/OpenMP solver (`data/solve_fixed.cpp.gz`) implementing hybrid adaptive **Dormand–Prince 5(4) + stability-safe fixed RK4** (`dopri5_rk4`, `rtol = 1e-9`) exact gradient flow, exact $O(N^2)$ active-contact graphs, cyclic Jacobi diagonalization of both $D = d^2 R^T R$ and the full prestressed Hessian $H$, Steinhardt $Q_6/Q_4$ and ten Wolde crystallinity checks for $d = 3$, and a separate FIRE + monotonic-bisection $\varphi_J(d, N)$ benchmark.
3. Quantified proof on all `37/37` archived Euler-timeout replicas and a `21 × 8` step-size convergence matrix (`audit_subset.json.gz`) showing that fixed-step explicit Euler at $\Delta t = 0.28/d^3$ causes violent early-time basin divergence (`37/37` contact-graph changes, `14/37` state mismatches — `3` flips between two converged runs, all in `d=3`, and `11` involving one `'unresolved'` run [`5` long-Euler, `6` repaired `dopri5_rk4`], with `6/37` repaired replays non-converged — up to `148.7×` jammed energy shift and `0.15–2.65×` unjammed rate ratios across converged pairs).
4. **2,166** exact `dopri5_rk4` trajectories across `d = 3, 4, 5, 6` and `N in {64, 128, 256, 512}` spanning the true sub-jamming window in every dimension, **224** separate FIRE $\varphi_J(d, N)$ packings (`222/224` strictly rigid), and **959** full cyclic-Jacobi unjammed spectra documenting:
   - Exact Rayleigh-quotient and single-mode alignment (`ov_median = 0.9999999942`, `rayleigh / lambda_*` median error `1.067e-8`, `trace_slope_late / rayleigh` median error `0.000506`).
   - Direct separation below the Wishart/Marchenko–Pastur lower bulk edge (`923/959` overall; `789/807` for $\widehat{\varphi} \ge 1.15$, with `18` exceptions all at `N = 64` [`15` in $d=3$, `3` in $d=4$, up to $\widehat{\varphi} = 1.635$]; `100%` holds at `N = 128` for $\widehat{\varphi} \ge 1.10$ in $d=3$ [`249/249`] and $\ge 1.15$ in $d=4$ [`114/114`], with $\lambda_* / \lambda_{\mathrm{MP}}^-$ falling overall from `0.817 -> 0.299` in $d = 3, N = 128$ and `0.712 -> 0.300` in $d = 4, N = 128$).
   - A finite-size crossover from **localized extreme-value dilute modes** ($d = 3, \widehat{\varphi} = 0.90$: $\mathrm{IPR} \propto N^{-0.276}$, $\tau_E(N)$ linear in $\ln N$ with slope $+0.0474 \pm 0.0020$, $R^2 = 0.9965$, consistent with the extreme-value mechanism of Nishikawa, Ikeda, & Berthier 2021) to **extended finite-$N$ modes** over our simulated window ($\mathrm{IPR} \propto N^{-\eta}$ with $\eta \approx 0.90$–$1.02$ in both $d = 3$ and $d = 4$). Crucially, Nishikawa, Ikeda, & Berthier (`arXiv:2007.09418`, DOI `10.1007/s10955-021-02710-8`) conclude that in finite dimensions ($d < \infty$) $\tau(N) \sim \ln N$ at any finite density below jamming, so that no critical exponent characterizes $\tau$ in the thermodynamic limit $N \to \infty$.
   - A **pre-asymptotic effective scaling** $\tau_E \sim (\Delta Z_a)^{-\alpha}$ across all `10` `(d, N)` datasets (`d = 3..6`, `N = 64..512`, `B = 2000` replica bootstraps) covering the normalized fitted density-average window **$\Delta Z_a / (2d) \in [0.0727, 0.3957]$** (with $\Delta Z_a$ keeping all `deg >= 1` particles without iterative `< d` rattler removal): inverse-variance weighted mean **$\alpha = 2.6200 \pm 0.0173$** (`Q = 5.13, df = 9, p = 0.823`; largest $N$ per dimension: **$\alpha = 2.6142 \pm 0.0226$**, `Q = 1.60, df = 3, p = 0.659`). This matches the pre-asymptotic $\approx 2.6$ regime of the mean-field Mari–Kurchan model in `arXiv:2007.09418` ($\Delta z / (2d) \gtrsim 4\times 10^{-2}$, before crossing over to $\approx 3.3$ below $\approx 10^{-2}$), is **not** the scaling approaching jamming, and its agreement across $d = 3..6$ at $N \le 512$ is **not** evidence for the critical exponent in infinite dimensions.
   - Monotonic dimensional progression of rescaled relaxation rates $r_*(\widehat{\varphi} = 0.90) / d^2$ at $N = 256$: `0.21898 -> 0.26143 -> 0.27385 -> 0.31507` for $d = 3 \to 4 \to 5 \to 6$, tracking the rise of $\widehat{\varphi}_J(d)$ from `1.6870 -> 1.7783 -> 1.9197 -> 2.0586`.

**Shared `fam11` lineage:** The original solver (`data/solve.cpp.gz`, `6,668` bytes, SHA-256 `e3d31828b8fff9238f5150febd5f29c07e785266803416ffdc8cb4bb9fab2346`) is byte-identical across sibling `fam11` problems `PC-4645` (`#7327`), `PC-6774` (`#7350`), `PC-1875` (`#7367`), `PC-1876`, and `PC-4466`.

---

## 2. Exact Model and Analytical Identities

Identical frictionless soft spheres of diameter $\sigma = 1$ ($a_i = 1$) occupy a $d$-dimensional periodic cubic box of volume $L^d = N V_d(\sigma/2) / \varphi$, where $V_d(R) = \pi^{d/2} R^d / \Gamma(d/2 + 1)$ and the scaled packing fraction is $\widehat{\varphi} = 2^d \varphi / d$. Starting from i.i.d. uniform positions $x_i(0) \in [0, L)^d$, the pair overlap and potential energy are
$$h_{ij} = d(1 - r_{ij}/\sigma)\,\mathbf{1}_{r_{ij}<\sigma}, \qquad U = \sum_{i<j}\tfrac{1}{2} h_{ij}^2, \qquad e = \frac{U}{Nd},$$
with forces $f_i = -\nabla_{x_i} U = \sum_{j: r_{ij}<\sigma} \frac{d h_{ij}}{r_{ij}\sigma}(x_i - x_j)$ and overdamped gradient flow $\dot{x}_i = f_i$. Note that $\mathrm{grad\_rms} = \sqrt{N^{-1}\sum_i |f_i|^2}$ and the per-bond radial stiffness is $k_{\mathrm{rad}} = d^2/\sigma^2 = d^2$, so the natural mean-field time unit is $t_{\mathrm{DMFT}} = d^2 t_{\mathrm{code}}$ (and rescaled rate $r_*/d^2$).

Three exact identities are audited directly in `verify.py`:

1. **Initial random-overlap moments:** For uniformly random positions at $t = 0$, the expected overlapping coordination is $\mathbb{E}[Z(0)] = 2^d \varphi = d\widehat{\varphi}$, so $\mathbb{E}[z(0)/(Nd)] = \widehat{\varphi}/2$. Because radial distances satisfy $f(r) = d r^{d-1}$ on $[0, 1]$, $\mathbb{E}[h^2] = d^2 \mathbb{E}[(1-r)^2] = \frac{2d^2}{(d+1)(d+2)} \to 2$ as $d \to \infty$, giving
   $$\mathbb{E}[e(0)] = \frac{\widehat{\varphi}}{2}\frac{d^2}{(d+1)(d+2)} \xrightarrow{d\to\infty} \frac{\widehat{\varphi}}{2}.$$
   Across all four archived shards (`512` replicas), observed means agree within `-1.41%` to `+0.12%` (`d=3`: `0.3078` vs `0.3122`; `d=4`: `0.3686` vs `0.3700`; `d=5`: `0.4134` vs `0.4129`; `d=6`: `0.4460` vs `0.4460`, relative error `-0.001%`).

2. **Rayleigh-quotient terminal-rate identity:** Because $\dot{U} = -\sum_i |f_i|^2$ and $U = Nde$,
   $$r(t) \equiv -\frac{e'(t)}{2e(t)} = \frac{\sum_i |f_i|^2}{2Nde(t)} = \frac{\mathrm{grad\_rms}(t)^2}{2de(t)}.$$
   In an exponential tail $e(t) \sim A e^{-2r_* t}$ with $\tau_E = 1/(2r_*)$, $r(t) \to r_*$ coincides with the eigenvalue $\lambda_*$ of the active central-force dynamical matrix $D = d^2 R^T R$ (as $h_{ij} \to 0$, the prestress term $k_{\mathrm{tan}} = -d^2(1-r)/r \to 0$, so $H \to D$) whose eigenvector aligns with $f(t)$.

3. **Marchenko–Pastur bulk edge reference:** For $C$ contacts on $N_a$ active particles with active coordination $Z_a = 2C/N_a$ and aspect ratio $c = C/(d N_a) = Z_a/(2d)$, each row of the compatibility matrix $R$ has squared norm $2$ ($+n_c$ and $-n_c$). The uncorrelated Wishart/Marchenko–Pastur nonzero bulk edges for $D = d^2 R^T R$ (Marchenko & Pastur 1967) are
   $$\lambda_{\mathrm{MP}}^{\pm}(D) = 2d^2\bigl(1 \pm \sqrt{c}\bigr)^2.$$
   Checks: isolated dimers ($c \to 0$) give $2d^2$; isostaticity ($c = 1$) gives $[0, 8d^2]$. For sub-isostatic unjammed networks ($c < 1$), eigenvalues below $\lambda_{\mathrm{MP}}^-$ lie outside the uncorrelated bulk spectrum.

---

## 3. Forensic Audit of Archived `PC-4466` (`fam11` `solve.cpp`)

The archived run covers `4` shards (`d = 3, 4` at `N in {128, 256}`; `d = 5, 6` at `N in {256, 512}`), `16` densities $\widehat{\varphi} = 0.900 + 0.065k$ ($k = 0..15$, range $[0.900, 1.875]$), `128` replicas per shard (`512` total), explicit Euler step $\Delta t = 0.28/d^3$, hard cap `160,000` steps, and stop tolerance `grad_rms < 1e-10`.

| Shard (`d`) | `N` | $\Delta t$ | $T_{\max}$ | Non-conv (`g >= 1e-10`) | `e == 0` | `nonmono` | `e0` rel err | `z0` rel err | `dt * g0_max` | `ray_slope/ray` med |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 (`d=3`) | 128, 256 | 0.010370 | 1659.26 | **10/128** | 0/128 | 0/128 | -1.41% | -1.12% | 0.0831 | 1.0053 |
| 1 (`d=4`) | 128, 256 | 0.004375 | 700.00 | **17/128** | 0/128 | 0/128 | -0.37% | -0.17% | 0.0558 | 1.0037 |
| 2 (`d=5`) | 256, 512 | 0.002240 | 358.40 | **10/128** | 0/128 | 0/128 | +0.12% | -0.41% | 0.0414 | 1.0029 |
| 3 (`d=6`) | 256, 512 | 0.001296 | 207.41 | 0/128 | 0/128 | 0/128 | -0.001% | -0.42% | 0.0328 | 1.0027 |

### Bugs & Limitations Identified

1. **Bug 1 — Hard Euler step cap (`descend(160000)`) leaves `37/512` critical-window replicas unconverged:**
   Timeouts concentrate directly at jamming onset: `d=3` (`8/8` at $\widehat{\varphi} = 1.680$, `1/8` at `1.745`, `1/8` at `1.810`), `d=4` (`7/8` at `1.745`, `7/8` at `1.810`, `3/8` at `1.875`), and `d=5` (`2/8` at `1.810`, `8/8` at `1.875`). None occurred in `d=6` only because the density grid stopped far below $\widehat{\varphi}_J(d=6)$.

2. **Bug 2 — Fixed-step explicit Euler ($\Delta t = 0.28/d^3$) causes severe early-time trajectory divergence and basin switching:**
   Although `PC-4466` uses **monodisperse** spheres ($a_i = 1$, avoiding the polydisperse Verlet-skin defect of `PC-4645`), its early random-overlap forces generate **single-step displacements far larger than `rebuild_disp = 0.06` and even `skin/2 = 0.10`**. On all `37/37` timeout seeds (`data/timeouts_repaired.json.gz`), replaying the exact same `mt19937_64` initial condition with long Euler (`1.2M` steps at $\Delta t = 0.28/d^3$) versus exact continuous gradient flow (`dopri5_rk4`, `rtol = 1e-9`) yields:

   | `d` | `n` | `diff_contacts` | `diff_state` (`conv / eu_u / dp_u`) | `nc` (`eu / dp`) | `eu max_disp` range | `eu > 0.06` | `eu > 0.10` | `dp max_disp` range | max `|dC|` | Jammed `e_dp / e_eu` | Unjammed `r_dp / r_eu` |
   |---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | 3 | 10 | **10/10** | **6/10** (`3 / 2 / 1`) | `2 / 1` | 0.132–0.192 | 10/10 | 10/10 | 0.019–0.023 | 75 | 1.57–**148.67** | 0.637 |
   | 4 | 17 | **17/17** | **2/17** (`0 / 1 / 1`) | `1 / 1` | 0.083–0.133 | 17/17 | 13/17 | 0.011–0.019 | 32 | 0.25–1.66 | 0.151–2.652 |
   | 5 | 10 | **10/10** | **6/10** (`0 / 2 / 4`) | `2 / 4` | 0.066–0.138 | 10/10 | 3/10 | 0.009–0.011 | 96 | — | 1.176–2.502 |
   | **All** | **37** | **37/37** | **14/37** (`3 / 5 / 6`) | **`5 / 6`** | 0.066–0.192 | **37/37** | **26/37** | 0.009–0.023 | **96** | 0.25–**148.67** | 0.151–2.652 |

   **Qualification of the `14/37` `diff_state` count (`conv / eu_u / dp_u` = both-converged flip / `euler_long` unresolved / `dopri5_rk4` unresolved):** Only **`3/14`** mismatches — all in `d=3` at $\widehat{\varphi} = 1.680$ — are state flips between **two converged runs**, where Euler's large initial step acts as an accidental transient kick that falsely relaxes seeds `0:56`, `0:120`, and `0:121` into unjammed basins that are genuinely `jammed_rigid` under exact gradient flow (`+41` to `+75` extra contacts, $e \approx 4.0\times 10^{-6}$ to $3.3\times 10^{-5}$). In the other **`11/14`** mismatches, one of the two runs reached its time limit (`tmax = 10000 / 4000 / 2500` for `d = 3 / 4 / 5`) and is labelled `'unresolved'`, so its final state is unknown: **`5` long-Euler unresolved** (`d=3`: `0:25` [`dp=unjammed`], `0:88` [`dp=jammed_rigid`]; `d=4`: `1:90` [`dp=unjammed`]; `d=5`: `2:30`, `2:63` [`dp=unjammed`]) and **`6` repaired (`dopri5_rk4`) unresolved** (`d=3`: `0:89` [`eu=unjammed`]; `d=4`: `1:26` [`eu=unjammed`]; `d=5`: `2:31`, `2:94`, `2:95`, `2:127` [`eu=unjammed`]). Thus **`6/37` repaired replays did not converge** (and `5/37` long-Euler replays did not converge; `0/37` were unresolved in both). Among the `23` pairs where both runs converged, `13` are `jammed_rigid`/`jammed_rigid` (energy ratios `0.25–148.67×`, including seed `0:24` shifted from `1.58e-5` to `1.06e-7`) and `10` are `unjammed`/`unjammed` (rate ratios `0.151–2.652×`), while `37/37` contact graphs still diverge (max `|dC| = 96` on both-converged `d=5` seed `2:125`). On the `21`-case step-size matrix (`data/audit_subset.json.gz`), compared against pure adaptive `dopri5_1e-9`:

   | Integrator tag | `diff_contacts` | `diff_state` | Median unjammed `|dr|/r` | Max unjammed `|dr|/r` | Max step disp |
   |---|---:|---:|---:|---:|---:|
   | `euler_dt_div1` (archived) | **20/21** | 2/21 | **0.12083** | **1.13588** | 0.1825 |
   | `euler_dt_div2` | 21/21 | 1/21 | 0.05155 | 0.45522 | 0.0912 |
   | `euler_dt_div4` | 20/21 | 2/21 | 0.04587 | 0.54389 | 0.0456 |
   | `euler_dt_div8` | 17/21 | 3/21 | 0.02320 | 0.98687 | 0.0228 |
   | `rk4_dt_div1` | 15/21 | 3/21 | 0.00129 | 0.11517 | 0.1515 |
   | `rk4_dt_div2` | 15/21 | 3/21 | 0.00064 | 0.03702 | 0.0831 |
   | **`dopri5_rk4_1e-9` (repaired)** | **6/21** | **0/21** | **0.00000** | **0.03551** | **0.0239** |
   | `dopri5_1e-9` (reference) | 0/21 | 0/21 | 0.00000 | 0.00000 | 0.0124 |

   Resolving Stage 1 ($t < 2/d^2$) with adaptive DOPRI5 (`rtol = 1e-9`, Dormand & Prince 1980) and handing off to fixed RK4 ($\Delta t = 0.35/d^3$, well inside RK4's linear stability limit $2.785$, avoiding stiffness-boundary ringing seen in unconstrained adaptive `dopri5` at `rtol = 1e-7`) eliminates both the early-time basin switching and late-time ringing. Notice also that even `euler_dt_div8` still diverges in `17/21` contact graphs because trajectories near grazing/saddle thresholds are sensitive to $O(\Delta t)$ errors during early overlap release.

3. **Bug 3 — Fixed density grid $\widehat{\varphi} \in [0.900, 1.875]$ mismatches $\widehat{\varphi}_J(d)$:**
   In `d=3` ($\widehat{\varphi}_J \approx 1.67$–$1.69$), the top 3 grid points (`1.745, 1.810, 1.875`) are **jammed**; in `d=4` ($\widehat{\varphi}_J \approx 1.76$–$1.78$), the top 2 (`1.810, 1.875`) are jammed; in `d=5` ($\widehat{\varphi}_J \approx 1.91$–$1.92$), the grid stops short of jamming; and in `d=6` ($\widehat{\varphi}_J \approx 2.06$), the grid stops `0.18` below jamming, completely omitting critical slowing down.

4. **Bug 4 — Missing diagnostics & minor code defects:**
   The original code omits $\varphi_J(d, N)$ measurement, jammed-vs-unjammed classification, Hessian/$R^T R$ spectral analysis, Marchenko–Pastur comparison, $d=3$ Steinhardt $Q_6$/ten Wolde crystallinity checks, and uses zero-threshold `h < 0` in `hist()` (so unjammed slow-mode networks at $h \sim 10^{-11}$ yield `rattlers_lower_bound < N` — actually counting the transient slow-mode graph rather than a rigid jammed backbone!). Minor inherited `fam11` defects (`Box::set()` guard `saved.size()||x[0][0]!=0`, benign in `pc==4466` since `set()` runs only once during construction; case-sensitive `:nan`/`:inf` check; non-exact final `hist()` using Verlet list) are fixed in `solve_fixed.cpp`. Note also that all box sizes used here satisfy $L > 2.15 > 2.0$, avoiding self-image wrap (e.g., `d=6, N=256, phi=0.205` has $L = 2.157$; `N=128` in `d=6` would violate $L > 2$ and is excluded).

---

## 4. Repaired Solver, Jamming Thresholds $\varphi_J(d, N)$, and Crystallinity

### Separate FIRE + Monotonic-Bisection Jamming Thresholds (`data/fire_phij.json.gz`)

Following Bitzek et al. (2006), we measure ensemble jamming thresholds separately from GD trajectories (`224/224` found and converged to `grad_rms < 1e-12`; `222/224` strictly rigid with $N_{\mathrm{nr}} > d+1$ and $\Delta N_c = N_{c,\mathrm{nr}} - [d(N_{\mathrm{nr}}-1)+1] \ge 0$; exactly `2` `d=5` replicas, seeds `44669512801` and `44669525602`, inertially unjammed during the $+10^{-5}$ post-bisection nudges and settled to $e < 10^{-20}$):

| `d` | `N` | Rigid / Total | $\varphi_J$ (mean ± SEM) | $\widehat{\varphi}_J^{\mathrm{FIRE}}$ (mean ± SEM) | $\widehat{\varphi}_J^{\mathrm{GD}}$ (logistic) | $|\Delta\widehat{\varphi}_J|$ | $Z_{\mathrm{nr}}$ | $\Delta N_c$ range | $Q_6$ mean (max) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 64 | 32/32 | 0.62495 ± 0.00163 | 1.6665 ± 0.0043 | 1.6664 | 0.0002 | 5.940 | [0, 1] | 0.1329 (0.4101) |
| 3 | 128 | 32/32 | 0.62762 ± 0.00072 | 1.6736 ± 0.0019 | 1.6731 | 0.0005 | 5.987 | [0, 6] | 0.0896 (0.1467) |
| 3 | 256 | 24/24 | 0.63263 ± 0.00059 | 1.6870 ± 0.0016 | 1.6866 | 0.0005 | 6.027 | [0, 37] | 0.0641 (0.1130) |
| 4 | 64 | 32/32 | 0.44092 ± 0.00086 | 1.7637 ± 0.0034 | 1.7565 | 0.0072 | 7.964 | [0, 15] | — |
| 4 | 128 | 32/32 | 0.44030 ± 0.00070 | 1.7612 ± 0.0028 | 1.7565 | 0.0047 | 8.091 | [0, 46] | — |
| 4 | 256 | 16/16 | 0.44458 ± 0.00050 | 1.7783 ± 0.0020 | 1.7794 | 0.0011 | 8.074 | [2, 54] | — |
| 5 | 128 | 23/24 | 0.29810 ± 0.00051 | 1.9078 ± 0.0033 | 1.9059 | 0.0020 | 10.061 | [0, 28] | — |
| 5 | 256 | 15/16 | 0.29995 ± 0.00048 | 1.9197 ± 0.0031 | 1.9059 | **0.0138** | 10.143 | [4, 77] | — |
| 6 | 256 | 16/16 | 0.19299 ± 0.00035 | 2.0586 ± 0.0038 | 2.0287 | **0.0300** | 12.147 | [8, 146] | — |

The measured $\varphi_J$ values sit slightly below the dense Lubachevsky–Stillinger MRJ benchmarks of Skoge, Donev, Stillinger, & Torquato (2006) (`0.64, 0.46, 0.31, 0.20`), as expected for rapid unannealed random-IC quenches. Across all `9` paired `(d, N)` sets, $|\widehat{\varphi}_J^{\mathrm{FIRE}} - \widehat{\varphi}_J^{\mathrm{GD}}|$ (computed from unrounded values) spans **`0.0002–0.0300`** (`0.00016–0.02996`): `0.0002–0.0072` across `d = 3, 4` and `0.0020` for `d = 5, N = 128`, rising to **`0.0138`** for `d = 5, N = 256` (`1.9197` vs `1.9059`) and **`0.0300`** for `d = 6, N = 256` (`2.0586` vs `2.0287`, exact unrounded difference `0.02996`). The logistic estimates for `d = 5, N = 256` and `d = 6, N = 256` are limited by the **coarse density grid** (`Δphat = 0.030` in `d = 5` and `0.040` in `d = 6` near jamming, vs `0.015–0.020` in `d = 3`) and the **many unresolved runs near jamming**: in `d = 5, N = 256`, `3/10` runs are unresolved at `1.860` (`7` unjammed), `9/10` at `1.890` (`1` unjammed), `9/10` at `1.920` (`1` jammed), and `7/10` at `1.950` (`3` jammed); in `d = 6, N = 256`, `7/12` are unresolved at `1.990` (`5` unjammed), **`12/12` at `2.030`**, `11/12` at `2.070` (`1` jammed), and `7/12` at `2.110` (`5` jammed). This censoring pins the logistic fits for `d3_N256`, `d4_N256`, `d5_N128`, `d5_N256`, and `d6_N256` to the sharp lower-width bound `0.00216` (and leaves `d3_N512` without a logistic fit, `null`, because no replicas jammed before `hit_tmax`).

### Monodisperse $d = 3$ Crystallinity Check (Steinhardt 1983; ten Wolde 1996)

Across all `1,176` `d = 3` exact `dopri5_rk4` GD trajectories:
- `N = 64` (`448` reps): `Q6_mean = 0.1029`, `Q6_max = 0.3272`, `f_xtal_7_mean = 0.0062`, `8/448` (`1.8%`) with `Q6 > 0.20` (`1` with `Q6 > 0.30`).
- `N = 128` (`336` reps): `Q6_mean = 0.0713`, `Q6_max = 0.1479`, `f_xtal_7_mean = 0.0006`, **`0/336` with `Q6 > 0.20`**.
- `N = 256` (`224` reps): `Q6_mean = 0.0510`, `Q6_max = 0.0892`, `f_xtal_7_mean = 0.0005`, **`0/224` with `Q6 > 0.20`**.
- `N = 512` (`168` reps): `Q6_mean = 0.0362`, `Q6_max = 0.0651`, `f_xtal_7_mean = 0.0005`, **`0/168` with `Q6 > 0.20`**.

(By comparison, FCC has $Q_6 = 0.5745$.) Removing the `8` `Q6 > 0.20` configurations in `d=3, N=64` leaves $\alpha_{\mathrm{crit}} = 2.7021$ (`[2.5528, 2.8560]`, $R^2 = 0.9889$), unchanged from the unfiltered fit (`2.7021 [2.5353, 2.8576]`).

---

## 5. Slow-Mode Spectrum and Separation Below the Marchenko–Pastur Edge

Across all `959` exact cyclic-Jacobi unjammed dynamical matrices (`d = 3, 4` at `N = 64, 128`), and `1,175` logged late-time trajectories (`d = 3..6`):

- **Single-mode alignment:** `median |<v_*, f_hat>| = 0.9999999942` (min `0.7544`, rare near-degenerate pairs at dilute/cutoff densities).
- **Exact Rayleigh-to-eigenvalue match:** `median |rayleigh / lambda_* - 1| = 1.067e-8`.
- **Exact trace-slope-to-Rayleigh match:** `median |trace_slope_late / rayleigh - 1| = 0.000506` (`1,175` trajectories).
- **Mechanical stability:** `0/959` negative modes in the full prestressed Hessian $H$ (`lam_min_H_min = -1.53e-8`, pure float64 roundoff relative to $\lambda_{\max} \sim 50$–$100$).
- **Separation below Marchenko–Pastur edge:** **`923/959` (`96.2%`)** of all unjammed spectra have $\lambda_* < \lambda_{\mathrm{MP}}^-(D) = 2d^2(1 - \sqrt{c})^2$. For $\widehat{\varphi} \ge 1.15$, **`789/807` (`97.8%`)** lie below the edge, with **`18` exceptions — all at `N = 64`**: `15` in `d = 3` (`278/293` below; exceptions up to $\widehat{\varphi} = 1.635$: `3` at `1.250`, `5` at `1.380`, `3` at `1.460`, and `1` each at `1.520`, `1.560`, `1.615`, `1.635`) and `3` in `d = 4` (`172/175` below; `1` each at `1.150`, `1.350`, `1.500`). Similarly, the `d = 3`, $\widehat{\varphi} \ge 1.10$ threshold fails at `N = 64`, where **`26/32`** spectra at $\widehat{\varphi} = 1.10$ lie below the edge (`6/32` exceptions; `553/574` across all `d = 3`, $\widehat{\varphi} \ge 1.10$). Restricting to **`N = 128`**, **`100%`** lie below the edge: **`249/249`** for `d = 3, N = 128` at $\widehat{\varphi} \ge 1.10$ (`225/225` at $\widehat{\varphi} \ge 1.15$) and **`114/114`** for `d = 4, N = 128` at $\widehat{\varphi} \ge 1.15$ (overall `N = 128`: `272/273` in `d = 3` and `129/130` in `d = 4`, with `1` exception each at $\widehat{\varphi} = 0.900$). As jamming is approached, $\lambda_* / \lambda_{\mathrm{MP}}^-$ drops overall (with minor intermediate bumps at `1.52 -> 1.56` [`0.592 -> 0.607`] and `1.635 -> 1.65` [`0.334 -> 0.353`] in `d = 3, N = 128`, and `1.15 -> 1.35` [`0.657 -> 0.663`] and `1.70 -> 1.73` [`0.342 -> 0.364`] in `d = 4, N = 128`):
  - `d=3, N=128`: `0.817` (`0.900`) → `0.709` (`1.250`) → `0.625` (`1.460`) → `0.493` (`1.590`) → `0.410` (`1.615`) → `0.334` (`1.635`) → **`0.299` (`1.665`)**.
  - `d=4, N=128`: `0.712` (`0.900`) → `0.663` (`1.350`) → `0.609` (`1.500`) → `0.526` (`1.600`) → `0.420` (`1.660`) → `0.342` (`1.700`) → **`0.300` (`1.755`)**.

This directly parallels the infinite-dimensional slow-mode characterization in `#3832` (Manacorda & Zamponi 2022) and the force-balance-induced eigenvalue separation below the Marchenko–Pastur edge in the perceptron model (Ikeda 2020; see also Franz, Parisi, Urbani, & Zamponi 2015 for the jammed bulk MP law).

---

## 6. Pre-Asymptotic Effective Scaling, Finite-Size Crossover, and Dimensional Progression

### Power-Law Fits (Strictly 100%-Converged Unjammed Densities, `B = 2000` Replica Bootstrap)

Fits restrict strictly to densities with zero jammed and zero censored (`hit_tmax`) replicas above $\widehat{\varphi}_{\mathrm{cut}} = \{3: 1.38, 4: 1.50, 5: 1.62, 6: 1.70\}$. Here $\Delta Z_a = 2d - 2C/N_a$ keeps all particles with at least one contact (`deg >= 1`) and does **not** iteratively remove particles with fewer than $d$ contacts as in Nishikawa, Ikeda, & Berthier (`arXiv:2007.09418`, Sec. II). Across all `10` datasets, the fitted density averages span **$\Delta Z_a/(2d) \in [0.0727, 0.3957]$** ($\Delta Z_{\mathrm{all}}/(2d) \in [0.0753, 0.4065]$; individual replicas `[0.0573, 0.4476]`). Every fitted density average lies above `0.04`.

| Dataset | $\Delta Z_a/(2d)$ window | $\alpha$ ($\Delta Z_a^{-\alpha}$, crit) | 95% CI | $R^2$ | $\alpha$ (all / top4 / $\Delta Z_{\mathrm{all}}$) | $\beta_{\mathrm{FIRE}}$ | 95% CI | $R^2$ | Free $\widehat{\varphi}_J$ ($\beta$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `d3_N64` | [0.1252, 0.3772] | 2.7021 | [2.5353, 2.8576] | 0.9889 | 2.687 / 2.498 / 2.725 | 1.8104 | [1.6681, 1.9605] | 0.9984 | 1.6700 (1.867) |
| `d3_N128` | [0.0974, 0.3796] | 2.6568 | [2.5579, 2.7481] | 0.9945 | 2.637 / 2.975 / 2.671 | 1.7798 | [1.6782, 1.8875] | 0.9957 | 1.6597 (1.501) |
| `d3_N256` | [0.1113, 0.3957] | 2.5651 | [2.4740, 2.6494] | 0.9990 | 2.553 / 2.720 / 2.581 | 1.8627 | [1.7733, 1.9506] | 0.9962 | 1.6912 (1.930) |
| `d3_N512` | [0.0727, 0.3919] | 2.5859 | [2.5120, 2.6564] | 0.9985 | 2.521 / 2.733 / 2.608 | 2.0504 | [1.9824, 2.1226] | 0.9943 | 1.6714 (1.683) |
| `d4_N64` | [0.1367, 0.3324] | 2.6551 | [2.4603, 2.8574] | 0.9966 | 2.661 / 2.655 / 2.648 | 1.6553 | [1.4944, 1.8135] | 0.9928 | 1.8245 (2.453) |
| `d4_N128` | [0.1071, 0.3195] | 2.6309 | [2.4632, 2.7867] | 0.9988 | 2.596 / 2.631 / 2.621 | 2.0253 | [1.7985, 2.2495] | 0.9871 | 1.8180 (2.963) |
| `d4_N256` | [0.0780, 0.3160] | **2.6234** | [2.5243, 2.7047] | **1.0000** | 2.570 / 2.608 / 2.637 | 2.0970 | [1.9483, 2.2382] | **0.9999** | 1.7803 (2.137) |
| `d5_N128` | [0.1393, 0.2834] | 2.6853 | [2.4298, 2.9009] | 0.9988 | 2.587 / 2.685 / 2.667 | 2.1361 | [1.8676, 2.4254] | 0.9988 | 1.8696 (1.667) |
| `d5_N256` | [0.0909, 0.2709] | 2.6578 | [2.5681, 2.7451] | 0.9992 | 2.554 / 2.658 / 2.669 | 2.4541 | [2.2824, 2.6348] | 0.9929 | 1.8865 (1.914) |
| `d6_N256` | [0.0978, 0.2858] | 2.5977 | [2.4793, 2.7145] | 0.9971 | 2.573 / 2.598 / 2.604 | 2.2843 | [2.1054, 2.4605] | 0.9997 | 2.0568 (2.262) |

- **Inverse-variance weighted summaries across fit windows:** For `alpha_dZa_crit` (`[0.0727, 0.3957]`): **$\alpha = 2.6200 \pm 0.0173$** (`Q = 5.13, df = 9, p = 0.823`); largest $N$ per dimension (`d3_N512, d4_N256, d5_N256, d6_N256`): **$\alpha = 2.6142 \pm 0.0226$** (`Q = 1.60, df = 3, p = 0.659`). Across `alpha_dZa_all` (including dilute densities up to $\Delta Z_a/(2d) \approx 0.64$–$0.72$), $\alpha = 2.5780 \pm 0.0090$ (`Q = 22.72, df = 9, p = 0.0069`, inhomogeneous across dilute points); across `alpha_dZa_top4` (`[0.0727, 0.3324]`), $\alpha = 2.6527 \pm 0.0256$ (`Q = 9.73, df = 9, p = 0.373`; largest $N$: `2.6373 ± 0.0312, Q = 1.47, p = 0.689`); across `alpha_dZall_crit` (`[0.0753, 0.4065]`), $\alpha = 2.6330 \pm 0.0184$ (`Q = 4.10, df = 9, p = 0.905`).
- **Sub-window and local effective slopes:** Splitting `crit_phats` at $\Delta Z_a/(2d) = 0.20$ yields a modest upward drift in $d = 3$ (`d3_N128`: `2.295` for $\ge 0.20$ vs `2.975` for $< 0.20$; `d3_N256`: `2.421` vs `2.728`; `d3_N512`: `2.397` vs `2.733`) and `d4_N128` (`2.375` vs `2.677`), while `d4_N256` stays near `2.611–2.687` (`local_dZa_slopes`: `2.687, 2.593, 2.628, 2.597` across $\Delta Z_a \in [0.624, 2.528]$). In `d3_N512`, seven consecutive intervals down to $\Delta Z_a = 0.436$ ($\Delta Z_a/(2d) = 0.0727$) yield `2.019, 2.714, 2.329, 2.620, 2.467, 3.055, 2.611`. (Even at the censored density $\widehat{\varphi} = 1.665$, the `3/12` unconverged-free unjammed `d3_N512` replicas still sit at $\Delta Z_a/(2d) = 0.0612 > 0.04$.)
- **Rattler-definition sensitivity check (`deg > d` peeled core `nr_n`):** In `arXiv:2007.09418` Sec. II, contact numbers are evaluated after iteratively removing rattler particles with fewer than $d$ contacts ("less than $d$ contacts until all remaining particles have more than $d$ contacts"). Our stored `nr_n` field peels `deg <= d` (leaving strictly `> d` contacts), whereas per-particle degree histograms (needed to compute `deg >= d` peeling separately) were not saved. On the four densest two-density subsets where every replica has `nr_n > 0`:
  - `d3_N512` ($\widehat{\varphi} = 1.635, 1.650$): $\Delta Z_{\mathrm{nr}}/(2d) \in [0.0672, 0.0974]$, 2-point slope `2.223` vs `2.611` for $\Delta Z_a$;
  - `d4_N256` ($\widehat{\varphi} = 1.700, 1.730$): $\Delta Z_{\mathrm{nr}}/(2d) \in [0.0752, 0.1150]$, `2.338` vs `2.597`;
  - `d5_N256` ($\widehat{\varphi} = 1.790, 1.830$): $\Delta Z_{\mathrm{nr}}/(2d) \in [0.0900, 0.1289]$, `2.556` vs `2.842`;
  - `d6_N256` ($\widehat{\varphi} = 1.900, 1.950$): $\Delta Z_{\mathrm{nr}}/(2d) \in [0.0983, 0.1481]$, `2.198` vs `2.297`.
  All peeled values remain well above `0.04`, and the systematic offset confirms sensitivity to the rattler-removal convention.
- **Literature comparison (`arXiv:2007.09418` Sec. III & Fig. 1; `arXiv:2312.13466`):** In the notation of Nishikawa, Ikeda, & Berthier (*J. Stat. Phys.* **182**, 37, 2021, `arXiv:2007.09418`, DOI `10.1007/s10955-021-02710-8`), the contact-shortage exponent is denoted $\beta$ ($\tau \sim (\Delta z)^{-\beta}$, corresponding to our $\alpha$, whereas our $\beta$ denotes the density exponent $\tau_E \sim |\widehat{\varphi}_J - \widehat{\varphi}|^{-\beta}$). For the mean-field Mari–Kurchan (MK) model, Sec. III.A and Fig. 1 report $\approx 2.6$ at $\Delta z / (2d) \gtrsim 4\times 10^{-2}$ (entirely encompassing our `[0.0727, 0.3957]` window), $\approx 3.0$ when fitted up to $\approx 3\times 10^{-2}$, and a crossover to $\approx 3.3$ below $\approx 10^{-2}$; in finite dimensions (`d = 3, 4, 8`), Fig. 1 shows $\approx 3.3$ at small $\Delta z$ (and $\approx 2.8$ in `d = 2`). Consequently, our $\alpha \approx 2.62$ must be interpreted strictly as a **pre-asymptotic effective exponent** — not the asymptotic scaling approaching jamming — and its agreement across `d = 3..6` at `N <= 512` is **not** evidence for the critical exponent in infinite dimensions. (For protocol comparison, `arXiv:2007.09418`'s pre-asymptotic `~2.6` and our `~2.62` are steeper than the empirical FIRE $\Delta Z^{-2}$ terminal energy-minimization scaling of Interiano-Alberto, Morse, & Hoy 2024, `arXiv:2312.13466`; see also Olsson & Teitel 2011 and Lerner, Düring, & Wyart 2012 for rheology scaling. Note that $\beta$ exhibits stronger covariance with $\widehat{\varphi}_J$ and finite-$d$ variation, `1.66–2.45`.)

### Finite-Size Scaling: Localized Extreme-Value vs Extended Collective Regime

In $d = 3$ across `N = 64, 128, 256, 512` (an `8×` range):

| $\widehat{\varphi}$ | $\tau_{\mathrm{geo}}(64, 128, 256, 512)$ | $d\tau/d\ln N$ | $R^2(\ln N)$ | $\mathrm{IPR}_{\mathrm{med}}(64..512)$ | $\eta$ ($\mathrm{IPR} \propto N^{-\eta}$) | $R^2(\mathrm{IPR})$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.900 | 0.191, 0.218, 0.254, 0.288 | **+0.0474 ± 0.0020** | **0.9965** | 0.0936, 0.0729, 0.0678, 0.0507 | **0.276** | 0.9565 |
| 1.100 | 0.305, 0.346, 0.358, 0.420 | +0.0515 ± 0.0094 | 0.9376 | 0.0794, 0.0403, 0.0297, 0.0241 | 0.560 | 0.9274 |
| 1.250 | 0.493, 0.519, 0.539, 0.580 | +0.0406 ± 0.0047 | 0.9737 | 0.0522, 0.0269, 0.0159, 0.0133 | 0.666 | 0.9468 |
| 1.460 | 1.382, 1.544, 1.618, 1.543 | +0.0804 ± 0.0541 | 0.5249 | 0.0344, 0.0169, 0.0098, 0.0045 | **0.954** | 0.9960 |
| 1.560 | 4.917, 4.566, 4.472, 4.385 | -0.2439 ± 0.0653 | 0.8745 | 0.0317, 0.0161, 0.0086, 0.0047 | **0.917** | 0.9993 |
| 1.615 | 18.047, 16.246, 13.435, 15.208 | -1.6343 ± 0.9952 | 0.5741 | 0.0391, 0.0173, 0.0096, 0.0046 | **1.012** | 0.9965 |
| 1.635 | 21.190, 37.579, 24.199, 32.592 | +3.0045 ± 5.5654 | 0.1272 | 0.0334, 0.0199, 0.0099, 0.0053 | **0.897** | 0.9968 |

In the **dilute** phase ($\widehat{\varphi} = 0.900$), $\tau_E$ grows logarithmically with $N$ ($R^2 = 0.9965$) and the slowest eigenmode is partially localized ($\eta = 0.276$), consistent with the extreme-value rare-cluster mechanism of Nishikawa, Ikeda, & Berthier (2021, `arXiv:2007.09418`, DOI `10.1007/s10955-021-02710-8`). Over our finite system sizes ($N \le 512$) closer to jamming ($\widehat{\varphi} = 1.46$–$1.635$), $\mathrm{IPR}$ crosses over to $\eta \approx 0.90$–$1.01$ ($N\cdot\mathrm{IPR} \approx 2.1$–$2.5$, extended system-spanning mode) — mirrored in $d = 4$ (`N = 64, 128, 256`), where $\eta$ rises from `0.533` (`0.900`, $d\tau/d\ln N = +0.0134 \pm 0.0038$, $R^2 = 0.9253$) to `0.908–1.023` (`1.350–1.700`). Crucially, Nishikawa, Ikeda, & Berthier (2021, Sec. IV and Abstract) conclude that in **finite dimensions ($d < \infty$)**, the relaxation time diverges as **$\tau(N) \sim \ln N$ at any finite density below jamming** once $L > \xi(\phi)$, **so that no critical exponent characterizes $\tau$ approaching jamming in the thermodynamic limit $N \to \infty$** (only in the mean-field MK model is $\beta \approx 3.3$ free of $\ln N$ divergence). Therefore, our $\alpha \approx 2.62$ must be viewed strictly as a **finite-size ($N \le 512$), pre-asymptotic ($\Delta Z_a/(2d) \in [0.0727, 0.3957]$) effective exponent**, and its agreement across $d = 3..6$ is **not** evidence for the critical exponent in infinite dimensions.

### Dimensional Progression (`N = 256`, $\widehat{\varphi} = 0.900$)

| `d` | $r_*/d^2$ (geo mean) | $\tau_E d^2$ (geo mean) | $\widehat{\varphi}_J^{\mathrm{FIRE}}$ (`N=256`) | $\varphi_J^{\mathrm{FIRE}}$ (`N=256`) |
|---:|---:|---:|---:|---:|
| 3 | 0.21898 | 2.2833 | 1.6870 | 0.63263 |
| 4 | 0.26143 | 1.9126 | 1.7783 | 0.44458 |
| 5 | 0.27385 | 1.8258 | 1.9197 | 0.29995 |
| 6 | 0.31507 | 1.5869 | 2.0586 | 0.19299 |

The rescaled relaxation rate increases monotonically with dimension at fixed $\widehat{\varphi} = 0.900$, moving deeper into the fast-relaxing unjammed phase as $\widehat{\varphi}_J(d)$ grows toward the infinite-dimensional regime.

---

## 7. Limitations and Open Questions

1. **Finite dimensions, finite sizes, pre-asymptotic window, and rattler convention:** Results cover $d \in \{3, 4, 5, 6\}$ and $N \le 512$ over the normalized fitted window $\Delta Z_a/(2d) \in [0.0727, 0.3957]$ ($\Delta Z_a \gtrsim 0.44$ in $d=3$, $\gtrsim 0.62$ in $d=4$, $\gtrsim 0.91$ in $d=5$, $\gtrsim 1.17$ in $d=6$; $\Delta Z_a$ keeps all `deg >= 1` particles without iteratively removing `< d`-contact rattlers as in `arXiv:2007.09418` Sec. II). Per `arXiv:2007.09418`, in finite dimensions $\tau(N) \sim \ln N$ at any finite density below jamming, so no thermodynamic-limit critical exponent characterizes $\tau$, and agreement of $\alpha \approx 2.62$ across $d = 3..6$ at $N \le 512$ is not evidence for the $d \to \infty$ critical exponent (nor is finiteness on $4 < \widehat{\varphi} < \widehat{\varphi}_J$ settled).
2. **Box size in $d = 6$:** At $d = 6, N = 256, \varphi = 0.205$, $L = 2.157 > 2.0$ (no self-image wrap), though the linear extent is only $\sim 2.16$ diameters.
3. **Censoring near $\widehat{\varphi}_J$:** Densities with any jammed or `hit_tmax` replica are excluded from power-law fits; exact survival-analysis modeling is left for future work.
4. **Two inertial nudge-unjammed FIRE replicas:** `2/224` `fire_phij` runs (`d=5`, seeds `44669512801` and `44669525602`) unjammed during the $+10^{-5}$ post-bisection nudges and are excluded from the rigid $\varphi_J$ averages (shifting `d=5, N=128` $\varphi_J$ by $+0.00027$).
5. **Minor residual difference in `dopri5_rk4`:** On `6/21` audit cases, switching at $t = 2/d^2$ differed slightly in final contact count from pure `dopri5_1e-9` (`0/21` state flips, median rate error `0.00000`, max `0.03551` on razor-edge `d=5, phat=1.875`).

---

## 8. Reproducibility

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Pure Python 3.6+ standard library (`copy`, `gzip`, `hashlib`, `json`, `math`, `pathlib`, `random`, `statistics`, `sys`). Reproduces `check_output.txt` (SHA-256 `9e15157350fe051a3a2519af225893c7f76ecc375bc9d4eee036465e0f39276e`) byte-identically across repeated runs and under `python3 -O`, with `15/15` fail-closed tamper tests rejected.

---

## 9. Sources

1. A. Manacorda and F. Zamponi, *Gradient descent dynamics and the jamming transition in infinite dimensions*, J. Phys. A: Math. Theor. **55**, 334001 (2022), https://doi.org/10.1088/1751-8121/ac7f06, https://arxiv.org/abs/2201.01161
2. H.-M. Yu and Q. Qian, Physics Commons issue `#3832` (accepted partial result for `PC-4466`), https://github.com/OpenRSI-Foundation/physics-commons/issues/3832
3. K. A. Interiano-Alberto, P. K. Morse, and R. S. Hoy, *Critical-like slowdown in thermal soft-sphere glasses via energy minimization*, Phys. Rev. E **109**, L062603 (2024), https://doi.org/10.1103/PhysRevE.109.L062603, https://arxiv.org/abs/2312.13466
4. Y. Nishikawa, A. Ikeda, and L. Berthier, *Relaxation dynamics of non-Brownian spheres below jamming*, J. Stat. Phys. **182**, 37 (2021), https://doi.org/10.1007/s10955-021-02710-8, https://arxiv.org/abs/2007.09418
5. H. Ikeda, *Force balance controls the relaxation time of the gradient descent algorithm in the satisfiable phase*, Phys. Rev. E **101**, 052308 (2020), https://doi.org/10.1103/PhysRevE.101.052308, https://arxiv.org/abs/1910.07307
6. P. Charbonneau and P. K. Morse, *Jamming, relaxation, and memory in a structureless glass former*, https://arxiv.org/abs/2304.11100
7. S. Franz, G. Parisi, P. Urbani, and F. Zamponi, *Universal spectrum of normal modes in low-temperature glasses: An exact solution*, Proc. Natl. Acad. Sci. U.S.A. **112**, 14539–14544 (2015), https://doi.org/10.1073/pnas.1511134112
8. M. Skoge, A. Donev, F. H. Stillinger, and S. Torquato, *Packing hyperspheres in high-dimensional Euclidean spaces*, Phys. Rev. E **74**, 041127 (2006), https://doi.org/10.1103/PhysRevE.74.041127
9. P. Olsson and S. Teitel, *Critical scaling of shearing rheology at the jamming transition of soft-core frictionless disks*, Phys. Rev. E **83**, 030302(R) (2011), https://doi.org/10.1103/PhysRevE.83.030302
10. E. Lerner, G. Düring, and M. Wyart, *A unified framework for non-Brownian suspension flows and soft amorphous solids*, Proc. Natl. Acad. Sci. U.S.A. **109**, 4798–4803 (2012), https://doi.org/10.1073/pnas.1120215109
11. P. Charbonneau, E. I. Corwin, R. C. Dennis, R. Díaz Hernández Rojas, H. Ikeda, G. Parisi, and F. Ricci-Tersenghi, *Finite-size effects in the microscopic critical properties of jammed configurations: A comprehensive study of the effects of different types of disorder*, Phys. Rev. E **104**, 014102 (2021), https://doi.org/10.1103/PhysRevE.104.014102
12. E. Bitzek, P. Koskinen, F. Gähler, M. Moseler, and P. Gumbsch, *Structural Relaxation Made Simple*, Phys. Rev. Lett. **97**, 170201 (2006), https://doi.org/10.1103/PhysRevLett.97.170201
13. J. R. Dormand and P. J. Prince, *A family of embedded Runge-Kutta formulae*, J. Comput. Appl. Math. (1980), https://doi.org/10.1016/0771-050X(80)90013-3
14. V. A. Marchenko and L. A. Pastur, *Distribution of eigenvalues for some sets of random matrices*, Math. USSR-Sb. (1967), https://doi.org/10.1070/SM1967v001n04ABEH001994
15. P. J. Steinhardt, D. R. Nelson, and M. Ronchetti, *Bond-orientational order in liquids and glasses*, Phys. Rev. B **28**, 784 (1983), https://doi.org/10.1103/PhysRevB.28.784
16. P. R. ten Wolde, M. J. Ruiz-Montero, and D. Frenkel, *Numerical calculation of the rate of crystal nucleation in a Lennard-Jones system at moderate undercooling*, J. Chem. Phys. (1996), https://doi.org/10.1063/1.471721
