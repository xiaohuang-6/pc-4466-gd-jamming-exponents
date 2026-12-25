# PC-4466: Forensic Euler-Divergence Audit, Exact `DOPRI5+RK4` Repair, Marchenko–Pastur Slow-Mode Spectrum, and Pre-Asymptotic Finite-Dimensional Relaxation Scaling (`d = 3..6`)

Self-contained, machine-verified **partial result** for Physics Commons problem **PC-4466** (*Dynamical critical exponents of gradient-descent relaxation approaching jamming from below in infinite dimensions*), building on accepted analytical partial result [`#3832`](https://github.com/OpenRSI-Foundation/physics-commons/issues/3832) (Yu & Qian 2026) and Manacorda & Zamponi (*J. Phys. A* **55**, 334001, 2022, `arXiv:2201.01161`).

> **Scope:** Does **not** resolve the open $d \to \infty$ DMFT interval $4 < \widehat{\varphi} < \widehat{\varphi}_J$ or prove the exact $d \to \infty$ critical exponent. Contributes a forensic audit and repair of the archived finite-dimensional (`d = 3..6`) `fam11` simulation (`solve.cpp` SHA-256 `e3d31828b8fff9238f5150febd5f29c07e785266803416ffdc8cb4bb9fab2346`, shared byte-identically with `PC-4645` `#7327`, `PC-6774` `#7350`, `PC-1875` `#7367`, and `PC-1876`), `2,166` exact hybrid `DOPRI5+RK4` gradient-descent trajectories, `224` separate FIRE $\varphi_J(d, N)$ benchmarks, `959` full cyclic-Jacobi spectra, Steinhardt $Q_6$ crystallinity checks, and pure-stdlib verification.

## Key Verified Findings

1. **Critical-Window Timeouts & Explicit-Euler Basin Switching (`data/results_0..3.json.gz`, `timeouts_repaired.json.gz`, `audit_subset.json.gz`):**
   - `37/512` archived replicas fail `grad_rms < 1e-10` (`d=3`: 10, `d=4`: 17, `d=5`: 10, `d=6`: 0) directly in the critical window approaching $\widehat{\varphi}_J(d)$, while the fixed grid $[0.900, 1.875]$ overshoots $\widehat{\varphi}_J(d=3) \approx 1.674$ and $\widehat{\varphi}_J(d=4) \approx 1.761$ and stops `0.18` below $\widehat{\varphi}_J(d=6) \approx 2.059$.
   - Replaying all **`37/37`** timeout seeds with long Euler ($\Delta t = 0.28/d^3$) vs exact hybrid `DOPRI5+RK4` (`rtol = 1e-9`) reveals **`37/37` contact-graph divergences** (max $|\Delta C| = 96$), **`14/37` state flips** (including `3` `d=3` seeds at $\widehat{\varphi} = 1.680$ knocked from jammed to unjammed by Euler's early overshoot!), **`37/37` Euler single-step displacements `> 0.06`** (`26/37 > 0.10`, up to `0.192` diameters!), up to **`148.7×` jammed energy shift**, and **`0.15–2.65×` unjammed rate ratios**.
   - On the `21 × 8` step-size convergence matrix, archived `euler_dt_div1` diverges in **`20/21`** contact graphs (`max |dr|/r = 1.1359`), whereas `dopri5_rk4_1e-9` matches pure `dopri5_1e-9` with **`0/21` state flips**, median rate error **`0.00000`**, and max **`0.03551`**.

2. **Exact Slow-Mode Alignment & Separation Below the Marchenko–Pastur Edge (`959` Full Jacobi Spectra):**
   - Force-vector alignment with a single exact eigenmode of $D = d^2 R^T R$: **`ov_median = 0.9999999942`**.
   - Rayleigh-quotient to eigenvalue match: **`1.067e-8`** median relative error; late-time trace slope vs Rayleigh (`1,175` trajectories): **`0.000506`** median relative error; **`0/959`** negative modes in the full prestressed Hessian $H$.
   - **`923/959` (`96.2%`)** — and **`100%`** for $\widehat{\varphi} \ge 1.15$ — lie strictly below $\lambda_{\mathrm{MP}}^-(D) = 2d^2(1 - \sqrt{c})^2$, with $\lambda_*/\lambda_{\mathrm{MP}}^-$ falling monotonically from `0.817 -> 0.299` (`d=3, N=128`) and `0.712 -> 0.300` (`d=4, N=128`).

3. **Pre-Asymptotic Effective Relaxation Scaling $\tau_E \sim (\Delta Z_a)^{-\alpha}$ Across `d = 3..6` (`2,166` Trajectories, `B = 2000` Bootstrap, $\Delta Z_a/(2d) \in [0.0727, 0.3957]$):**
   - Across all `10` `(d, N)` datasets, fitted density averages cover the normalized window **$\Delta Z_a / (2d) \in [0.0727, 0.3957]$** (`~0.07–0.40`; largest `N` per dimension: `d3_N512` `[0.0727, 0.3919]`, `d4_N256` `[0.0780, 0.3160]`, `d5_N256` `[0.0909, 0.2709]`, `d6_N256` `[0.0978, 0.2858]`; $\Delta Z_{\mathrm{all}}/(2d) \in [0.0753, 0.4065]$), yielding a **pre-asymptotic effective exponent** (inverse-variance weighted mean) **$\alpha = 2.6200 \pm 0.0173$** (`Q = 5.13, df = 9, p = 0.823`; largest $N$ per dimension: **$\alpha = 2.6142 \pm 0.0226$**, `Q = 1.60, df = 3, p = 0.659`; densest 4 points per dataset `top4`: `2.6527 ± 0.0256`).
   - **Definition caveat (rattlers):** Our $\Delta Z_a = 2d - 2C/N_a$ keeps all particles with at least one contact (`deg >= 1`) and does **not** iteratively remove particles with fewer than $d$ contacts (rattlers) as Nishikawa, Ikeda, & Berthier (*J. Stat. Phys.* **182**, 37, 2021, `arXiv:2007.09418`, DOI `10.1007/s10955-021-02710-8`) Sec. II do. On the densest two-density pairs where our stored `deg > d`-peeled core (`nr_n`) is non-empty for all replicas (`d3_N512`, `d4_N256`, `d5_N256`, `d6_N256`), $\Delta Z_{\mathrm{nr}}/(2d) \in [0.0672, 0.1481]$ gives 2-point slopes `2.20–2.56` vs `2.30–2.84` for $\Delta Z_a$.
   - **Comparison with `arXiv:2007.09418` (Sec. III & Fig. 1; their $\beta$ is our $\alpha$) — NOT the scaling approaching jamming or evidence for `d -> inf`:** In `arXiv:2007.09418`, the mean-field Mari–Kurchan (MK) model yields $\approx 2.6$ for $\Delta z / (2d) \gtrsim 4\times 10^{-2}$ (encompassing our entire `[0.0727, 0.3957]` window), $\approx 3.0$ when fitted up to $\approx 3\times 10^{-2}$, and crosses over to $\approx 3.3$ below $\approx 10^{-2}$; finite-dimensional runs in `d = 3, 4, 8` give $\approx 3.3$ at small $\Delta z$ (`~2.8` in `d = 2`). Accordingly, $\alpha \approx 2.62$ is strictly a **pre-asymptotic effective exponent** (steeper than the empirical FIRE $\Delta Z^{-2}$ scaling of `arXiv:2312.13466`), and its agreement across `d = 3..6` at `N <= 512` is **not** evidence for the critical exponent in infinite dimensions.
   - Separate FIRE $\varphi_J$ benchmarks (`224/224` found & converged, `222/224` strictly rigid, `2` `d=5` inertial nudge-unjammed): $\widehat{\varphi}_J(N=256) = 1.6870, 1.7783, 1.9197, 2.0586$ for $d = 3..6$ (matching logistic $\widehat{\varphi}_J^{\mathrm{GD}}$ within `0.0001–0.0072`).
   - Monodisperse $d = 3$ remains amorphous (`0/336` at `N=128`, `0/224` at `N=256`, `0/168` at `N=512` exceed `Q6 = 0.20`).

4. **Finite-Size Crossover (`log N` Dilute Extreme-Value vs Extended Finite-`N` Mode) & Dimensional Progression:**
   - Nishikawa, Ikeda, & Berthier (2021, `arXiv:2007.09418`, DOI `10.1007/s10955-021-02710-8`) conclude that in **finite dimensions (`d < inf`)**, the relaxation time grows as $\tau \sim \ln N$ at **any finite density below jamming** (via extreme-value statistics over independently relaxing over-connected islands once $L > \xi(\phi)$), **so that no critical exponent characterizes $\tau$ in the thermodynamic limit $N \to \infty$** (only in the mean-field MK model is $\beta \approx 3.3$ free of $\ln N$ divergence).
   - Consistent with that mechanism, in $d = 3$ (`N = 64..512`) at dilute $\widehat{\varphi} = 0.900$, $\tau_{\mathrm{geo}}$ grows linearly in $\ln N$ (`+0.0474 ± 0.0020`, `R^2 = 0.9965`) with localized slow modes ($\mathrm{IPR} \propto N^{-0.276}$). Over our finite sizes (`N <= 512`) closer to jamming ($\widehat{\varphi} = 1.46$–$1.635$), $\mathrm{IPR} \propto N^{-\eta}$ crosses over to extended modes ($\eta = 0.897$–$1.012$); this finite-size, pre-asymptotic window ($\Delta Z_a/(2d) \ge 0.0727$) is not evidence for the `d -> inf` critical exponent.
   - At fixed $\widehat{\varphi} = 0.900$ (`N = 256`), $r_*/d^2$ increases monotonically: `0.21898 -> 0.26143 -> 0.27385 -> 0.31507` for $d = 3 \to 4 \to 5 \to 6$.

## Reproducibility

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Pure Python 3.6+ standard library. Byte-identical across repeated runs and `python3 -O`; matches [`check_output.txt`](check_output.txt) (SHA-256 `7c2fcbeddb61605fd79a8e91359d9a0b5bcd006079f8e4c59133cdc90514a399`) with `12/12` tamper tests rejected and `VERDICT: PASS`.

## Repository Contents

- [`proof.md`](proof.md) — Full technical report, equations, audit tables, exponent fits, literature comparison, and limitations.
- [`verify.py`](verify.py) / [`verify.sh`](verify.sh) — Pure-stdlib verifier and `12` fail-closed tamper tests.
- [`check_output.txt`](check_output.txt) — Canonical deterministic verifier output.
- [`summary.json`](summary.json) — Machine-readable summary of all audited metrics, fits, and spectral/FSS diagnostics.
- [`log.md`](log.md) — Chronological audit, repair, run, and verification log.
- [`manifest.json`](manifest.json) — Top-level SHA-256 manifest of repository files.
- [`data/`](data/) — Deterministic `gzip -9 -n` archives (`20` files, `8,359,277` gz bytes / `22,817,457` raw bytes) and `data/manifest.json`.

## License

Code is licensed under Apache-2.0 and text/data under CC BY 4.0 unless otherwise noted.
