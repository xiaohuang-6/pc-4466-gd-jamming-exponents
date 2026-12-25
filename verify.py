#!/usr/bin/env python3
"""Pure-stdlib verification and tamper-resistance suite for PC-4466.

Python 3.6+ compatible; uses only the standard library and explicit
ValueError exceptions (so all checks hold even under `python3 -O`).

Verifies:
  1. SHA-256 and byte-length integrity of all 20 gzipped files in data/manifest.json
     (both compressed and decompressed payloads), plus shared fam11 solve.cpp hash.
  2. Complete forensic audit of all 4 archived shards (512 replicas): finiteness,
     exact analytical initial random-overlap moments E[e(0)] and E[z(0)/(Nd)],
     monotonicity, zero e==0 states, 37/512 Euler-timeout count (10, 17, 10, 0),
     and Rayleigh vs late-time trace slope agreement.
  3. All 37 repaired timeout comparisons (timeouts_repaired.json.gz): 37/37 contact
     divergence, 14/37 state flips, 37/37 euler max_step_disp > 0.06, 26/37 > 0.10,
     and dopri5_rk4 max_step_disp < 0.025.
  4. All 21 x 8 step-size convergence cases (audit_subset.json.gz): 20/21
     euler_dt_div1 contact divergence (max unjammed r* rel err 1.1359) vs
     0/21 dopri5_rk4 state flips (median rel err 0.00000, max 0.03551).
  5. All 224 FIRE + monotonic bisection phi_J(d, N) packings (fire_phij.json.gz):
     100% found & converged, exact phi_J / phat_J / Z_nr / delta_Nc algebra,
     rigid backbone (nr_n > d+1, delta_Nc >= 0), and d=3 Q6 diagnostics.
  6. All 2,166 production dopri5_rk4 trajectories (10 datasets, d=3..6, N=64..512):
     finiteness, exact phi = phat * d / 2^d, exact Rayleigh identity
     grad_rms^2 / (2 d e) == rayleigh and tau_E_ray == 0.5 / rayleigh,
     exact Marchenko-Pastur edge lam_mp_minus = 2 d^2 (1 - sqrt(C/(d N_a)))^2,
     independent recomputation of trace_slope_late from logged traces,
     exact Jacobi spectral audit (959 unjammed spectra, ov_median > 0.999999,
     923/959 below MP lower edge, 0/959 negative prestressed Hessian modes),
     and d=3 Steinhardt Q6 crystallinity bounds (0 above 0.20 for N >= 128).
  7. Independent recomputation of all 10 power-law fits (B=2000 bootstrap CIs),
     normalized Delta Z_a/(2d) and Delta Z_all/(2d) windows, sub-window and
     deg>d peeled two-density sensitivity checks, IVW summaries, verified
     arXiv:2007.09418 DOI, finite-size log(N) / IPR scaling, and dimensional
     progression against summary.json.
  8. Twelve fail-closed in-memory tamper tests verifying every defect is rejected.
"""

import copy
import gzip
import hashlib
import json
import math
import pathlib
import random
import statistics as st
import sys

ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "data"
FAM11_SOLVE_SHA256 = "e3d31828b8fff9238f5150febd5f29c07e785266803416ffdc8cb4bb9fab2346"
GD_SPECS = [
    (3, 64), (3, 128), (3, 256), (3, 512),
    (4, 64), (4, 128), (4, 256),
    (5, 128), (5, 256),
    (6, 256),
]
PH_CUT = {3: 1.38, 4: 1.50, 5: 1.62, 6: 1.70}


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def check_finite(obj, ctx):
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError("{0}: non-finite float {1}".format(ctx, obj))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_finite(v, "{0}[{1}]".format(ctx, i))
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_finite(v, "{0}.{1}".format(ctx, k))


def load_manifest():
    return json.loads((DATA / "manifest.json").read_text(encoding="utf-8"))


def check_manifest(manifest, overrides=None):
    if manifest.get("problem") != "PC-4466":
        raise ValueError("manifest problem mismatch")
    if manifest.get("shared_fam11_solve_cpp_sha256") != FAM11_SOLVE_SHA256:
        raise ValueError("manifest fam11 hash mismatch")
    tot_gz = 0
    tot_raw = 0
    for entry in manifest["files"]:
        name = entry["file"]
        gz_b = overrides[name] if (overrides and name in overrides) else (DATA / name).read_bytes()
        if len(gz_b) != entry["gz_bytes"]:
            raise ValueError("{0}: gz_bytes mismatch".format(name))
        if sha256_bytes(gz_b) != entry["gz_sha256"]:
            raise ValueError("{0}: gz_sha256 mismatch".format(name))
        raw_b = gzip.decompress(gz_b)
        if len(raw_b) != entry["raw_bytes"]:
            raise ValueError("{0}: raw_bytes mismatch".format(name))
        if sha256_bytes(raw_b) != entry["raw_sha256"]:
            raise ValueError("{0}: raw_sha256 mismatch".format(name))
        if name == "solve.cpp.gz" and sha256_bytes(raw_b) != FAM11_SOLVE_SHA256:
            raise ValueError("solve.cpp raw sha256 mismatch")
        tot_gz += len(gz_b)
        tot_raw += len(raw_b)
    if tot_gz != manifest["total_gz_bytes"] or tot_raw != manifest["total_raw_bytes"]:
        raise ValueError("manifest total bytes mismatch")
    if len(manifest["files"]) != manifest["n_files"]:
        raise ValueError("manifest n_files mismatch")


def load_gz_json(name):
    raw = gzip.decompress((DATA / name).read_bytes())
    obj = json.loads(raw.decode("utf-8"))
    check_finite(obj, name)
    return obj


def ols(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    syy = sum((y - my) ** 2 for y in ys)
    slope = sxy / sxx
    intercept = my - slope * mx
    ss_res = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
    r2 = 1.0 - ss_res / syy if syy > 0 else 1.0
    se = math.sqrt((ss_res / max(1, n - 2)) / sxx) if n > 2 else 0.0
    return {"slope": slope, "intercept": intercept, "r2": r2, "se": se}


def boot_powerlaw(groups_pts, n_boot, seed):
    rng = random.Random(seed)
    def fit_once(sample):
        xs, ys = [], []
        for xlist, tlist in sample:
            xm = sum(xlist) / len(xlist)
            ym = sum(math.log(t) for t in tlist) / len(tlist)
            xs.append(math.log(xm))
            ys.append(ym)
        f = ols(xs, ys)
        return -f["slope"], f["r2"]
    exp0, r2_0 = fit_once(groups_pts)
    boots = []
    for _ in range(n_boot):
        samp = []
        for xlist, tlist in groups_pts:
            m = len(tlist)
            idxs = [rng.randrange(m) for _ in range(m)]
            samp.append(([xlist[i] for i in idxs], [tlist[i] for i in idxs]))
        boots.append(fit_once(samp)[0])
    boots.sort()
    return exp0, [boots[int(0.025 * len(boots))], boots[int(0.975 * len(boots)) - 1]], r2_0


def chi2_sf(df, x):
    """Exact upper-tail chi-square probability Q(df/2, x/2) using only math stdlib."""
    if x <= 0.0:
        return 1.0
    z = 0.5 * x
    if df % 2 == 0:
        m = df // 2
        term = 1.0
        s = term
        for k in range(1, m):
            term *= z / k
            s += term
        return max(0.0, min(1.0, math.exp(-z) * s))
    # Odd df: recurse from Q(1/2, z) = erfc(sqrt(z))
    q = math.erfc(math.sqrt(z))
    # Q(k + 1/2, z) = Q(k - 1/2, z) + z^(k - 1/2) e^(-z) / Gamma(k + 1/2)
    for k in range(1, (df + 1) // 2):
        q += math.exp((k - 0.5) * math.log(z) - z - math.lgamma(k + 0.5))
    return max(0.0, min(1.0, q))


def assert_close(a, b, tol, label):
    if abs(a - b) > tol:
        raise ValueError("{0}: {1:.10g} != {2:.10g} (tol {3:.2e})".format(label, a, b, tol))


def verify_archived(shards, summary):
    exp_nonconv = {3: 10, 4: 17, 5: 10, 6: 0}
    tot_nonconv = 0
    for sh in range(4):
        obj = shards[sh]
        reps = obj["replicas"]
        dim = sh + 3
        if obj["pc"] != 4466 or obj["shard"] != sh or len(reps) != 128:
            raise ValueError("archived shard {0} header mismatch".format(sh))
        nonconv = 0
        nonmono = 0
        e_zero = 0
        e0_obs, e0_th, z0_obs, z0_th = [], [], [], []
        ratios = []
        for r in reps:
            if r["d"] != dim:
                raise ValueError("archived shard {0} dimension mismatch".format(sh))
            phat = r["phi"] * (2 ** dim) / dim
            e0_obs.append(r["trace"][0][1])
            e0_th.append(0.5 * phat * (dim * dim) / ((dim + 1) * (dim + 2)))
            z0_obs.append(r["trace"][0][3])
            z0_th.append(0.5 * phat)
            if any(b[1] > a[1] for a, b in zip(r["trace"], r["trace"][1:])):
                nonmono += 1
            if r["energy_over_Nd"] == 0.0:
                e_zero += 1
            if r["grad_rms"] >= 1e-10:
                nonconv += 1
            elif 0.0 < r["energy_over_Nd"] < 1e-12:
                tr = r["trace"]
                if len(tr) >= 5 and tr[-5][1] > 0.0:
                    slp = -0.5 * (math.log(tr[-1][1]) - math.log(tr[-5][1])) / (tr[-1][0] - tr[-5][0])
                    ray = (r["grad_rms"] ** 2) / (2.0 * dim * r["energy_over_Nd"])
                    ratios.append(slp / ray)
        if nonconv != exp_nonconv[dim]:
            raise ValueError("archived d={0}: nonconv {1} != {2}".format(dim, nonconv, exp_nonconv[dim]))
        if nonmono != 0 or e_zero != 0:
            raise ValueError("archived d={0}: unexpected nonmono={1} e_zero={2}".format(dim, nonmono, e_zero))
        e0_rel = sum(e0_obs) / sum(e0_th) - 1.0
        z0_rel = sum(z0_obs) / sum(z0_th) - 1.0
        if abs(e0_rel) > 0.02 or abs(z0_rel) > 0.02:
            raise ValueError("archived d={0}: initial moment mismatch e0={1} z0={2}".format(dim, e0_rel, z0_rel))
        sa = summary["archived_audit"]["d{0}".format(dim)]
        if sa["nonconv_count"] != nonconv:
            raise ValueError("archived summary nonconv mismatch d={0}".format(dim))
        assert_close(sa["e0_rel_err"], e0_rel, 1e-9, "arch e0_rel d={0}".format(dim))
        assert_close(sa["z0_rel_err"], z0_rel, 1e-9, "arch z0_rel d={0}".format(dim))
        assert_close(sa["ray_slope_ratio_median"], st.median(ratios), 1e-9, "arch ray_ratio d={0}".format(dim))
        tot_nonconv += nonconv
    if tot_nonconv != 37:
        raise ValueError("total archived nonconv != 37")
    return tot_nonconv


def verify_timeouts(to_obj, summary):
    items = to_obj["items"]
    if len(items) != 37 or to_obj["count"] != 37:
        raise ValueError("timeouts count != 37")
    diff_c = 0
    diff_st = 0
    gt_06 = 0
    gt_10 = 0
    for it in items:
        eu = it["euler_long"]
        dp = it["dopri5"]
        if eu["seed"] != dp["seed"] or eu["d"] != dp["d"] or eu["N"] != dp["N"]:
            raise ValueError("timeout seed mismatch")
        if eu["contacts_exact"] != dp["contacts_exact"]:
            diff_c += 1
        if eu["state"] != dp["state"]:
            diff_st += 1
        if eu["max_step_disp"] > 0.06:
            gt_06 += 1
        if eu["max_step_disp"] > 0.10:
            gt_10 += 1
        if dp["max_step_disp"] >= 0.025:
            raise ValueError("dopri5 max_step_disp too large: {0}".format(dp["max_step_disp"]))
    if diff_c != 37 or diff_st != 14 or gt_06 != 37 or gt_10 != 26:
        raise ValueError("timeouts summary mismatch: diff_c={0} diff_st={1} gt06={2} gt10={3}".format(
            diff_c, diff_st, gt_06, gt_10))
    ts = summary["timeouts_repaired"]
    if ts["total_diff_contacts"] != diff_c or ts["total_diff_state"] != diff_st:
        raise ValueError("summary timeouts mismatch")
    return diff_c, diff_st, gt_06, gt_10


def verify_audit_subset(aud_obj, summary):
    cases = aud_obj["cases"]
    if len(cases) != 21:
        raise ValueError("audit_subset len != 21")
    tags = [r["tag"] for r in cases[0]["runs"]]
    if "dopri5_1e-9" not in tags or "dopri5_rk4_1e-9" not in tags or "euler_dt_div1" not in tags:
        raise ValueError("audit_subset missing required tags")
    for tag in tags:
        diff_c = 0
        diff_st = 0
        errs = []
        for c in cases:
            ref = [r["res"] for r in c["runs"] if r["tag"] == "dopri5_1e-9"][0]
            cur = [r["res"] for r in c["runs"] if r["tag"] == tag][0]
            if cur["contacts_exact"] != ref["contacts_exact"]:
                diff_c += 1
            if cur["state"] != ref["state"]:
                diff_st += 1
            if ref["state"] == "unjammed" and cur["state"] == "unjammed" and ref["rayleigh"] > 0 and cur["rayleigh"] > 0:
                errs.append(abs(cur["rayleigh"] / ref["rayleigh"] - 1.0))
        st_row = summary["audit_subset"]["tags"][tag]
        if st_row["diff_contacts"] != diff_c or st_row["diff_state"] != diff_st:
            raise ValueError("audit_subset mismatch for {0}".format(tag))
        assert_close(st_row["max_unj_r_rel_err"], max(errs) if errs else 0.0, 1e-9, "audit max err " + tag)
        assert_close(st_row["median_unj_r_rel_err"], st.median(errs) if errs else 0.0, 1e-9, "audit med err " + tag)
    if summary["audit_subset"]["tags"]["euler_dt_div1"]["diff_contacts"] != 20:
        raise ValueError("euler_dt_div1 diff_contacts != 20")
    if summary["audit_subset"]["tags"]["dopri5_rk4_1e-9"]["diff_state"] != 0:
        raise ValueError("dopri5_rk4_1e-9 diff_state != 0")
    return len(cases)


def verify_fire(fire_obj, summary):
    groups = fire_obj["groups"]
    if len(groups) != 9:
        raise ValueError("fire groups len != 9")
    tot = 0
    tot_rig = 0
    tot_nu = 0
    for g in groups:
        d, n = g["d"], g["N"]
        rs = g["replicas"]
        tot += len(rs)
        rig = []
        n_nu = 0
        for r in rs:
            if not (r["found"] and r["conv"]):
                raise ValueError("fire d={0} N={1} unconverged/unfound".format(d, n))
            if r["grad_rms"] >= 1e-12:
                raise ValueError("fire grad_rms >= 1e-12")
            assert_close(r["phi_J"], 0.5 * (r["phi_lo"] + r["phi_hi"]), 1e-9, "fire phi_J")
            assert_close(r["phat_J"], r["phi_hi"] * (2 ** d) / d, 1e-8, "fire phat_J")
            iso = d * (r["nr_n"] - 1) + 1
            if r["nr_n"] > d + 1 and r["delta_Nc"] >= 0:
                if r["delta_Nc"] != r["nr_contacts"] - iso:
                    raise ValueError("fire rigidity algebra mismatch d={0} N={1}".format(d, n))
                assert_close(r["Z_nr"], 2.0 * r["nr_contacts"] / r["nr_n"], 1e-8, "fire Z_nr")
                rig.append(r)
            else:
                # Documented inertial nudge-unjammed replicas (must have vanishing energy < 1e-20)
                if r["energy_over_Nd"] >= 1e-20:
                    raise ValueError("fire non-rigid replica with non-vanishing e={0}".format(r["energy_over_Nd"]))
                n_nu += 1
        key = "d{0}_N{1}".format(d, n)
        fs = summary["fire_phij"][key]
        if fs["n_ok"] != len(rig) or fs["n_nudge_unjammed"] != n_nu:
            raise ValueError("fire rigid/nudge counts mismatch " + key)
        assert_close(fs["phi_J_mean"], st.mean(r["phi_J"] for r in rig), 1e-9, "fire sum phi_J " + key)
        assert_close(fs["phat_J_mean"], st.mean(r["phat_J"] for r in rig), 1e-9, "fire sum phat_J " + key)
        tot_rig += len(rig)
        tot_nu += n_nu
    if tot != 224 or tot_rig != 222 or tot_nu != 2:
        raise ValueError("fire totals mismatch: tot={0} rig={1} nu={2}".format(tot, tot_rig, tot_nu))
    return tot, tot_rig, tot_nu


def verify_gd_and_fits(gd_objs, summary):
    tot = 0
    n_jac = 0
    n_below = 0
    n_neg_h = 0
    n_slp = 0
    ovs = []
    ray_errs = []
    slp_errs = []
    all_dza_lo, all_dza_hi = [], []
    all_dzall_lo, all_dzall_hi = [], []
    all_rep_lo, all_rep_hi = [], []
    all_top4_lo, all_top4_hi = [], []
    for d, n in GD_SPECS:
        obj = gd_objs[(d, n)]
        reps = obj["replicas"]
        tot += len(reps)
        if obj["d"] != d or obj["N"] != n:
            raise ValueError("gd header mismatch d={0} N={1}".format(d, n))
        for r in reps:
            assert_close(r["phi"], r["phat"] * d / (2 ** d), 1e-9, "gd phi")
            if r["energy_over_Nd"] > 0.0:
                ray_exp = (r["grad_rms"] ** 2) / (2.0 * d * r["energy_over_Nd"])
                assert_close(r["rayleigh"], ray_exp, 1e-8 * max(1.0, abs(ray_exp)), "gd rayleigh")
            if r["rayleigh"] > 0.0:
                assert_close(r["tau_E_ray"], 0.5 / r["rayleigh"], 1e-8 * max(1.0, abs(r["tau_E_ray"])), "gd tau_E_ray")
            if r["contacts_exact"] > 0 and r["active_n"] > 0:
                c_mp = r["contacts_exact"] / (d * r["active_n"])
                lmp_exp = 2.0 * d * d * ((1.0 - math.sqrt(c_mp)) ** 2)
                assert_close(r["lam_mp_minus"], lmp_exp, 1e-7 * max(1.0, lmp_exp), "gd lam_mp_minus")
            if "trace" in r:
                tr = r["trace"]
                m = len(tr)
                if m >= 6 and tr[m - 1][1] > 0.0 and tr[max(0, m - 6)][1] > 0.0 and tr[m - 1][0] > tr[max(0, m - 6)][0]:
                    i0 = max(0, m - 6)
                    slp_re = -0.5 * (math.log(tr[m - 1][1]) - math.log(tr[i0][1])) / (tr[m - 1][0] - tr[i0][0])
                    assert_close(r["trace_slope_late"], slp_re, 1e-7 * max(1.0, abs(slp_re)), "gd trace_slope_late")
            if r["state"] == "unjammed":
                if r.get("did_jacobi"):
                    n_jac += 1
                    ovs.append(r["lam_mode_overlap"])
                    if r["lam_mode_match"] > 0.0:
                        ray_errs.append(abs(r["rayleigh"] / r["lam_mode_match"] - 1.0))
                    if r["contacts_exact"] / (d * max(1, r["active_n"])) < 1.0 and r["lam_mode_match"] < r["lam_mp_minus"]:
                        n_below += 1
                    if r["n_neg_H"] > 0:
                        n_neg_h += 1
                if r["trace_slope_late"] > 0.0 and r["rayleigh"] > 0.0:
                    n_slp += 1
                    slp_errs.append(abs(r["trace_slope_late"] / r["rayleigh"] - 1.0))
        if d == 3 and n >= 128:
            if any(r["Q6"] > 0.20 for r in reps):
                raise ValueError("d=3 N={0} unexpected Q6 > 0.20".format(n))
        # Recompute power-law fits & compare with summary.json
        by_ph = {}
        for r in reps:
            by_ph.setdefault(round(r["phat"], 4), []).append(r)
        pure_phs = sorted(ph for ph, rs in by_ph.items() if all(r["state"] == "unjammed" and r["rayleigh"] > 0 for r in rs))
        crit_phs = [ph for ph in pure_phs if ph >= PH_CUT[d]]
        pts_dza = [([2 * d - 2 * r["contacts_exact"] / max(1, r["active_n"]) for r in by_ph[ph]],
                    [r["tau_E_ray"] for r in by_ph[ph]]) for ph in crit_phs]
        a_exp, a_ci, a_r2 = boot_powerlaw(pts_dza, 2000, 5466 + d * 1000 + n)
        key = "d{0}_N{1}".format(d, n)
        fs = summary["powerlaw_fits"][key]["alpha_dZa_crit"]
        assert_close(fs["exponent"], a_exp, 1e-9, "alpha_dZa_crit " + key)
        assert_close(fs["ci95"][0], a_ci[0], 1e-9, "alpha_dZa_crit ci_lo " + key)
        assert_close(fs["ci95"][1], a_ci[1], 1e-9, "alpha_dZa_crit ci_hi " + key)
        assert_close(fs["r2"], a_r2, 1e-9, "alpha_dZa_crit r2 " + key)
        phij_ref = summary["powerlaw_fits"][key]["phat_J_fire_ref"]
        pts_ph = [([phij_ref - ph] * len(by_ph[ph]), [r["tau_E_ray"] for r in by_ph[ph]]) for ph in crit_phs if ph < phij_ref]
        b_exp, b_ci, b_r2 = boot_powerlaw(pts_ph, 2000, 8466 + d * 1000 + n)
        fb = summary["powerlaw_fits"][key]["beta_phatJ_fire"]
        assert_close(fb["exponent"], b_exp, 1e-9, "beta_phatJ_fire " + key)
        assert_close(fb["ci95"][0], b_ci[0], 1e-9, "beta ci_lo " + key)
        assert_close(fb["ci95"][1], b_ci[1], 1e-9, "beta ci_hi " + key)

        # Normalized Delta Z_a/(2d), Delta Z_all/(2d), sub-window, and nr_n checks
        pf = summary["powerlaw_fits"][key]
        dza_means = [sum(2 * d - 2 * r["contacts_exact"] / max(1, r["active_n"]) for r in by_ph[ph]) / len(by_ph[ph]) / (2 * d) for ph in crit_phs]
        dzall_means = [sum(2 * d - 2 * r["contacts_exact"] / n for r in by_ph[ph]) / len(by_ph[ph]) / (2 * d) for ph in crit_phs]
        rep_dzan = [(2 * d - 2 * r["contacts_exact"] / max(1, r["active_n"])) / (2 * d) for ph in crit_phs for r in by_ph[ph]]
        top4_phs = crit_phs[-4:]
        top4_means = [sum(2 * d - 2 * r["contacts_exact"] / max(1, r["active_n"]) for r in by_ph[ph]) / len(by_ph[ph]) / (2 * d) for ph in top4_phs]
        assert_close(pf["dZa_over_2d_window"][0], min(dza_means), 1e-9, "dZa_over_2d_window lo " + key)
        assert_close(pf["dZa_over_2d_window"][1], max(dza_means), 1e-9, "dZa_over_2d_window hi " + key)
        assert_close(pf["dZall_over_2d_window"][0], min(dzall_means), 1e-9, "dZall_over_2d_window lo " + key)
        assert_close(pf["dZall_over_2d_window"][1], max(dzall_means), 1e-9, "dZall_over_2d_window hi " + key)
        assert_close(pf["dZa_over_2d_replica_range"][0], min(rep_dzan), 1e-9, "dZa_rep_range lo " + key)
        assert_close(pf["dZa_over_2d_replica_range"][1], max(rep_dzan), 1e-9, "dZa_rep_range hi " + key)
        assert_close(pf["dZa_top4_over_2d_window"][0], min(top4_means), 1e-9, "dZa_top4_win lo " + key)
        assert_close(pf["dZa_top4_over_2d_window"][1], max(top4_means), 1e-9, "dZa_top4_win hi " + key)
        all_dza_lo.append(min(dza_means)); all_dza_hi.append(max(dza_means))
        all_dzall_lo.append(min(dzall_means)); all_dzall_hi.append(max(dzall_means))
        all_rep_lo.append(min(rep_dzan)); all_rep_hi.append(max(rep_dzan))
        all_top4_lo.append(min(top4_means)); all_top4_hi.append(max(top4_means))

        sub_pts = [(math.log(sum(2 * d - 2 * r["contacts_exact"] / max(1, r["active_n"]) for r in by_ph[ph]) / len(by_ph[ph])),
                    sum(math.log(r["tau_E_ray"]) for r in by_ph[ph]) / len(by_ph[ph]))
                   for ph, zn in zip(crit_phs, dza_means) if zn < 0.20]
        sup_pts = [(math.log(sum(2 * d - 2 * r["contacts_exact"] / max(1, r["active_n"]) for r in by_ph[ph]) / len(by_ph[ph])),
                    sum(math.log(r["tau_E_ray"]) for r in by_ph[ph]) / len(by_ph[ph]))
                   for ph, zn in zip(crit_phs, dza_means) if zn >= 0.20]
        if len(sub_pts) >= 2:
            assert_close(pf["alpha_dZa_lt_020"]["exponent"], -ols([p[0] for p in sub_pts], [p[1] for p in sub_pts])["slope"], 1e-9, "alpha_lt_020 " + key)
        elif pf["alpha_dZa_lt_020"] is not None:
            raise ValueError("unexpected alpha_dZa_lt_020 " + key)
        if len(sup_pts) >= 2:
            assert_close(pf["alpha_dZa_ge_020"]["exponent"], -ols([p[0] for p in sup_pts], [p[1] for p in sup_pts])["slope"], 1e-9, "alpha_ge_020 " + key)
        elif pf["alpha_dZa_ge_020"] is not None:
            raise ValueError("unexpected alpha_dZa_ge_020 " + key)

        nr_phs = [ph for ph in crit_phs if all(r["nr_n"] > 0 for r in by_ph[ph])]
        if len(nr_phs) >= 2:
            pts_nr, pts_a, znr_norm = [], [], []
            for ph in nr_phs:
                rs = by_ph[ph]
                tl = sum(math.log(r["tau_E_ray"]) for r in rs) / len(rs)
                znr = sum(2 * d - 2 * r["nr_contacts"] / r["nr_n"] for r in rs) / len(rs)
                za = sum(2 * d - 2 * r["contacts_exact"] / max(1, r["active_n"]) for r in rs) / len(rs)
                pts_nr.append((math.log(znr), tl))
                pts_a.append((math.log(za), tl))
                znr_norm.append(znr / (2 * d))
            nc = pf["dZnr_two_point_check"]
            if nc is None or nc["phats"] != nr_phs:
                raise ValueError("dZnr_two_point_check phats mismatch " + key)
            assert_close(nc["dZnr_over_2d_window"][0], min(znr_norm), 1e-9, "dZnr win lo " + key)
            assert_close(nc["dZnr_over_2d_window"][1], max(znr_norm), 1e-9, "dZnr win hi " + key)
            assert_close(nc["alpha_dZnr"], -ols([p[0] for p in pts_nr], [p[1] for p in pts_nr])["slope"], 1e-9, "alpha_dZnr " + key)
            assert_close(nc["alpha_dZa_same_phats"], -ols([p[0] for p in pts_a], [p[1] for p in pts_a])["slope"], 1e-9, "alpha_dZa_same_phats " + key)
        elif pf["dZnr_two_point_check"] is not None:
            raise ValueError("unexpected dZnr_two_point_check " + key)

    # Verify pre-asymptotic revision audit block (windows, DOI, IVW summaries)
    pa = summary["preasymptotic_revision_audit"]
    if pa.get("arXiv_2007_09418_doi") != "10.1007/s10955-021-02710-8":
        raise ValueError("arXiv:2007.09418 DOI mismatch: {0}".format(pa.get("arXiv_2007_09418_doi")))
    assert_close(pa["overall_dZa_over_2d_window"][0], min(all_dza_lo), 1e-9, "overall_dZa_win lo")
    assert_close(pa["overall_dZa_over_2d_window"][1], max(all_dza_hi), 1e-9, "overall_dZa_win hi")
    assert_close(pa["overall_dZall_over_2d_window"][0], min(all_dzall_lo), 1e-9, "overall_dZall_win lo")
    assert_close(pa["overall_dZall_over_2d_window"][1], max(all_dzall_hi), 1e-9, "overall_dZall_win hi")
    assert_close(pa["overall_dZa_over_2d_replica_range"][0], min(all_rep_lo), 1e-9, "overall_dZa_rep lo")
    assert_close(pa["overall_dZa_over_2d_replica_range"][1], max(all_rep_hi), 1e-9, "overall_dZa_rep hi")
    assert_close(pa["overall_dZa_top4_over_2d_window"][0], min(all_top4_lo), 1e-9, "overall_dZa_top4 lo")
    assert_close(pa["overall_dZa_top4_over_2d_window"][1], max(all_top4_hi), 1e-9, "overall_dZa_top4 hi")
    if pa["overall_dZa_over_2d_window"][0] <= 0.04:
        raise ValueError("unexpected density mean inside asymptotic crossover <= 0.04")
    all_keys = ["d{0}_N{1}".format(d, n) for d, n in GD_SPECS]
    max_keys = ["d3_N512", "d4_N256", "d5_N256", "d6_N256"]
    for field in ("alpha_dZa_crit", "alpha_dZa_top4", "alpha_dZall_crit", "alpha_dZa_all"):
        for subset_name, keys in (("all10", all_keys), ("largestN_per_d", max_keys)):
            ws, vals = [], []
            for kk in keys:
                ff = summary["powerlaw_fits"][kk][field]
                ws.append(1.0 / (ff["se_boot"] ** 2))
                vals.append(ff["exponent"])
            mu = sum(w * v for w, v in zip(ws, vals)) / sum(ws)
            se_mu = 1.0 / math.sqrt(sum(ws))
            q_val = sum(w * (v - mu) ** 2 for w, v in zip(ws, vals))
            df = len(keys) - 1
            p_val = chi2_sf(df, q_val)
            got = pa["ivw_summaries"][field][subset_name]
            assert_close(got["alpha"], mu, 1e-9, "ivw alpha {0} {1}".format(field, subset_name))
            assert_close(got["se"], se_mu, 1e-9, "ivw se {0} {1}".format(field, subset_name))
            assert_close(got["Q"], q_val, 1e-9, "ivw Q {0} {1}".format(field, subset_name))
            if got["df"] != df:
                raise ValueError("ivw df mismatch {0} {1}".format(field, subset_name))
            assert_close(got["p"], p_val, 1e-9, "ivw p {0} {1}".format(field, subset_name))

    if tot != 2166 or n_jac != 959 or n_below != 923 or n_neg_h != 0 or n_slp != 1175:
        raise ValueError("spectral counts mismatch: tot={0} jac={1} below={2} negH={3} slp={4}".format(
            tot, n_jac, n_below, n_neg_h, n_slp))
    sa = summary["spectral_audit"]
    assert_close(sa["ov_median"], st.median(ovs), 1e-10, "ov_median")
    if sa["ov_median"] <= 0.999999:
        raise ValueError("ov_median too low")
    assert_close(sa["ray_match_median_err"], st.median(ray_errs), 1e-10, "ray_match_median_err")
    assert_close(sa["slp_ray_median_err"], st.median(slp_errs), 1e-10, "slp_ray_median_err")
    # Check d=3 FSS log(N) at phat=0.90 and IPR eta at phat=1.56
    ns3 = [64, 128, 256, 512]
    taus09 = [math.exp(st.mean(math.log(r["tau_E_ray"]) for r in gd_objs[(3, n)]["replicas"]
                               if abs(r["phat"] - 0.90) < 1e-4)) for n in ns3]
    ft09 = ols([math.log(n) for n in ns3], taus09)
    assert_close(summary["finite_size_scaling"]["d3"]["0.900"]["logN_slope"], ft09["slope"], 1e-9, "fss d3 0.90 logN slope")
    assert_close(summary["finite_size_scaling"]["d3"]["0.900"]["logN_r2"], ft09["r2"], 1e-9, "fss d3 0.90 logN r2")
    iprs156 = [st.median((r["lam_mode_ipr"] if r.get("did_jacobi") else r["f_ipr"]) for r in gd_objs[(3, n)]["replicas"]
                         if abs(r["phat"] - 1.56) < 1e-4) for n in ns3]
    fi156 = ols([math.log(n) for n in ns3], [math.log(x) for x in iprs156])
    assert_close(summary["finite_size_scaling"]["d3"]["1.560"]["ipr_eta"], -fi156["slope"], 1e-9, "fss d3 1.56 ipr_eta")
    # Check dimensional progression
    for idx, d in enumerate((3, 4, 5, 6)):
        rs = [r for r in gd_objs[(d, 256)]["replicas"] if abs(r["phat"] - 0.90) < 1e-4]
        rd2 = math.exp(st.mean(math.log(r["rayleigh"] / (d * d)) for r in rs))
        assert_close(summary["dim_progression_phat090_N256"][idx]["r_over_d2_geo"], rd2, 1e-9, "dim prog d={0}".format(d))
    return tot, n_jac, n_below, n_neg_h, n_slp


def expect_reject(name, fn):
    try:
        fn()
    except ValueError:
        return name
    raise RuntimeError("TAMPER TEST FAILED TO REJECT: " + name)


def run_tamper_tests(manifest, shards, to_obj, aud_obj, fire_obj, gd_objs, summary):
    rejected = []

    def t1_gz_bitflip():
        b = bytearray((DATA / "results_3.json.gz").read_bytes())
        b[len(b) // 2] ^= 0x01
        check_manifest(manifest, {"results_3.json.gz": bytes(b)})
    rejected.append(expect_reject("manifest_gz_bitflip", t1_gz_bitflip))

    def t2_raw_sha():
        m = copy.deepcopy(manifest)
        m["files"][0]["raw_sha256"] = "0" * 64
        check_manifest(m)
    rejected.append(expect_reject("manifest_raw_sha_mismatch", t2_raw_sha))

    def t3_nan_grad():
        g = copy.deepcopy(gd_objs[(3, 64)])
        g["replicas"][0]["grad_rms"] = float("nan")
        check_finite(g, "tamper_nan")
    rejected.append(expect_reject("gd_nan_grad_rms", t3_nan_grad))

    def t4_tau_perturb():
        g = dict(gd_objs)
        g3 = copy.deepcopy(gd_objs[(3, 64)])
        g3["replicas"][0]["tau_E_ray"] *= 1.01
        g[(3, 64)] = g3
        verify_gd_and_fits(g, summary)
    rejected.append(expect_reject("gd_tau_E_ray_mismatch", t4_tau_perturb))

    def t5_mp_perturb():
        g = dict(gd_objs)
        g3 = copy.deepcopy(gd_objs[(3, 64)])
        g3["replicas"][0]["lam_mp_minus"] *= 1.01
        g[(3, 64)] = g3
        verify_gd_and_fits(g, summary)
    rejected.append(expect_reject("gd_lam_mp_minus_mismatch", t5_mp_perturb))

    def t6_arch_nonconv():
        s = copy.deepcopy(summary)
        s["archived_audit"]["d3"]["nonconv_count"] = 9
        verify_archived(shards, s)
    rejected.append(expect_reject("archived_nonconv_count_tamper", t6_arch_nonconv))

    def t7_timeout_match():
        t = copy.deepcopy(to_obj)
        t["items"][0]["dopri5"]["contacts_exact"] = t["items"][0]["euler_long"]["contacts_exact"]
        verify_timeouts(t, summary)
    rejected.append(expect_reject("timeout_contact_diff_tamper", t7_timeout_match))

    def t8_fire_rigidity():
        f = copy.deepcopy(fire_obj)
        f["groups"][0]["replicas"][0]["delta_Nc"] = -1
        verify_fire(f, summary)
    rejected.append(expect_reject("fire_negative_delta_Nc", t8_fire_rigidity))

    def t9_summary_alpha():
        s = copy.deepcopy(summary)
        s["powerlaw_fits"]["d4_N256"]["alpha_dZa_crit"]["exponent"] += 0.02
        verify_gd_and_fits(gd_objs, s)
    rejected.append(expect_reject("summary_alpha_dZa_crit_tamper", t9_summary_alpha))

    def t10_dZa_window():
        s = copy.deepcopy(summary)
        s["powerlaw_fits"]["d3_N512"]["dZa_over_2d_window"][0] -= 0.01
        verify_gd_and_fits(gd_objs, s)
    rejected.append(expect_reject("dZa_over_2d_window_tamper", t10_dZa_window))

    def t11_ivw_alpha():
        s = copy.deepcopy(summary)
        s["preasymptotic_revision_audit"]["ivw_summaries"]["alpha_dZa_crit"]["all10"]["alpha"] += 0.01
        verify_gd_and_fits(gd_objs, s)
    rejected.append(expect_reject("ivw_alpha_tamper", t11_ivw_alpha))

    def t12_bad_doi():
        s = copy.deepcopy(summary)
        s["preasymptotic_revision_audit"]["arXiv_2007_09418_doi"] = "10.1007/s10955-021-02712-9"
        verify_gd_and_fits(gd_objs, s)
    rejected.append(expect_reject("arXiv_2007_09418_bad_doi", t12_bad_doi))

    return rejected


def main():
    manifest = load_manifest()
    check_manifest(manifest)
    summary = json.loads((ROOT / "summary.json").read_text(encoding="utf-8"))
    check_finite(summary, "summary.json")

    shards = {sh: load_gz_json("results_{0}.json.gz".format(sh)) for sh in range(4)}
    to_obj = load_gz_json("timeouts_repaired.json.gz")
    aud_obj = load_gz_json("audit_subset.json.gz")
    fire_obj = load_gz_json("fire_phij.json.gz")
    gd_objs = {(d, n): load_gz_json("gd_d{0}_n{1}.json.gz".format(d, n)) for d, n in GD_SPECS}

    tot_nonconv = verify_archived(shards, summary)
    diff_c, diff_st, gt_06, gt_10 = verify_timeouts(to_obj, summary)
    n_aud = verify_audit_subset(aud_obj, summary)
    n_fire, n_fire_rig, n_fire_nu = verify_fire(fire_obj, summary)
    tot_gd, n_jac, n_below, n_neg_h, n_slp = verify_gd_and_fits(gd_objs, summary)
    rejected = run_tamper_tests(manifest, shards, to_obj, aud_obj, fire_obj, gd_objs, summary)

    print("PC-4466 VERIFICATION REPORT")
    print("manifest: {0} files, gz_bytes={1}, raw_bytes={2}, fam11_solve_sha256={3}".format(
        manifest["n_files"], manifest["total_gz_bytes"], manifest["total_raw_bytes"], FAM11_SOLVE_SHA256))
    print("archived_audit: 512 replicas, nonconv={0}/512 (d3=10, d4=17, d5=10, d6=0), nonmono=0, e_zero=0".format(tot_nonconv))
    print("timeouts_repaired: 37 items, diff_contacts={0}/37, diff_state={1}/37, eu_disp_gt_0.06={2}/37, eu_disp_gt_0.10={3}/37".format(
        diff_c, diff_st, gt_06, gt_10))
    print("audit_subset: {0} cases x 8 integrators, euler_dt_div1 diff_c=20/21 max_r_err={1:.5f}, dopri5_rk4 diff_st=0/21 med_r_err={2:.5f} max_r_err={3:.5f}".format(
        n_aud,
        summary["audit_subset"]["tags"]["euler_dt_div1"]["max_unj_r_rel_err"],
        summary["audit_subset"]["tags"]["dopri5_rk4_1e-9"]["median_unj_r_rel_err"],
        summary["audit_subset"]["tags"]["dopri5_rk4_1e-9"]["max_unj_r_rel_err"]))
    print("fire_phij: {0}/{0} found & converged, {1}/{0} strictly rigid (delta_Nc >= 0), {2} d=5 inertial nudge-unjammed (e < 1e-20)".format(
        n_fire, n_fire_rig, n_fire_nu))
    print("gd_production: {0} replicas across 10 (d, N) sets (d=3..6, N=64..512)".format(tot_gd))
    print("spectral_audit: n_jacobi={0}, ov_median={1:.10f}, ray_match_med_err={2:.3e}, slp_checked={3}, slp_ray_med_err={4:.6f}, below_MP={5}/{0}, neg_H={6}/{0}".format(
        n_jac,
        summary["spectral_audit"]["ov_median"],
        summary["spectral_audit"]["ray_match_median_err"],
        n_slp,
        summary["spectral_audit"]["slp_ray_median_err"],
        n_below,
        n_neg_h))
    print("alpha_dZa_crit (pre-asymptotic effective exponent, B=2000 bootstrap; deg>=1, no <d rattler removal):")
    for d, n in GD_SPECS:
        k = "d{0}_N{1}".format(d, n)
        pf = summary["powerlaw_fits"][k]
        f = pf["alpha_dZa_crit"]
        b = pf["beta_phatJ_fire"]
        w = pf["dZa_over_2d_window"]
        print("  {0:7s}: alpha={1:.4f} [{2:.4f}, {3:.4f}] R2={4:.4f} dZa/(2d)=[{5:.4f},{6:.4f}] | beta_fire={7:.4f} [{8:.4f}, {9:.4f}] R2={10:.4f}".format(
            k, f["exponent"], f["ci95"][0], f["ci95"][1], f["r2"], w[0], w[1],
            b["exponent"], b["ci95"][0], b["ci95"][1], b["r2"]))
    pa = summary["preasymptotic_revision_audit"]
    ic = pa["ivw_summaries"]["alpha_dZa_crit"]
    it = pa["ivw_summaries"]["alpha_dZa_top4"]
    ia = pa["ivw_summaries"]["alpha_dZa_all"]
    print("preasymptotic_window: dZa/(2d)=[{0:.4f}, {1:.4f}] (dZall/(2d)=[{2:.4f}, {3:.4f}], all > 0.04); arXiv:2007.09418 DOI={4}".format(
        pa["overall_dZa_over_2d_window"][0], pa["overall_dZa_over_2d_window"][1],
        pa["overall_dZall_over_2d_window"][0], pa["overall_dZall_over_2d_window"][1],
        pa["arXiv_2007_09418_doi"]))
    print("ivw_alpha: crit_all10={0:.4f}+/-{1:.4f} (Q={2:.2f}, df={3}, p={4:.3f}); crit_maxN={5:.4f}+/-{6:.4f} (Q={7:.2f}, df={8}, p={9:.3f}); top4_all10={10:.4f}+/-{11:.4f}; all_all10={12:.4f}+/-{13:.4f} (Q={14:.2f}, p={15:.4f})".format(
        ic["all10"]["alpha"], ic["all10"]["se"], ic["all10"]["Q"], ic["all10"]["df"], ic["all10"]["p"],
        ic["largestN_per_d"]["alpha"], ic["largestN_per_d"]["se"], ic["largestN_per_d"]["Q"], ic["largestN_per_d"]["df"], ic["largestN_per_d"]["p"],
        it["all10"]["alpha"], it["all10"]["se"],
        ia["all10"]["alpha"], ia["all10"]["se"], ia["all10"]["Q"], ia["all10"]["p"]))
    nr_parts = []
    for k in ("d3_N512", "d4_N256", "d5_N256", "d6_N256"):
        nc = summary["powerlaw_fits"][k]["dZnr_two_point_check"]
        nr_parts.append("{0}:nr={1:.3f}/a={2:.3f}[{3:.4f},{4:.4f}]".format(
            k, nc["alpha_dZnr"], nc["alpha_dZa_same_phats"], nc["dZnr_over_2d_window"][0], nc["dZnr_over_2d_window"][1]))
    print("nr_peeled_2pt_check (deg>d): " + ", ".join(nr_parts))
    print("crystallinity_d3: N64 Q6_max={0:.4f} (n>0.20: {1}), N128 Q6_max={2:.4f} (n>0.20: {3}), N256 Q6_max={4:.4f} (n>0.20: {5}), N512 Q6_max={6:.4f} (n>0.20: {7})".format(
        summary["crystallinity_d3"]["d3_N64"]["Q6_max"], summary["crystallinity_d3"]["d3_N64"]["n_Q6_gt_020"],
        summary["crystallinity_d3"]["d3_N128"]["Q6_max"], summary["crystallinity_d3"]["d3_N128"]["n_Q6_gt_020"],
        summary["crystallinity_d3"]["d3_N256"]["Q6_max"], summary["crystallinity_d3"]["d3_N256"]["n_Q6_gt_020"],
        summary["crystallinity_d3"]["d3_N512"]["Q6_max"], summary["crystallinity_d3"]["d3_N512"]["n_Q6_gt_020"]))
    print("fss_d3: phat=0.900 logN_slope={0:+.4f} R2={1:.4f} eta={2:.3f}; phat=1.560 eta={3:.3f} R2={4:.4f}; phat=1.615 eta={5:.3f}".format(
        summary["finite_size_scaling"]["d3"]["0.900"]["logN_slope"],
        summary["finite_size_scaling"]["d3"]["0.900"]["logN_r2"],
        summary["finite_size_scaling"]["d3"]["0.900"]["ipr_eta"],
        summary["finite_size_scaling"]["d3"]["1.560"]["ipr_eta"],
        summary["finite_size_scaling"]["d3"]["1.560"]["ipr_r2"],
        summary["finite_size_scaling"]["d3"]["1.615"]["ipr_eta"]))
    print("dim_prog_phat090_N256: " + ", ".join(
        "d={0}:r/d2={1:.5f}".format(x["d"], x["r_over_d2_geo"]) for x in summary["dim_progression_phat090_N256"]))
    print("tamper_tests: {0}/{0} rejected ({1})".format(len(rejected), ", ".join(rejected)))
    print("VERDICT: PASS")


if __name__ == "__main__":
    main()
