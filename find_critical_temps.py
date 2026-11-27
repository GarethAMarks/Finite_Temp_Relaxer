#!/usr/bin/env python3
"""Find critical temperature T_c(lambda) — the saddle-node temperature where
the local M-max and new local min of the finite-T family merge (= the max
vanishes and the stable branch ceases to exist).

Approach (unified for all lambda):
  1. Locate the T=0 M-max (sigma_max_T0, omega_at_max_T0).
  2. Scan T across the full range using *dilute-side* ω-continuation with a
     large num_models (so Newton can push past the turning point at sigma_max).
  3. At each T detect the near-saddle-node max+min pair (max near sigma_max_T0,
     min paired to it by closest sigma). Record prominence = M_max - M_min.
  4. Fit prom^(2/3) linearly vs T. Depending on which side of the saddle-node
     we observe:
       - If prominence is DECREASING with T → approaching saddle-node from
         BELOW (standard scenario for small/medium lambda). Extrapolate forward
         to prom=0.
       - If prominence is INCREASING with T → observing only the pair-birth
         side for large lambda; saddle-node is above solver's reach. Extrapolate
         backward (the pair-birth T is reported as T_c; actual death T is
         higher but unreachable — noted in log).
  5. Save:
       critical_families/lam{lam}_T0.dat    — T=0 baseline family
       critical_families/lam{lam}_Tcrit.dat — family at T with smallest
                                              observed prominence (visually
                                              shows the near-vanishing max)
"""

import argparse
import math
import re
import shutil
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PAR = ROOT / "FiniteTempRelaxer.par"
BIN = ROOT / "finite_temp_relaxer"
MODELS = ROOT / "bs_models.dat"
FAMDIR = ROOT / "critical_families"
FAMDIR.mkdir(exist_ok=True)

LAMBDAS = [1, 2, 3, 5, 7.5, 10, 15, 20, 25, 30, 40, 50, 75, 100,
           150, 200, 250, 300, 400, 500, 750, 1000]

CUTOFF = 99
OMEGA_STEP_T0 = +0.00025
OMEGA_STEP = +0.00020
NUM_MODELS_T0 = 500
NUM_MODELS = 2000


def grid_size_for(lam):
    if lam <= 50: return 300
    if lam <= 200: return 400
    if lam <= 500: return 500
    return 600


def set_kv(txt, k, v):
    pat = re.compile(rf"^(\s*{re.escape(k)}\s*=\s*)([^\n#]*)(.*)$", re.M)
    return pat.sub(lambda m: m.group(1) + str(v) + m.group(3), txt)


def write_par(overrides):
    t = PAR.read_text()
    for k, v in overrides.items():
        t = set_kv(t, k, v)
    PAR.write_text(t)


def run_once(overrides, timeout=300):
    MODELS.write_text("# sigma0 M omega r99 r90 N\n")
    write_par(overrides)
    try:
        subprocess.run([str(BIN)], cwd=str(ROOT), capture_output=True,
                       text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return []
    rows = []
    for l in MODELS.read_text().splitlines():
        if l.startswith("#") or not l.strip(): continue
        try: rows.append(list(map(float, l.split())))
        except ValueError: continue
    return rows


def near_sn_pair(rows, sigma_max_T0, max_sig_sep_frac=0.35, edge_frac=0.02):
    """Return (max, min) closest-in-sigma near sigma_max_T0, or (None, None)."""
    if len(rows) < 20: return (None, None)
    rs = sorted(rows, key=lambda r: r[0])
    M = [r[1] for r in rs]; s = [r[0] for r in rs]
    n = len(M); buf = max(3, int(edge_frac * n))
    tol_max = max_sig_sep_frac * sigma_max_T0
    # Max must be CLOSE to sigma_max_T0; min just needs to be interior and
    # paired to the max.
    mxs = [(i, s[i], M[i]) for i in range(buf, n - buf)
           if M[i] > M[i-1] and M[i] > M[i+1] and abs(s[i] - sigma_max_T0) < tol_max]
    mns = [(i, s[i], M[i]) for i in range(buf, n - buf)
           if M[i] < M[i-1] and M[i] < M[i+1]]
    if not mxs or not mns: return (None, None)
    # Pair the highest-M max with the closest-in-sigma min to it
    best = None; best_dist = 1e9
    for mx in mxs:
        for mn in mns:
            d = abs(mx[1] - mn[1])
            if d < best_dist:
                best_dist = d
                best = (mx, mn)
    return best


def find_T0_max(lam, log=None):
    N = grid_size_for(lam)
    sig_c = max(0.005, 0.5 * 0.25 / math.sqrt(max(1.0, lam)))
    sig_options = sorted({sig_c * f for f in (0.3, 0.5, 0.8, 1.2, 1.7, 2.5, 3.5)})
    om_options = (0.95, 0.92, 0.88, 0.84, 0.80)
    for sig, om in [(s, o) for s in sig_options for o in om_options]:
        ovr = {'lambda': lam, 'temperature_target': 0.0, 'temperature_step': 1e-4,
            'first_thermalized_only': 0, 'num_models': NUM_MODELS_T0,
            'n_gridpoints': N, 'sigma_central': sig,
            'seed_frequency_guess': om, 'omega_step': OMEGA_STEP_T0,
            'cutoff_percent': CUTOFF, 'use_suppression_factor': 1,
            'increment_omega': 0, 'sigma_jump_on_fail': 4.0,
            'max_newton_iterations': 60, 'newton_tolerance': 1e-10}
        rows = run_once(ovr)
        if len(rows) < 20: continue
        rs = sorted(rows, key=lambda r: r[0])
        M = [r[1] for r in rs]
        i_max = max(range(len(M)), key=lambda i: M[i])
        if i_max < 3 or i_max > len(M) - 4: continue
        shutil.copy(MODELS, FAMDIR / f"lam{lam:g}_T0.dat")
        if log: log(f"  T=0 max: sigma={rs[i_max][0]:.5f} omega={rs[i_max][2]:.5f} M={rs[i_max][1]:.5f}")
        return rs[i_max][0], rs[i_max][2]
    return None


def trace_at(lam, T, sigma_max, omega_at_max, N, seed_frac=0.5,
             nmodels=NUM_MODELS, omega_step=OMEGA_STEP):
    sig_seed = seed_frac * sigma_max
    om_guess = min(0.995, omega_at_max + 0.08 * (1 - seed_frac))
    ovr = {'lambda': lam, 'temperature_target': T,
        'temperature_step': max(T / 8.0, 2e-4),
        'first_thermalized_only': 0, 'num_models': nmodels,
        'n_gridpoints': N, 'sigma_central': sig_seed,
        'seed_frequency_guess': om_guess,
        'omega_step': omega_step, 'cutoff_percent': CUTOFF,
        'use_suppression_factor': 1, 'increment_omega': 0,
        'sigma_jump_on_fail': 4.0, 'max_newton_iterations': 60,
        'newton_tolerance': 1e-10}
    return run_once(ovr)


def scan_T(lam, sigma_max, omega_at_max, log=None):
    """Return list of (T, prominence, rows) for T values with a valid pair."""
    N = grid_size_for(lam)
    T = 0.0003
    T_grid = []
    while T < 0.03:
        T_grid.append(T); T *= 1.13
    data = []
    saw_pair = False
    missed_after = 0
    for T in T_grid:
        rows = trace_at(lam, T, sigma_max, omega_at_max, N)
        if len(rows) < 20:
            if saw_pair:
                missed_after += 1
                if missed_after >= 2: break
            continue
        pair = near_sn_pair(rows, sigma_max)
        if pair == (None, None):
            if saw_pair:
                missed_after += 1
                if missed_after >= 2: break
            continue
        mx, mn = pair
        prom = mx[2] - mn[2]
        data.append((T, prom, rows))
        saw_pair = True
        missed_after = 0
        if log: log(f"    T={T:.5f}: prom={prom:.6f}  (max@s={mx[1]:.4f} M={mx[2]:.5f}, min@s={mn[1]:.4f} M={mn[2]:.5f})")
    return data


def fit_T_c(data):
    """Extrapolate prom^(2/3) → 0 vs T. Return (T_c, direction).

    direction = 'death' if prominence monotonically decreasing (standard saddle-
    node merger at HIGHER T);  = 'birth' if monotonically increasing (we only
    see the pair-birth side, so extrapolation gives the lower bound where pair
    first forms — saddle-node death is above this)."""
    if len(data) < 2: return None, None
    xs = [d[0] for d in data]
    ys = [max(d[1], 1e-15) ** (2.0/3.0) for d in data]
    n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    num = sum((xs[i]-mx)*(ys[i]-my) for i in range(n))
    den = sum((xs[i]-mx)**2 for i in range(n))
    if den == 0: return None, None
    slope = num/den
    intercept = my - slope*mx
    if slope == 0: return None, None
    T0 = -intercept/slope
    direction = 'death' if slope < 0 else 'birth'
    return T0, direction


def cleanup_lambda_files(lam):
    for fp in FAMDIR.iterdir():
        if not fp.name.startswith(f"lam{lam:g}_"): continue
        if fp.name.endswith("_T0.dat") or fp.name.endswith("_Tcrit.dat"): continue
        fp.unlink()


def round_sig(x, sig=3):
    if x is None or x == 0: return x
    d = math.ceil(math.log10(abs(x)))
    f = 10 ** (sig - int(d))
    return round(x * f) / f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lambdas", type=str, default=",".join(str(x) for x in LAMBDAS))
    ap.add_argument("--out", type=str, default="critical_temps.dat")
    args = ap.parse_args()
    lams = [float(x) for x in args.lambdas.split(",")]

    log_file = Path("find_critical_temps.log")
    log_fp = log_file.open("w")
    def log(msg):
        print(msg)
        log_fp.write(msg + "\n")
        log_fp.flush()

    out_file = Path(args.out)
    out_file.write_text("# T_critical  lambda\n")
    results = {}

    for lam in lams:
        t0 = time.perf_counter()
        log(f"\n=== lambda = {lam} ===")
        info = find_T0_max(lam, log=log)
        if info is None:
            log(f"[FAIL] no T=0 max"); continue
        sig_max, om_max = info
        data = scan_T(lam, sig_max, om_max, log=log)
        if len(data) < 2:
            log(f"[FAIL] insufficient pair data ({len(data)} pts)")
            continue
        # Save family at T with smallest prominence (closest to saddle-node)
        i_min = min(range(len(data)), key=lambda i: data[i][1])
        rows_crit = data[i_min][2]
        # Re-run to get the file written (data might not have persisted MODELS)
        rows2 = trace_at(lam, data[i_min][0], sig_max, om_max, grid_size_for(lam))
        shutil.copy(MODELS, FAMDIR / f"lam{lam:g}_Tcrit.dat")
        T_c, direction = fit_T_c([(d[0], d[1]) for d in data])
        if T_c is None:
            log(f"[FAIL] extrapolation failed"); continue
        T_c_rounded = round_sig(T_c, 3)
        elapsed = time.perf_counter() - t0
        log(f"  T_c = {T_c:.6f} -> {T_c_rounded} [{direction}]  "
            f"(smallest prom={data[i_min][1]:.1e} at T={data[i_min][0]:.5f}, elapsed {elapsed:.1f}s)")
        results[lam] = T_c_rounded
        with out_file.open("w") as f:
            f.write("# T_critical  lambda\n")
            for k in sorted(results):
                v = results[k]
                s = f"{int(k)}" if k == int(k) else f"{k}"
                f.write(f"{v:<12g} {s}\n")
        cleanup_lambda_files(lam)

    log(f"\nWrote {len(results)} rows to {out_file}")
    log_fp.close()


if __name__ == "__main__":
    main()
