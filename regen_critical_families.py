#!/usr/bin/env python3
"""Regenerate the T=0 baseline and critical family files for each lambda,
using the T_c values from critical_temps.dat. Saves trace at T slightly below
reported T_c so the pair is still visible (and small).
"""
import math
import re
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PAR = ROOT / "FiniteTempRelaxer.par"
BIN = ROOT / "finite_temp_relaxer"
MODELS = ROOT / "bs_models.dat"
FAMDIR = ROOT / "critical_families"
FAMDIR.mkdir(exist_ok=True)
CRIT = ROOT / "critical_temps.dat"


def grid_size_for(lam):
    if lam <= 50: return 300
    if lam <= 200: return 400
    if lam <= 500: return 500
    return 600


def set_kv(txt, k, v):
    pat = re.compile(rf"^(\s*{re.escape(k)}\s*=\s*)([^\n#]*)(.*)$", re.M)
    return pat.sub(lambda m: m.group(1) + str(v) + m.group(3), txt)


def run(overrides, timeout=300):
    MODELS.write_text("# sigma0 M omega r99 r90 N\n")
    t = PAR.read_text()
    for k, v in overrides.items():
        t = set_kv(t, k, v)
    PAR.write_text(t)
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


def find_T0(lam):
    """T=0 scan from dilute side, broad seed search."""
    N = grid_size_for(lam)
    sig_c = max(0.005, 0.5 * 0.25 / math.sqrt(max(1.0, lam)))
    for sig in sorted({sig_c * f for f in (0.3, 0.5, 0.8, 1.2, 1.7, 2.5, 3.5)}):
        for om in (0.95, 0.92, 0.88, 0.84, 0.80):
            ovr = dict(**{'lambda': lam, 'temperature_target': 0.0, 'temperature_step': 1e-4,
                'first_thermalized_only': 0, 'num_models': 500,
                'n_gridpoints': N, 'sigma_central': sig, 'seed_frequency_guess': om,
                'omega_step': +0.00025, 'cutoff_percent': 99, 'use_suppression_factor': 1,
                'increment_omega': 0, 'sigma_jump_on_fail': 4.0,
                'max_newton_iterations': 60, 'newton_tolerance': 1e-10})
            rows = run(ovr)
            if len(rows) < 20: continue
            rs = sorted(rows, key=lambda r: r[0])
            M = [r[1] for r in rs]
            i_max = max(range(len(M)), key=lambda i: M[i])
            if 3 <= i_max <= len(M) - 4:
                shutil.copy(MODELS, FAMDIR / f"lam{lam:g}_T0.dat")
                return rs[i_max][0], rs[i_max][2]
    return None


def trace_crit(lam, T, sigma_max, omega_at_max):
    """Dilute-side trace with large num_models."""
    N = grid_size_for(lam)
    sig_seed = 0.5 * sigma_max
    om_guess = min(0.995, omega_at_max + 0.04)
    ovr = dict(**{'lambda': lam, 'temperature_target': T,
        'temperature_step': max(T / 8.0, 2e-4),
        'first_thermalized_only': 0, 'num_models': 2000,
        'n_gridpoints': N, 'sigma_central': sig_seed,
        'seed_frequency_guess': om_guess,
        'omega_step': +0.00020, 'cutoff_percent': 99,
        'use_suppression_factor': 1, 'increment_omega': 0,
        'sigma_jump_on_fail': 4.0, 'max_newton_iterations': 60,
        'newton_tolerance': 1e-10})
    return run(ovr)


def main():
    # Read T_c values
    pairs = []
    for l in CRIT.read_text().splitlines():
        l = l.strip()
        if not l or l.startswith('#'): continue
        parts = l.split()
        T_c = float(parts[0]); lam = float(parts[1])
        pairs.append((lam, T_c))

    for lam, T_c in pairs:
        print(f"\n=== lambda={lam} T_c={T_c} ===")
        t0_info = find_T0(lam)
        if t0_info is None:
            print(f"  [FAIL] T=0 max not found")
            continue
        sig_max, om_max = t0_info
        print(f"  T=0 max: sigma={sig_max:.4f} omega={om_max:.4f}")
        # Try T slightly below T_c (0.98 and 0.95 if first fails)
        best_n = 0
        best_T_used = None
        for frac in (0.99, 0.97, 0.95, 0.90, 0.85, 0.80, 0.70, 0.60):
            T_try = T_c * frac
            rows = trace_crit(lam, T_try, sig_max, om_max)
            if len(rows) > best_n:
                best_n = len(rows)
                best_T_used = T_try
                shutil.copy(MODELS, FAMDIR / f"lam{lam:g}_Tcrit.dat")
                print(f"  T={T_try:.5f} ({frac:.2f}×T_c): n={len(rows)} ✓")
                if len(rows) > 500:
                    break
            else:
                print(f"  T={T_try:.5f} ({frac:.2f}×T_c): n={len(rows)}")
        print(f"  saved Tcrit at T={best_T_used} (n={best_n})")


if __name__ == "__main__":
    main()
