#!/usr/bin/env python3
"""Benchmark relaxation at various grid sizes.
Runs first_thermalized_only (T 0 -> 0.005) at each N, records wall time,
final residual, final (sigma0, M, omega), and a per-point diff vector so
we can verify correctness across versions.
"""
import argparse
import json
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PAR = ROOT / "FiniteTempRelaxer.par"
BIN = ROOT / "finite_temp_relaxer"
PROFILE = ROOT / "profile.dat"


def set_kv(txt, k, v):
    pat = re.compile(rf"^(\s*{re.escape(k)}\s*=\s*)([^\n#]*)(.*)$", re.M)
    return pat.sub(lambda m: m.group(1) + str(v) + m.group(3), txt)


def write_par(overrides):
    t = PAR.read_text()
    for k, v in overrides.items():
        t = set_kv(t, k, v)
    PAR.write_text(t)


def profile_summary():
    rows = [l.split() for l in PROFILE.read_text().splitlines() if not l.startswith("#")]
    sigma = [float(r[2]) for r in rows]
    r = [float(r[1]) for r in rows]
    Xs = [float(r[5]) for r in rows]
    alpha = [float(r[4]) for r in rows]
    omega = [float(r[6]) for r in rows]
    sigma0 = sigma[0]
    omega_inf = omega[-1]
    alpha0 = alpha[0]
    M = 0.5 * r[-1] * (1.0 - 1.0 / Xs[-1] ** 2)
    # Sample sigma at ~20 pts for signature
    nrow = len(rows)
    sig_sig = [sigma[int(i * (nrow - 1) / 19)] for i in range(20)]
    alp_sig = [alpha[int(i * (nrow - 1) / 19)] for i in range(20)]
    Xs_sig = [Xs[int(i * (nrow - 1) / 19)] for i in range(20)]
    return dict(
        sigma0=sigma0, M=M, omega_inf=omega_inf, alpha0=alpha0,
        nrow=nrow, sig_sig=sig_sig, alp_sig=alp_sig, Xs_sig=Xs_sig,
    )


def parse_final_residual(stdout):
    # look for last line like "OK (12 iterations, residual = 7.95e-11)"
    m = list(re.finditer(r"residual\s*=\s*([0-9.eE+\-]+)", stdout))
    return float(m[-1].group(1)) if m else None


def run_bench(N, label):
    write_par({
        "n_gridpoints": N,
        "temperature_target": 0.005,
        "temperature_step": 0.001,
        "first_thermalized_only": 1,
        "sigma_central": 0.06,
        "mu_chem_infty": 0.85,
        "seed_frequency_guess": 0.95,
        "max_newton_iterations": 80,
        "newton_tolerance": 1e-10,
        "solver_mode": 1,
        "cutoff_percent": 100,
        "use_shooting_seed": 1,
    })
    t0 = time.perf_counter()
    p = subprocess.run([str(BIN)], cwd=str(ROOT), capture_output=True, text=True,
                       timeout=1200)
    elapsed = time.perf_counter() - t0
    ok = ("Relaxation complete" in p.stdout)
    final_res = parse_final_residual(p.stdout)
    summ = profile_summary()
    summ.update(elapsed_s=elapsed, ok=ok, final_res=final_res, label=label, N=N)
    return summ


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--Ns", type=str, default="201,401")
    ap.add_argument("--label", type=str, required=True)
    ap.add_argument("--out", type=str, default="bench_results.json")
    args = ap.parse_args()
    Ns = [int(x) for x in args.Ns.split(",")]
    out = Path(args.out)
    existing = json.loads(out.read_text()) if out.exists() else []
    for N in Ns:
        res = run_bench(N, args.label)
        existing.append(res)
        print(f"[{args.label}] N={N:4d}  t={res['elapsed_s']:7.2f}s  "
              f"ok={res['ok']}  res={res['final_res']}  "
              f"sigma0={res['sigma0']:.6g}  M={res['M']:.6g}  omega={res['omega_inf']:.6g}")
        out.write_text(json.dumps(existing, indent=2))


if __name__ == "__main__":
    main()
