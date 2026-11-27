#!/usr/bin/env python3
"""Trace the omega-continuation family of boson-star models at several temperatures.
Writes one bs_models.dat-like file per temperature so we can plot the full M-R and
sigma0-omega loci and extract the terminal (sigma_min, omega_max) at each T.
"""
import argparse
import re
import shutil
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PAR = ROOT / "FiniteTempRelaxer.par"
BIN = ROOT / "finite_temp_relaxer"
MODELS = ROOT / "bs_models.dat"


def set_kv(txt, k, v):
    pat = re.compile(rf"^(\s*{re.escape(k)}\s*=\s*)([^\n#]*)(.*)$", re.M)
    return pat.sub(lambda m: m.group(1) + str(v) + m.group(3), txt)


def write_par(overrides):
    t = PAR.read_text()
    for k, v in overrides.items():
        t = set_kv(t, k, v)
    PAR.write_text(t)


def run_family(T, label, overrides=None, timeout=1200):
    MODELS.write_text("# sigma0 M omega r99 r90 N\n")
    base = {
        "n_gridpoints": 401,
        "temperature_target": T,
        "temperature_step": max(T / 5.0, 1e-4) if T > 0 else 1e-4,
        "first_thermalized_only": 0,
        "num_models": 1500,
        "increment_omega": 0,
        "omega_target": 0.885,
        "omega_step": -0.0005,
        "sigma_jump_on_fail": 4.0,
        "sigma_central": 0.06,
        "mu_chem_infty": 0.85,
        "seed_frequency_guess": 0.95,
        "max_newton_iterations": 60,
        "newton_tolerance": 1e-10,
        "cutoff_percent": 100,
        "use_suppression_factor": 1,
        "use_shooting_seed": 1,
    }
    if overrides:
        base.update(overrides)
    write_par(base)
    t0 = time.perf_counter()
    p = subprocess.run([str(BIN)], cwd=str(ROOT), capture_output=True, text=True,
                       timeout=timeout)
    elapsed = time.perf_counter() - t0
    out = Path(f"family_{label}.dat")
    shutil.copy(MODELS, out)
    n_models = len([l for l in out.read_text().splitlines() if l and not l.startswith("#")])
    ok = ("Relaxation complete" in p.stdout) or ("Relaxation did not converge" in p.stdout)
    tail = "\n".join(p.stdout.splitlines()[-5:])
    print(f"[{label}] T={T:.4f}  elapsed={elapsed:7.2f}s  models={n_models:4d}  "
          f"finished={'yes' if ok else 'TIMEOUT'}")
    return out, n_models, elapsed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--Ts", type=str, default="0.001,0.003,0.005,0.007,0.009",
                    help="comma list of temperatures")
    ap.add_argument("--cutoff", type=float, default=100.0)
    ap.add_argument("--n", type=int, default=401)
    ap.add_argument("--num_models", type=int, default=1500)
    ap.add_argument("--tag", type=str, default="")
    args = ap.parse_args()
    Ts = [float(x) for x in args.Ts.split(",") if x.strip()]
    for T in Ts:
        tag = f"T{T:.4f}" + (f"_{args.tag}" if args.tag else "")
        run_family(T, tag, overrides={
            "n_gridpoints": args.n,
            "num_models": args.num_models,
            "cutoff_percent": args.cutoff,
        })


if __name__ == "__main__":
    main()
