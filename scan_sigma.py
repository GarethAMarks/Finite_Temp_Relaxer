#!/usr/bin/env python3
"""Scan over central amplitude (and optionally other params) at fixed T.
Collects M, R99, N, omega, sigma0 by running the binary once per σ(0) with
first_thermalized_only=1, parsing profile.dat each time.

Not a one-shot analysis: dump CSV so we can re-plot/compare.
"""
import argparse
import math
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PAR = ROOT / "FiniteTempRelaxer.par"
BIN = ROOT / "finite_temp_relaxer"
PROFILE = ROOT / "profile.dat"


def read_par():
    return PAR.read_text()


def write_par(overrides: dict):
    txt = PAR.read_text()
    for key, val in overrides.items():
        pat = re.compile(rf"^(\s*{re.escape(key)}\s*=\s*)([^\n#]*)(.*)$", re.M)
        if not pat.search(txt):
            raise RuntimeError(f"key {key} not in par file")
        txt = pat.sub(rf"\g<1>{val}\g<3>", txt)
    PAR.write_text(txt)


def parse_profile():
    """Return (sigma0, M, R99, N, omega_infty, Tlocal_center, alpha_center)."""
    rows = []
    with PROFILE.open() as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 7:
                continue
            rows.append([float(x) for x in parts])
    if not rows:
        return None
    import math as m
    # columns: rbar r sigma eta alpha Xs omega Tlocal P_scalar P_th_supp P_th_raw
    r = [row[1] for row in rows]
    sigma = [row[2] for row in rows]
    alpha = [row[4] for row in rows]
    Xs = [row[5] for row in rows]
    omega = [row[6] for row in rows]
    # metric mass at each r:
    masses = [0.5 * r[i] * (1.0 - 1.0 / max(1e-12, Xs[i]) ** 2) for i in range(len(r))]
    M_inf = masses[-1]
    # R99 by linear interp on cumulative mass
    target = 0.99 * M_inf
    R99 = r[-1]
    for i in range(1, len(r)):
        if (masses[i - 1] - target) * (masses[i] - target) <= 0.0 and masses[i] != masses[i - 1]:
            t = (target - masses[i - 1]) / (masses[i] - masses[i - 1])
            R99 = r[i - 1] * (1 - t) + r[i] * t
            break
    sigma0 = sigma[0]
    omega_inf = omega[-1]
    alpha0 = alpha[0]
    return dict(sigma0=sigma0, M=M_inf, R99=R99, omega=omega_inf,
                alpha0=alpha0, N=None, rows=rows)


def run_once(sigma_central, T_target, T_step, extra=None, quiet=True, timeout=120):
    overrides = {
        "sigma_central": f"{sigma_central:.10g}",
        "temperature_target": f"{T_target:.10g}",
        "temperature_step": f"{T_step:.10g}",
        "first_thermalized_only": "1",
    }
    # Heuristic: seed frequency should be below 1 and reasonable given sigma scale.
    # If caller supplies seed_frequency_guess in extras, respect it; otherwise choose
    # a reasonable default scaling with sigma (compact → low ω, dilute → high ω).
    if not extra or "seed_frequency_guess" not in extra:
        if sigma_central <= 0.03:
            overrides["seed_frequency_guess"] = "0.97"
        elif sigma_central <= 0.07:
            overrides["seed_frequency_guess"] = "0.92"
        elif sigma_central <= 0.15:
            overrides["seed_frequency_guess"] = "0.82"
        else:
            overrides["seed_frequency_guess"] = "0.78"
    if extra:
        overrides.update({k: str(v) for k, v in extra.items()})
    write_par(overrides)
    try:
        p = subprocess.run([str(BIN)], cwd=str(ROOT), timeout=timeout,
                           capture_output=True, text=True)
    except subprocess.TimeoutExpired:
        return None, "timeout"
    if p.returncode != 0:
        return None, p.stdout[-400:] + "\n" + p.stderr[-200:]
    if not PROFILE.exists():
        return None, "no profile"
    data = parse_profile()
    return data, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=float, required=True)
    ap.add_argument("--Tstep", type=float, default=None,
                    help="defaults to T/5")
    ap.add_argument("--sigmas", type=str, required=True,
                    help="comma list of sigma_central values")
    ap.add_argument("--extra", type=str, default="",
                    help="k=v,k=v extra par overrides, e.g. seed_eigen=1,seed_frequency_guess=0.6")
    ap.add_argument("--out", type=str, required=True)
    ap.add_argument("--tag", type=str, default="")
    args = ap.parse_args()

    T = args.T
    Tstep = args.Tstep if args.Tstep else max(1e-4, T / 5)
    sigmas = [float(x) for x in args.sigmas.split(",") if x.strip()]
    extra = {}
    for kv in [x for x in args.extra.split(",") if x.strip()]:
        k, v = kv.split("=")
        extra[k.strip()] = v.strip()

    out = Path(args.out)
    header = "tag T sigma_central sigma0 M R99 omega alpha0 status\n"
    if not out.exists():
        out.write_text(header)

    for s in sigmas:
        data, err = run_once(s, T, Tstep, extra=extra)
        if data is None:
            with out.open("a") as fh:
                fh.write(f"{args.tag} {T} {s} nan nan nan nan nan FAIL:{err[:60] if err else '?'}\n")
            print(f"[FAIL] T={T} sig={s}: {err[:120] if err else '?'}")
            continue
        with out.open("a") as fh:
            fh.write(f"{args.tag} {T} {s} {data['sigma0']:.8g} {data['M']:.8g} "
                     f"{data['R99']:.8g} {data['omega']:.8g} {data['alpha0']:.8g} OK\n")
        print(f"[OK]  T={T} sig_in={s} sigma0={data['sigma0']:.4g} "
              f"M={data['M']:.4g} R99={data['R99']:.4g} omega={data['omega']:.4g}")


if __name__ == "__main__":
    main()
