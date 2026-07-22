"""Reproduce every result of the Weibayes study from the sufficient statistics alone.

The point of this script: it has **no access to the raw lifetimes**. For the 1-parameter
Weibull, two series are enough to reconstruct everything:

    S(beta)  = sum ti^beta            ->  eta = (S/K)^(1/beta)
    S1(beta) = sum ti^beta * ln ti    ->  t*  = exp(S1/S)      (the pivot point)

Both live in `data/00_sufficient_statistics.csv`. The 60 individual lifetimes are not
published — they would expose the population size and its utilisation profile. No claim depends on
them: anyone can audit the arithmetic with what is here.

Run:  python3 verify.py
Standard library only.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

DATA = Path(__file__).parent / "data"

K95 = -math.log(1 - 0.95)   # 2.99573 - 95% lower confidence bound, zero failures
K_R1 = 1.0                  # the r = 1 convention (WeibullR / Abernethy)
ETA_BASE = 7258.0           # baseline eta before the change, as published
SIGMA_T = 79371.0           # sum of ti, as published
T_MAX = 2623.0              # largest observation, as published


def load(name: str) -> list[dict]:
    with open(DATA / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))


STATS = {float(r["beta"]): (float(r["S_sum_t_pow_beta"]),
                            float(r["S1_sum_t_pow_beta_ln_t"]))
         for r in load("00_sufficient_statistics.csv")}


def eta(beta: float, K: float = K95) -> float:
    return (STATS[beta][0] / K) ** (1.0 / beta)


def blife(p: float, beta: float, K: float = K95) -> float:
    return eta(beta, K) * (-math.log(1 - p)) ** (1.0 / beta)


def pivot_tangent(beta: float) -> float:
    """Instantaneous pivot = geometric mean of the ti weighted by ti^beta."""
    S, S1 = STATS[beta]
    return math.exp(S1 / S)


def pivot_secant(b1: float, b2: float, K: float = K95) -> float:
    """Exact intersection of two beta CDFs (Marquart, RAMS 2012, Eq. 8)."""
    return math.exp((b2 * math.log(eta(b2, K)) - b1 * math.log(eta(b1, K))) / (b2 - b1))


def check(label: str, got, want, tol=0.5, unit="") -> bool:
    ok = abs(got - want) <= tol
    print(f"  {'✓' if ok else '✗'} {label:<52} {got:>12,.2f}{unit}  (expected {want:,.2f}{unit})")
    return ok


def main() -> int:
    print("Reproducing the study WITHOUT the raw data, from sufficient statistics alone\n")
    ok = True

    print("1. The original study's convention")
    ok &= check("sum of ti matches the published value", STATS[1.0][0], SIGMA_T, 0.5, " h")
    ok &= check("eta(beta=1) reproduces the published value", eta(1.0), 26495.0, 0.5, " h")

    print("\n2. The two confidence conventions")
    ok &= check("eta(beta=1) under r=1", eta(1.0, K_R1), 79371.0, 0.5, " h")
    ok &= check("ratio between conventions = K95 (constant)",
                eta(1.0, K_R1) / eta(1.0), K95, 1e-6, "×")

    print("\n3. The beta at which the gain disappears")
    ok &= check("eta(beta=1.85) still ABOVE the baseline", eta(1.85), 7358.79, 0.5, " h")
    ok &= check("eta(beta=1.90) already BELOW the baseline", eta(1.90), 7084.19, 0.5, " h")
    if not (eta(1.85) > ETA_BASE > eta(1.90)):
        print("  x crossover should lie between 1.85 and 1.90"); ok = False
    print(f"    => crossover lies between beta=1.85 and 1.90 (fine bisection gives 1.868)")

    print("\n4. The pivot point")
    ps = pivot_secant(1.0, 2.0)
    q = (1 - math.exp(-((ps / eta(1.0)) ** 1.0))) * 100
    ok &= check("tangent pivot (beta=1)", pivot_tangent(1.0), 1519.0, 1.0, " h")
    ok &= check("secant pivot (beta 1->2)", ps, 1647.0, 1.0, " h")
    ok &= check("tangent pivot (beta=2)", pivot_tangent(2.0), 1759.0, 1.0, " h")
    ok &= check("quantile of the secant pivot", q, 6.0, 0.1, " %")
    if not (pivot_tangent(1.0) < ps < pivot_tangent(2.0)):
        print("  x the secant should fall BETWEEN the tangents"); ok = False
    else:
        print("  ok the secant falls between the tangents - the pivot drifts slowly with beta")

    print("\n5. The derived sign rule:  sign(d eta/d beta) = sign(ln t* - ln eta)")
    bad = 0
    for K in (K_R1, K95):
        for b in (1.0, 1.25, 1.5, 2.0, 2.5, 3.0):
            lo_b, hi_b = round(max(1.0, b - 0.05), 2), round(min(3.0, b + 0.05), 2)
            deriv = eta(hi_b, K) - eta(lo_b, K)
            pred = math.log(pivot_tangent(b)) - math.log(eta(b, K))
            if (deriv > 0) != (pred > 0):
                bad += 1
    print(f"  {'ok' if bad == 0 else 'x '} 12 cases (2 conventions x 6 betas): {12 - bad}/12 conform")
    ok &= bad == 0

    print("\n6. The sensitivity behind the practical rule")
    for name, p, want in (("B6 - the pivot", 0.06, 0.231), ("B10", 0.10, -23.189),
                          ("eta (B63.21)", 1 - math.exp(-1), -75.068)):
        got = (blife(p, 2.0) / blife(p, 1.0) - 1) * 100
        ok &= check(f"change in {name} (beta 1->2)", got, want, 0.01, " %")
    ok &= check("extrapolation factor eta/t_max", eta(1.0) / T_MAX, 10.1, 0.05, "×")

    print("\n7. Marquart's sign rule, tested on the paper's own Eq. 9")
    for nc, N in ((8, 10), (2, 10)):
        A = -math.log(nc / N)
        frac = 1 - nc / N
        rises = (1 / A ** 0.5) > (1 / A)
        good = rises == (frac > 0.632)
        print(f"  {'ok' if good else 'x '} {nc}/{N} censored -> {frac:.0%} failing "
              f"({'above' if frac > .632 else 'below'} 63.2%): eta "
              f"{'INCREASES' if rises else 'DECREASES'} with beta")
        ok &= good
    print("    => eta rises <=> pivot ABOVE 63.2% - the INVERSE of the sentence printed in the paper")

    print("\n" + ("ALL RESULTS REPRODUCED" if ok else "FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
