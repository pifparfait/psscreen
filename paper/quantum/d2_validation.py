"""Statistical validation of the triplet-yield decision D2 (Phi_T > 0.5 <=> p > p_th) with a factor-2 indifference
zone p_th/2 < p < 2 p_th, error 0.05 on each side, for the two estimators of the cost model:

  sampling  Wald's sequential probability ratio test of p <= p_th/2 against p >= 2 p_th on the success flag;
  MLAE      precision-staged maximum-likelihood amplitude estimation: depths m = 0, 1, 2, 4, ... (100 shots each),
            one depth added per stage; after each stage the likelihood-ratio interval at level z(delta/L) is
            compared with the zone edges, and the test stops when it excludes one of them (lower end above theta_0:
            class high; upper end below theta_1: class low). L = L_FIX stages for every p (a union bound that
            does not use the true p; the cost model's own L is 1-4 here).

Both are run as binomial simulations of the ideal Grover law P(m) = sin^2((2m+1) theta), which ae_demo.py verifies on
the filter circuit, for p/p_th = 0.01 ... 100 at p_th = 1e-5, and compared with the call counts of the cost model
(decision_cost.py: Wald's average sample number; MLAE constant scaled by z(delta/L)/z(delta), twice the last stage).
Neither test uses the true p; the cost model evaluates its call count at the true p, so the simulated counts check
that prediction.

Usage (repository root): python paper/quantum/d2_validation.py -> paper/quantum/results/d2_validation.json
Other thresholds: P_TH=1e-7 RATIOS=0.1,0.5,2,10 python paper/quantum/d2_validation.py -> d2_validation_pth1e-07.json
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import decision_cost as dc  # noqa: E402

P_TH = float(os.environ.get("P_TH", 1e-5))
F = dc.F_IND
DELTA = dc.DELTA_CONF
RATIOS = [float(x) for x in os.environ.get("RATIOS", "0.01,0.1,0.5,0.8,1.0,1.2,2.0,10.0,100.0").split(",")]
N_SPRT = int(os.environ.get("N_SPRT", 4000))
N_MLAE = int(os.environ.get("N_MLAE", 1000))
SHOTS = 100
L_FIX = 8
rng = np.random.default_rng(2026)


def sprt_run(p, p0, p1):
    """One SPRT run; the log-likelihood ratio falls by zf per failure and rises by zs per success, so the run is
    advanced from success to success with geometric gaps. Returns (decision_high, samples)."""
    lnA, lnB = math.log((1 - DELTA) / DELTA), math.log(DELTA / (1 - DELTA))
    zs, zf = math.log(p1 / p0), math.log((1 - p1) / (1 - p0))     # zf < 0
    llr, n = 0.0, 0
    while True:
        g = int(rng.geometric(p))                 # trials up to and including the next success
        # failures before it: g - 1; the lower boundary is crossed after ceil((llr - lnB)/(-zf)) failures
        need = math.ceil((llr - lnB) / (-zf))
        if need <= g - 1:
            return False, n + need
        llr += (g - 1) * zf + zs
        n += g
        if llr >= lnA:
            return True, n


def mlae_run(theta, th0, th1, L):
    z = dc.z_two_sided(DELTA / L)
    ms, hits, fisher, calls = [], [], 0.0, 0
    lo, hi = 1e-9, math.pi / 2 - 1e-9
    k = -1
    while True:
        m = 0 if k < 0 else 2 ** k
        k += 1
        ms.append(m)
        hits.append(rng.binomial(SHOTS, math.sin((2 * m + 1) * theta) ** 2))
        fisher += SHOTS * (2 * (2 * m + 1)) ** 2
        calls += SHOTS * (2 * m + 1)
        g = np.linspace(lo, hi, 6001)
        ll = np.zeros_like(g)
        for mm, h in zip(ms, hits):
            q = np.clip(np.sin((2 * mm + 1) * g) ** 2, 1e-15, 1 - 1e-15)
            ll += h * np.log(q) + (SHOTS - h) * np.log(1 - q)
        th = g[np.argmax(ll)]
        inside = g[2 * (ll.max() - ll) <= z * z]          # likelihood-ratio interval (exact counts, no normal tail)
        a, b = inside.min(), inside.max()
        lo, hi = max(1e-9, th - 30 / math.sqrt(fisher)), min(math.pi / 2 - 1e-9, th + 30 / math.sqrt(fisher))
        if a > th0 and b >= th1:
            return True, calls, k
        if b < th1 and a <= th0:
            return False, calls, k
        if a > th0 and b < th1:                  # interval inside the zone: either answer is allowed
            return th > math.asin(math.sqrt(P_TH)), calls, k
        if k > 40:
            return None, calls, k


def stats(x):
    x = np.asarray(x, float)
    return {"mean": float(x.mean()), "median": float(np.median(x)), "q95": float(np.quantile(x, 0.95))}


def main():
    p0, p1 = P_TH / F, P_TH * F
    th0, th1 = math.asin(math.sqrt(p0)), math.asin(math.sqrt(p1))
    out = {"p_th": P_TH, "F": F, "delta": DELTA, "shots_per_depth": SHOTS, "n_sprt": N_SPRT, "n_mlae": N_MLAE,
           "rows": []}
    for r in RATIOS:
        p = r * P_TH
        th = math.asin(math.sqrt(p))
        side = "low" if p <= p0 else ("high" if p >= p1 else "zone")
        # sampling
        dec, n = zip(*[sprt_run(p, p0, p1) for _ in range(N_SPRT)])
        dec = np.array(dec)
        model_s = dc.sprt_zone_calls(p, p0, p1)
        row = {"ratio": r, "p": p, "side": side,
               "sprt": {"frac_high": float(dec.mean()), "calls": stats(n), "model_calls": model_s,
                        "frac_above_3x_model": float(np.mean(np.array(n) > 3 * model_s))}}
        # MLAE
        dth = max(th - th0, th1 - th) / 2
        L = dc.adaptive_stages(th, dth)
        zfac = dc.z_two_sided(DELTA / L) / dc.z_two_sided(DELTA)
        model_m = 2 * max(dc.C_MLAE * zfac / (2 * dth), 100.0)
        res = [mlae_run(th, th0, th1, L_FIX) for _ in range(N_MLAE)]
        dm = np.array([x[0] for x in res], dtype=object)
        cm = [x[1] for x in res]
        row["mlae"] = {"stages_model": L, "frac_high": float(np.mean(dm == True)),  # noqa: E712
                       "frac_undecided": float(np.mean([x is None for x in dm])), "calls": stats(cm),
                       "model_calls": model_m, "frac_above_model": float(np.mean(np.array(cm) > model_m))}
        wrong = {"low": "frac_high", "high": None}.get(side)
        for est in ("sprt", "mlae"):
            fh = row[est]["frac_high"]
            row[est]["error_rate"] = fh if side == "low" else (1 - fh if side == "high" else None)
        print(json.dumps(row), flush=True)
        out["rows"].append(row)
    tag = "" if P_TH == 1e-5 else f"_pth{P_TH:.0e}"
    json.dump(out, open(os.path.join(HERE, "results", f"d2_validation{tag}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
