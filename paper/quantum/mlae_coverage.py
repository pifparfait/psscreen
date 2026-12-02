"""Coverage of the MLAE cost model: for success probabilities p = 1e-3 ... 1e-9 run MLAE (exponential schedule,
100 shots per depth) with the number of calls the cost model assigns to D1 (20% relative error), and count how
often the estimate is within 20% of p. Binomial statistics are exact for the ideal Grover law
P(m) = sin^2((2m+1) theta), which ae_demo.py verifies on the filter circuit.
Usage (repository root): python paper/quantum/mlae_coverage.py -> paper/quantum/results/mlae_coverage.json
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ae_demo import mlae_err  # noqa: E402

C_MLAE = 45.0
R = 0.2
N_TRIALS = int(os.environ.get("N_TRIALS", 400))
rng = np.random.default_rng(11)
out = {"r": R, "c_mlae": C_MLAE, "n_trials": N_TRIALS, "rows": []}
for p in (1e-3, 1e-5, 1e-7, 1e-9):
    th = math.asin(math.sqrt(p))
    model_calls = C_MLAE / (R * th)
    K = 0
    while 100 * sum(2 * m + 1 for m in [0] + [2 ** k for k in range(K + 1)]) < model_calls:
        K += 1
    err, calls = mlae_err(th, K, rng, n_trials=N_TRIALS)
    row = {"p": p, "model_calls": model_calls, "calls": calls, "K": K,
           "coverage": float(np.mean(err <= R)), "err_q95": float(np.quantile(err, 0.95)),
           "c_empirical_q95": float(np.quantile(err, 0.95) * math.sqrt(p) * calls)}
    print(json.dumps(row), flush=True)
    out["rows"].append(row)
json.dump(out, open(os.path.join(HERE, "results", "mlae_coverage.json"), "w"), indent=1)
