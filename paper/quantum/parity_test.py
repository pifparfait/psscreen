"""Asymmetric-spectrum test of the QSVT filter: two triplets at E_S1 - Delta and E_S1 + Delta.
The filter acts on A = (H - E_c)/alpha with E_c below the spectrum, so x >= 0 and an even polynomial
represents the asymmetric MLJ line shape. The circuit must return rho(-Delta) and rho(+Delta) separately.
Usage (repository root): python paper/quantum/parity_test.py -> paper/quantum/results/parity_test.json
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from psscreen.isc_filtered import _qsvt_prob, _rho_vec, filter_poly  # noqa: E402
from psscreen.qsp_angles import qsp_phases_fpi, to_pennylane_qsvt  # noqa: E402
from psscreen.quantum_pl import HARTREE_EV  # noqa: E402
from psscreen.rates import MLJParams  # noqa: E402

p = MLJParams()
E_S1 = 0.0
out = {"cases": []}
for delta_eV in (0.11, 0.30, 0.61):
    d = delta_eV / HARTREE_EV
    # spectrum: the two triplets and two spectator levels that widen the normalization, as in a real Hamiltonian
    levels = np.array([E_S1 - d, E_S1 + d, E_S1 - 1.5 / HARTREE_EV, E_S1 + 1.0 / HARTREE_EV])
    H = np.diag(levels)
    e_c = levels.min() - 1e-3
    alpha = 1.01 * (levels.max() - e_c)
    f, ceven, deg, rho_max, err = filter_poly(alpha, e_c, E_S1, p, tol=2e-3, max_degree=8000)
    phases, _, _ = qsp_phases_fpi(ceven, deg)
    angles = to_pennylane_qsvt(phases)
    res = {"delta_eV": delta_eV, "degree": int(deg), "poly_err": err}
    for lab, vec in (("minus", [1, 0, 0, 0]), ("plus", [0, 1, 0, 0]), ("both", [1, 1, 0, 0])):
        chi = np.array(vec, complex)
        prob, _ = _qsvt_prob(H, chi, e_c, alpha, angles)
        res[f"p_{lab}"] = prob
    r_m = float(_rho_vec([-delta_eV], p)[0] / rho_max)
    r_p = float(_rho_vec([+delta_eV], p)[0] / rho_max)
    res.update(target_minus=0.98 ** 2 * r_m, target_plus=0.98 ** 2 * r_p, target_both=0.98 ** 2 * (r_m + r_p) / 2,
               rho_ratio_minus_over_plus=r_m / r_p)
    out["cases"].append(res)
    print(json.dumps(res))
json.dump(out, open(os.path.join(ROOT, "paper", "quantum", "results", "parity_test.json"), "w"), indent=1)
