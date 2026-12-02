"""Decision cost of the gap-resolved filter in active spaces beyond exact CASCI.

For canonical windows (n/2 occupied + n/2 virtual B3LYP orbitals; (12e,11o) as in the paper for reference) we compute
  - lambda_DF, the double-factorization one-norm of the active-space Hamiltonian (PennyLane),
  - alpha_SO, the block-encoding norm of the one-body spin-orbit operator (as in alpha_so.py),
  - the Toffolis and logical qubits per THC walk step at rank 3N (PennyLane estimator, 5 angle batches),
and scale the (12e,11o) decision costs of decision_cost.py:
  C_call ~ lambda' C_walk (filter degree ~ lambda'/Delta), calls(MLAE) ~ 1/sqrt(p) ~ alpha_SO / V_eff,
with V_eff, the Franck--Condon-weighted coupling between the physical states, held at the pipeline value.
The THC one-norm is taken as lambda_DF times the ratio found for the BODIPY core at (12e,11o) (17.3/15.9).

Usage (from the repository root): python paper/quantum/active_space_scaling.py [NAME ... | --scale-only]
Writes paper/quantum/results/active_space_scaling.json (merged with existing entries).
"""
import json
import math
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pennylane.estimator as qre  # noqa: E402
from pennylane.estimator.qpe_resources.second_quantization import DoubleFactorization as DF  # noqa: E402
from pyscf import dft, gto, lib  # noqa: E402

from alpha_so import HA_CM, XYZ, spin_orbital_matrix  # noqa: E402
from psscreen.backends import _ecp  # noqa: E402
from psscreen.geometry import read_xyz, to_pyscf_atom  # noqa: E402
from psscreen.quantum_pl import active_space  # noqa: E402

WINDOWS = [(12, 11), (24, 24), (40, 40)]          # (electrons, orbitals)
THC_OVER_DF = 17.3 / 15.9
EPS = 0.16e-3
OUT = os.path.join(ROOT, "paper", "quantum", "results", "active_space_scaling.json")


def walk_step(n, lam):
    aleph = int(np.ceil(2.5 + np.log2(lam / EPS)))
    beth = int(np.ceil(5.625 + np.log2(2 * lam * n / EPS)))
    h = qre.THCHamiltonian(num_orbitals=n, tensor_rank=3 * n, one_norm=lam)
    prep = qre.PrepTHC(h, coeff_precision=aleph)
    sel = qre.SelectTHC(h, num_batches=5, rotation_precision=beth)
    res = qre.estimate(qre.QubitizeTHC(h, prep_op=prep, select_op=sel))
    lines = str(res).splitlines()
    wires = int(lines[1].split(":")[1].strip().replace(",", ""))
    tof = [x.split(":")[1].strip(" ,") for x in lines if "Toffoli" in x][0]
    return wires, float(tof.replace(",", ""))


def scaled_costs(res):
    """Scale the (12e,11o) MLAE decision costs of decision_cost.json to the larger windows:
    cost_N = cost_11 * (lambda_N C_walk,N)/(lambda_11 C_walk,11) * alpha_N/alpha_11 (walk-dominated calls, V_eff fixed)."""
    rows = {r["name"]: r for r in json.load(open(os.path.join(os.path.dirname(OUT), "decision_cost.json")))["rows"]}
    for name, win in res.items():
        if name == "scaled" or "12e,11o" not in win or name not in rows:
            continue
        b = win["12e,11o"]
        for key, v in win.items():
            r_call = (v["lambda_thc_Ha"] / b["lambda_thc_Ha"]) * (v["walk_toffolis"] / b["walk_toffolis"])
            r_alpha = v["alpha_so_cm"] / b["alpha_so_cm"]
            v["call_ratio"] = r_call
            v["alpha_ratio"] = r_alpha
            v["D1_mlae_toffoli"] = rows[name]["D1"]["toffoli_mlae"] * r_call * r_alpha
            v["D2_toffoli"] = rows[name]["D2"]["toffoli_best"] * r_call * r_alpha
    return res


def main(names):
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for name in names:
        t0 = time.time()
        sym, xyz = read_xyz(os.path.join(ROOT, XYZ[name]))
        atom = to_pyscf_atom(sym, xyz)
        mol = gto.M(atom=atom, basis="def2-svp", ecp=_ecp(atom, "def2-svp"), verbose=0)
        mf = dft.RKS(mol, xc="b3lyp").density_fit()
        mf.grids.level = 2
        mf.kernel()
        res.setdefault(name, {})
        for nele, ncas in WINDOWS:
            asp = active_space(mf, ncas, nele, "def2-svp")
            M = spin_orbital_matrix(asp["soc"])
            mu = np.linalg.eigvalsh(0.5 * (M + M.conj().T))
            alpha = 0.5 * float(np.sum(np.abs(mu))) * HA_CM
            lam_df = float(DF(asp["h1"], asp["h2"].transpose(0, 2, 3, 1)).lamb)
            lam_thc = lam_df * THC_OVER_DF
            wires, tof = walk_step(ncas, lam_thc)
            key = f"{nele}e,{ncas}o"
            res[name][key] = {"alpha_so_cm": alpha, "lambda_df_Ha": lam_df, "lambda_thc_Ha": lam_thc,
                              "walk_wires": wires, "walk_toffolis": tof,
                              "log10_determinants": float(2 * np.log10(math.comb(ncas, nele // 2)))}
            print(name, key, json.dumps(res[name][key]), f"{time.time() - t0:.0f} s", flush=True)
            json.dump(res, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    lib.num_threads(4)
    if sys.argv[1:] == ["--scale-only"]:
        json.dump(scaled_costs(json.load(open(OUT))), open(OUT, "w"), indent=1)
    else:
        main(sys.argv[1:] or ["BODIPY_core", "I2-BDP", "azaBDP_Br2"])
        json.dump(scaled_costs(json.load(open(OUT))), open(OUT, "w"), indent=1)
