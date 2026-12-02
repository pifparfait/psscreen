"""ISC observable on THC Hamiltonians: does the factorization that meets the gap tolerance also reproduce the rate?

For aza-BDP-Br2 (canonical (12e,11o) window, B3LYP/def2-SVP orbitals) the rank-33 and rank-44 THC fits with the
one-norm penalty rho = 1e-7 (same fit as paper/quantum/thc_regularized.py, best of two starts, warm-started from the
unregularized fit) replace the two-electron integrals; the one-electron and spin-orbit integrals are unchanged.
For each Hamiltonian the CASCI S1 and the first six triplets give V_n, Delta E_n and the MLJ rate exactly as in
paper/quantum/cas_consistent_p.py, and each THC state is compared with the exact CASCI state of the same index
(overlap |<exact|THC>|^2). The reference is the rate of the exact CASCI Hamiltonian, not the pipeline target.

Usage (repository root): python paper/quantum/thc_observable.py [NAME] [--ranks 33 44] [--starts 2]
Writes paper/quantum/results/NAME.thc_observable.json.
"""
import argparse
import json
import math
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "paper", "quantum"))
import numpy as np  # noqa: E402
from pyscf import dft, gto, lib  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

from psscreen.backends import _ecp  # noqa: E402
from psscreen.geometry import read_xyz, to_pyscf_atom  # noqa: E402
from psscreen.quantum_pl import active_space  # noqa: E402
from psscreen.rates import CM1_TO_EV, HBAR_EVS, MLJParams, fcwd_mlj  # noqa: E402
from cas_consistent_p import EV, HA_CM, lower, solve  # noqa: E402
from alpha_so import XYZ  # noqa: E402

P = MLJParams()
EPS = 1e-8


def unpack(x, N, M):
    X = x[:N * M].reshape(N, M)
    Z = np.zeros((M, M))
    Z[np.triu_indices(M)] = x[N * M:]
    return X, Z + np.triu(Z, 1).T


def loss_grad(x, N, M, Vm, rho):
    X, Z = unpack(x, N, M)
    T = np.einsum("pm,qm->mpq", X, X).reshape(M, N * N)
    R = T.T @ Z @ T - Vm
    L = (R ** 2).sum()
    GT = 2 * (Z @ T @ R.T + Z.T @ T @ R)
    GZ = 2 * T @ R @ T.T
    GT = GT.reshape(M, N, N)
    GX = np.einsum("mpq,qm->pm", GT, X) + np.einsum("mqp,qm->pm", GT, X)
    if rho:
        nrm = (X ** 2).sum(0)
        A = np.sqrt(Z ** 2 + EPS ** 2)
        lz = 0.5 * (A * np.outer(nrm, nrm)).sum()
        L += rho * lz ** 2
        GZ = GZ + rho * 2 * lz * 0.5 * (Z / A) * np.outer(nrm, nrm)
        GX = GX + rho * 2 * lz * 2 * X * (A @ nrm)[None, :]
    GZu = (GZ + GZ.T - np.diag(np.diag(GZ)))[np.triu_indices(M)]
    return L, np.concatenate([GX.ravel(), GZu])


def fit(N, M, Vm, seed, rho=0.0, x0=None, maxiter=20000):
    if x0 is None:
        rng = np.random.default_rng(seed)
        w, U = np.linalg.eigh(Vm)
        X0 = np.zeros((N, M))
        for m in range(M):
            u = U[:, -1 - (m % (N * N))].reshape(N, N)
            e, v = np.linalg.eigh((u + u.T) / 2)
            X0[:, m] = v[:, np.argmax(abs(e))] * np.sqrt(abs(e).max())
        X0 += 0.1 * rng.standard_normal(X0.shape)
        T = np.einsum("pm,qm->mpq", X0, X0).reshape(M, N * N)
        Z0 = np.linalg.lstsq(T @ T.T, T @ Vm @ T.T @ np.linalg.pinv(T @ T.T), rcond=None)[0]
        Z0 = (Z0 + Z0.T) / 2
        x0 = np.concatenate([X0.ravel(), Z0[np.triu_indices(M)]])
    return minimize(loss_grad, x0, args=(N, M, Vm, rho), jac=True, method="L-BFGS-B",
                    options={"maxiter": maxiter, "maxfun": 4 * maxiter, "ftol": 1e-16, "gtol": 1e-12})


def one_norm(h1, V, X, Z):
    T = h1 - 0.5 * np.einsum("prrq->pq", V) + np.einsum("pqrr->pq", V)
    nrm = (X ** 2).sum(0)
    return float(np.abs(np.linalg.eigvalsh(T)).sum() + 0.5 * (np.abs(Z) * np.outer(nrm, nrm)).sum())


def observable(h1, h2, N, ec, soc, ntrip=6):
    eS, cS = solve(h1, h2, N, (6, 6), 0, 3, ec)
    eT, cT1 = solve(h1, h2, N, (7, 5), 2, ntrip, ec)
    cT = [lower(c, N) for c in cT1]
    chans = []
    for n in range(ntrip):
        da, db = __import__("pyscf").fci.direct_spin1.trans_rdm1s(cS[1], cT[n], N, (6, 6))
        rho = 0.5 * (da - db)
        V = math.sqrt(sum(abs(np.einsum("pq,pq->", soc[k], rho.T)) ** 2 for k in range(3))) * HA_CM
        dE = (eT[n] - eS[1]) * EV
        k = 2 * math.pi / HBAR_EVS * (V * CM1_TO_EV) ** 2 * fcwd_mlj(dE, P)
        chans.append({"T": n + 1, "dE_eV": float(dE), "V_cm": V, "k": k})
    return {"channels": chans, "k_isc": sum(c["k"] for c in chans)}, cS, cT1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name", nargs="?", default="azaBDP_Br2")
    ap.add_argument("--ranks", type=int, nargs="+", default=[33, 44])
    ap.add_argument("--starts", type=int, default=2)
    ap.add_argument("--rho", type=float, default=1e-7)
    a = ap.parse_args()
    lib.num_threads(4)
    t0 = time.time()
    sym, xyz = read_xyz(os.path.join(ROOT, XYZ[a.name]))
    atom = to_pyscf_atom(sym, xyz)
    mol = gto.M(atom=atom, basis="def2-svp", ecp=_ecp(atom, "def2-svp"), verbose=0)
    mf = dft.RKS(mol, xc="b3lyp").density_fit()
    mf.grids.level = 2
    mf.kernel()
    asp = active_space(mf, 11, 12, "def2-svp")
    h1, V, N, ec, soc = asp["h1"], asp["h2"], asp["ncas"], asp["ecore"], asp["soc"]
    Vm = V.reshape(N * N, N * N)
    ref, rS, rT = observable(h1, V, N, ec, soc)
    res = {"name": a.name, "rho": a.rho, "exact": ref, "ranks": {}}
    print("exact", ref, flush=True)
    out = os.path.join(ROOT, "paper", "quantum", "results", f"{a.name}.thc_observable.json")
    for M in a.ranks:
        best = None
        for s in range(a.starts):
            r = fit(N, M, Vm, s)
            best = r if best is None or r.fun < best.fun else best
        r = fit(N, M, Vm, 0, a.rho, best.x)
        X, Z = unpack(r.x, N, M)
        Vt = np.einsum("pm,qm,mn,rn,sn->pqrs", X, X, Z, X, X, optimize=True)
        obs, cS, cT = observable(h1, Vt, N, ec, soc)
        ovS = [float(abs((u * v).sum()) ** 2) for u, v in zip(rS, cS)]
        ovT = [float(abs((u * v).sum()) ** 2) for u, v in zip(rT, cT)]
        chan = [{**c, "V_ratio": c["V_cm"] / e["V_cm"] if e["V_cm"] else None,
                 "dE_error_eV": c["dE_eV"] - e["dE_eV"]} for c, e in zip(obs["channels"], ref["channels"])]
        res["ranks"][str(M)] = {"lambda_Ha": one_norm(h1, V, X, Z), "overlap_S": ovS, "overlap_T": ovT,
                                "channels": chan, "k_isc": obs["k_isc"], "k_ratio": obs["k_isc"] / ref["k_isc"]}
        print(M, json.dumps({k: v for k, v in res["ranks"][str(M)].items() if k != "channels"}), flush=True)
        for c in chan:
            print("  ", c, flush=True)
        json.dump(res, open(out, "w"), indent=1)
    res["seconds"] = time.time() - t0
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
