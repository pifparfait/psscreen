"""Overlap gamma^2 of classically prepared S1 trial states with the CASCI(12e,11o) S1 state.

The cost model assumes gamma^2 = 0.5 for the trial state that enters the S1 eigenstate filter. Here gamma^2 is
computed for two trial states that can be prepared without knowing S1, both built in the same canonical (12e,11o)
window with B3LYP/def2-SVP orbitals:
    CIS   lowest excited singlet of H projected on the singly excited determinants of the closed-shell
          reference (61 determinants, spin-adapted by construction of the root);
    CISD  the same with single and double excitations.
gamma^2 = |<trial|S1_CASCI>|^2. For reference, the weight of S1_CASCI in its 10^4 largest determinants (an
a-posteriori upper bound for a 10^4-term trial, not a preparation recipe) is also reported.

Usage (repository root): python paper/quantum/gamma_overlap.py NAME [NAME ...]
Writes paper/quantum/results/gamma_overlap.json (entries merged by name).
"""
import argparse
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
import numpy as np  # noqa: E402
from pyscf import dft, fci, gto  # noqa: E402
from pyscf.fci import cistring  # noqa: E402

from psscreen.backends import _ecp  # noqa: E402
from psscreen.geometry import read_xyz, to_pyscf_atom  # noqa: E402
from psscreen.quantum_pl import active_space  # noqa: E402

EV = 27.211386245988
NCAS, NEL = 11, 12
NA = NB = NEL // 2
OUT = os.path.join(ROOT, "paper", "quantum", "results", "gamma_overlap.json")


def xyz_path(name):
    p = os.path.join(ROOT, "validation", "runs", f"{name}.xyz")
    return p if os.path.exists(p) else os.path.join(ROOT, "screening", "runs", "candidates_round1", f"{name}.xyz")


def excitation_level(strs):
    """Number of electrons outside the lowest NA orbitals for each occupation string."""
    ref = (1 << NA) - 1
    return np.array([bin(int(s) & ~ref).count("1") for s in strs])


def truncated_ci(h2e, nroots, max_exc, ecore):
    """Diagonalize H in the determinants with total excitation level <= max_exc; return (energies, vectors, S^2)."""
    strs = cistring.make_strings(range(NCAS), NA)
    lev = excitation_level(strs)
    na = len(strs)
    ia, ib = np.nonzero(lev[:, None] + lev[None, :] <= max_exc)
    idx = ia * na + ib
    H = np.zeros((len(idx), len(idx)))
    for j, k in enumerate(idx):
        v = np.zeros(na * na)
        v[k] = 1.0
        H[:, j] = fci.direct_spin1.contract_2e(h2e, v.reshape(na, na), NCAS, (NA, NB)).ravel()[idx]
    H = (H + H.T) / 2
    e, c = np.linalg.eigh(H)
    out = []
    for i in range(min(nroots, len(e))):
        v = np.zeros(na * na)
        v[idx] = c[:, i]
        v = v.reshape(na, na)
        ss = fci.spin_op.spin_square0(v, NCAS, (NA, NB))[0]
        out.append((e[i] + ecore, v, ss))
    return out, len(idx)


def run(name):
    t0 = time.time()
    sym, xyz = read_xyz(xyz_path(name))
    atom = to_pyscf_atom(sym, xyz)
    mol = gto.M(atom=atom, basis="def2-svp", ecp=_ecp(atom, "def2-svp"), verbose=0)
    mf = dft.RKS(mol, xc="b3lyp").density_fit()
    mf.grids.level = 2
    mf.kernel()
    asp = active_space(mf, NCAS, NEL, "def2-svp")
    h1, V, ecore = asp["h1"], asp["h2"], asp["ecore"]
    s = fci.addons.fix_spin_(fci.direct_spin1.FCI(), ss=0)
    s.nroots = 3
    e, c = s.kernel(h1, V, NCAS, (NA, NB), ecore=ecore, max_cycle=400)
    S0, S1 = c[0], c[1]
    res = {"name": name, "E_S1_eV": float((e[1] - e[0]) * EV), "E_S2_eV": float((e[2] - e[0]) * EV)}
    h2e = fci.direct_spin1.absorb_h1e(h1, V, NCAS, (NA, NB), 0.5)
    for lab, lev in (("CIS", 1), ("CISD", 2)):
        roots, dim = truncated_ci(h2e, 40, lev, 0.0)
        singlets = [(en, v) for en, v, ss in roots if ss < 0.1]
        en1, v1 = singlets[1]                     # first excited singlet of the truncated space
        res[lab] = {"determinants": dim, "gamma2": float(abs((v1 * S1).sum()) ** 2),
                    "overlap_S0": float(abs((v1 * S0).sum()) ** 2),
                    "E_exc_eV": float((en1 + ecore - singlets[0][0] - ecore) * EV)}
        print(name, lab, res[lab], flush=True)
    w = np.sort(S1.ravel() ** 2)[::-1]
    res["weight_top_1e4_determinants"] = float(w[:10000].sum())
    res["weight_top_1e3_determinants"] = float(w[:1000].sum())
    res["determinants_total"] = int(S1.size)
    res["seconds"] = time.time() - t0
    print(name, {k: v for k, v in res.items() if not isinstance(v, dict)}, flush=True)
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="+")
    a = ap.parse_args()
    for n in a.names:
        r = run(n)
        allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
        allr[n] = r
        json.dump(allr, open(OUT, "w"), indent=1)
