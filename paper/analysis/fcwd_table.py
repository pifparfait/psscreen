"""Write the SI section on the multimode line shape (paper/si_fcwd.tex).

Runs fcwd_multimode.analyse for BDP and I2-BDP at three outer-sphere
reorganization energies and tabulates lambda, Huang-Rhys factors, the
leading modes and the S1->T1 rate against the single-mode MLJ value.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from fcwd_multimode import ROOT, analyse  # noqa: E402

NAMES = ["BDP", "I2-BDP"]
SOLV = [0.0, 0.05, 0.10]


def sci(x):
    m, e = f"{x:.1e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def aza_t2_rows():
    """S1->T2 of aza-BDP-Br2: multimode line shape from TDA vertical gradients, scanned over the candidate gaps."""
    import math
    import numpy as np
    from fcwd_multimode import RES, huang_rhys, normal_modes, rho_multimode
    from psscreen.rates import CM1_TO_EV, HBAR_EVS
    run = json.load(open(os.path.join(ROOT, "screening", "runs", "candidates_round1", "azaBDP_Br2.json")))["photophysics"]
    ch = {c["T"]: c for c in run["channels"]}[2]
    kd = run["k_r"] + run["k_ic"]
    adi = json.load(open(os.path.join(RES, "azaBDP_Br2.adiabatic.json")))["summary"]
    hz = np.load(os.path.join(RES, "azaBDP_Br2.s0_hessian.npz"))
    sym = [str(s) for s in hz["symbols"]]
    om, L, sm, P = normal_modes(hz["H"], np.asarray(hz["xyz_A"], float), sym)
    g = np.load(os.path.join(RES, "azaBDP_Br2.vertical_gradients.npz"))
    q = {st: -(L.T @ (P @ (np.asarray(g[st]).ravel() / sm))) / om ** 2 for st in ("S1", "T1", "T2")}
    lam = {st: float(huang_rhys(om, q[st])[1].sum()) for st in q}
    S, l12 = huang_rhys(om, q["S1"] - q["T2"])
    dEv = ch["dE_eV"]
    gaps = [("$\\Delta$SCF S$_1$ relaxation, TDA-gradient T$_2$", dEv - lam["T2"] + adi["lambda_S1_eV"]),
            ("TDA-gradient S$_1$ and T$_2$", dEv - lam["T2"] + lam["S1"]),
            ("vertical (pipeline)", dEv)]
    pref = 2 * math.pi / HBAR_EVS * (ch["V_cm"] * CM1_TO_EV) ** 2
    rows = []
    for lab, dE in gaps:
        ks = [pref * rho_multimode(dE, om, S, ls)[0] for ls in SOLV]
        rows.append((lab, dE, ks, [k / (k + kd) for k in ks]))
    return lam, float(l12.sum()), adi["lambda_S1_eV"], ch["V_cm"], rows

def main():
    res = {(n, l): analyse(n, l) for n in NAMES for l in SOLV}
    L = [r"\section{Multimode line shape for BDP, I2-BDP and aza-BDP-Br$_2$}", r"\label{sec:si-fcwd}", ""]
    L.append(
        r"The B3LYP/def2-SVP S$_0$ Hessian is diagonalized after projecting out translations and rotations. "
        r"The $\Delta$SCF S$_1$ and T$_1$ minima are aligned on the S$_0$ minimum (mass-weighted Kabsch alignment~\cite{Kabsch1976}) and their "
        r"displacements projected on the S$_0$ normal modes give Huang--Rhys factors~\cite{HuangRhys1950} $S_j=\omega_j\Delta Q_j^2/2$ "
        r"(displaced harmonic oscillators, no Duschinsky rotation~\cite{Duschinsky1937}, S$_0$ frequencies for all states). Modes below "
        r"200~cm$^{-1}$ are treated classically and added to an optional outer-sphere $\lambda_\mathrm{out}$; the "
        r"density of states is the Kubo generating-function line shape~\cite{Kubo1955} at 298~K with a minimum Gaussian width "
        r"of 0.01~eV. The S$_1\leftrightarrow$T$_1$ Huang--Rhys factors use the difference of the two displacements. "
        r"The gap and coupling are the pipeline values; MLJ is the single-mode model of the main text "
        r"($\lambda_s=0.10$~eV, $\hbar\omega=0.17$~eV, $S=0.8$)."
    )
    L.append("")
    L += [r"\begin{table}[h]\centering\small",
          r"\caption{Reorganization energies from the S$_0$ normal modes (eV) and S$_1\leftrightarrow$T$_1$ line-shape "
          r"parameters. $\lambda(\mathrm{X})$: relaxation energy of state X from the S$_0$ minimum; $\sum S_j$ over modes above 200~cm$^{-1}$; $\langle\hbar\omega\rangle$ and leading modes in cm$^{-1}$ (Huang--Rhys factor in parentheses).}",
          r"\begin{tabular}{p{2.6cm}cccccp{4.2cm}}\hline",
          r"Dye & $\lambda(\mathrm{S}_1)$ & $\lambda(\mathrm{T}_1)$ & $\lambda_{\mathrm{S}_1\mathrm{T}_1}$ & "
          r"$\sum S_j$ & $\langle\hbar\omega\rangle$ & leading modes \\ \hline"]
    for n in NAMES:
        r = res[(n, 0.0)]
        d = r["displacements"]
        for c in r["channels"]:
            if c["channel"] != "S1->T1":
                continue
            kind = c["model"]
            lab = n if kind == "min" else f"{n} (TDA gradients)"
            top = ", ".join(f"{m['omega_cm']:.0f} ({m['S']:.2f})" for m in c["top_modes"][:3])
            L.append(f"{lab} & {d[kind + ':S1']['lambda_from_S0_eV']:.3f} & {d[kind + ':T1']['lambda_from_S0_eV']:.3f} & "
                     f"{c['lambda_total_eV']:.3f} & {c['S_quantum']:.2f} & {c['mean_quantum_mode_cm']:.0f} & {top} \\\\")
    L += [r"\hline\end{tabular}\end{table}", ""]
    L += [r"\begin{table}[h]\centering\small",
          r"\caption{S$_1\to$T$_1$ density of states and rate with the multimode line shape against single-mode MLJ. "
          r"The BDP coupling vanishes by symmetry, so only the ratio is meaningful there. Measured "
          r"$\kisc$(I2-BDP) $=3.5\times10^{9}$~s$^{-1}$.}",
          r"\begin{tabular}{lccccc}\hline",
          r"Dye & $\lambda_\mathrm{out}$ (eV) & $\Delta E$ (eV) & $\rho_\mathrm{multi}/\rho_\mathrm{MLJ}$ & "
          r"$k_\mathrm{multi}$ (s$^{-1}$) & $k_\mathrm{MLJ}$ (s$^{-1}$) \\ \hline"]
    for n in NAMES:
        for l in SOLV:
          for c in res[(n, l)]["channels"]:
            if c["channel"] != "S1->T1":
                continue
            lab = n if c["model"] == "min" else f"{n} (grad.)"
            km = sci(c["k_multimode"]) if c["V_cm"] > 1e-2 else "--"
            kp = sci(c["k_pipeline_channel"]) if c["V_cm"] > 1e-2 else "--"
            L.append(f"{lab} & {l:.2f} & {c['dE_pipeline_eV']:.3f} & {c['ratio_multimode_to_mlj']:.2f} & {km} & {kp} \\\\")
    L += [r"\hline\end{tabular}\end{table}", ""]
    L.append(
        r"For both dyes the harmonic S$_1\leftrightarrow$T$_1$ reorganization energy is larger than the one from "
        r"energy differences at the optimized minima (0.09 and 0.12~eV, main text), which points to anharmonicity "
        r"or Duschinsky mixing along the displacement. The single-mode MLJ model of the main text assumes 0.24~eV, "
        r"above both estimates; its factor-2 agreement for I2-BDP survives because the multimode density of states at "
        r"the pipeline gap is within a factor of 1.7 of the MLJ one. "
        r"The vertical-gradient model, which describes S$_1$ by TDA rather than $\Delta$SCF, gives an "
        r"S$_1\leftrightarrow$T$_1$ reorganization energy of 0.18~eV for BDP (0.13~eV from the minima) and 0.14~eV for "
        r"I2-BDP (0.19~eV), and its density of states at the pipeline gap is 2.2--2.7 times larger for BDP and about 3 "
        r"times smaller for I2-BDP; a line shape built from vertical gradients, as for the upper triplets, is therefore "
        r"uncertain by about a factor of 3 in either direction."
    )
    lam, l12, lam_s1_dscf, V2, rows = aza_t2_rows()
    L += ["", r"\paragraph{Near-resonant S$_1\to$T$_2$ channel of aza-BDP-Br$_2$.} No $\Delta$SCF minimum exists for "
          r"T$_2$, so its relaxation follows from the vertical-gradient model on the B3LYP S$_0$ Hessian of aza-BDP-Br$_2$. "
          f"The TDA relaxation energies from the S$_0$ minimum are {lam['S1']:.3f} (S$_1$), {lam['T1']:.3f} (T$_1$) and "
          f"{lam['T2']:.3f}~eV (T$_2$); the $\\Delta$SCF optimization relaxes S$_1$ by {lam_s1_dscf:.3f}~eV only, and "
          r"projecting the $\Delta$SCF S$_1$ minimum on the S$_0$ modes gives 0.40~eV, so the harmonic model fails along the "
          r"190--260~cm$^{-1}$ modes of this dye. The adiabatic T$_2-$S$_1$ gap is therefore known only to within the range "
          r"of the rows below. S$_1$ and T$_2$ are displaced almost in parallel (cosine 0.97 between their gradients, "
          f"mutual reorganization {l12:.3f}~eV), so the width of the line comes from the outer sphere. The TDA S$_2$ lies "
          r"0.13~eV above S$_1$ at this geometry, so the S$_1$ gradient may carry S$_1$/S$_2$ mixing; we did not check the "
          f"state character. Rate and $\\Phi_T$ with the pipeline coupling ($V_2={V2:.1f}$~cm$^{{-1}}$), $k_r$ and $k_\\mathrm{{ic}}$:", "",
          r"\begin{table}[h]\centering\small",
          r"\caption{S$_1\to$T$_2$ rate of aza-BDP-Br$_2$ (s$^{-1}$) and $\Phi_T$ (in parentheses), multimode line shape "
          r"from TDA vertical gradients, at three estimates of the T$_2-$S$_1$ gap.}",
          r"\begin{tabular}{p{3.3cm}cccc}\hline",
          r"gap from & $\Delta E$ (eV) & $\lambda_\mathrm{out}=0$ & 0.05~eV & 0.10~eV \\ \hline"]
    for lab, dE, ks, phis in rows:
        L.append(f"{lab} & {dE:+.3f} & " + " & ".join(f"{sci(k)} ({p:.2f})" for k, p in zip(ks, phis)) + " \\\\")
    L += [r"\hline\end{tabular}\end{table}", "",
          r"With an outer-sphere width of 0.05--0.10~eV the class of the candidate holds over the whole gap range; in the "
          r"gas phase $\Phi_T$ falls to 0.55 at the vertical gap, close to the threshold, and the rate spans four orders "
          r"of magnitude. The factor-2 gap tolerance of this "
          r"channel with these modes is 0.010--0.021~eV."]
    open(os.path.join(ROOT, "paper", "si_fcwd.tex"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
