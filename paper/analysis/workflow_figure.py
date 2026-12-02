"""Overview figure of the screening workflow: classical pipeline, accuracy budget and quantum pipeline, with a
schematic of one call of the gap-resolved ISC circuit.
Usage (repository root): python paper/analysis/workflow_figure.py   -> paper/figures/workflow.pdf, workflow.png
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "paper" / "figures"

plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans"})
C_CL, C_BU, C_QU, C_DEC = "#dbeafe", "#fef3c7", "#ede9fe", "#dcfce7"
E_CL, E_BU, E_QU, E_DEC = "#2b6cb0", "#b7791f", "#6b46c1", "#2f855a"

fig = plt.figure(figsize=(17.0 / 2.54, 12.4 / 2.54))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 170)
ax.set_ylim(0, 124)
ax.axis("off")


def box(x, y, w, h, title, body, fc, ec, fs=6.3):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.6", fc=fc, ec=ec, lw=0.8))
    ax.text(x + w / 2, y + h - 2.6, title, ha="center", va="top", fontsize=fs + 0.6, weight="bold", color=ec)
    ax.text(x + w / 2, y + h - 7.2, body, ha="center", va="top", fontsize=fs, linespacing=1.35)


def arrow(x0, y0, x1, y1, c="0.35", ls="-"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", lw=0.9, color=c, ls=ls, shrinkA=0, shrinkB=0, mutation_scale=7))


def lane(y, h, label, ec):
    ax.add_patch(Rectangle((1, y), 168, h, fc="none", ec=ec, lw=0.6, ls=(0, (3, 2))))
    ax.text(3, y + h - 2, label, ha="left", va="top", fontsize=7.4, weight="bold", color=ec)


# ---------------------------------------------------------------- (a) classical pipeline
lane(92, 31, "(a) Classical pipeline", E_CL)
w, h, y = 30, 19, 95
xs = [5, 39, 73, 107]
box(xs[0], y, w, h, "Structure", "SMILES\n→ RDKit / MMFF94\n→ GFN2-xTB", C_CL, E_CL)
box(xs[1], y, w, h, "Excited states", "B3LYP/def2-SVP\nΔSCF S$_1$, T$_1$\nTDA T$_n$", C_CL, E_CL)
box(xs[2], y, w, h, "Couplings", "$V_n=\\langle$S$_1|\\hat H_\\mathrm{SO}|$T$_n\\rangle$\nscaled one-electron\nSOC", C_CL, E_CL)
box(xs[3], y, w, h, "Golden rule", "$k_\\mathrm{ISC}=\\frac{2\\pi}{\\hbar}\\Sigma_n V_n^2\\rho(\\Delta E_n)$\nMLJ line shape\n$\\Phi_T$, $\\lambda_\\mathrm{abs}$", C_CL, E_CL)
for a, b in zip(xs[:-1], xs[1:]):
    arrow(a + w + 0.6, y + h / 2, b - 0.6, y + h / 2)
box(141, y, 25, h, "Decision", "D1: $k_\\mathrm{ISC}$ to 20%\nD2: $\\Phi_T>0.5$?", C_DEC, E_DEC)
arrow(xs[3] + w + 0.6, y + h / 2, 140.4, y + h / 2)

# ---------------------------------------------------------------- (b) accuracy budget
lane(62, 28, "(b) Accuracy budget", E_BU)
box(5, 65, 47, 19, "Perturb the gaps", "$\\Delta E_n\\to\\Delta E_n+\\delta$\nrecompute $k_\\mathrm{ISC}$, $\\Phi_T$", C_BU, E_BU)
box(61, 65, 47, 19, "Tolerance", "largest $|\\delta|$ with $k_\\mathrm{ISC}$\nwithin a factor 2:\n≈0.08 eV (0.016 eV near resonance)", C_BU, E_BU)
box(117, 65, 36, 19, "Target", "gaps, SOC and\nline shape at\nmatching accuracy", C_BU, E_BU)
arrow(52.6, 74.5, 60.4, 74.5)
arrow(108.6, 74.5, 116.4, 74.5)
arrow(122, 94.4, 122, 84.8, c=E_BU, ls="--")
ax.text(123.5, 87.3, "pipeline rates", fontsize=5.8, color=E_BU, va="center")

# ---------------------------------------------------------------- (c) quantum pipeline
lane(1, 59, "(c) Quantum pipeline", E_QU)
w, h, y = 30, 20, 34
xq = [5, 38, 71, 104]
box(xq[0], y, w, h, "Active space", "CAS(12e,11o) → (40e,40o)\nTHC qubitization\n$\\lambda$, $C_\\mathrm{walk}$", C_QU, E_QU)
box(xq[1], y, w, h, "Prepare S$_1$", "trial state\n+ eigenstate filter ($\\gamma^2$)\nQPE for $E_{\\mathrm{S}_1}$", C_QU, E_QU)
box(xq[2], y, w, h, "Spin–orbit", "block encoding of $\\hat H_\\mathrm{SO}$\n$|\\chi\\rangle=\\hat H_\\mathrm{SO}|$S$_1\\rangle/\\alpha_\\mathrm{SO}$", C_QU, E_QU)
box(xq[3], y, w, h, "QSVT filter", "$P(\\hat H-E_{\\mathrm{S}_1})\\approx\\sqrt{\\rho/\\rho_\\mathrm{max}}$\nkeeps triplets\nnear resonance", C_QU, E_QU)
for a, b in zip(xq[:-1], xq[1:]):
    arrow(a + w + 0.6, y + h / 2, b - 0.6, y + h / 2)
box(139, y, 27, h, "Estimate $p$", "$p=\\gamma^2k_\\mathrm{ISC}/K'$\nMLAE: $\\propto1/\\sqrt{p}$ calls\n→ Toffolis per decision", C_QU, E_QU, fs=6.0)
arrow(xq[3] + w + 0.6, y + h / 2, 138.4, y + h / 2)
arrow(159.5, 54.6, 159.5, 94.4, c=E_DEC)
ax.text(161, 74.5, "$k_\\mathrm{ISC}$", fontsize=6.3, color=E_DEC, ha="left")
arrow(46, 64.4, 46, 54.6, c=E_BU, ls="--")
ax.text(47.5, 63.3, "required accuracy", fontsize=5.8, color=E_BU, va="center")

# circuit schematic
yq = {"anc": 26, "flag": 20, "sys": 12}
x0, x1 = 22, 158
for k, yy in yq.items():
    ax.plot([x0, x1], [yy, yy], color="0.2", lw=0.7)
ax.text(x0 - 1, yq["anc"], "QSVT ancilla", ha="right", va="center", fontsize=6)
ax.text(x0 - 1, yq["flag"], "SO ancilla", ha="right", va="center", fontsize=6)
ax.text(x0 - 1, yq["sys"], "orbitals ($2N$)\n+ THC register", ha="right", va="center", fontsize=6)
ax.plot([x0 - 0.5, x0 - 0.5], [yq["sys"] - 3, yq["sys"] + 3], color="0.2", lw=0.7)


def gate(x, w, ylo, yhi, label, fc):
    ax.add_patch(Rectangle((x, ylo), w, yhi - ylo, fc=fc, ec="0.2", lw=0.7, zorder=3))
    ax.text(x + w / 2, (ylo + yhi) / 2, label, ha="center", va="center", fontsize=6, zorder=4)


gate(26, 17, yq["sys"] - 3.5, yq["sys"] + 3.5, "prep S$_1$", C_QU)
gate(47, 14, yq["sys"] - 3.5, yq["flag"] + 2.5, "$U_\\mathrm{SO}$", C_QU)
xg = 66
for i in range(4):
    ax.add_patch(Rectangle((xg, yq["anc"] - 2.2), 5, 4.4, fc="white", ec="0.2", lw=0.7, zorder=3))
    ax.text(xg + 2.5, yq["anc"], f"$\\phi_{i}$" if i < 3 else "$\\phi_d$", ha="center", va="center", fontsize=5.6,
            zorder=4)
    xg += 6
    if i < 3:
        gate(xg, 9, yq["sys"] - 3.5, yq["sys"] + 3.5, "$W_H$" if i % 2 == 0 else "$W_H^\\dagger$", "#f3f0ff")
        xg += 10
    if i == 2:
        ax.text(xg - 2, yq["sys"] + 6.2, "…", fontsize=8, ha="center")
ax.add_patch(Rectangle((64.5, 6.5), xg - 64, 23.5, fc="none", ec=E_QU, lw=0.7, ls=(0, (2, 1.5))))
ax.text((64.5 + xg) / 2, 4.3, "QSVT: degree $d\\sim\\lambda/\\Delta$, $d\\,C_\\mathrm{walk}$ Toffolis", ha="center",
        fontsize=6, color=E_QU)
for yy in (yq["anc"], yq["flag"]):
    ax.add_patch(Rectangle((x1 - 8, yy - 2.3), 6, 4.6, fc="white", ec="0.2", lw=0.7, zorder=3))
    ax.text(x1 - 5, yy, "0?", ha="center", va="center", fontsize=6, zorder=4)
ax.text(x1 - 1, yq["anc"] + 4.5, "success: ancillas in $|0\\rangle$, prob. $p$", ha="right", fontsize=5.8)

OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT / "workflow.pdf")
fig.savefig(OUT / "workflow.png", dpi=200)
print("wrote", OUT / "workflow.pdf")
