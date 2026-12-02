"""Overview figure of the screening workflow: (a) classical pipeline, (b) accuracy budget, (c) quantum pipeline with a
schematic of one call of the gap-resolved ISC circuit. Small plots are computed with the MLJ line shape of the paper
(lambda_s = 0.10 eV, hbar*omega = 0.17 eV, S = 0.8, T = 298 K); the triplet stick spectrum in (c) is illustrative.
Usage (repository root): python paper/analysis/workflow_figure.py   -> paper/figures/workflow.pdf, workflow.png
"""
import math
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "paper" / "figures"

plt.rcParams.update({"font.size": 6.5, "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
                     "axes.linewidth": 0.5, "xtick.major.width": 0.4, "ytick.major.width": 0.4,
                     "xtick.major.size": 1.8, "ytick.major.size": 1.8, "xtick.labelsize": 5,
                     "ytick.labelsize": 5, "axes.labelsize": 5.5, "axes.labelpad": 1})

COL = {"cl": "#1f5a96", "bu": "#a3670b", "qu": "#5b3fa3", "de": "#2f7d4f", "ink": "#222222", "mute": "#6b6b6b"}
FILL = {"cl": "#eef4fb", "bu": "#fdf6e7", "qu": "#f3effb", "de": "#eaf6ee"}

KB = 8.617333e-5
LAM, HW, S_HR, T = 0.10, 0.17, 0.8, 298.0


def rho(de):
    de = np.asarray(de, float)
    out = np.zeros_like(de)
    for v in range(12):
        out += math.exp(-S_HR) * S_HR ** v / math.factorial(v) * np.exp(-(de + LAM + v * HW) ** 2 / (4 * LAM * KB * T))
    return out / math.sqrt(4 * math.pi * LAM * KB * T)


W, H = 17.0, 13.6                       # cm
fig = plt.figure(figsize=(W / 2.54, H / 2.54))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 170)
ax.set_ylim(0, 136)
ax.axis("off")


def inset(x, y, w, h):
    """Axes in canvas units."""
    a = fig.add_axes([x / 170, y / 136, w / 170, h / 136])
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    return a


def card(x, y, w, h, key, title, body=None, body_y=None, fs=5.9):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.4", fc="white",
                                ec=COL[key], lw=0.7, zorder=1))
    ax.add_patch(FancyBboxPatch((x, y + h - 5.2), w, 5.2, boxstyle="round,pad=0,rounding_size=1.4",
                                fc=FILL[key], ec="none", zorder=1.5))
    ax.plot([x, x + w], [y + h - 5.2, y + h - 5.2], color=COL[key], lw=0.4, zorder=2)
    ax.text(x + w / 2, y + h - 2.6, title, ha="center", va="center", fontsize=6.4, weight="bold",
            color=COL[key], zorder=3)
    if body:
        ax.text(x + w / 2, body_y if body_y is not None else y + h - 7.5, body, ha="center", va="top", fontsize=fs,
                color=COL["ink"], linespacing=1.3, zorder=3)


def arrow(x0, y0, x1, y1, c=COL["mute"], ls="-", lw=0.9, rad=0.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=7, color=c, lw=lw, ls=ls,
                                 connectionstyle=f"arc3,rad={rad}", zorder=4))


def band(y, h, key, letter, label):
    ax.add_patch(Rectangle((0.8, y), 168.4, h, fc=FILL[key], ec="none", alpha=0.55, zorder=0))
    ax.add_patch(Rectangle((0.8, y), 1.2, h, fc=COL[key], ec="none", zorder=0.5))
    ax.text(3.5, y + h - 1.6, f"({letter})", ha="left", va="top", fontsize=7.2, weight="bold", color=COL[key])
    ax.text(9.5, y + h - 1.6, label, ha="left", va="top", fontsize=7.2, weight="bold", color=COL[key])


# =============================================================================================== (a) classical
band(101, 34, "cl", "a", "Classical pipeline")
y0, hh = 103, 25.5
card(4, y0, 27, hh, "cl", "Structure", "SMILES\n↓\nRDKit, MMFF94\n↓\nGFN2-xTB", body_y=y0 + hh - 7.0)
card(35, y0, 36, hh, "cl", "Excited states")
# Jablonski diagram
ja = inset(37.5, y0 + 1.2, 31, 17.8)
ja.set_xlim(0, 10)
ja.set_ylim(-0.25, 2.75)
ja.axis("off")
lv = {"S$_0$": (0.4, 3.6, 0.0), "S$_1$": (0.4, 3.6, 2.30), "T$_1$": (6.0, 9.4, 1.70), "T$_2$": (6.0, 9.4, 2.41)}
for lab, (a_, b_, e) in lv.items():
    c = COL["cl"] if lab.startswith("S") else COL["qu"]
    ja.plot([a_, b_], [e, e], color=c, lw=1.2, solid_capstyle="butt")
    ja.text(b_ + 0.15 if lab.startswith("T") else a_ - 0.15, e, lab, ha="left" if lab.startswith("T") else "right",
            va="center", fontsize=5.6, color=c)
ja.annotate("", xy=(1.4, 2.28), xytext=(1.4, 0.02), arrowprops=dict(arrowstyle="-|>", lw=0.7, color=COL["cl"],
                                                                     mutation_scale=5))
ja.text(1.65, 1.0, "ΔSCF", fontsize=5, color=COL["cl"], rotation=90, va="center")
for e_t, lab in ((1.70, "$V_1$"), (2.41, "$V_2$")):
    ja.annotate("", xy=(6.0, e_t), xytext=(3.6, 2.30),
                arrowprops=dict(arrowstyle="-|>", lw=0.6, color=COL["ink"], ls=(0, (2, 1.2)), mutation_scale=5))
ja.text(4.6, 1.72, "$V_1$", fontsize=5.2, ha="center")
ja.text(4.8, 2.60, "$V_2$", fontsize=5.2, ha="center")
ja.text(7.7, 0.55, "B3LYP\nΔSCF S$_1$, T$_1$\nTDA T$_n$", fontsize=4.9, ha="center", va="center", color=COL["mute"],
        linespacing=1.15)

card(75, y0, 52, hh, "cl", "Golden-rule rate (MLJ)")
ax.text(101, y0 + hh - 7.3, r"$k_\mathrm{ISC}=\frac{2\pi}{\hbar}\sum_n V_n^2\,\rho(\Delta E_n)$", ha="center", va="top",
        fontsize=6.4)
rp = inset(86, y0 + 5.2, 37, 8.6)
xg = np.linspace(-1.0, 0.4, 600)
r = rho(xg)
rp.fill_between(xg, r / r.max(), color=COL["cl"], alpha=0.15, lw=0)
rp.plot(xg, r / r.max(), color=COL["cl"], lw=0.9)
for de, c in ((-0.61, COL["cl"]), (0.11, COL["qu"])):
    rp.axvline(de, color=c, lw=0.6, ls=":")
rp.text(-0.61, 1.05, "S$_1$→T$_1$", fontsize=4.8, ha="center", color=COL["cl"])
rp.text(0.11, 1.05, "→T$_2$", fontsize=4.8, ha="center", color=COL["qu"])
rp.set_xlim(-1.0, 0.4)
rp.set_ylim(0, 1.25)
rp.set_yticks([])
rp.set_xticks([-1.0, -0.5, 0.0])
rp.tick_params(pad=0.8)
rp.set_xlabel(r"$\Delta E_n$ (eV)", labelpad=0.5)
rp.set_ylabel(r"$\rho$", labelpad=1)

card(131, y0, 31, hh, "de", "Decision", "D1:  $k_\\mathrm{ISC}$ to 20%\n\nD2:  $\\Phi_T>0.5$ ?\n\n$\\Phi_T=\\dfrac{k_\\mathrm{ISC}}"
     "{k_\\mathrm{ISC}+k_r+k_\\mathrm{ic}}$", body_y=y0 + hh - 7.6, fs=5.8)
arrow(31.3, y0 + hh / 2, 34.7, y0 + hh / 2)
arrow(71.3, y0 + hh / 2, 74.7, y0 + hh / 2)
arrow(127.3, y0 + hh / 2, 130.7, y0 + hh / 2)

# =============================================================================================== (b) budget
band(67, 32, "bu", "b", "Accuracy budget")
y1, hb = 69, 24.5
card(4, y1, 67, hb, "bu", "Gap error → rate error")
bp = inset(16, y1 + 5.6, 51, 11.6)
d = np.linspace(-0.2, 0.2, 401)
for de0, c, lab in ((-0.61, COL["cl"], "S$_1$→T$_1$ (inverted)"), (0.11, COL["qu"], "S$_1$→T$_2$ (uphill)")):
    ratio = rho(de0 + d) / rho(de0)
    bp.plot(d, ratio, color=c, lw=0.9, label=lab)
bp.axhspan(0.5, 2.0, color=COL["bu"], alpha=0.13, lw=0)
bp.set_yscale("log")
bp.set_ylim(0.1, 10)
bp.set_xlim(-0.2, 0.2)
bp.set_yticks([0.1, 0.5, 1, 2, 10])
bp.set_yticklabels(["0.1", "0.5", "1", "2", "10"])
bp.minorticks_off()
bp.set_xticks([-0.2, -0.1, 0, 0.1, 0.2])
bp.tick_params(pad=0.8)
for xv in (-0.08, 0.08):
    bp.axvline(xv, color=COL["bu"], lw=0.5, ls=":")
bp.set_xlabel(r"gap error $\delta$ (eV)", labelpad=0.5)
bp.set_ylabel(r"$k_\mathrm{ISC}(\delta)/k_\mathrm{ISC}(0)$")
bp.text(0.195, 1.35, "factor 2", fontsize=4.8, color=COL["bu"], ha="right")
bp.legend(fontsize=4.6, frameon=False, loc="upper left", handlelength=1.2, borderaxespad=0.1)

card(75, y1, 52, hb, "bu", "Tolerance", "largest $|\\delta|$ keeping $k_\\mathrm{ISC}$\nwithin a factor 2", body_y=y1 + hb - 7.2)
ax.text(101, y1 + 7.8, "≈ 0.08 eV", ha="center", va="center", fontsize=10, weight="bold", color=COL["bu"])
ax.text(101, y1 + 3.3, "0.016 eV for a near-resonant T$_n$ (≈ $k_BT\\ln 2$)", ha="center", va="center", fontsize=5.4,
        color=COL["ink"])
card(131, y1, 31, hb, "bu", "Target", "gaps, SOC and\nline shape at\nmatching accuracy\n\n(rate error budget)",
     body_y=y1 + hb - 7.2, fs=5.8)
arrow(71.3, y1 + hb / 2, 74.7, y1 + hb / 2)
arrow(127.3, y1 + hb / 2, 130.7, y1 + hb / 2)
arrow(101, y0 - 0.3, 101, y1 + hb + 0.3, c=COL["bu"], ls=(0, (3, 1.5)))
ax.text(102.3, (y0 + y1 + hb) / 2, "pipeline rates", fontsize=5.2, color=COL["bu"], va="center")

# =============================================================================================== (c) quantum
band(1, 64, "qu", "c", "Quantum pipeline")
y2, hq = 35, 25
card(4, y2, 27, hq, "qu", "Active space",
     "CAS(12e,11o)\nto (40e,40o)\n\nTHC qubitization\n$\\lambda$, $C_\\mathrm{walk}$", body_y=y2 + hq - 7.2, fs=5.7)
card(35, y2, 36, hq, "qu", "Prepare S$_1$, apply $\\hat H_\\mathrm{SO}$",
     "trial state + eigenstate\nfilter ($\\gamma^2$), QPE for $E_{\\mathrm{S}_1}$\n\n"
     "$|\\bar\\chi\\rangle=\\hat H_\\mathrm{SO}|\\mathrm{S}_1\\rangle/\\alpha_\\mathrm{SO}$", body_y=y2 + hq - 7.2, fs=5.7)
card(75, y2, 52, hq, "qu", "QSVT filter of $(\\hat H-E_c)/\\lambda'$")
fp = inset(84, y2 + 5.4, 39, 12.0)
rng = np.random.default_rng(3)
e_n = np.array([-0.61, -0.95, -0.38, 0.11, 0.42, 0.66, -1.25, 0.88])
w_n = np.array([0.55, 0.9, 0.35, 0.6, 0.8, 0.45, 0.7, 0.5])
xf = np.linspace(-1.4, 1.0, 800)
pf = rho(xf) / rho(xf).max()
fp.fill_between(xf, pf, color=COL["qu"], alpha=0.12, lw=0)
fp.plot(xf, pf, color=COL["qu"], lw=0.9, label=r"$P^2\approx\rho/\rho_\mathrm{max}$")
kept = rho(e_n) / rho(xf).max()
fp.vlines(e_n, 0, w_n, color="0.65", lw=1.4, label=r"$|\langle \mathrm{T}_n|\chi\rangle|^2$")
fp.vlines(e_n, 0, w_n * kept, color=COL["qu"], lw=1.4)
fp.set_xlim(-1.4, 1.0)
fp.set_ylim(0, 1.32)
fp.set_yticks([])
fp.set_xticks([-1, -0.5, 0, 0.5])
fp.tick_params(pad=0.8)
fp.set_xlabel(r"$E(\mathrm{T}_n)-E(\mathrm{S}_1)$ (eV)", labelpad=0.5)
fp.legend(fontsize=4.6, frameon=False, loc="upper right", handlelength=1.0, borderaxespad=0.0, ncol=2,
          columnspacing=0.8)
card(131, y2, 31, hq, "qu", "Estimate $p$")
ax.text(146.5, y2 + hq - 7.4, r"$p=\gamma^2 k_\mathrm{ISC}/K'$", ha="center", va="top", fontsize=6.0)
ep = inset(140.5, y2 + 5.4, 19.5, 8.0)
n = np.logspace(1, 6, 50)
ep.loglog(n, 1 / np.sqrt(n), color=COL["mute"], lw=0.8, label="sampling")
ep.loglog(n, 1 / n, color=COL["qu"], lw=0.9, label="MLAE")
ep.set_xticks([1e2, 1e4, 1e6])
ep.set_yticks([1e-5, 1e-3, 1e-1])
ep.minorticks_off()
ep.tick_params(pad=0.8)
ep.set_xlabel("calls", labelpad=0.3)
ep.set_ylabel("error", labelpad=0.5)
ep.text(3e3, 2.2e-2, "sampling", fontsize=4.5, color=COL["mute"], ha="left", va="bottom", rotation=-8)
ep.text(1e1, 1.5e-6, "MLAE", fontsize=4.5, color=COL["qu"], ha="left", va="bottom")
for xa, xb in ((31.3, 34.7), (71.3, 74.7), (127.3, 130.7)):  # noqa
    arrow(xa, y2 + hq / 2, xb, y2 + hq / 2)
# links between lanes
ax.plot([165.2, 165.2], [y2 + hq / 2, y0 + hh / 2], color=COL["de"], lw=1.0, zorder=4)
ax.plot([162.3, 165.2], [y2 + hq / 2, y2 + hq / 2], color=COL["de"], lw=1.0, zorder=4)
arrow(165.2, y0 + hh / 2 - 0.01, 162.4, y0 + hh / 2, c=COL["de"], lw=1.0)
ax.text(167.6, 70, "$k_\\mathrm{ISC}$, Toffolis per decision", fontsize=5.0, color=COL["de"], va="center",
        ha="left", rotation=90, rotation_mode="anchor")
arrow(55, y1 - 0.3, 55, y2 + hq + 0.3, c=COL["bu"], ls=(0, (3, 1.5)))
ax.text(56.3, (y1 + y2 + hq) / 2, "required accuracy", fontsize=5.2, color=COL["bu"], va="center")

# ---------------------------------------------------------------- circuit of one call
yq = {"anc": 26.0, "so": 19.5, "sys": 11.0}
xL, xR = 27, 157
lab = {"anc": "QSVT ancilla  $|0\\rangle$", "so": "SO ancilla  $|0\\rangle$",
       "sys": "orbitals ($2N$ qubits)\n+ THC registers"}
for k, yy in yq.items():
    lw = 2.2 if k == "sys" else 0.7
    ax.plot([xL, xR], [yy, yy], color=COL["ink"], lw=0.7, zorder=2)
    if k == "sys":
        ax.plot([xL, xR], [yy - 0.8, yy - 0.8], color=COL["ink"], lw=0.7, zorder=2)
        ax.plot([xL + 2, xL + 3], [yy - 1.8, yy + 1.0], color=COL["ink"], lw=0.6, zorder=2)
    ax.text(xL - 1.0, yy - (0.4 if k == "sys" else 0), lab[k], ha="right", va="center", fontsize=5.5,
            color=COL["ink"], linespacing=1.1)


def gate(x, w, ylo, yhi, label, fc="white", ec=None, fs=5.8):
    ax.add_patch(FancyBboxPatch((x, ylo), w, yhi - ylo, boxstyle="round,pad=0,rounding_size=0.6", fc=fc,
                                ec=ec or COL["qu"], lw=0.8, zorder=5))
    ax.text(x + w / 2, (ylo + yhi) / 2, label, ha="center", va="center", fontsize=fs, zorder=6)


ys0, ys1 = yq["sys"] - 3.6, yq["sys"] + 2.8
gate(31, 16, ys0, ys1, r"$U_{\mathrm{S}_1}$", fc=FILL["qu"])
ax.text(39, ys0 - 1.4, "prepare S$_1$", ha="center", va="top", fontsize=5.0, color=COL["mute"])
gate(51, 12, ys0, yq["so"] + 2.6, r"$U_\mathrm{SO}$", fc=FILL["qu"])
ax.text(57, ys0 - 1.4, r"block enc. $\hat H_\mathrm{SO}$", ha="center", va="top", fontsize=5.0, color=COL["mute"])
x = 68
phis = [r"$\phi_0$", r"$\phi_1$", r"$\phi_2$", r"$\phi_d$"]
walks = [r"$W_H$", r"$W_H^{\dagger}$", r"$W_H$"]
x_start = x - 1.5
for i, ph in enumerate(phis):
    ax.add_patch(plt.Circle((x + 2.2, yq["anc"]), 2.0, fc="white", ec=COL["qu"], lw=0.8, zorder=5))
    ax.text(x + 2.2, yq["anc"], ph, ha="center", va="center", fontsize=5.3, zorder=6)
    x += 5.4
    if i < len(walks):
        if i == 2:
            ax.text(x + 1.5, yq["sys"] + 5.2, "⋯", fontsize=8, ha="center", va="center", color=COL["ink"])
            x += 3.2
        gate(x, 9, ys0, ys1, walks[i])
        x += 10.5
x_end = x + 0.8
ax.add_patch(FancyBboxPatch((x_start, ys0 - 2.2), x_end - x_start, yq["anc"] + 3.4 - ys0 + 2.2,
                            boxstyle="round,pad=0,rounding_size=1.2", fc="none", ec=COL["qu"], lw=0.6,
                            ls=(0, (3, 1.5)), zorder=4))
ax.text((x_start + x_end) / 2, ys0 - 3.2, r"QSVT polynomial of degree $d\sim\lambda'/\Delta$:  $d\,C_\mathrm{walk}$ Toffolis",
        ha="center", va="top", fontsize=5.3, color=COL["qu"])


def meter(xm, ym):
    ax.add_patch(Rectangle((xm, ym - 2.3), 7, 4.6, fc="white", ec=COL["ink"], lw=0.7, zorder=5))
    th = np.linspace(np.pi * 0.15, np.pi * 0.85, 30)
    ax.plot(xm + 3.5 + 2.4 * np.cos(th), ym - 1.3 + 2.4 * np.sin(th), color=COL["ink"], lw=0.6, zorder=6)
    ax.plot([xm + 3.5, xm + 5.3], [ym - 1.3, ym + 1.0], color=COL["ink"], lw=0.6, zorder=6)


for k in ("anc", "so"):
    meter(xR - 9, yq[k])
ax.text(xR - 5.5, yq["sys"] + 0.2, "success if the S$_1$\nflag and both\nancillas read 0:\nprobability $p$", ha="center", va="center",
        fontsize=5.2, color=COL["qu"], bbox=dict(fc="white", ec="none", pad=0.6), zorder=6)

OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT / "workflow.pdf")
fig.savefig(OUT / "workflow.png", dpi=250)
print("wrote", OUT / "workflow.pdf")
