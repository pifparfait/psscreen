"""Table-of-contents graphic for JCTC (8.25 cm x 4.45 cm), in the style of the workflow figure:
left, how a gap error moves the ISC rate (inverted and uphill channel, factor-2 band, MLJ line shape of the paper);
right, the QSVT filter that keeps the near-resonant part of H_SO|S1> (illustrative triplet weights).
Usage (repository root): python paper/analysis/toc_graphic.py   -> paper/figures/toc.pdf, toc.png
"""
import math
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "paper" / "figures"
COL = {"cl": "#1f5a96", "bu": "#a3670b", "qu": "#5b3fa3", "mute": "#6b6b6b"}
FILL = {"bu": "#fdf6e7", "qu": "#f3effb"}
KB, LAM, HW, S_HR, T = 8.617333e-5, 0.10, 0.17, 0.8, 298.0


def rho(de):
    de = np.asarray(de, float)
    out = np.zeros_like(de)
    for v in range(12):
        out += math.exp(-S_HR) * S_HR ** v / math.factorial(v) * np.exp(-(de + LAM + v * HW) ** 2 / (4 * LAM * KB * T))
    return out / math.sqrt(4 * math.pi * LAM * KB * T)


plt.rcParams.update({"font.size": 5.5, "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
                     "axes.linewidth": 0.5, "xtick.major.width": 0.4, "ytick.major.width": 0.4,
                     "xtick.major.size": 1.6, "ytick.major.size": 1.6, "xtick.labelsize": 4.6,
                     "ytick.labelsize": 4.6, "axes.labelsize": 5.0, "axes.labelpad": 1})
fig = plt.figure(figsize=(8.25 / 2.54, 4.45 / 2.54))
bg = fig.add_axes([0, 0, 1, 1])
bg.axis("off")
bg.add_patch(plt.Rectangle((0.005, 0.01), 0.475, 0.98, transform=bg.transAxes, fc=FILL["bu"], ec="none"))
bg.add_patch(plt.Rectangle((0.52, 0.01), 0.475, 0.98, transform=bg.transAxes, fc=FILL["qu"], ec="none"))
bg.text(0.24, 0.93, "How accurate?", ha="center", va="center", fontsize=6.4, weight="bold", color=COL["bu"])
bg.text(0.758, 0.93, "At what cost?", ha="center", va="center", fontsize=6.4, weight="bold", color=COL["qu"])
bg.add_patch(FancyArrowPatch((0.468, 0.5), (0.532, 0.5), transform=bg.transAxes, arrowstyle="-|>",
                             mutation_scale=6, color=COL["mute"], lw=0.8))

# left: gap error -> rate error
a = fig.add_axes([0.105, 0.2, 0.345, 0.62])
d = np.linspace(-0.2, 0.2, 401)
for de0, c, lab in ((-0.61, COL["cl"], "S$_1$→T$_1$"), (0.11, COL["qu"], "S$_1$→T$_2$")):
    a.plot(d, rho(de0 + d) / rho(de0), color=c, lw=0.9, label=lab)
a.axhspan(0.5, 2.0, color=COL["bu"], alpha=0.16, lw=0)
for xv in (-0.08, 0.08):
    a.axvline(xv, color=COL["bu"], lw=0.5, ls=":")
a.set_yscale("log")
a.set_ylim(0.1, 10)
a.set_xlim(-0.2, 0.2)
a.set_yticks([0.1, 1, 10])
a.set_yticklabels(["0.1", "1", "10"])
a.minorticks_off()
a.set_xticks([-0.2, -0.1, 0, 0.1, 0.2])
a.set_xticklabels(["−0.2", "", "0", "", "0.2"])
a.tick_params(pad=0.8)
a.set_xlabel("gap error (eV)", labelpad=0.5)
a.set_ylabel(r"$k_\mathrm{ISC}$ ratio", labelpad=0.5)
a.text(-0.195, 1.6, "factor 2", ha="left", va="center", fontsize=4.6, color=COL["bu"], weight="bold")
a.text(0.195, 0.15, "±0.016 eV\n(T$_2$)", ha="right", va="center", fontsize=4.6, color=COL["qu"], weight="bold",
       linespacing=1.0)
a.text(-0.195, 0.27, "±0.08 eV", ha="left", va="center", fontsize=4.6, color=COL["bu"],
       weight="bold", linespacing=1.0)
a.legend(fontsize=4.3, frameon=False, loc="upper right", handlelength=1.0, borderaxespad=0.1, labelspacing=0.2)
a.set_facecolor("none")
for s in ("top", "right"):
    a.spines[s].set_visible(False)

# right: QSVT filter and decision cost
b = fig.add_axes([0.565, 0.2, 0.405, 0.5])
e_n = np.array([-0.61, -0.95, -0.38, 0.11, 0.42, 0.66, -1.25, 0.88])
w_n = np.array([0.55, 0.9, 0.35, 0.6, 0.8, 0.45, 0.7, 0.5])
xf = np.linspace(-1.4, 1.0, 800)
pf = rho(xf) / rho(xf).max()
b.fill_between(xf, pf, color=COL["qu"], alpha=0.14, lw=0)
b.plot(xf, pf, color=COL["qu"], lw=0.9)
b.vlines(e_n, 0, w_n, color="0.68", lw=1.3)
b.vlines(e_n, 0, w_n * rho(e_n) / rho(xf).max(), color=COL["qu"], lw=1.3)
b.set_xlim(-1.4, 1.0)
b.set_ylim(0, 1.15)
b.set_yticks([])
b.set_xticks([-1, 0])
b.tick_params(pad=0.8)
b.set_xlabel(r"$E(\mathrm{T}_n)-E(\mathrm{S}_1)$ (eV)", labelpad=0.5)
b.text(0.30, 1.0, "QSVT filter", fontsize=4.8, color=COL["qu"], ha="left", va="center")
b.set_facecolor("none")
for s in ("top", "right", "left"):
    b.spines[s].set_visible(False)
bg.text(0.758, 0.80, "class (D2): $10^{11}$–$7\\times10^{14}$ Toffolis\nrate (D1): $8\\times10^{12}$–$10^{15}$ Toffolis", ha="center", va="center", fontsize=4.6, linespacing=1.1,
        color=COL["qu"])

OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT / "toc.pdf")
fig.savefig(OUT / "toc.png", dpi=400)
print("wrote", OUT / "toc.pdf")
