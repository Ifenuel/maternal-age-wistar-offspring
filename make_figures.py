"""Create single-panel figures for the maternal-age Wistar rat pilot."""
import csv
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm

FONT_DIR = "fonts"
font_files = ["Tinos-Regular.ttf", "Tinos-Bold.ttf", "Tinos-Italic.ttf", "Tinos-BoldItalic.ttf"]
if all(os.path.exists(f"{FONT_DIR}/{f}") for f in font_files):
    for f in font_files:
        fm.fontManager.addfont(f"{FONT_DIR}/{f}")
    font_family = "Tinos"
else:
    font_family = "DejaVu Serif"
plt.rcParams.update({
    "font.family": font_family,
    "font.size": 11,
    "axes.labelsize": 12,
    "xtick.labelsize": 11,
    "ytick.labelsize": 11,
    "axes.linewidth": 0.9,
    "errorbar.capsize": 4,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "text.color": "black",
    "axes.labelcolor": "black",
    "xtick.color": "black",
    "ytick.color": "black",
})

GROUPS = ["M14", "F14", "M30", "F30"]
COLORS = {"M14": "#6f6f6f", "F14": "#d9d9d9", "M30": "#6f6f6f", "F30": "#d9d9d9"}
HATCH = {"M14": "", "F14": "", "M30": "///", "F30": "///"}

with open("data/master_final_endpoint.csv", newline="") as f:
    rows = list(csv.DictReader(f))
for r in rows:
    for k in list(r.keys()):
        if k in ["birth_weight_g", "weight_3mo_g", "final_sbp_mmHg", "final_dbp_mmHg", "final_bpm",
                 "protein", "mda_nmol_per_mg", "catalase", "sod_corrected_U_per_mg",
                 "serum_triglyceride", "serum_cholesterol"]:
            r[k] = float(r[k]) if str(r[k]).strip() else None


def plot(key, ylabel, fname, ylim, ptext, brackets=None, nd=1, bottom0=True):
    fig, ax = plt.subplots(figsize=(4.6, 4.0))
    for i, g in enumerate(GROUPS):
        vals = [r[key] for r in rows if r["group"] == g and r[key] is not None]
        ax.bar(i, np.mean(vals), width=0.62, color=COLORS[g], edgecolor="black",
               linewidth=0.9, hatch=HATCH[g], zorder=1)
        x = np.linspace(-0.12, 0.12, len(vals)) if len(vals) > 1 else np.array([0.0])
        ax.plot(i + x, vals, "o", color="black", markersize=3.2, alpha=0.85, zorder=3)
        ax.errorbar(i, np.mean(vals), yerr=np.std(vals, ddof=1) / np.sqrt(len(vals)),
                    fmt="none", ecolor="black", elinewidth=1.0, capsize=4, zorder=4)
    ax.set_xticks(range(4))
    ax.set_xticklabels(GROUPS)
    ax.set_ylabel(ylabel)
    ax.set_ylim(*ylim)
    if bottom0:
        ax.set_ylim(bottom=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(length=3, width=0.8)
    ax.set_title(ptext, loc="left", fontsize=9.5, pad=6, linespacing=1.25)
    if brackets:
        for x1, x2, y, label in brackets:
            h = (ylim[1] - ylim[0]) * 0.025
            ax.plot([x1, x1, x2, x2], [y - h, y, y, y - h], color="black", lw=0.8)
            ax.text((x1 + x2) / 2, y + h * 0.3, label, ha="center", va="bottom", fontsize=9)
    ax.set_xlim(-0.55, 3.55)
    fig.tight_layout()
    os.makedirs("figures", exist_ok=True)
    fig.savefig(f"figures/{fname}", bbox_inches="tight", facecolor="white")
    plt.close(fig)


# Fig 1: 3-month weight
plot("weight_3mo_g", "Body weight at 3 months (g)", "fig1_weight_3mo.png", (0, 230),
     "Age P=0.043\nSex P=0.161\nAge x Sex P=0.108",
     brackets=[(0, 2, 200, "Tukey P=0.061")])

# Fig 2: DBP
plot("final_dbp_mmHg", "Diastolic blood pressure (mmHg)", "fig2_dbp.png", (0, 185),
     "Age P=0.003\nSex P=0.864\nAge x Sex P=0.441",
     brackets=[(1, 3, 162, "Tukey P=0.033")])

# Fig 3: heart rate
plot("final_bpm", "Heart rate (bpm)", "fig3_heart_rate.png", (0, 160),
     "Age P<0.001\nSex P=0.183\nAge x Sex P=0.006",
     brackets=[(0, 2, 145, "P<0.001"), (2, 3, 130, "P=0.026")])

# Fig 4: cardiac MDA
plot("mda_nmol_per_mg", "Cardiac MDA (nmol/mg protein)", "fig4_mda.png", (0, 10.2),
     "Age P=0.535\nSex P<0.001\nAge x Sex P=0.081",
     brackets=[(0, 1, 9.0, "Tukey P<0.001")], nd=2)

# Fig 5: serum TAG
plot("serum_triglyceride", "Serum triglycerides (mg/dL)", "fig5_tag.png", (0, 320),
     "Age P=0.014\nSex P=0.415\nAge x Sex P=0.182",
     brackets=[(1, 3, 292, "Tukey P=0.037")])

print("wrote figures")
