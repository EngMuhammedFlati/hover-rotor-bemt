"""Plots for the Knight & Hefner (1937) validation, from the CSV files of validate_knight_hefner.m."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

D = Path(__file__).resolve().parents[1] / "results" / "validation"
P = pd.read_csv(D / "knight_hefner_points.csv")
C = pd.read_csv(D / "knight_hefner_curves.csv")
col = {2: "#1f77b4", 3: "#ff7f0e", 4: "#2ca02c", 5: "#d62728"}

fig, ax = plt.subplots(2, 2, figsize=(12.5, 9.5), constrained_layout=True)

# (a) C_T vs pitch
a = ax[0, 0]
for nb, s in P.groupby("Nb"):
    c = C[(C.Nb == nb) & (C.model == "BEMT_tiploss")]
    c0 = C[(C.Nb == nb) & (C.model == "BEMT_noTiploss")]
    a.plot(c.theta_deg, c.CT, "-", color=col[nb], lw=1.5)
    a.plot(c0.theta_deg, c0.CT, ":", color=col[nb], lw=1.2)
    a.errorbar(s.theta_deg, s.CT_exp, yerr=2 * s.uCT_exp, fmt="o", color=col[nb], ms=5, capsize=2,
               label=fr"$N_b={nb}$, $\sigma={s.sigma.iloc[0]:.4f}$")
a.plot([], [], "k-", label="BEMT + tip loss"); a.plot([], [], "k:", label="BEMT, no tip loss")
a.set_xlabel(r"blade pitch $\theta$ (deg)"); a.set_ylabel(r"$C_T$")
a.set_title("(a) thrust vs pitch"); a.grid(alpha=.3); a.legend(fontsize=8)

# (b) C_P vs C_T
a = ax[0, 1]
ct = np.linspace(0, 0.0105, 200)
for nb, s in P.groupby("Nb"):
    c = C[(C.Nb == nb) & (C.model == "BEMT_tiploss")]
    a.plot(c.CT, c.CP, "-", color=col[nb], lw=1.5)
    a.plot(ct, 1.15 * ct ** 1.5 / np.sqrt(2) + s.sigma.iloc[0] * 0.0113 / 8, "--", color=col[nb], lw=1)
    a.errorbar(s.CT_exp, s.CP_exp, xerr=0.01 * s.CT_exp, yerr=2 * s.uCP_exp, fmt="o", color=col[nb], ms=5,
               capsize=2, label=fr"$N_b={nb}$")
a.plot([], [], "k-", label="BEMT + tip loss"); a.plot([], [], "k--", label=r"mod. momentum theory, $\kappa=1.15$")
a.set_xlabel(r"$C_T$"); a.set_ylabel(r"$C_P$"); a.set_title("(b) power vs thrust")
a.grid(alpha=.3); a.legend(fontsize=8)

# (c) figure of merit vs C_T
a = ax[1, 0]
for nb, s in P.groupby("Nb"):
    c = C[(C.Nb == nb) & (C.model == "BEMT_tiploss") & (C.CT > 0)]
    a.plot(c.CT, c.CT ** 1.5 / (np.sqrt(2) * c.CP), "-", color=col[nb], lw=1.5)
    q = s[s.CT_exp > 0]
    a.plot(q.CT_exp, q.FM_exp, "o", color=col[nb], ms=5, label=fr"$N_b={nb}$")
a.set_xlabel(r"$C_T$"); a.set_ylabel("figure of merit"); a.set_title("(c) figure of merit (lines: BEMT + tip loss)")
a.set_ylim(0, 0.8); a.grid(alpha=.3); a.legend(fontsize=8)

# (d) error vs pitch
a = ax[1, 1]
for nb, s in P.groupby("Nb"):
    q = s[s.theta_deg >= 2]
    a.plot(q.theta_deg, 100 * (q.CT_BEMT_tiploss / q.CT_exp - 1), "o-", color=col[nb], ms=5, label=fr"$C_T$, $N_b={nb}$")
    a.plot(q.theta_deg, 100 * (q.CPatCT_BEMT_tiploss / q.CP_exp - 1), "s--", color=col[nb], ms=4, mfc="none")
a.plot([], [], "ks--", mfc="none", label=r"$C_P$ at measured $C_T$")
a.axhspan(-2, 2, color="0.85", zorder=0, label=r"$\pm$2% (about 2$\times$ test accuracy)")
a.axhline(0, color="k", lw=.8)
a.set_xlabel(r"blade pitch $\theta$ (deg)"); a.set_ylabel("model / test - 1 (%)")
a.set_title("(d) BEMT + tip loss error"); a.grid(alpha=.3); a.legend(fontsize=7, ncol=2)

fig.suptitle("Validation against Knight & Hefner (1937, NACA TN-626): untwisted NACA 0015 rotors, R = 0.762 m")
fig.savefig(D / "knight_hefner_validation.png", dpi=200)
fig.savefig(D / "knight_hefner_validation.pdf")
print("saved", D / "knight_hefner_validation.png")
