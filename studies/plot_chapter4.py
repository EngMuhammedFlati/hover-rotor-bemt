"""Plots for the chapter 4 redo, from the CSV files of chapter4_redo.m."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

D = Path(__file__).resolve().parents[1] / "results" / "chapter4"
A = pd.read_csv(D / "A_momentum.csv")
S = pd.read_csv(D / "B_bemt_sweeps.csv")
C = pd.read_csv(D / "C_design_points.csv")
S["below_stall"] = S.below_stall.astype(bool)
C["below_stall"] = C.below_stall.astype(bool)
cm = plt.get_cmap("viridis")


def save(fig, name):
    fig.savefig(D / f"{name}.png", dpi=200)
    fig.savefig(D / f"{name}.pdf")
    plt.close(fig)
    print("saved", D / f"{name}.png")


# ---- Figure 1: original vs realistic disk area -------------------------------------------------
g, rho = 9.80665, 1.225
T = 27500 * g
Aa = np.logspace(np.log10(5), np.log10(600), 300)
vi = np.sqrt(T / (2 * rho * Aa))
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4), constrained_layout=True)
for a, y, lab in ((ax[0], vi, "induced velocity $v_i$ (m/s)"), (ax[1], T * vi / 1e6, "ideal power $P_i = T v_i$ (MW)")):
    a.loglog(Aa, y, "k-")
    a.axvspan(np.pi * 1.5**2, np.pi * 3**2, color="#d62728", alpha=.18, label="original project: $R$ = 1.5-3 m")
    a.axvspan(np.pi * 9**2, np.pi * 12**2, color="#2ca02c", alpha=.25, label="this study: $R$ = 9-12 m")
    a.set_xlabel("disk area $A$ (m$^2$)"); a.set_ylabel(lab); a.grid(alpha=.3, which="both")
from matplotlib.ticker import ScalarFormatter
for a in ax:
    for axis in (a.xaxis, a.yaxis):
        axis.set_major_formatter(ScalarFormatter()); axis.set_minor_formatter(ScalarFormatter())
        axis.get_minor_formatter().set_scientific(False)
ax[0].yaxis.set_minor_formatter(plt.NullFormatter()); ax[1].yaxis.set_minor_formatter(plt.NullFormatter())
ax[0].set_yticks([15, 20, 30, 40, 60, 100, 150]); ax[1].set_yticks([4, 6, 10, 20, 30, 40])
for a in ax:
    a.xaxis.set_minor_formatter(plt.NullFormatter()); a.set_xticks([5, 10, 20, 50, 100, 200, 500])
ax[0].legend(); ax[0].set_title("(a) induced velocity, 27,500 kg, sea level")
ax[1].set_title("(b) ideal power, 27,500 kg, sea level")
save(fig, "fig1_original_vs_realistic_area")

# ---- Figure 2: momentum theory with realistic radius ------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4), constrained_layout=True)
hs = sorted(A.h_m.unique()); ms = sorted(A.mass_kg.unique())
for i, h in enumerate(hs):
    s = A[(A.h_m == h) & (A.mass_kg == 27000)]
    ax[0].plot(s.R_m, s.vi_ms, color=cm(i / 4), label=f"{h / 1000:.0f} km")
    ax[1].plot(s.R_m, s.Pideal_MW, color=cm(i / 4), label=f"{h / 1000:.0f} km")
for i, m in enumerate(ms):
    s = A[(A.h_m == 0) & (A.mass_kg == m)]
    ax[2].plot(s.DL_Nm2, s.PLideal_NW, color=cm(i / 4), label=f"{m / 1000:.0f} t, sea level")
s = A[(A.h_m == 4000) & (A.mass_kg == 27000)]
ax[2].plot(s.DL_Nm2, s.PLideal_NW, "k--", label="27 t, 4 km")
ax[0].set(xlabel="rotor radius $R$ (m)", ylabel="induced velocity $v_i$ (m/s)", title="(a) $v_i$ vs radius, 27,000 kg")
ax[1].set(xlabel="rotor radius $R$ (m)", ylabel="ideal power (MW)", title="(b) ideal power vs radius, 27,000 kg")
ax[2].set(xlabel="disk loading $T/A$ (N/m$^2$)", ylabel="ideal power loading $T/P_i$ (N/W)",
          title="(c) power loading vs disk loading")
for a in ax:
    a.grid(alpha=.3); a.legend(fontsize=8)
save(fig, "fig2_momentum_theory")


# ---- Figures 3-4: BEMT sweeps ------------------------------------------------------------------
def sweep_fig(key, unit, name, title):
    s0 = S[S.sweep == key]
    vals = sorted(s0.value.unique())
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4), constrained_layout=True)
    for i, v in enumerate(vals):
        s = s0[s0.value == v]
        ok, bad = s[s.below_stall], s[~s.below_stall]
        lab = f"{key} = {v:g}{unit} ($\\sigma$ = {s.sigma.iloc[0]:.3f})"
        c = cm(i / max(len(vals) - 1, 1))
        ax[0].plot(ok.theta75_deg, ok.CT, color=c, label=lab)
        ax[1].plot(ok.CT, ok.CP, color=c, label=lab)
        ax[2].plot(ok.CT, ok.FM, color=c, label=lab)
        if len(bad):
            ax[0].plot(bad.theta75_deg, bad.CT, ":", color=c)
            ax[2].plot(bad.CT, bad.FM, ":", color=c)
    ax[0].set(xlabel=r"collective pitch $\theta_{0.75}$ (deg)", ylabel="$C_T$", title="(a) thrust vs pitch")
    ax[1].set(xlabel="$C_T$", ylabel="$C_P$", title="(b) power vs thrust")
    ax[2].set(xlabel="$C_T$", ylabel="figure of merit", title="(c) figure of merit", ylim=(0, 0.9))
    for a in ax:
        a.grid(alpha=.3)
    ax[0].legend(fontsize=7)
    fig.suptitle(title + r" (dotted: blade angle of attack above 14$^\circ$, stall likely)")
    save(fig, name)


sweep_fig("Nb", "", "fig3_bemt_blade_number", "BEMT: effect of the number of blades (c = 0.85 m, R = 11 m)")
sweep_fig("c", " m", "fig4_bemt_chord", "BEMT: effect of the chord (5 blades, R = 11 m)")

# ---- Figure 5: hover design points -------------------------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4), constrained_layout=True)
for i, h in enumerate(sorted(C.h_m.unique())):
    s = C[(C.h_m == h) & (C.mass_kg == 27500)]
    c = cm(i / 4)
    ax[0].plot(s.R_m, s.P_MW, "o-", color=c, label=f"{h / 1000:.0f} km")
    ax[0].plot(s.R_m, s.Pideal_MW, "--", color=c, lw=1)
    ax[0].fill_between(s.R_m, s.P_MW, s.P_MW * 1.08, color=c, alpha=.15)
    ax[1].plot(s.R_m, s.theta75_deg, "o-", color=c, label=f"{h / 1000:.0f} km")
    ax[2].plot(s.R_m, 6 * s.CT_over_sigma, "o-", color=c, label=f"{h / 1000:.0f} km")
ax[0].plot([], [], "k--", lw=1, label="ideal (momentum theory)")
ax[0].fill_between([], [], [], color="0.6", alpha=.3, label="+8 %: power under-prediction found in validation")
ax[0].set(xlabel="rotor radius $R$ (m)", ylabel="hover power (MW)", title="(a) power to hover 27,500 kg (BEMT)")
ax[1].set(xlabel="rotor radius $R$ (m)", ylabel=r"collective $\theta_{0.75}$ (deg)", title="(b) collective pitch needed")
ax[2].set(xlabel="rotor radius $R$ (m)", ylabel=r"mean lift coefficient $\bar C_l = 6 C_T/\sigma$",
          title="(c) blade loading (5 blades, c = 0.85 m)")
for a in ax:
    a.grid(alpha=.3); a.legend(fontsize=7)
save(fig, "fig5_hover_design_points")
