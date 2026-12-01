"""Draw the verification plots from the CSV files written by verify_all.m."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

D = Path(__file__).resolve().parents[1] / "results" / "verification"
g = pd.read_csv(D / "grid_convergence.csv")
lam = pd.read_csv(D / "inflow_linear_twist.csv")
tl = pd.read_csv(D / "tip_loss_factor.csv")

fig, ax = plt.subplots(1, 3, figsize=(14, 4.3), constrained_layout=True)
a = ax[0]
a.loglog(g.N, g.relerr_CT, "o-", label="$C_T$")
a.loglog(g.N, g.relerr_CP, "s-", label="$C_P$")
a.loglog(g.N, g.relerr_CT[0] * (g.N / g.N[0]) ** -2.0, "k--", lw=1, label="slope $-2$")
a.set_xlabel("number of blade elements $N$"); a.set_ylabel("relative error vs exact")
a.set_title("V4: grid convergence (linear twist)"); a.grid(alpha=.3, which="both"); a.legend()

a = ax[1]
r = np.linspace(0, 1, 400)
sig, a0, th0, tw = 0.08, 2 * np.pi, 0.20, -0.14
a.plot(r, sig * a0 / 16 * (np.sqrt(1 + 32 * (th0 + tw * r) * r / (sig * a0)) - 1), "k-", label="exact")
a.plot(lam.r, lam.lambda_code, "o", ms=5, label="code, $N=20$")
a.set_xlabel("$r = y/R$"); a.set_ylabel(r"inflow ratio $\lambda$")
a.set_title("V4: inflow, code vs exact"); a.grid(alpha=.3); a.legend(loc="upper left")

a = ax[2]
for nb, s in tl.groupby("Nb"):
    a.plot(s.r, s.F, lw=1.5, label=f"$N_b = {nb}$")
a.set_ylim(0, 1.05); a.set_xlabel("$r = y/R$"); a.set_ylabel("Prandtl tip loss factor $F$")
a.set_title("V5/V6: tip loss factor"); a.grid(alpha=.3); a.legend(loc="lower left")

fig.savefig(D / "verification.png", dpi=200)
fig.savefig(D / "verification.pdf")
print("saved", D / "verification.png")
