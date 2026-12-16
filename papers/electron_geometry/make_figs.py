#!/usr/bin/env python3
"""Three figures for the electron paper."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 10, "axes.linewidth": 0.8,
                     "xtick.direction": "in", "ytick.direction": "in"})
OUT = "_staging/paper/figs/"

# ---------------- Figure 1: mass circle ----------------
b = np.sqrt(2)
d0 = 2/9
th0 = 2*np.pi/3 + d0
th = np.linspace(0, 2*np.pi, 1200)
fig, ax = plt.subplots(figsize=(5.2, 4.0))
for n in range(3):
    ax.plot(np.degrees(th), 1 + b*np.cos(th + 2*np.pi*n/3),
            lw=1.0, color="C%d" % n, alpha=0.55,
            label=r"$\sqrt{m_%d}/A$" % (n+1))
th_star = np.degrees(th0)
for n in range(3):
    y = 1 + b*np.cos(th0 + 2*np.pi*n/3)
    ax.plot(th_star + 120*n, y, "o", ms=6, color="C%d" % n,
            markeredgecolor="k", markeredgewidth=0.6)
ax.axvline(th_star, ls=":", color="k", lw=0.8)
ax.text(th_star+3, 2.25, r"$\theta_0=2\pi/3+2/9$", fontsize=9)
ax.set_xlabel(r"$\theta$ (deg)")
ax.set_ylabel(r"$\sqrt{m_n}/A$")
ax.set_xlim(0, 360)
ax.legend(frameon=False, fontsize=8, loc="lower right")
ax.set_title("Fig. 1  Three-generation mass law", fontsize=10)
fig.tight_layout(); fig.savefig(OUT+"fig1_mass_circle.png", dpi=200); plt.close(fig)

# ---------------- Figure 2: one offset, two observables ----------------
def alpha_inv(dd):
    k = 2*np.cos(np.pi/12 - dd)
    def S(tM, tC):
        tI = np.pi/2 - tM - tC
        return (1/np.sin(tM)**2 + 1/np.sin(tC)**2 + 1/np.sin(tI)**2
                + 1/(np.sin(tM)*np.sin(tC)) + 1/(np.sin(tM)*np.sin(tI))
                + 1/(np.sin(tC)*np.sin(tI)))
    from scipy.optimize import brentq
    def f(tM):
        disc = k*k*tM*tM + 4*k*tM*(np.pi/2 - tM)
        tC = (-k*tM + np.sqrt(disc))/2
        return S(tM, tC) - 137
    tM = brentq(f, 0.8, 1.15)
    disc = k*k*tM*tM + 4*k*tM*(np.pi/2 - tM)
    tC = (-k*tM + np.sqrt(disc))/2
    return S(tM, tC + 1/57624)
def ratios(dd):
    t = 2*np.pi/3 + dd
    m = [(1 + b*np.cos(t + 2*np.pi*n/3))**2 for n in range(3)]
    return m[1]/m[0]
dd = np.linspace(2/9 - 2e-3, 2/9 + 2e-3, 41)
ai = np.array([alpha_inv(x) for x in dd])
rm = np.array([ratios(x) for x in dd])
dev_a = ai/137.035999084 - 1
dev_m = rm/206.7682830 - 1
fig, ax = plt.subplots(figsize=(5.4, 4.0))
ax.plot((dd-2/9)*1e3, dev_a*1e3, "C0-", lw=1.6, label=r"$\alpha^{-1}$ deviation")
ax.plot((dd-2/9)*1e3, dev_m*1e3, "C1--", lw=1.6, label=r"$m_\mu/m_e$ deviation")
ax.axhline(0, color="k", lw=0.8)
ax.axvline(0, ls=":", color="k", lw=0.8)
ax.set_xlabel(r"$\delta_0 - 2/9$  $(10^{-3}\,{\rm rad})$")
ax.set_ylabel(r"relative deviation from experiment  $(10^{-3})$")
ax.legend(frameon=False, fontsize=9)
ax.set_title(r"Fig. 2  Both deviations vanish at $\delta_0=2/9$", fontsize=10)
ax.ticklabel_format(useOffset=False)
fig.tight_layout(); fig.savefig(OUT+"fig2_one_offset.png", dpi=200); plt.close(fig)

# ---------------- Figure 3: a_e ----------------
fig, ax = plt.subplots(figsize=(5.2, 3.4))
vals = [1.1625144e-3, 1.1596522e-3, 1.1625144e-3*(1-0.00152)]
lbl = [r"geometric", r"experiment", r"geom. + QED $2$nd order"]
ax.bar(range(3), [v*1e3 for v in vals], width=0.55,
       color=["C0", "C3", "C0"], edgecolor="k", linewidth=0.6)
ax.set_xticks(range(3)); ax.set_xticklabels(lbl, fontsize=8)
ax.set_ylabel(r"$a_e$  $(10^{-3})$")
ax.set_ylim(1.155, 1.166)
for i, v in enumerate(vals):
    ax.text(i, v*1e3+0.0003, f"{v*1e3:.6f}", ha="center", fontsize=8)
ax.set_title(r"Fig. 3  $a_e$: geometric value vs experiment", fontsize=10)
fig.tight_layout(); fig.savefig(OUT+"fig3_ae.png", dpi=200); plt.close(fig)
print("figures written")
