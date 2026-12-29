"""Generate Figure 3 (fig_entanglement.pdf) for 'No Free Clock'.

Plots Cancellation #3 (Huelga 1997 snapback) and the entanglement ladder
across isolated vacuum ensembles (τ_coh = 10 s, T = 1 s):
  (a) 87Sr optical lattice atoms
  (b) Isolated 229Th ions
"""

import numpy as np
import matplotlib.pyplot as plt

# Editable parameters
TAU_COH_S = 10.0
T_INT_S = 1.0
OUTPUT_FILE = "fig_entanglement.pdf"


def set_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.linewidth": 0.9,
    })


def main():
    set_style()

    hbar = 1.0545718e-34
    G = 6.67430e-11
    c = 2.99792458e8
    t_P = np.sqrt(hbar * G / c**5)

    omega_Sr = 2 * np.pi * 4.292e14
    omega_Th = 2 * np.pi * 2.0204e15
    holo = np.sqrt(2 * t_P / T_INT_S)
    N = np.logspace(0, 12.5, 400)

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.25), sharey=True)
    specs = [
        (axes[0], omega_Sr, rf"(a) $^{{87}}$Sr Optical Lattice ($\tau_{{\mathrm{{coh}}}} = {TAU_COH_S:g}$ s)", True),
        (axes[1], omega_Th, rf"(b) Isolated $^{{229}}$Th Ions ($\tau_{{\mathrm{{coh}}}} = {TAU_COH_S:g}$ s)", False),
    ]

    for ax, om, title, mark_jila in specs:
        N_SQL = 1.0 / (2 * t_P * om**2 * TAU_COH_S)
        N_Zeno = N_SQL**(2 / 3)
        N_GHZ = np.sqrt(N_SQL)

        sig_SQL = 1.0 / (om * np.sqrt(N * TAU_COH_S * T_INT_S))
        ax.loglog(N, sig_SQL, color="#1f5aa6", lw=2.2,
                  label=r"Unentangled SQL ($\propto N^{-1/2}$)")
        ax.loglog(N, np.sqrt(np.e) * sig_SQL, color="#b22222", lw=1.7, ls=":",
                  label=r"GHZ w/ Huelga loss ($\sqrt{e}\times$SQL)")
        ax.loglog(N, 1.0 / (om * (N**0.75) * np.sqrt(TAU_COH_S * T_INT_S)),
                  color="#e07b00", lw=2.2, ls="-.",
                  label=r"Non-Markovian / Zeno ($\propto N^{-3/4}$)")
        ax.loglog(N, 1.0 / (om * N * np.sqrt(TAU_COH_S * T_INT_S)),
                  color="#1c6e3d", lw=2.4,
                  label=r"Ideal / QEC GHZ ($\propto N^{-1}$)")
        ax.axhline(holo, color="#6e2373", lw=2.1, ls="--",
                   label=rf"Floor $\sqrt{{2t_P/T}} \approx {holo:.1e}$")
        ax.scatter([N_GHZ, N_Zeno, N_SQL], [holo, holo, holo], s=85,
                   color="gold", edgecolor="black", zorder=9)
        if mark_jila:
            ax.axvline(4e4, color="gray", ls="--", alpha=0.55)
            ax.text(5.2e4, 2.5e-15, "JILA\n(~40k)", fontsize=8, color="dimgray")
        ax.set_title(title)
        ax.set_xlabel(r"Number of atoms / ions $N$")
        ax.set_ylim(1e-26, 1e-14)
        ax.grid(True, which="both", alpha=0.2)

    axes[0].set_ylabel(rf"Fractional timing jitter $\sigma_y({T_INT_S:g}\,$s$)$")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.04),
               ncol=3, frameon=True)
    plt.subplots_adjust(wspace=0.10, bottom=0.24)
    plt.savefig(OUTPUT_FILE, bbox_inches="tight")
    plt.close(fig)

    print(f"Saved {OUTPUT_FILE}!")


if __name__ == "__main__":
    main()
