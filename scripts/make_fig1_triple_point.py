"""Generate Figure 1 (fig_triple_point.pdf) for 'No Free Clock'.

Plots:
  (a) Watch-wall bounds vs. candidate spacetime-jitter floors at the idealized
      229Th:CaF2 triple point (m* ≈ 10.9 µg, L* ≈ 2,520 km).
  (b) Idealized zero-defect triple-point baseline L* vs. 229Th doping density n.
"""

import numpy as np
import matplotlib.pyplot as plt

# Editable parameters
DOPING_CM3 = 1e18
TUR_POWER_W = 1.0
TUR_TEMP_K = 300.0
OUTPUT_FILE = "fig_triple_point.pdf"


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

    # Fundamental constants (SI)
    hbar = 1.0545718e-34
    c = 2.99792458e8
    G = 6.67430e-11
    k_B = 1.380649e-23

    l_P = np.sqrt(hbar * G / c**3)
    t_P = np.sqrt(hbar * G / c**5)
    m_P = np.sqrt(hbar * c / G)

    # 229Th:CaF2 nuclear clock properties
    rho_CaF2 = 3180.0
    f_Th = 2.0204e15
    omega_Th = 2 * np.pi * f_Th

    n0 = DOPING_CM3 * 1e6
    eta0 = n0 / rho_CaF2
    m_star = m_P / 2.0
    T_star = c**2 / (omega_Th**2 * eta0 * hbar)
    L_star = c * T_star / 2.0
    dt_star = np.sqrt(2 * t_P * T_star)

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.35))

    # Panel (a): Watch walls vs. floor wall
    m = np.logspace(-26, 8, 700)
    frac_TUR = np.sqrt(2 * k_B * TUR_TEMP_K / (TUR_POWER_W * T_star)) * np.ones_like(m)
    frac_SW = np.sqrt(hbar / (m * c**2 * T_star))
    frac_SQL = np.where(
        eta0 * m >= 1.0,
        1.0 / (omega_Th * np.sqrt(np.maximum(eta0 * m, 1.0)) * T_star),
        np.nan,
    )
    frac_BH = (2 * G * m / c**2) / L_star
    frac_holo = np.sqrt(2 * t_P / T_star) * np.ones_like(m)
    frac_NvD = ((l_P**(2 / 3) * L_star**(1 / 3)) / L_star) * np.ones_like(m)

    ax = axes[0]
    ax.loglog(m, frac_TUR, color="#b22222", ls="--", lw=1.7,
              label=rf"Classical TUR ({TUR_POWER_W:g} W, {TUR_TEMP_K:g} K)")
    ax.loglog(m, frac_SW, color="#1f5aa6", lw=2.1,
              label=r"Salecker--Wigner COM ($\propto m^{-1/2}$)")
    ax.loglog(m, frac_SQL, color="#e07b00", lw=2.1, ls="-.",
              label=r"$^{229}$Th:CaF$_2$ SQL ($N\geq 1$, zero-defect)")
    ax.loglog(m, frac_BH, color="black", lw=1.8, ls=":",
              label=r"BH collapse ($2Gm/c^2$)")
    ax.loglog(m, frac_holo, color="#6e2373", lw=2.3,
              label=r"Holographic floor $\sqrt{\ell_P/L}$")
    ax.loglog(m, frac_NvD, color="#008080", lw=1.7, ls="--",
              label=r"Ng--van Dam $(\ell_P/L)^{2/3}$")
    ax.scatter([m_star], [dt_star / T_star], s=180, marker="*", color="gold",
               edgecolor="black", zorder=10,
               label=rf"Triple point (${m_star * 1e9:.1f}\,\mu$g)")
    ax.axvline(m_P, color="#6e2373", alpha=0.22, lw=1.3)
    ax.text(m_P * 1.4, 2e-7, r"$m_P \approx 22\,\mu$g", color="#6e2373",
            fontsize=8, rotation=90, va="top")
    ax.set_xlim(1e-26, 1e8)
    ax.set_ylim(1e-34, 1e-6)
    ax.set_title(rf"(a) Watch Walls vs.\ Floor Wall ($L_* \approx {L_star / 1e3:,.0f}$ km)")
    ax.set_xlabel(r"Clock mass $m$ (kg)")
    ax.set_ylabel(r"Fractional timing jitter $\delta t / T$")
    ax.grid(True, which="both", alpha=0.2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=2, frameon=True)

    # Panel (b): Ideal baseline L* vs. doping density
    ax2 = axes[1]
    n_grid = np.logspace(16, 22.5, 300)
    L_grid_km = (c / 2.0) * c**2 / (omega_Th**2 * ((n_grid * 1e6) / rho_CaF2) * hbar) / 1e3
    ax2.loglog(n_grid, L_grid_km, color="#1c6e3d", lw=2.4,
               label=r"Ideal triple-point $L_* \propto n^{-1}$")
    ax2.scatter([DOPING_CM3], [L_star / 1e3], s=170, marker="*", color="gold",
                edgecolor="black", zorder=10,
                label=rf"$10^{{18}}\,$cm$^{{-3}} \rightarrow {L_star / 1e3:,.0f}$ km")
    ax2.axhline(4.0, color="#1f5aa6", ls="--", alpha=0.65, label=r"LIGO arm (4 km)")
    ax2.axhline(2.5e6, color="#b22222", ls=":", alpha=0.75, label=r"LISA arm ($2.5\times 10^6$ km)")
    ax2.set_ylim(3e-2, 1e7)
    ax2.set_title(r"(b) Ideal Baseline $L_*$ vs.\ $^{229}$Th Doping")
    ax2.set_xlabel(r"$^{229}$Th doping concentration $n$ (cm$^{-3}$)")
    ax2.set_ylabel(r"Triple-point baseline $L_*$ (km)")
    ax2.grid(True, which="both", alpha=0.2)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=2, frameon=True)

    plt.subplots_adjust(wspace=0.27, bottom=0.29)
    plt.savefig(OUTPUT_FILE, bbox_inches="tight")
    plt.close(fig)

    print(f"Saved {OUTPUT_FILE} | m*={m_star*1e6:.2f} µg | L*={L_star/1e3:,.1f} km | δt*/T*={dt_star/T_star:.2e}")


if __name__ == "__main__":
    main()
