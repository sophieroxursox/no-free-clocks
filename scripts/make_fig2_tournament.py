"""Generate Figure 2 (fig_tournament.pdf) for 'No Free Clock'.

Plots:
  (a) Head-to-head fractional timing jitter δt/T vs. integration time T comparing
      defect-broadened 229Th:CaF2, a squeezed 27Al+ ion clock (Sorci et al., 2026),
      and a GQuEST-scale homodyne floor (illustrative 10 kW) against sqrt(2 t_P / T).
  (b) Cancellation #2: linear defect broadening (Δν ∝ n; Radkevich et al., Dec 2026)
      cancels doping concentration n in σ_y(1 s).
"""

import numpy as np
import matplotlib.pyplot as plt

# Editable parameters
DOPING_CM3 = 1e18
LINEWIDTH_HZ = 20e3       # Try 9.4 Hz to intersect the holographic floor
GQUEST_L_M = 7.0
GQUEST_P_W = 10e3         # Illustrative circulating power (W)
ION_SQUEEZE_DB = 20.0
OUTPUT_FILE = "fig_tournament.pdf"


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

    t_P = np.sqrt(hbar * G / c**5)
    m_P = np.sqrt(hbar * c / G)

    # 229Th:CaF2 speck properties
    rho_CaF2 = 3180.0
    omega_Th = 2 * np.pi * 2.0204e15
    n0 = DOPING_CM3 * 1e6
    m_star = m_P / 2.0
    N_Th = (n0 / rho_CaF2) * m_star
    tau_coh_Th = 1.0 / (2 * np.pi * LINEWIDTH_HZ)

    # Single trapped 27Al+ optical ion clock (5 MHz trap)
    m_ion = 27 * 1.6605e-27
    omega_trap = 2 * np.pi * 5e6
    vSODS = (hbar * omega_trap) / (4 * m_ion * c**2)
    sqSODS = vSODS * 10**(ION_SQUEEZE_DB / 10.0)

    # GQuEST-scale light interferometer (1550 nm)
    E_gam = hbar * 2 * np.pi * c / 1550e-9
    S_h_shot_ASD = (1550e-9 / (4 * np.pi * GQUEST_L_M)) * np.sqrt(E_gam / GQUEST_P_W)
    df_GQuEST = c / (2 * GQUEST_L_M)

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.35))
    T = np.logspace(-8, 4, 500)

    # Panel (a): Contender scoreboard
    ax = axes[0]
    ax.loglog(T, np.sqrt(2 * t_P / T), color="#6e2373", lw=2.4,
              label=r"Holographic floor $\sqrt{2t_P/T}$ [spec.]")
    ax.loglog(T, 1.0 / (omega_Th * np.sqrt(N_Th * tau_coh_Th * T)), color="#e07b00", lw=2.2,
              label=rf"$^{{229}}$Th speck ($\Delta\nu = {LINEWIDTH_HZ / 1e3:g}$ kHz)")
    ax.loglog(T, np.maximum(1.0 / (omega_Th * np.sqrt(N_Th * T)),
                            np.sqrt(hbar / (m_star * c**2 * T))),
              color="#d4a017", ls="--", lw=1.7, label=r"$^{229}$Th speck (zero-defect)")
    ax.loglog(T, 3e-12 / np.sqrt(T), color="#b22222", ls=":", lw=1.9,
              label=r"Oct 2026 $^{229}$Th ($\sim 3\times 10^{-12}/\sqrt{T}$)")
    ax.loglog(T, np.sqrt(hbar / (m_ion * c**2 * T)), color="#1f5aa6", ls="-.", lw=1.7,
              label=r"$^{27}$Al$^{+}$ ion COM fuzz ($m \ll m_P$)")
    ax.axhline(sqSODS, color="#0099aa", ls="--", lw=1.6,
               label=rf"Ion sqSODS target ({ION_SQUEEZE_DB:g} dB)")
    ax.loglog(T, S_h_shot_ASD / np.sqrt(2 * T), color="#1c6e3d", lw=2.0,
              label=rf"GQuEST homodyne ({GQUEST_P_W / 1e3:g} kW model)")
    ax.scatter([1.0 / df_GQuEST], [np.sqrt(2 * t_P * df_GQuEST)], s=65,
               color="#6e2373", zorder=8)
    ax.annotate(rf"$f_c \approx {df_GQuEST / 1e6:.0f}$ MHz",
                xy=(1 / df_GQuEST, np.sqrt(2 * t_P * df_GQuEST)),
                xytext=(1.8e-7, 2e-17), fontsize=7.6, color="#6e2373",
                arrowprops=dict(arrowstyle="->", color="#6e2373", lw=0.8))
    ax.set_ylim(1e-26, 1e-7)
    ax.set_title(r"(a) Contender Scoreboard: $\delta t/T$ vs.\ Time $T$")
    ax.set_xlabel(r"Measurement / round-trip time $T$ (s)")
    ax.set_ylabel(r"Fractional timing jitter $\delta t / T$")
    ax.grid(True, which="both", alpha=0.2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=2, frameon=True)

    # Panel (b): Doping cancellation proof
    ax2 = axes[1]
    n_cm3 = np.logspace(16, 22, 200)
    n_m3 = n_cm3 * 1e6
    N_grid = (n_m3 / rho_CaF2) * m_star
    alpha = LINEWIDTH_HZ / n0
    tau_grid = 1.0 / (2 * np.pi * alpha * n_m3)
    ax2.loglog(n_cm3, 1.0 / (omega_Th * np.sqrt(N_grid * 1.0)),
               color="#d4a017", ls="--", lw=2.2, label=r"Fixed $\tau_{\mathrm{coh}} = 1$ s (ignores defects)")
    ax2.loglog(n_cm3, 1.0 / (omega_Th * np.sqrt(N_grid * tau_grid * 1.0)),
               color="#e07b00", lw=2.6, label=r"Real $\Delta\nu \propto n$ scaling (flat!)")
    ax2.axhline(np.sqrt(2 * t_P), color="#6e2373", lw=2.1,
                label=r"Holographic floor at 1 s: $\sqrt{2t_P}$")
    ax2.set_ylim(1e-25, 1e-18)
    ax2.set_title(r"(b) Cancellation \#2: Doping Dropouts ($T = 1$ s)")
    ax2.set_xlabel(r"$^{229}$Th doping concentration $n$ (cm$^{-3}$)")
    ax2.set_ylabel(r"Fractional precision $\sigma_y(1\,$s$)$")
    ax2.grid(True, which="both", alpha=0.2)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=1, frameon=True)

    plt.subplots_adjust(wspace=0.27, bottom=0.31)
    plt.savefig(OUTPUT_FILE, bbox_inches="tight")
    plt.close(fig)

    sig_1s = 1.0 / (omega_Th * np.sqrt(N_Th * tau_coh_Th))
    print(f"Saved {OUTPUT_FILE} | σ_y(1s)={sig_1s:.2e} | sqSODS={sqSODS:.2e} | homodyne ASD={S_h_shot_ASD:.2e}")


if __name__ == "__main__":
    main()
