"""Generate Figure 5 (fig_cross_corr.pdf) for 'No Free Clock'.

Synthetic demonstration of the four-noise fingerprint matrix (L = 7 m,
f_c = c / (2L) ≈ 21.4 MHz, M = 6,000 segments) and idealized broadband
Dicke-radiometer integration time for SNR = 5 across Δf = 20 MHz.
(Figure 4 in the paper is the native TikZ diagram inside main.tex.)
"""

import numpy as np
import matplotlib.pyplot as plt

# Editable parameters
SEED = 2026
L_M = 7.0
N_SEGMENTS = 6000
TDI_LEAK = 0.0025         # 52 dB amplitude rejection
DF_BW_HZ = 20e6
SNR_TARGET = 5.0
OUTPUT_FILE = "fig_cross_corr.pdf"


def set_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.3,
        "axes.titlesize": 10.1,
        "axes.labelsize": 9.3,
        "legend.fontsize": 7.4,
        "xtick.labelsize": 8.3,
        "ytick.labelsize": 8.3,
        "axes.linewidth": 0.9,
    })


def cgauss(rng, shape, asd):
    """Complex Gaussian noise with E[|X|^2] = asd^2 (one-sided PSD convention)."""
    return (asd / np.sqrt(2.0)) * (
        rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
    )


def main():
    set_style()
    rng = np.random.default_rng(SEED)

    hbar = 1.0545718e-34
    G = 6.67430e-11
    c = 2.99792458e8
    t_P = np.sqrt(hbar * G / c**5)
    f_c = c / (2 * L_M)

    f = np.linspace(2e6, 55e6, 300)

    # Four noise components
    asd_white = 1.0e-21
    line_A = 4.0e-21 * np.exp(-0.5 * ((f - 28e6) / 0.45e6)**2)
    line_B = 4.0e-21 * np.exp(-0.5 * ((f - 35e6) / 0.45e6)**2)
    asd_cm = 1.0e-20 * (10e6 / f)**1.5
    asd_gw = 3.5e-22 * np.exp(-0.5 * ((f - 12e6) / 0.45e6)**2)
    asd_holo = np.sqrt(t_P) * np.exp(-0.5 * ((f - f_c) / 6.5e6)**2)

    nA = cgauss(rng, (N_SEGMENTS, len(f)), np.sqrt(asd_white**2 + line_A**2))
    nB = cgauss(rng, (N_SEGMENTS, len(f)), np.sqrt(asd_white**2 + line_B**2))
    cm = cgauss(rng, (N_SEGMENTS, len(f)), asd_cm)
    gw = cgauss(rng, (N_SEGMENTS, len(f)), asd_gw)

    hz_shared = cgauss(rng, (N_SEGMENTS, len(f)), asd_holo)
    hz_disA = cgauss(rng, (N_SEGMENTS, len(f)), asd_holo)
    hz_disB = cgauss(rng, (N_SEGMENTS, len(f)), asd_holo)

    PSD_A_raw = np.mean(np.abs(nA + cm + gw + hz_shared)**2, axis=0)
    A_tdi_s = nA + TDI_LEAK * cm + gw + hz_shared
    B_tdi_s = nB + TDI_LEAK * cm - gw + hz_shared
    A_tdi_d = nA + TDI_LEAK * cm + gw + hz_disA
    B_tdi_d = nB + TDI_LEAK * cm - gw + hz_disB

    CAB_shared = np.mean(np.real(A_tdi_s * np.conj(B_tdi_s)), axis=0)
    CAB_disjoint = np.mean(np.real(A_tdi_d * np.conj(B_tdi_d)), axis=0)
    scale, f_MHz = 1e44, f / 1e6

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.15))

    # Panel (a): Raw single-node A
    ax = axes[0]
    ax.semilogy(f_MHz, np.sqrt(PSD_A_raw), color="#444444", lw=1.3,
                label="Raw Node A (all 4 mixed)")
    ax.semilogy(f_MHz, asd_cm, color="#b22222", ls="--", lw=1.4,
                label="Common-mode $1/f$ drift")
    ax.semilogy(f_MHz, asd_holo, color="#6e2373", lw=2.2,
                label=r"Hidden holographic ($\sqrt{t_P}$)")
    ax.semilogy(f_MHz, asd_gw, color="#1f5aa6", lw=1.6,
                label="Classical GW tone (12 MHz)")
    ax.axvline(f_c / 1e6, color="#6e2373", ls=":", alpha=0.55)
    ax.set_ylim(5e-23, 3e-19)
    ax.set_title("(a) Single Node A (Before TDI)")
    ax.set_xlabel("Frequency (MHz)")
    ax.set_ylabel(r"Strain ASD $\sqrt{S_h(f)}$ (Hz$^{-1/2}$)")
    ax.grid(True, which="both", alpha=0.2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=1, frameon=True)

    # Panel (b): TDI cross-spectrum
    ax2 = axes[1]
    ax2.plot(f_MHz, CAB_shared * scale, color="#6e2373", lw=1.5,
             label=rf"Shared diamond ($d=0$, $M={N_SEGMENTS}$)")
    ax2.plot(f_MHz, CAB_disjoint * scale, color="#1c6e3d", lw=1.2, alpha=0.78,
             label=r"Disjoint control ($d \gg L$)")
    ax2.plot(f_MHz, (asd_holo**2) * scale, color="black", ls="--", lw=1.6,
             label=r"True holographic PSD ($t_P$ peak)")
    ax2.axhline(0, color="gray", lw=0.8)
    ax2.axvline(f_c / 1e6, color="#6e2373", ls=":", alpha=0.55)
    ax2.text(12.8, -14.2, "GW\n(−1 flip)", fontsize=7.2, color="#1f5aa6", ha="left")
    ax2.text(27.0, 9.0, "A-line\nvariance", fontsize=6.7, color="dimgray", ha="right")
    ax2.text(36.0, 9.0, "B-line\nvariance", fontsize=6.7, color="dimgray", ha="left")
    ax2.set_ylim(-16, 12.5)
    ax2.set_title(r"(b) Differential Cross-Spectrum $\mathrm{Re}[C_{AB}(f)]$")
    ax2.set_xlabel("Frequency (MHz)")
    ax2.set_ylabel(r"$\mathrm{Re}[C_{AB}]$ ($\times 10^{-44}$ Hz$^{-1}$)")
    ax2.grid(True, alpha=0.22)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=1, frameon=True)

    # Panel (c): Dicke radiometer integration time
    ax3 = axes[2]
    asd_loc = np.logspace(-21, -18, 250)
    T_req_s = SNR_TARGET**2 / (2.0 * DF_BW_HZ * (t_P / asd_loc**2)**2)
    ax3.loglog(asd_loc, T_req_s, color="#b22222", lw=2.3,
               label=rf"Homodyne SNR$={SNR_TARGET:g}$ (flat ${DF_BW_HZ / 1e6:g}$ MHz)")
    for val, name, col, dy in [
        (3.0e-20, "QUEST\n(~3 min)", "#1f5aa6", 0.16),
        (6.3e-20, "GQuEST 10 kW\n(~57 min)", "#1c6e3d", 4.0),
        (3.0e-19, "10× worse\n(~20 days)", "#e07b00", 0.11),
    ]:
        t_pt = SNR_TARGET**2 / (2.0 * DF_BW_HZ * (t_P / val**2)**2)
        ax3.scatter([val], [t_pt], s=65, color=col, edgecolor="black", zorder=8)
        ax3.text(val, t_pt * dy, name, fontsize=7.0, color=col, ha="center", va="center")
    ax3.axhline(60, color="gray", ls=":", alpha=0.6)
    ax3.text(1.15e-21, 95, "1 min", fontsize=7.2, color="dimgray")
    ax3.axhline(3600, color="gray", ls=":", alpha=0.6)
    ax3.text(1.15e-21, 5600, "1 hour", fontsize=7.2, color="dimgray")
    ax3.axhline(86400, color="gray", ls=":", alpha=0.6)
    ax3.text(1.15e-21, 1.35e5, "1 day", fontsize=7.2, color="dimgray")
    ax3.set_title(r"(c) Ideal Run Time ($T_{\mathrm{int}} \propto S_{\mathrm{loc}}^2$)")
    ax3.set_xlabel(r"Local noise ASD $\sqrt{S_{\mathrm{loc}}}$ (Hz$^{-1/2}$)")
    ax3.set_ylabel(r"Integration time $T_{\mathrm{int}}$ (s)")
    ax3.grid(True, which="both", alpha=0.2)
    ax3.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=1, frameon=True)

    plt.subplots_adjust(wspace=0.31, bottom=0.31)
    plt.savefig(OUTPUT_FILE, bbox_inches="tight")
    plt.close(fig)

    print(f"Saved {OUTPUT_FILE}!")


if __name__ == "__main__":
    main()
