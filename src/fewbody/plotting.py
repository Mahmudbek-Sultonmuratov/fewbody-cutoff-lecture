"""Plot style (readable on a projector) and the lecture's larger figures."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

LAMBDA_COLORS = {4.0: "tab:purple", 6.0: "tab:red", 8.0: "tab:green", 10.0: "tab:blue",
                 20.0: "tab:orange"}


def setup_style() -> None:
    """Large fonts (>= 14 pt) and a consistent figure size for projector readability."""
    plt.rcParams.update({
        "font.size": 14, "axes.titlesize": 16, "axes.labelsize": 16,
        "xtick.labelsize": 14, "ytick.labelsize": 14, "legend.fontsize": 14,
        "figure.figsize": (8, 5), "figure.dpi": 110, "lines.linewidth": 2.2,
        "axes.grid": True, "grid.alpha": 0.3,
    })


def plot_potentials_and_wavefunctions(r: np.ndarray, potentials: dict[float, np.ndarray],
                                      wavefunctions: dict[float, np.ndarray],
                                      r_max: float = 30.0) -> plt.Figure:
    """Left axis: potentials V(r) (dashed); right axis: dimer wave functions u(r) (solid)."""
    fig, ax_v = plt.subplots(figsize=(12, 7))
    ax_u = ax_v.twinx()
    mask = r <= r_max
    for lam, V in potentials.items():
        color = LAMBDA_COLORS.get(lam, None)
        ax_v.plot(r[mask], V[mask], "--", color=color, label=f"V(r), λ = {lam:g} fm⁻²")
        ax_u.plot(r[mask], wavefunctions[lam][mask], "-", color=color, alpha=0.8,
                  label=f"u(r), λ = {lam:g} fm⁻²")
    ax_v.set_xscale("symlog", linthresh=1.0)
    ax_v.set_xlabel("r (fm)   [linear below 1 fm, logarithmic above]")
    ax_v.set_ylabel("potential V(r) (MeV)")
    ax_u.set_ylabel("dimer wave function u(r) (fm$^{-1/2}$)")
    ax_u.grid(False)
    ax_v.set_title("Very different potentials, almost the same dimer")
    lines = ax_v.get_legend_handles_labels()[0] + ax_u.get_legend_handles_labels()[0]
    labels = ax_v.get_legend_handles_labels()[1] + ax_u.get_legend_handles_labels()[1]
    ax_v.legend(lines, labels, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=4, fontsize=14)
    fig.tight_layout()
    return fig


def plot_threshold_sketch() -> plt.Figure:
    """Schematic 4-body thresholds versus zeta1 = B3/B2 (after the paper's Fig. 3).

    Energies in units of B2: dimer-dimer threshold at -2 B2, trimer-atom at -zeta1 B2,
    dimer-atom-atom at -B2. Where two lines cross, two scattering channels open at the
    same energy: there the scattering lengths a22 and a31 can diverge.
    """
    zeta = np.linspace(1.0, 4.0, 200)
    fig, ax = plt.subplots()
    ax.plot(zeta, -2.0 * np.ones_like(zeta), label="dimer + dimer (dd): −2 B₂")
    ax.plot(zeta, -zeta, label="trimer + atom (ta): −ζ₁ B₂")
    ax.plot(zeta, -1.0 * np.ones_like(zeta), label="dimer + atom + atom: −B₂")
    for z_crit in (1.0, 2.0):
        ax.axvline(z_crit, color="gray", ls=":", lw=1.5)
    ax.set_xlabel("ζ₁ = B₃⁽¹⁾ / B₂  (dimensionless)")
    ax.set_ylabel("threshold energy (units of B₂)")
    ax.set_title("4-body thresholds — schematic, after Fig. 3 of the paper")
    ax.legend(loc="lower left")
    fig.tight_layout()
    return fig


def plot_table2(df: pd.DataFrame, critical_bands: tuple[tuple[float, float], ...] =
                ((0.9, 1.35), (1.85, 2.15))) -> plt.Figure:
    """Two panels: a22 and a31 against zeta1, one marker per cutoff, with the paper's error bars.

    Points are shifted slightly sideways per cutoff so the error bars do not overlap.
    Shaded bands mark the regions near the threshold crossings (zeta1 ~ 1 and ~ 2).
    """
    fig, axes = plt.subplots(1, 2, figsize=(15, 6))
    markers = {6: "o", 8: "s", 10: "^"}
    offsets = {6: -0.04, 8: 0.0, 10: 0.04}
    for ax, col, name in zip(axes, ("a22", "a31"), ("dimer-dimer $a_{22}$", "trimer-atom $a_{31}$")):
        for lo, hi in critical_bands:
            ax.axvspan(lo, hi, color="gold", alpha=0.25)
        for lam, sub in df.groupby("lambda_fm2"):
            ax.errorbar(sub["zeta1"] + offsets[lam], sub[f"{col}_fm"], yerr=sub[f"{col}_err_fm"],
                        fmt=markers[lam], color=LAMBDA_COLORS[float(lam)], capsize=4, ms=7,
                        ls="none", label=f"λ = {lam} fm⁻²")
        ax.axhline(0, color="black", lw=0.8)
        ax.set_xscale("log")
        ax.set_xticks([1.2, 1.5, 2, 3, 4, 6, 9], labels=["1.2", "1.5", "2", "3", "4", "6", "9"])
        ax.set_xlabel("ζ₁ = B₃⁽¹⁾ / B₂  (dimensionless)")
        ax.set_ylabel(f"{name} (fm)")
        ax.set_title(f"Paper Table II: {name}")
        ax.legend(loc="best", fontsize=14)
    lowest = (df["a31_fm"] - df["a31_err_fm"]).min()          # show every error bar in full
    axes[1].set_ylim(lowest - 3, 15)
    fig.tight_layout()
    return fig
