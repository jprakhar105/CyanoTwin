"""Clean, publication-grade matplotlib plotting functions for CyanoTwin."""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ..core.pbr_diel import PBRSimulationResult


def plot_screening_pareto(ranked_df: pd.DataFrame, top_n_label: int = 5):
    """Plot Tier-1 combinatorial screening Pareto front and proteome crowding cliff.

    Renders a two-panel figure comparing specific growth rate vs. product flux
    (colored by TOPSIS score, highlighting diel-inviable glycogen KOs and the
    Pareto-optimal frontier) alongside mandatory overexpression burden vs. flux.

    Args:
        ranked_df: TOPSIS-ranked screening DataFrame from ``rank_screened_strains``.
        top_n_label: Maximum number of top-ranked strain designs to annotate.

    Returns:
        Matplotlib ``Figure`` object.
    """
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))

    # Left: Growth vs Specific Product Rate colored by TOPSIS score
    ax = axes[0]
    inviable = ranked_df[~ranked_df["diel_viable"]]
    viable = ranked_df[ranked_df["diel_viable"]]
    pareto = ranked_df[ranked_df["is_pareto"]]

    if len(inviable) > 0:
        ax.scatter(
            inviable["mu_h"],
            inviable["q_product_mg_gdw_h"],
            c="#cccccc",
            marker="x",
            s=30,
            alpha=0.65,
            label="Diel-inviable (e.g. ΔglgC KO)",
        )
    sc = ax.scatter(
        viable["mu_h"],
        viable["q_product_mg_gdw_h"],
        c=viable["topsis_score"],
        cmap="viridis",
        s=42,
        alpha=0.85,
        edgecolors="none",
        label="Diel-viable candidates",
    )
    if len(pareto) > 0:
        p_sorted = pareto.sort_values("mu_h")
        ax.plot(
            p_sorted["mu_h"],
            p_sorted["q_product_mg_gdw_h"],
            color="#d62728",
            lw=1.8,
            ls="--",
            marker="o",
            ms=6,
            mfc="none",
            label="Pareto-optimal front",
        )
    # Annotate top-ranked distinct candidates without overlapping labels
    placed = []
    for _, row in ranked_df.head(top_n_label * 3).iterrows():
        pt = (float(row["mu_h"]), float(row["q_product_mg_gdw_h"]))
        if any(abs(pt[0] - p[0]) < 0.0015 and abs(pt[1] - p[1]) < 0.8 for p in placed):
            continue
        placed.append(pt)
        ax.annotate(
            f"#{int(row['rank'])} {row['design_name']}",
            pt,
            xytext=(6, 4),
            textcoords="offset points",
            fontsize=8,
            fontweight="bold",
        )
        if len(placed) >= top_n_label:
            break
    fig.colorbar(sc, ax=ax, label="TOPSIS Multi-Objective Score")
    ax.set_xlabel("Specific Growth Rate $\\mu$ ($\\mathrm{h^{-1}}$)")
    ax.set_ylabel("Specific Product Flux $q_P$ ($\\mathrm{mg\\,gDW^{-1}\\,h^{-1}}$)")
    ax.set_title("Tier-1 Combinatorial Screen: Growth vs. Product Pareto Front")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8, loc="best")

    # Right: Proteome Burden vs Specific Product Flux (shows the mechanistic crowding cliff!)
    ax2 = axes[1]
    sc2 = ax2.scatter(
        ranked_df["oe_burden_frac"] * 100.0,
        ranked_df["q_product_mg_gdw_h"],
        c=ranked_df["genetic_stability"],
        cmap="plasma",
        s=40,
        alpha=0.85,
    )
    fig.colorbar(sc2, ax=ax2, label="Genetic Stability Score")
    ax2.set_xlabel("Mandatory OE Proteome Burden (% of $P_{met}$)")
    ax2.set_ylabel("Specific Product Flux $q_P$ ($\\mathrm{mg\\,gDW^{-1}\\,h^{-1}}$)")
    ax2.set_title("Mechanistic Proteome Crowding & Genetic Stability Trade-Off")
    ax2.grid(True, alpha=0.25)

    plt.tight_layout()
    return fig


def plot_proteome_breakdown(proteome_dicts: Dict[str, Dict[str, float]], p_met: float):
    """Plot stacked pathway proteome mass allocations across candidate strains.

    Visualizes how active catalytic protein mass (``MW / k_cat``) and mandatory
    synthetic overexpression overhead consume the finite metabolic proteome
    budget ``P_met``.

    Args:
        proteome_dicts: Mapping from strain display name to pathway mass breakdown
            dictionaries (g protein / gDW_s).
        p_met: Total metabolic proteome budget (g protein / gDW_s).

    Returns:
        Matplotlib ``Figure`` object.
    """
    groups = ["photosynthesis", "carbon_fixation", "mep_pathway", "product_pathway", "storage", "central", "background", "oe_overhead"]
    colors = {
        "photosynthesis": "#2ca02c",
        "carbon_fixation": "#1f77b4",
        "mep_pathway": "#ff7f0e",
        "product_pathway": "#d62728",
        "storage": "#9467bd",
        "central": "#8c564b",
        "background": "#7f7f7f",
        "oe_overhead": "#e377c2",
    }
    names = list(proteome_dicts.keys())
    x = np.arange(len(names))
    fig, ax = plt.subplots(figsize=(10, 4.8))
    bottom = np.zeros(len(names))

    for g in groups:
        vals = np.array([proteome_dicts[n].get(g, 0.0) / p_met * 100.0 for n in names])
        if np.any(vals > 0.1):
            ax.bar(x, vals, bottom=bottom, label=g.replace("_", " ").title(), color=colors.get(g, "#aaaaaa"), width=0.55)
            bottom += vals

    ax.axhline(100.0, color="black", ls="--", lw=1.2, label="Metabolic Proteome Ceiling (100% $P_{met}$)")
    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=20, ha="right")
    ax.set_ylabel("Allocated Proteome (% of $P_{met}$)")
    ax.set_title("Enzyme Mass Allocation Breakdown Across Strain Designs (MW / $k_{cat}$)")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8.5)
    ax.grid(True, axis="y", alpha=0.25)
    plt.tight_layout()
    return fig


def plot_diel_lifecycle_trajectories(
    sims: Sequence[PBRSimulationResult],
    title: str = "Coupled Diel Lifecycle & 3-Phase Photobioreactor Dynamics",
):
    """Render a 6-panel diagnostic plot of coupled diel PBR lifecycle dynamics.

    Displays total/structural biomass with bleed events, diurnal glycogen battery
    charging/discharging, cumulative harvested product, culture vitality and
    genetic stability decay, dissolved oxygen photorespiration driver, and
    headspace flammability margin (% LEL).

    Args:
        sims: One or more completed ``PBRSimulationResult`` trajectories to overlay.
        title: Overall figure suptitle.

    Returns:
        Matplotlib ``Figure`` object.
    """
    fig, axes = plt.subplots(3, 2, figsize=(14, 11), sharex=True)
    palette = plt.cm.tab10(np.linspace(0, 0.9, max(len(sims), 2)))

    for idx, sim in enumerate(sims):
        df = sim.trajectory
        c = palette[idx]
        lbl = f"{sim.design_name}"

        # 1. Total & Structural Biomass (lifecycle phases + bleeds)
        axes[0, 0].plot(df["time_d"], df["X_tot_g_L"], color=c, lw=1.8, label=lbl)
        axes[0, 0].plot(df["time_d"], df["X_struct_g_L"], color=c, lw=1.0, ls=":", alpha=0.7)

        # 2. Intracellular Glycogen Quota (diel charging/discharging!)
        axes[0, 1].plot(df["time_d"], df["g_quota"] * 100.0, color=c, lw=1.5, label=lbl)

        # 3. Cumulative Stripped / Harvested Product (g/L)
        axes[1, 0].plot(df["time_d"], df["cum_prod_g_L"], color=c, lw=2.0, label=lbl)

        # 4. Culture Vitality & Genetic Stability
        axes[1, 1].plot(df["time_d"], df["vitality"], color=c, lw=1.8, label=f"{lbl} (vitality)")
        axes[1, 1].plot(df["time_d"], df["gen_stability"], color=c, lw=1.1, ls="--", alpha=0.75)

        # 5. Dissolved O2 (mM) & DIC (mM)
        axes[2, 0].plot(df["time_d"], df["C_o2_mM"], color=c, lw=1.5, label=lbl)

        # 6. Headspace Product % of LEL (Process Safety!)
        axes[2, 1].plot(df["time_d"], df["lel_ratio"] * 100.0, color=c, lw=1.5, label=lbl)

    axes[0, 0].set_ylabel("Biomass $X_{tot}$ (solid) / $X_s$ (dot) [g/L]")
    axes[0, 0].set_title("Culture Biomass Lifecycle & Bleed-and-Feed Events")
    axes[0, 0].legend(fontsize=8)

    axes[0, 1].set_ylabel("Intracellular Glycogen Quota (% DW)")
    axes[0, 1].set_title("Diel Glycogen Battery (Daytime Charge / Nighttime Respiration)")

    axes[1, 0].set_ylabel("Cumulative Product Output [g/L]")
    axes[1, 0].set_title("Cumulative Stripped / Harvested Product")

    axes[1, 1].set_ylabel("Vitality (solid) & Gen. Stability (dash)")
    axes[1, 1].set_title("Senescence, Starvation Stress & Genetic Reversion")
    axes[1, 1].set_ylim(0, 1.05)

    axes[2, 0].set_ylabel("Dissolved $\\mathrm{O_2}$ [mM]")
    axes[2, 0].set_xlabel("Campaign Time [days]")
    axes[2, 0].set_title("Dissolved Oxygen Dynamics (Photorespiration Driver)")

    axes[2, 1].axhline(25.0, color="red", ls="--", lw=1.2, label="25% LEL Safety Limit")
    axes[2, 1].set_ylabel("Headspace Conc. (% of LEL)")
    axes[2, 1].set_xlabel("Campaign Time [days]")
    axes[2, 1].set_title("Volatile Off-Gas Flammability Margin")
    axes[2, 1].legend(fontsize=8)

    for ax in axes.ravel():
        ax.grid(True, alpha=0.25)

    fig.suptitle(title, fontsize=13, fontweight="bold", y=0.995)
    plt.tight_layout()
    return fig


def plot_campaign_cycle_optimization(cycle_df: pd.DataFrame):
    """Plot the harvest/CIP reset horizon trade-off between senescence and downtime.

    Args:
        cycle_df: DataFrame returned by ``sweep_campaign_cycle_lengths`` containing
            ``scheduled_cycle_days``, ``sustained_areal_g_m2_d``, ``final_vitality``,
            and ``duty_cycle_pct``.

    Returns:
        Matplotlib ``Figure`` object.
    """
    fig, ax1 = plt.subplots(figsize=(8.5, 4.5))
    ax1.plot(
        cycle_df["scheduled_cycle_days"],
        cycle_df["sustained_areal_g_m2_d"],
        marker="o",
        lw=2.2,
        color="#1f77b4",
        label="Sustained Areal Productivity (g/m²/d)",
    )
    ax1.set_xlabel("Scheduled Campaign Cycle Length Before CIP Reset [days]")
    ax1.set_ylabel("Sustained Areal Productivity [g/m²/d]", color="#1f77b4")
    ax1.tick_params(axis="y", labelcolor="#1f77b4")
    ax1.grid(True, alpha=0.25)

    ax2 = ax1.twinx()
    ax2.plot(
        cycle_df["scheduled_cycle_days"],
        cycle_df["final_vitality"],
        marker="s",
        ls="--",
        color="#d62728",
        label="End-of-Cycle Vitality",
    )
    ax2.plot(
        cycle_df["scheduled_cycle_days"],
        cycle_df["duty_cycle_pct"] / 100.0,
        marker="^",
        ls=":",
        color="#2ca02c",
        label="Duty Cycle Fraction",
    )
    ax2.set_ylabel("Vitality / Duty Cycle Fraction", color="#d62728")
    ax2.set_ylim(0, 1.05)

    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc="best", fontsize=8.5)
    ax1.set_title("Operational Harvest / Reset Horizon Optimization")
    plt.tight_layout()
    return fig


def plot_strain_comparison_bars(summary_df: pd.DataFrame):
    """Compare true sustained multi-cycle yield against naive peak extrapolation.

    Args:
        summary_df: Multi-strain comparison DataFrame containing
            ``design_name``, ``sustained_areal_prod_g_m2_d``,
            ``peak_areal_extrap_g_m2_d``, and ``eta_par_product_pct``.

    Returns:
        Matplotlib ``Figure`` object.
    """
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    x = np.arange(len(summary_df))
    w = 0.36

    axes[0].bar(x - w / 2, summary_df["sustained_areal_prod_g_m2_d"], width=w, color="#1f77b4", label="True Sustained (incl. diel, senescence, CIP, recovery)")
    axes[0].bar(x + w / 2, summary_df["peak_areal_extrap_g_m2_d"], width=w, color="#ff7f0e", alpha=0.75, label="Naive Peak Instantaneous Extrapolation")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(summary_df["design_name"], rotation=20, ha="right")
    axes[0].set_ylabel("Areal Productivity [g/m²/d]")
    axes[0].set_title("Sustained Multi-Cycle Yield vs. Naive Peak Extrapolation")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, axis="y", alpha=0.25)

    axes[1].bar(x, summary_df["eta_par_product_pct"], width=0.5, color="#2ca02c")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(summary_df["design_name"], rotation=20, ha="right")
    axes[1].set_ylabel("Product Photosynthetic Efficiency $\\eta_{PAR,prod}$ [%]")
    axes[1].set_title("Solar PAR-to-Product Thermodynamic Efficiency")
    axes[1].grid(True, axis="y", alpha=0.25)

    plt.tight_layout()
    return fig


def plot_sensitivity_tornado(sens_df: pd.DataFrame, mc_df: Optional[pd.DataFrame] = None):
    """Plot global OAT sensitivity tornado and optional CatPred Monte Carlo histogram.

    Args:
        sens_df: DataFrame from ``run_oat_sensitivity`` with ``parameter``,
            ``pct_change_low``, and ``pct_change_high`` columns.
        mc_df: Optional DataFrame from ``run_catpred_monte_carlo`` containing
            ``sustained_areal_g_m2_d`` draws for P10/P50/P90 uncertainty bands.

    Returns:
        Matplotlib ``Figure`` object.
    """
    n_cols = 2 if mc_df is not None else 1
    fig, axes = plt.subplots(1, n_cols, figsize=(7.5 * n_cols, 4.8))
    if n_cols == 1:
        axes = [axes]

    ax = axes[0]
    df_p = sens_df.iloc[::-1]
    y = np.arange(len(df_p))
    ax.barh(y, df_p["pct_change_low"], color="#1f77b4", alpha=0.85, label="-25% perturbation")
    ax.barh(y, df_p["pct_change_high"], color="#d62728", alpha=0.85, label="+25% perturbation")
    ax.axvline(0.0, color="black", lw=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(df_p["parameter"], fontsize=9)
    ax.set_xlabel("% Change in Sustained Areal Productivity")
    ax.set_title("Global OAT Sensitivity Tornado (Biology vs. Reactor)")
    ax.legend(fontsize=8.5)
    ax.grid(True, axis="x", alpha=0.25)

    if mc_df is not None:
        ax2 = axes[1]
        vals = mc_df["sustained_areal_g_m2_d"].to_numpy()
        p10, p50, p90 = np.percentile(vals, [10, 50, 90])
        ax2.hist(vals, bins=min(12, max(5, len(vals) // 2)), color="#9467bd", alpha=0.75, edgecolor="white")
        ax2.axvline(p50, color="black", lw=2.0, label=f"Median: {p50:.2f} g/m²/d")
        ax2.axvline(p10, color="#d62728", ls="--", lw=1.4, label=f"P10–P90: [{p10:.2f}, {p90:.2f}]")
        ax2.axvline(p90, color="#d62728", ls="--", lw=1.4)
        ax2.set_xlabel("Sustained Areal Productivity [g/m²/d]")
        ax2.set_ylabel("Monte Carlo Count")
        ax2.set_title("CatPred $k_{cat}$ Uncertainty Propagation")
        ax2.legend(fontsize=8.5)
        ax2.grid(True, alpha=0.25)

    plt.tight_layout()
    return fig
