"""Module 6: Industrial PBR Scale-Up Sizing, Campaign Optimization, & Global Sensitivity/Uncertainty."""

from __future__ import annotations

import copy
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from ..config.schemas import CampaignConfig, OrganismConfig, ProductConfig, ReactorConfig, StrainDesign
from .ecfba import EnzymeConstrainedEngine
from .pbr_diel import PBRSimulationResult, simulate_pbr_campaign


def compute_scaleup_design(
    sim: PBRSimulationResult,
    org_cfg: OrganismConfig,
    prod_cfg: ProductConfig,
    reactor: ReactorConfig,
    campaign: CampaignConfig,
) -> Dict[str, float | str]:
    """Size an industrial photobioreactor plant on a true sustained multi-cycle basis.

    Accounts for CIP turnaround downtime, seed-train inoculum footprint, harvest
    and downstream recovery losses, optical ground-spacing factor, nutrient
    stoichiometry (NaNO3, K2HPO4), CO2 capture efficiency, pneumatic/recovery
    energy intensity, and energy return on investment (EROI).

    Args:
        sim: Completed dynamic PBR campaign simulation result.
        org_cfg: Organism adapter configuration.
        prod_cfg: Product properties (LHV, recovery energy, market price).
        reactor: Photobioreactor module geometry and power ratings.
        campaign: Multi-cycle campaign and target plant capacity parameters.

    Returns:
        Dictionary of industrial plant sizing, utility, energy, and economic metrics.
    """
    target_t_yr = campaign.target_plant_tonnes_per_year
    sustained_t_ha_yr = sim.kpis["annual_yield_tonnes_per_ha"]
    if sustained_t_ha_yr <= 1e-6:
        return {
            "design_name": sim.design_name,
            "feasible": 0.0,
            "note": "Zero sustained productivity",
        }

    # Illuminated PBR area required [ha and m^2] (already accounts for seed-train deduction!)
    illum_area_ha = target_t_yr / sustained_t_ha_yr
    illum_area_m2 = illum_area_ha * 10_000.0

    # Ground footprint factor (spacing between flat panels or tubular manifolds to avoid self-shading)
    ground_factor = 1.60 if reactor.geometry == "flat_panel" else 1.30
    total_land_ha = illum_area_ha * ground_factor

    # Number of discrete reactor modules
    n_modules = illum_area_m2 / reactor.illuminated_area_m2
    total_liquid_m3 = n_modules * (reactor.volume_l * 1e-3)

    # Number of full campaigns per operating year
    cycles_per_year = campaign.operating_days_per_year / sim.kpis["total_cycle_days_incl_cip"]

    # Annual material flows (tonnes/year) across all active modules
    active_liq_l_yr = total_liquid_m3 * 1000.0 * cycles_per_year
    co2_captured_t_yr = (sim.tallies["cum_co2_transferred_mmol_l"] * 44.01e-6 * active_liq_l_yr) * 1e-3
    co2_sparged_t_yr = (sim.tallies["cum_co2_sparged_mmol_l"] * 44.01e-6 * active_liq_l_yr) * 1e-3
    no3_demand_t_yr = (sim.tallies["cum_n_consumed_mmol_l"] * 84.99e-6 * active_liq_l_yr) * 1e-3  # as NaNO3
    po4_demand_t_yr = (sim.tallies["cum_p_consumed_mmol_l"] * 174.18e-6 * active_liq_l_yr) * 1e-3  # as K2HPO4

    # Annual electrical & thermal energy consumption
    # Active operating hours/yr = operating_days * 24 * duty_cycle
    active_hours_yr = campaign.operating_days_per_year * 24.0 * sim.kpis["duty_cycle_fraction"]
    pbr_power_w = total_liquid_m3 * (reactor.blower_power_w_per_m3 + reactor.mixing_power_w_per_m3)
    pbr_energy_mj_yr = (pbr_power_w * 1e-6) * active_hours_yr * 3600.0
    pbr_energy_mj_per_kg = pbr_energy_mj_yr / (target_t_yr * 1000.0)

    # Add artificial LED lighting energy if continuous indoor lighting mode!
    # Typical horticultural LED efficacy ~2.8 umol PAR / J (= 2.8 mol PAR / MJ)
    if reactor.light_mode == "continuous":
        par_mol_m2_yr = reactor.i_max_umol * 1e-6 * 3600.0 * active_hours_yr
        led_energy_mj_yr = (par_mol_m2_yr * illum_area_m2) / 2.8
        led_energy_mj_per_kg = led_energy_mj_yr / (target_t_yr * 1000.0)
    else:
        led_energy_mj_per_kg = 0.0

    rec_energy_mj_per_kg = prod_cfg.recovery_energy_mj_per_kg
    total_energy_mj_per_kg = pbr_energy_mj_per_kg + led_energy_mj_per_kg + rec_energy_mj_per_kg
    eroi = prod_cfg.lhv_mj_kg / max(total_energy_mj_per_kg, 1e-6)

    # Gross annual product revenue & naive peak-extrapolation comparison
    gross_revenue_usd_yr = target_t_yr * 1000.0 * prod_cfg.market_price_usd_per_kg
    naive_peak_t_ha_yr = (
        sim.kpis["peak_vol_prod_g_L_d"]
        * (reactor.volume_l / reactor.illuminated_area_m2)
        * 0.01
        * campaign.operating_days_per_year
    )

    return {
        "design_name": sim.design_name,
        "signature": sim.signature,
        "target_plant_t_yr": target_t_yr,
        "sustained_areal_g_m2_d": round(sim.kpis["sustained_areal_prod_g_m2_d"], 3),
        "sustained_t_ha_yr": round(sustained_t_ha_yr, 2),
        "naive_peak_extrap_t_ha_yr": round(naive_peak_t_ha_yr, 2),
        "peak_overstatement_factor": round(naive_peak_t_ha_yr / max(sustained_t_ha_yr, 1e-6), 2),
        "illuminated_area_ha": round(illum_area_ha, 2),
        "total_land_footprint_ha": round(total_land_ha, 2),
        "n_reactor_modules": round(n_modules, 0),
        "total_liquid_volume_m3": round(total_liquid_m3, 1),
        "cycles_per_year": round(cycles_per_year, 1),
        "co2_captured_t_yr": round(co2_captured_t_yr, 1),
        "co2_sparged_t_yr": round(co2_sparged_t_yr, 1),
        "co2_capture_eff_pct": round(sim.kpis["co2_capture_efficiency"] * 100.0, 1),
        "nano3_demand_t_yr": round(no3_demand_t_yr, 1),
        "k2hpo4_demand_t_yr": round(po4_demand_t_yr, 2),
        "pbr_pumping_MJ_per_kg": round(pbr_energy_mj_per_kg, 2),
        "led_lighting_MJ_per_kg": round(led_energy_mj_per_kg, 2),
        "recovery_MJ_per_kg": round(rec_energy_mj_per_kg, 2),
        "total_energy_MJ_per_kg": round(total_energy_mj_per_kg, 2),
        "energy_return_EROI": round(eroi, 3),
        "gross_revenue_M_USD_yr": round(gross_revenue_usd_yr * 1e-6, 3),
        "max_lel_pct_of_limit": round(sim.kpis["max_lel_ratio"] * 100.0, 2),
    }


def optimize_campaign_cycle_length(
    base_engine: EnzymeConstrainedEngine,
    design: StrainDesign,
    reactor: ReactorConfig,
    base_campaign: CampaignConfig,
    cycle_days_grid: List[float] = [7.0, 10.0, 14.0, 21.0, 28.0, 35.0],
    dt_h: float = 1.0,
) -> pd.DataFrame:
    """Sweep campaign cycle length to identify the optimal harvest and reset horizon.

    Balances early lag-phase and clean-in-place (CIP) turnaround losses against long-term
    culture senescence and genetic reversion decay to maximize sustained areal productivity.

    Args:
        base_engine: Initialized ``EnzymeConstrainedEngine`` for the target host and product.
        design: Target ``StrainDesign`` being evaluated.
        reactor: Photobioreactor configuration.
        base_campaign: Nominal ``CampaignConfig`` whose ``cycle_days`` is varied.
        cycle_days_grid: Candidate campaign lengths in days.
        dt_h: Outer dynamic integration step in hours.

    Returns:
        DataFrame comparing active run duration, duty cycle, final vitality, genetic
        stability, and sustained areal yield across each scheduled cycle horizon.
    """
    prebuilt = base_engine.prepare_strain_context(design)
    rows = []
    for cd in cycle_days_grid:
        camp = copy.deepcopy(base_campaign)
        camp.cycle_days = float(cd)
        sim = simulate_pbr_campaign(base_engine, design, reactor, camp, dt_h=dt_h, prebuilt_strain=prebuilt)
        rows.append({
            "scheduled_cycle_days": cd,
            "actual_active_days": round(sim.kpis["active_campaign_days"], 2),
            "duty_cycle_pct": round(sim.kpis["duty_cycle_fraction"] * 100.0, 1),
            "final_vitality": round(sim.kpis["final_vitality"], 3),
            "final_gen_stability": round(sim.kpis["final_gen_stability"], 3),
            "sustained_areal_g_m2_d": round(sim.kpis["sustained_areal_prod_g_m2_d"], 3),
            "annual_t_ha_yr": round(sim.kpis["annual_yield_tonnes_per_ha"], 2),
            "reset_reason": sim.kpis["reset_reason"],
        })
    return pd.DataFrame(rows)


def run_oat_sensitivity(
    base_engine: EnzymeConstrainedEngine,
    design: StrainDesign,
    base_reactor: ReactorConfig,
    base_campaign: CampaignConfig,
    perturbation_frac: float = 0.25,
    dt_h: float = 1.0,
) -> pd.DataFrame:
    """Perform one-at-a-time (OAT) global sensitivity analysis on sustained areal yield.

    Perturbs key biological (enzyme ``k_cat``), photobioreactor (optical depth ``L``,
    irradiance ``I_max``, ``sparge_vvm``, ``k_La``), and operational (CIP downtime,
    bleed fraction) parameters by ``+/- perturbation_frac`` around nominal values.

    Args:
        base_engine: Initialized ``EnzymeConstrainedEngine``.
        design: Target ``StrainDesign`` under evaluation.
        base_reactor: Nominal photobioreactor configuration.
        base_campaign: Nominal multi-cycle campaign configuration.
        perturbation_frac: Fractional perturbation magnitude (default ``0.25`` = +/-25%).
        dt_h: Time step in hours for dynamic dFBA integration.

    Returns:
        DataFrame ranked by ``total_swing_pct`` (descending) ready for Tornado plotting.
    """
    prebuilt = base_engine.prepare_strain_context(design)
    base_sim = simulate_pbr_campaign(base_engine, design, base_reactor, base_campaign, dt_h=dt_h, prebuilt_strain=prebuilt)
    base_val = base_sim.kpis["sustained_areal_prod_g_m2_d"]

    # Parameter specs: (label, target_obj_type, attr_name)
    params = [
        ("Optical path length L (m)", "reactor", "optical_path_m"),
        ("Peak solar irradiance I_max", "reactor", "i_max_umol"),
        ("Sparging rate (vvm)", "reactor", "sparge_vvm"),
        ("Mass transfer kLa_O2", "reactor", "kla_o2_h"),
        ("CIP turnaround downtime (d)", "campaign", "turnaround_downtime_days"),
        ("Bleed harvest fraction", "campaign", "bleed_fraction"),
        ("Primary product enzyme k_cat", "kinetics", "primary_het"),
        ("DXS bottleneck k_cat", "kinetics", "DXPS"),
    ]

    het_rxn = base_engine.prod.pathway_reactions[0].rxn_id if base_engine.prod.pathway_reactions else None
    rows = []

    for label, kind, attr in params:
        vals = {}
        for tag, mult in [("low", 1.0 - perturbation_frac), ("high", 1.0 + perturbation_frac)]:
            r_mod = copy.deepcopy(base_reactor)
            c_mod = copy.deepcopy(base_campaign)
            k_mod = None
            if kind == "reactor":
                setattr(r_mod, attr, getattr(r_mod, attr) * mult)
                sim = simulate_pbr_campaign(base_engine, design, r_mod, c_mod, dt_h=dt_h, prebuilt_strain=prebuilt)
            elif kind == "campaign":
                setattr(c_mod, attr, getattr(c_mod, attr) * mult)
                sim = simulate_pbr_campaign(base_engine, design, r_mod, c_mod, dt_h=dt_h, prebuilt_strain=prebuilt)
            elif kind == "kinetics":
                rid = het_rxn if attr == "primary_het" else attr
                strain_eng, meta = prebuilt
                cons = strain_eng.model.constraints[strain_eng._proteome_constraint_name]
                if rid and rid in strain_eng.cost_map:
                    rxn = strain_eng.model.reactions.get_by_id(rid)
                    a_old = strain_eng.cost_map[rid]
                    ub_old = rxn.upper_bound
                    a_new = a_old / mult
                    strain_eng.cost_map[rid] = a_new
                    cons.set_linear_coefficients({rxn.forward_variable: a_new, rxn.reverse_variable: a_new})
                    if ub_old < 500.0:
                        rxn.upper_bound = ub_old * mult
                    sim = simulate_pbr_campaign(base_engine, design, r_mod, c_mod, dt_h=dt_h, prebuilt_strain=prebuilt)
                    # Restore cleanly
                    strain_eng.cost_map[rid] = a_old
                    cons.set_linear_coefficients({rxn.forward_variable: a_old, rxn.reverse_variable: a_old})
                    rxn.upper_bound = ub_old
                else:
                    sim = simulate_pbr_campaign(base_engine, design, r_mod, c_mod, dt_h=dt_h, prebuilt_strain=prebuilt)
            vals[tag] = sim.kpis["sustained_areal_prod_g_m2_d"]

        pct_low = ((vals["low"] - base_val) / max(base_val, 1e-6)) * 100.0
        pct_high = ((vals["high"] - base_val) / max(base_val, 1e-6)) * 100.0
        rows.append({
            "parameter": label,
            "base_g_m2_d": round(base_val, 3),
            "low_g_m2_d": round(vals["low"], 3),
            "high_g_m2_d": round(vals["high"], 3),
            "pct_change_low": round(pct_low, 2),
            "pct_change_high": round(pct_high, 2),
            "total_swing_pct": round(abs(pct_high - pct_low), 2),
        })

    return pd.DataFrame(rows).sort_values("total_swing_pct", ascending=False).reset_index(drop=True)


def run_catpred_uncertainty_monte_carlo(
    base_engine: EnzymeConstrainedEngine,
    design: StrainDesign,
    reactor: ReactorConfig,
    campaign: CampaignConfig,
    n_samples: int = 12,
    seed: int = 42,
    dt_h: float = 1.0,
) -> pd.DataFrame:
    """Propagate CatPred ``log10(k_cat)`` uncertainty into sustained areal yield bands.

    Draws correlated Monte Carlo enzyme turnover realizations across Calvin cycle, MEP,
    and heterologous product bottlenecks, updating proteome cost coefficients in place to
    estimate p10, p50, and p90 reactor productivity bounds.

    Args:
        base_engine: Initialized ``EnzymeConstrainedEngine``.
        design: Target ``StrainDesign`` under uncertainty evaluation.
        reactor: Photobioreactor operating configuration.
        campaign: Multi-cycle campaign configuration.
        n_samples: Number of Monte Carlo realizations to simulate.
        seed: Random seed for reproducible draws.
        dt_h: Outer dynamic integration timestep in hours.

    Returns:
        DataFrame with one row per realization recording sampled turnover rates and
        resulting sustained areal productivity and annual yield.
    """
    rng = np.random.default_rng(seed)
    target_rxns = ["RBPC", "RBPCcx", "DXPS", "DXPRIi", "MECDPDH_syn", "MECDPDHf", "DMPPS_syn", "IPDPS_syn", "IPDDI"]
    for spec in base_engine.prod.pathway_reactions:
        target_rxns.append(spec.rxn_id)

    # Reuse ONE strain engine and update only the perturbed target enzyme costs & flux caps in-place!
    strain_eng, meta = base_engine.prepare_strain_context(design)
    cons = strain_eng.model.constraints[strain_eng._proteome_constraint_name]
    orig_cost = {rid: strain_eng.cost_map[rid] for rid in target_rxns if rid in strain_eng.cost_map}
    orig_ub = {rid: strain_eng.model.reactions.get_by_id(rid).upper_bound for rid in orig_cost}

    rows = []
    for i in range(n_samples):
        k_sample = strain_eng.base_kinetics.sample_perturbed_copy(rng, rxn_ids=list(orig_cost.keys()))
        # Update only perturbed reaction coefficients & caps in-place (avoids copying SBML!)
        coeff_updates = {}
        for rid, a_old in orig_cost.items():
            rxn = strain_eng.model.reactions.get_by_id(rid)
            eta_th = strain_eng.eta_map.get(rid, 0.85)
            a_new = k_sample.enzyme_cost_g_per_mmol_h(rid, strain_eng.phys.t_opt_c, strain_eng.phys, eta_thermo=eta_th)
            strain_eng.cost_map[rid] = a_new
            coeff_updates[rxn.forward_variable] = a_new
            coeff_updates[rxn.reverse_variable] = a_new
            # Scale basal expression cap inversely with cost ratio (v_cap = m_alloc / a_j)
            if orig_ub[rid] < 500.0 and a_new > 0:
                rxn.upper_bound = orig_ub[rid] * (a_old / a_new)
        if coeff_updates:
            cons.set_linear_coefficients(coeff_updates)

        sim = simulate_pbr_campaign(base_engine, design, reactor, campaign, dt_h=dt_h, prebuilt_strain=(strain_eng, meta))
        het_id = base_engine.prod.pathway_reactions[0].rxn_id if base_engine.prod.pathway_reactions else "RBPC"
        rows.append({
            "sample_id": i,
            "het_kcat_s_inv": round(k_sample.get_entry(het_id).kcat_s_inv, 3),
            "dxs_kcat_s_inv": round(k_sample.get_entry("DXPS").kcat_s_inv, 3),
            "rbc_kcat_s_inv": round(k_sample.get_entry("RBPC").kcat_s_inv, 3),
            "sustained_areal_g_m2_d": sim.kpis["sustained_areal_prod_g_m2_d"],
            "annual_t_ha_yr": sim.kpis["annual_yield_tonnes_per_ha"],
            "eta_par_product_pct": sim.kpis["eta_par_product_pct"],
            "max_lel_ratio": sim.kpis["max_lel_ratio"],
        })
    return pd.DataFrame(rows)
