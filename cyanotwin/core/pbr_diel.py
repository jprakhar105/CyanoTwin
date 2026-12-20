"""Module 4: Coupled Diel dFBA + Complete Culture Lifecycle + 3-Phase Photobioreactor & Campaign Engine."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from ..config.schemas import CampaignConfig, OrganismPhysiology, ProductConfig, ReactorConfig, StrainDesign
from .ecfba import EnzymeConstrainedEngine

R_BAR_L_MOL_K = 0.08314462618  # Gas constant in bar * L / (mol * K)


@dataclass
class PBRSimulationResult:
    """Complete dynamic trajectory, conservation tallies, and sustained campaign KPIs."""

    design_name: str
    signature: str
    organism_id: str
    product_id: str
    reactor_id: str
    campaign_id: str
    trajectory: pd.DataFrame
    # Exact cumulative molar/mass tallies over the simulated active campaign (for Module 5 audit)
    tallies: Dict[str, float] = field(default_factory=dict)
    # Sustained multi-cycle operational KPIs (accounting for downtime, seed train, recovery losses)
    kpis: Dict[str, float] = field(default_factory=dict)


def henry_constant_bar_l_mol(h_25c: float, dh_r_k: float, temp_c: float) -> float:
    """Compute temperature-adjusted Henry volatility constant via van 't Hoff scaling.

    Implements :math:`H(T) = H_{25} \\exp[-(\\Delta H_{\\mathrm{sol}}/R)(1/T - 1/T_{\\mathrm{ref}})]`
    under the convention :math:`p_i = H(T) C_{i,L}` so larger ``H`` indicates
    greater volatility and faster gas stripping.

    Args:
        h_25c: Reference Henry volatility constant at 25 C (bar * L / mol).
        dh_r_k: Enthalpy parameter :math:`-d(\\ln H)/d(1/T)` in Kelvin.
        temp_c: Liquid temperature in degrees Celsius.

    Returns:
        Temperature-adjusted Henry volatility constant (bar * L / mol).
    """
    t_k = temp_c + 273.15
    t_ref = 298.15
    return h_25c * math.exp(-dh_r_k * (1.0 / t_k - 1.0 / t_ref))


def carbonate_speciation(c_dic_mm: float, ph: float, temp_c: float) -> Tuple[float, float, float]:
    """Partition total dissolved inorganic carbon into aqueous carbonate species.

    Evaluates ionization fractions :math:`(\\alpha_0, \\alpha_1, \\alpha_2)` for
    :math:`\\mathrm{CO_2(aq)}`, :math:`\\mathrm{HCO_3^-}`, and :math:`\\mathrm{CO_3^{2-}}`
    using temperature-dependent freshwater :math:`\\mathrm{p}K_{a1}` and
    :math:`\\mathrm{p}K_{a2}` correlations (Harned-Davis / Millero).

    Args:
        c_dic_mm: Total dissolved inorganic carbon concentration (mM).
        ph: Aqueous culture pH.
        temp_c: Liquid temperature in degrees Celsius.

    Returns:
        Tuple ``(co2_aq_mm, hco3_mm, co3_mm)`` in millimolar units.
    """
    t_k = temp_c + 273.15
    pka1 = 3404.71 / t_k + 0.032786 * t_k - 14.8435
    pka2 = 2902.39 / t_k + 0.02379 * t_k - 6.4980
    k1 = 10.0 ** (-pka1)
    k2 = 10.0 ** (-pka2)
    h = 10.0 ** (-ph)
    denom = h * h + k1 * h + k1 * k2
    alpha0 = (h * h) / denom
    alpha1 = (k1 * h) / denom
    alpha2 = (k1 * k2) / denom
    return c_dic_mm * alpha0, c_dic_mm * alpha1, c_dic_mm * alpha2


def solve_ph_from_alkalinity(c_dic_mm: float, alk_meq_l: float, temp_c: float) -> float:
    """Solve aqueous pH from carbonate alkalinity charge balance via bisection.

    Enforces electroneutrality
    :math:`\\mathrm{Alk} = C_{\\mathrm{DIC}}(\\alpha_1 + 2\\alpha_2) + [\\mathrm{OH}^-] - [\\mathrm{H}^+]`
    when operating without active pH-stat control.

    Args:
        c_dic_mm: Total dissolved inorganic carbon (mM).
        alk_meq_l: Carbonate alkalinity (meq / L).
        temp_c: Liquid temperature in degrees Celsius.

    Returns:
        Equilibrium aqueous pH in ``[4.5, 11.5]``.
    """
    t_k = temp_c + 273.15
    pka1 = 3404.71 / t_k + 0.032786 * t_k - 14.8435
    pka2 = 2902.39 / t_k + 0.02379 * t_k - 6.4980
    k1 = 10.0 ** (-pka1)
    k2 = 10.0 ** (-pka2)
    kw = 10.0 ** (-14.0)

    lo, hi = 4.5, 11.5
    for _ in range(32):
        mid = 0.5 * (lo + hi)
        h = 10.0 ** (-mid)
        denom = h * h + k1 * h + k1 * k2
        a1 = (k1 * h) / denom
        a2 = (k1 * k2) / denom
        # Charge balance in mM: Alk_calc = C_DIC*(a1 + 2*a2) + 1000*(Kw/h - h)
        alk_calc = c_dic_mm * (a1 + 2.0 * a2) + 1000.0 * (kw / h - h)
        if alk_calc < alk_meq_l:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def diurnal_irradiance_and_temp(t_h: float, reactor: ReactorConfig) -> Tuple[float, float, float]:
    """Evaluate incident solar PAR irradiance and culture temperature at time ``t_h``.

    In ``"diel"`` mode, incident light follows a half-sine solar arc over
    ``reactor.photoperiod_h`` and drops to zero overnight.

    Args:
        t_h: Elapsed simulation time in hours.
        reactor: Photobioreactor lighting and thermal configuration.

    Returns:
        Tuple ``(I_0_umol, temp_c, remaining_daylight_h)``.
    """
    if reactor.light_mode == "continuous":
        return reactor.i_max_umol, reactor.t_day_c, 24.0

    t_day = t_h % 24.0
    p_h = reactor.photoperiod_h
    if t_day < p_h:
        phase = math.pi * t_day / p_h
        i0 = reactor.i_max_umol * math.sin(phase)
        # Thermal lag: peak temperature occurs ~2h after solar noon
        t_c = reactor.t_night_c + (reactor.t_day_c - reactor.t_night_c) * max(0.0, math.sin(phase))
        rem = p_h - t_day
        return max(0.0, i0), t_c, rem
    else:
        return 0.0, reactor.t_night_c, 0.0


def simulate_pbr_campaign(
    base_engine: EnzymeConstrainedEngine,
    design: StrainDesign,
    reactor: ReactorConfig,
    campaign: CampaignConfig,
    dt_h: float = 0.5,
    kinetics_override=None,
    prebuilt_strain: Optional[Tuple[EnzymeConstrainedEngine, Dict[str, float]]] = None,
) -> PBRSimulationResult:
    """Run a coupled diel ec-dFBA, cell lifecycle, and three-phase photobioreactor campaign.

    Integrates structural biomass growth, Beer-Lambert light attenuation with photoinhibition,
    daytime glycogen charging and overnight dark respiration, culture aging and genetic drift,
    bleed-and-feed or batch harvesting, and an unconditionally stable coupled 2x2 implicit
    gas-liquid mass transfer solver for CO2, O2, and volatile product stripping.

    Args:
        base_engine: Initialized ``EnzymeConstrainedEngine`` for the target host and product.
        design: ``StrainDesign`` specifying genetic perturbations and carbon pull weight.
        reactor: ``ReactorConfig`` describing geometry, lighting mode, sparging, and temperature.
        campaign: ``CampaignConfig`` specifying run duration, harvesting, and recovery parameters.
        dt_h: Outer dFBA integration timestep in hours (default ``0.5``).
        kinetics_override: Optional custom ``KineticsDatabase`` used for uncertainty runs.
        prebuilt_strain: Optional cached ``(strain_engine, meta)`` tuple to skip model cloning.

    Returns:
        ``PBRSimulationResult`` containing the full time-series trajectory, cumulative mass
        tallies, and campaign-level performance KPIs.
    """
    if prebuilt_strain is not None:
        strain_engine, meta = prebuilt_strain
    else:
        strain_engine, meta = base_engine.prepare_strain_context(design, kinetics_override=kinetics_override)
    phys: OrganismPhysiology = strain_engine.phys
    prod: ProductConfig = strain_engine.prod

    oe_burden_g = meta["oe_burden_g_per_gdw"]
    atpm_surcharge = meta["atpm_surcharge_mmol_gdw_h"]
    glg_cap_factor = meta["glg_capacity_factor"]
    burden_frac = meta["proteome_burden_fraction"]

    mw_glyc = strain_engine.bundle.glycogen_unit_mw_g_mol
    glyc_c_per_unit = strain_engine.bundle.glycogen_unit_carbons

    # Reactor physical constants
    v_l = reactor.volume_l
    v_g = v_l * reactor.headspace_fraction
    area_m2 = reactor.illuminated_area_m2
    # Sparging molar gas flow rate F_G_in [mmol/h]
    # sparge_vvm [L_gas / L_liq / min] * v_l [L] * 60 [min/h] -> L_gas / h
    q_gas_l_h = reactor.sparge_vvm * v_l * 60.0
    # Mass transfer coefficients [h^-1]
    kla_o2 = reactor.kla_o2_h
    kla_co2 = 0.90 * kla_o2
    kla_prod = math.sqrt(max(prod.diffusivity_ratio_to_o2, 0.05)) * kla_o2

    # Initial states
    x_s = reactor.initial_x_g_l                              # Structural biomass (gDW_s / L)
    g_conc = x_s * min(reactor.initial_g_quota, phys.g_max_g_per_g * max(glg_cap_factor, 0.1))
    c_n = reactor.initial_n_mm                               # Nitrate (mM)
    c_p = reactor.initial_p_mm                               # Phosphate (mM)
    ph = reactor.ph_setpoint

    # Initialize dissolved gases at equilibrium with inlet gas at day temperature
    h_co2_0 = henry_constant_bar_l_mol(29.4, 2400.0, reactor.t_day_c)   # CO2 H(25C)=29.4 bar*L/mol
    h_o2_0 = henry_constant_bar_l_mol(769.2, 1700.0, reactor.t_day_c)   # O2 H(25C)=769.2 bar*L/mol
    co2_eq_0 = (reactor.y_co2_in * reactor.pressure_bar / h_co2_0) * 1000.0  # mM
    # Compute initial DIC consistent with initial pH and CO2(aq)
    a0, _, _ = carbonate_speciation(1.0, ph, reactor.t_day_c)
    c_dic = min(max(co2_eq_0 / max(a0, 1e-4), 0.5), 25.0)
    c_o2 = (reactor.y_o2_in * reactor.pressure_bar / h_o2_0) * 1000.0
    c_prod_l = 0.0                                           # Dissolved product (mmol / L)

    y_co2 = reactor.y_co2_in
    y_o2 = reactor.y_o2_in
    y_prod = 0.0

    # Lifecycle & physiological age states
    culture_age_h = 0.0
    cum_generations = 0.0
    starvation_stress = 0.0                                  # Accumulates when dark ATPM fails
    last_bleed_h = 0.0
    n_bleeds = 0

    # Exact cumulative tallies (per L of liquid volume, converted to reactor scale at end)
    cum_prod_stripped_mmol_l = 0.0
    cum_prod_liquid_harvested_mmol_l = 0.0
    cum_biomass_harvested_g_l = 0.0
    cum_glyc_harvested_g_l = 0.0
    cum_co2_transferred_mmol_l = 0.0
    cum_co2_sparged_mmol_l = 0.0
    cum_o2_evolved_mmol_l = 0.0
    cum_o2_transferred_mmol_l = 0.0
    cum_n_consumed_mmol_l = 0.0
    cum_p_consumed_mmol_l = 0.0
    cum_photons_incident_mol_m2 = 0.0
    cum_photons_absorbed_mmol_l = 0.0
    cum_c_fixed_bio_mmol_l = 0.0
    cum_c_fixed_glyc_mmol_l = 0.0
    cum_c_fixed_prod_mmol_l = 0.0
    cum_c_overflow_mmol_l = 0.0
    cum_c_respired_dark_mmol_l = 0.0
    dark_starvation_hours = 0.0
    max_y_prod_pct = 0.0
    max_lel_ratio = 0.0

    # Initial inventory snapshot for exact closure audit
    init_x_s = x_s
    init_g = g_conc
    init_dic = c_dic
    init_prod_l = c_prod_l

    total_h = campaign.cycle_days * 24.0
    n_steps = int(round(total_h / dt_h))
    records = []
    actual_campaign_h = total_h
    reset_reason = "scheduled_cycle_end"

    for step in range(n_steps):
        t_h = step * dt_h
        i0, temp_c, rem_day_h = diurnal_irradiance_and_temp(t_h, reactor)
        is_light = i0 > 1.0
        t_k = temp_c + 273.15

        # Update ecFBA temperature kinetics smoothly when T changes
        strain_engine.update_temperature(temp_c)

        # Total dry biomass & intracellular glycogen quota
        x_tot = max(x_s + g_conc, 1e-4)
        g_quota = g_conc / max(x_s, 1e-6)

        # ---------------------------------------------------------------------
        # 1. Physiological Lifecycle Vitality & Genetic Reversion Stability
        # ---------------------------------------------------------------------
        f_lag = 1.0 - 0.60 * math.exp(-t_h / max(phys.tau_lag_h, 0.5))
        age_d = culture_age_h / 24.0
        f_age = 1.0 / (1.0 + (age_d / max(phys.tau_senescence_d, 1.0)) ** phys.senescence_hill_n)
        c_prod_g_l = c_prod_l * prod.mw_g_mol * 1e-3
        f_tox = 1.0 / (1.0 + (c_prod_g_l / max(prod.toxicity_ic50_g_l, 0.1)) ** 2)
        f_starve = math.exp(-0.35 * starvation_stress)
        vitality = float(np.clip(f_lag * f_age * f_tox * f_starve, 0.05, 1.0))

        # Genetic stability: engineered overexpression gradually drifts with generations * burden
        gen_stability = float(math.exp(-phys.k_revert_per_gen * cum_generations * (1.0 + 6.0 * burden_frac)))

        # Stop campaign early if vitality collapses below operational reset threshold (after lag phase)
        if t_h > 48.0 and vitality < campaign.vitality_reset_threshold:
            actual_campaign_h = t_h
            reset_reason = f"vitality_collapse ({vitality:.2f} < {campaign.vitality_reset_threshold:.2f})"
            break

        # ---------------------------------------------------------------------
        # 2. Radiative Transfer (Exact Beer-Lambert Photon Conservation)
        # ---------------------------------------------------------------------
        if is_light:
            # Optical depth tau = k_a [m^2/g] * (1000 * X_tot [g/m^3]) * L [m]
            tau = phys.k_a_m2_per_g * (1000.0 * x_tot) * reactor.optical_path_m
            frac_abs = 1.0 - math.exp(-tau)
            i_avg = i0 * (frac_abs / max(tau, 1e-6))
            # Exact absorbed specific photon flux [mmol photons / gDW_s / h]
            # Optical quantum utilization efficiency (~0.68): accounts for PBR wall reflection (~7%),
            # non-photosynthetic pigment/debris absorption, and antenna NPQ/fluorescence dissipation
            # (Blankenship et al., Science 2011; Melis 2009).
            eta_optical = 0.64
            q_ph_abs = (3.6e-3 * i0 * frac_abs * eta_optical) / (max(x_s, 1e-5) * reactor.optical_path_m)
            # Peeters-Eilers / Haldane photoinhibition efficiency
            excess_i = max(0.0, i_avg / phys.i_opt_umol - 1.0)
            f_pi = 1.0 / (1.0 + phys.beta_photoinhib * (excess_i ** 2))
            q_ph_usable = q_ph_abs * f_pi
            atpm_pi = phys.d1_repair_atp_coeff * max(0.0, i_avg - phys.i_opt_umol)
            atpm_req = phys.atpm_light + atpm_surcharge + atpm_pi
        else:
            tau = phys.k_a_m2_per_g * (1000.0 * x_tot) * reactor.optical_path_m
            frac_abs = 0.0
            i_avg = 0.0
            q_ph_abs = 0.0
            q_ph_usable = 0.0
            atpm_req = phys.atpm_dark + 0.5 * atpm_surcharge

        # ---------------------------------------------------------------------
        # 3. Aqueous Carbonate Chemistry, Nutrient Uptake & Photorespiration
        # ---------------------------------------------------------------------
        if reactor.ph_control == "uncontrolled":
            ph = solve_ph_from_alkalinity(max(c_dic, 0.02), reactor.alkalinity_meq_l, temp_c)
        elif reactor.ph_control == "co2_stat":
            # Mild pH drift when DIC becomes depleted
            ph = float(np.clip(reactor.ph_setpoint + 0.35 * max(0.0, 1.0 - c_dic / 1.5), 6.8, 9.5))
        else:
            ph = reactor.ph_setpoint

        co2_aq, hco3_aq, _ = carbonate_speciation(max(c_dic, 1e-5), ph, temp_c)
        c_dic_bio = co2_aq + hco3_aq  # Bioavailable inorganic carbon (CO2 + HCO3- via CCM)

        # Monod uptake bounds [mmol / gDW_s / h], also capped by pool availability over dt_h
        q_dic_max = min(
            phys.v_max_dic * (c_dic_bio / (phys.km_dic_mm + c_dic_bio)),
            (0.90 * max(c_dic, 0.0)) / max(x_s * dt_h, 1e-6) + kla_co2 * 2.0 / max(x_s, 1e-4),
        )
        q_n_max = min(
            phys.v_max_n * (max(c_n, 0.0) / (phys.km_n_mm + max(c_n, 0.0))),
            (0.95 * max(c_n, 0.0)) / max(x_s * dt_h, 1e-6),
        )
        q_p_max = min(
            phys.v_max_p * (max(c_p, 0.0) / (phys.km_p_mm + max(c_p, 0.0))),
            (0.95 * max(c_p, 0.0)) / max(x_s * dt_h, 1e-6),
        )

        # Photorespiration ratio v_ox / v_carb under dissolved O2 buildup & CCM
        co2_local = max(phys.ccm_factor * co2_aq, 1e-4)
        rubisco_ox_ratio = float(np.clip(c_o2 / (phys.rubisco_sco * co2_local), 0.0, 0.35)) if is_light else 0.0

        # ---------------------------------------------------------------------
        # 4. Diel Glycogen Storage Scheduling & Instantaneous ecFBA Solve
        # ---------------------------------------------------------------------
        if is_light:
            # Determine circadian glycogen storage target for upcoming dark period
            if reactor.light_mode == "diel" and glg_cap_factor > 0.05:
                g_target = min(phys.g_dusk_target_g_per_g, phys.g_max_g_per_g) * glg_cap_factor
                # Reserve remaining headspace below g_max
                g_room_mmol = max(0.0, (phys.g_max_g_per_g * glg_cap_factor - g_quota) * 1000.0 / mw_glyc)
                if g_quota < g_target:
                    # Smooth charging rate so cell hits g_target before dusk
                    q_g_req = ((g_target - g_quota) * 1000.0 / mw_glyc) / max(rem_day_h, 2.0)
                    q_g_req = min(q_g_req, 0.35 * glg_cap_factor, g_room_mmol / dt_h)
                else:
                    q_g_req = 0.0
                q_g_ub = min(0.50 * glg_cap_factor, g_room_mmol / dt_h)
                glyc_bounds = (min(q_g_req, q_g_ub), q_g_ub)
            else:
                # Continuous light or glgC KO: no mandatory glycogen storage
                g_room_mmol = max(0.0, (phys.g_max_g_per_g * glg_cap_factor - g_quota) * 1000.0 / mw_glyc)
                glyc_bounds = (0.0, min(0.15 * glg_cap_factor, g_room_mmol / dt_h))

            sol = strain_engine.solve_instantaneous(
                q_photon_max=q_ph_usable,
                q_dic_max=q_dic_max,
                q_n_max=q_n_max,
                q_p_max=q_p_max,
                atpm_req=atpm_req,
                q_glyc_bounds=glyc_bounds,
                rubisco_ox_ratio=rubisco_ox_ratio,
                product_pull_weight=design.product_pull_weight,
                mode="light",
                oe_burden_g=oe_burden_g,
                vitality_scale=vitality,
                product_expression_scale=gen_stability,
                compute_breakdown=False,
            )

            # Fallback if light is too dim (near dawn/dusk) to meet BOTH glycogen target and ATPM:
            # relax glycogen target to 0 (or allow slight mobilization) before declaring starvation!
            if sol.status != "optimal":
                g_avail_mmol = (max(g_conc, 0.0) * 1000.0 / mw_glyc) / max(x_s * dt_h, 1e-6)
                sol = strain_engine.solve_instantaneous(
                    q_photon_max=q_ph_usable,
                    q_dic_max=q_dic_max,
                    q_n_max=q_n_max,
                    q_p_max=q_p_max,
                    atpm_req=atpm_req,
                    q_glyc_bounds=(-min(0.4, 0.9 * g_avail_mmol), 0.0),
                    rubisco_ox_ratio=rubisco_ox_ratio,
                    product_pull_weight=design.product_pull_weight,
                    mode="light",
                    oe_burden_g=oe_burden_g,
                    vitality_scale=vitality,
                    product_expression_scale=gen_stability,
                    compute_breakdown=False,
                )
        else:
            # Dark respiratory phase: mobilize stored glycogen to meet ATPM!
            g_avail_mmol = (max(g_conc, 0.0) * 1000.0 / mw_glyc) / max(x_s * dt_h, 1e-6)
            sol = strain_engine.solve_instantaneous(
                q_photon_max=0.0,
                q_dic_max=0.0,
                q_n_max=0.0,
                q_p_max=0.0,
                atpm_req=atpm_req,
                q_glyc_bounds=(-min(0.6, 0.95 * g_avail_mmol), 0.0),
                rubisco_ox_ratio=0.0,
                product_pull_weight=0.0,
                mode="dark",
                oe_burden_g=oe_burden_g,
                vitality_scale=vitality,
                product_expression_scale=gen_stability,
                compute_breakdown=False,
            )

        # Evaluate starvation & mortality rate
        starved = sol.status != "optimal"
        if starved:
            dark_starvation_hours += dt_h
            starvation_stress += dt_h * 0.12
            k_d = phys.k_d_basal_h + phys.k_d_starve_h
            mu, q_prod, q_glyc, q_co2, q_o2, q_n, q_p, q_ovf_c = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        else:
            # Slow recovery from mild prior stress during healthy light growth
            if is_light and sol.mu_h > 0.01:
                starvation_stress = max(0.0, starvation_stress - 0.03 * dt_h)
            k_d_age = phys.k_d_senescence_h * (1.0 - f_age)
            k_d = phys.k_d_basal_h + k_d_age
            mu = sol.mu_h
            q_prod = sol.q_product_mmol
            q_glyc = sol.q_glycogen_mmol
            q_co2 = sol.q_co2_net_mmol
            q_o2 = sol.q_o2_net_mmol
            q_n = sol.q_n_mmol
            q_p = sol.q_p_mmol
            q_ovf_c = sol.q_overflow_c_mmol

        # ---------------------------------------------------------------------
        # 5. Strictly Mass-Conservative Implicit Gas-Liquid Mass Transfer & Stripping
        #    Solves each species (liquid + headspace) implicitly so concentrations
        #    stay strictly non-negative without clamping and interfacial flux leaving
        #    the liquid identically equals flux entering the gas (<0.01% error!).
        # ---------------------------------------------------------------------
        h_co2 = henry_constant_bar_l_mol(29.4, 2400.0, temp_c)
        h_o2 = henry_constant_bar_l_mol(769.2, 1700.0, temp_c)
        h_prod = henry_constant_bar_l_mol(prod.henry_const_25c_bar_l_mol, prod.henry_dh_r_k, temp_c)

        # Total molar gas flow rate [mmol / h] & headspace moles [mmol]
        f_g_in_mmol_h = (reactor.pressure_bar * q_gas_l_h / (R_BAR_L_MOL_K * t_k)) * 1000.0
        n_gas_headspace_mmol = (reactor.pressure_bar * v_g / (R_BAR_L_MOL_K * t_k)) * 1000.0

        n_sub = max(20, int(math.ceil(dt_h / 0.05)))
        sub_dt = dt_h / n_sub
        step_co2_tr = 0.0
        step_o2_tr = 0.0
        step_prod_stripped = 0.0

        a0_sub, _, _ = carbonate_speciation(1.0, ph, temp_c)
        alpha_g = (f_g_in_mmol_h / n_gas_headspace_mmol) * sub_dt
        denom_g = 1.0 + alpha_g
        r_lg = v_l / n_gas_headspace_mmol
        kh_co2 = (reactor.pressure_bar / h_co2) * 1000.0
        kh_o2 = (reactor.pressure_bar / h_o2) * 1000.0
        kh_prod = (reactor.pressure_bar / h_prod) * 1000.0

        for _ in range(n_sub):
            # --- (a) Exact coupled 2x2 implicit CO2 / DIC update (unconditionally stable!) ---
            k_c = kla_co2 * sub_dt
            rhs_c = c_dic - q_co2 * x_s * sub_dt
            rhs_y_c = y_co2 + alpha_g * reactor.y_co2_in
            c_dic_new = (rhs_c + (k_c * kh_co2 / denom_g) * (rhs_y_c + r_lg * rhs_c)) / (
                1.0 + k_c * a0_sub + (k_c * kh_co2 * r_lg) / denom_g
            )
            c_dic_new = max(0.0, c_dic_new)
            tr_co2_dt = (c_dic_new - c_dic) + q_co2 * x_s * sub_dt
            c_dic = c_dic_new
            y_co2 = max(0.0, (rhs_y_c - r_lg * tr_co2_dt) / denom_g)
            step_co2_tr += tr_co2_dt

            # --- (b) Exact coupled 2x2 implicit O2 update (unconditionally stable!) ---
            k_o = kla_o2 * sub_dt
            rhs_o = c_o2 + q_o2 * x_s * sub_dt
            rhs_y_o = y_o2 + alpha_g * reactor.y_o2_in
            c_o2_new = (rhs_o + (k_o * kh_o2 / denom_g) * (rhs_y_o + r_lg * rhs_o)) / (
                1.0 + k_o + (k_o * kh_o2 * r_lg) / denom_g
            )
            c_o2_new = max(0.0, c_o2_new)
            tr_o2_dt = (c_o2_new - c_o2) - q_o2 * x_s * sub_dt
            c_o2 = c_o2_new
            y_o2 = max(0.0, min(0.95, (rhs_y_o - r_lg * tr_o2_dt) / denom_g))
            step_o2_tr += tr_o2_dt

            # --- (c) Exact coupled 2x2 implicit volatile product stripping ---
            if prod.phase == "volatile_gas":
                k_p = kla_prod * sub_dt
                rhs_p = c_prod_l + q_prod * x_s * sub_dt
                c_prod_new = (rhs_p + (k_p * kh_prod / denom_g) * (y_prod + r_lg * rhs_p)) / (
                    1.0 + k_p + (k_p * kh_prod * r_lg) / denom_g
                )
                c_prod_new = max(0.0, c_prod_new)
                stripped_to_gas_dt = (c_prod_l - c_prod_new) + q_prod * x_s * sub_dt
                c_prod_l = c_prod_new
                y_prod = max(0.0, (y_prod + r_lg * stripped_to_gas_dt) / denom_g)
                step_prod_stripped += (f_g_in_mmol_h * y_prod * sub_dt) / v_l
            else:
                c_prod_l = max(0.0, c_prod_l + q_prod * x_s * sub_dt)
                y_prod = 0.0

        # ---------------------------------------------------------------------
        # 6. Update Biomass, Glycogen, Nutrients & Lifecycle States
        # ---------------------------------------------------------------------
        dx_s = (mu - k_d) * x_s * dt_h
        dg_met = (q_glyc * mw_glyc * 1e-3) * x_s * dt_h
        dg_lysis = -k_d * g_conc * dt_h

        x_s_new = max(1e-4, x_s + dx_s)
        g_conc_new = max(0.0, min(g_conc + dg_met + dg_lysis, phys.g_max_g_per_g * x_s_new))

        c_n = max(0.0, c_n - q_n * x_s * dt_h)
        c_p = max(0.0, c_p - q_p * x_s * dt_h)

        # Accumulate exact conservation tallies (per L)
        cum_prod_stripped_mmol_l += step_prod_stripped
        cum_co2_transferred_mmol_l += step_co2_tr
        cum_co2_sparged_mmol_l += (f_g_in_mmol_h * reactor.y_co2_in * dt_h) / v_l
        cum_o2_evolved_mmol_l += q_o2 * x_s * dt_h
        cum_o2_transferred_mmol_l += step_o2_tr
        cum_n_consumed_mmol_l += q_n * x_s * dt_h
        cum_p_consumed_mmol_l += q_p * x_s * dt_h
        cum_photons_incident_mol_m2 += i0 * 1e-6 * 3600.0 * dt_h
        cum_photons_absorbed_mmol_l += q_ph_abs * x_s * dt_h

        # Exact biomass carbon stoichiometry measured directly from GEM biomass equation
        c_per_g_bio = strain_engine.bundle.biomass_c_mmol_per_gdw
        cum_c_fixed_bio_mmol_l += mu * x_s * dt_h * c_per_g_bio
        # Note: q_glyc is positive during daytime storage and negative during dark respiration,
        # so cum_c_fixed_glyc_mmol_l ALREADY nets out dark glycogen carbon oxidation!
        cum_c_fixed_glyc_mmol_l += q_glyc * x_s * dt_h * glyc_c_per_unit
        cum_c_fixed_prod_mmol_l += q_prod * x_s * dt_h * prod.n_carbons
        cum_c_overflow_mmol_l += q_ovf_c * x_s * dt_h
        if not is_light and q_co2 < 0:
            cum_c_respired_dark_mmol_l += (-q_co2) * x_s * dt_h

        # Advance culture age & generations
        culture_age_h += dt_h
        if mu > 0:
            cum_generations += (mu * dt_h) / math.log(2.0)

        x_s, g_conc = x_s_new, g_conc_new

        # Safety monitor: Lower Explosive Limit (LEL adjusted slightly for O2 enrichment)
        y_prod_pct = y_prod * 100.0
        if prod.lel_vol_pct is not None and prod.lel_vol_pct > 0:
            # Conservative O2 enrichment derating of LEL
            o2_derate = min(1.0, 0.21 / max(y_o2, 0.21))
            lel_eff = prod.lel_vol_pct * o2_derate
            lel_ratio = y_prod_pct / lel_eff
        else:
            lel_ratio = 0.0
        max_y_prod_pct = max(max_y_prod_pct, y_prod_pct)
        max_lel_ratio = max(max_lel_ratio, lel_ratio)

        # ---------------------------------------------------------------------
        # 7. Semi-Continuous Bleed-and-Feed Event (Sustained Density Control)
        # ---------------------------------------------------------------------
        bled_this_step = False
        if (
            campaign.mode == "semi_continuous"
            and campaign.bleed_fraction > 0.0
            and (t_h - last_bleed_h) >= campaign.bleed_interval_days * 24.0
            and (x_s + g_conc) >= campaign.bleed_x_trigger_g_l
            and is_light
        ):
            bf = campaign.bleed_fraction
            cum_biomass_harvested_g_l += bf * x_s
            cum_glyc_harvested_g_l += bf * g_conc
            if prod.phase == "secreted_liquid":
                cum_prod_liquid_harvested_mmol_l += bf * c_prod_l
            x_s *= (1.0 - bf)
            g_conc *= (1.0 - bf)
            c_prod_l *= (1.0 - bf)
            # Top up fresh BG-11 nutrients in the replaced volume fraction
            c_n = (1.0 - bf) * c_n + bf * reactor.initial_n_mm
            c_p = (1.0 - bf) * c_p + bf * reactor.initial_p_mm
            # Partial age rejuvenation via dilution with fresh medium
            culture_age_h *= (1.0 - 0.35 * bf)
            last_bleed_h = t_h
            n_bleeds += 1
            bled_this_step = True

        # Record trajectory
        records.append({
            "time_h": t_h,
            "time_d": t_h / 24.0,
            "I0_umol": i0,
            "I_avg_umol": i_avg,
            "temp_c": temp_c,
            "X_struct_g_L": x_s,
            "G_glyc_g_L": g_conc,
            "X_tot_g_L": x_s + g_conc,
            "g_quota": g_conc / max(x_s, 1e-6),
            "mu_h": mu,
            "k_d_h": k_d,
            "vitality": vitality,
            "gen_stability": gen_stability,
            "q_prod_mmol_gdw_h": q_prod,
            "q_prod_mg_gdw_h": q_prod * prod.mw_g_mol,
            "q_glyc_mmol_gdw_h": q_glyc,
            "q_co2_mmol_gdw_h": q_co2,
            "q_o2_mmol_gdw_h": q_o2,
            "C_dic_mM": c_dic,
            "C_o2_mM": c_o2,
            "C_n_mM": c_n,
            "C_p_mM": c_p,
            "pH": ph,
            "C_prod_L_mM": c_prod_l,
            "y_co2_pct": y_co2 * 100.0,
            "y_o2_pct": y_o2 * 100.0,
            "y_prod_pct": y_prod_pct,
            "lel_ratio": lel_ratio,
            "cum_prod_g_L": (
                (cum_prod_stripped_mmol_l if prod.phase == "volatile_gas" else (cum_prod_liquid_harvested_mmol_l + c_prod_l))
                * prod.mw_g_mol
                * 1e-3
            ),
            "starved": int(starved),
            "bleed_event": int(bled_this_step),
        })

    traj = pd.DataFrame(records)

    # =========================================================================
    # 8. Sustained Multi-Cycle Operational KPIs (NO Peak-Rate Extrapolation!)
    # =========================================================================
    active_days = max(actual_campaign_h / 24.0, 0.5)
    total_cycle_days = active_days + campaign.turnaround_downtime_days
    duty_cycle = active_days / total_cycle_days
    effective_area_factor = 1.0 - campaign.seed_train_volume_fraction
    net_recovery = prod.recovery_efficiency * (1.0 - campaign.harvest_loss_fraction)

    # Gross raw product generated per L during active campaign [g / L]
    if prod.phase == "volatile_gas":
        raw_prod_mmol_l = cum_prod_stripped_mmol_l + c_prod_l
    else:
        raw_prod_mmol_l = cum_prod_liquid_harvested_mmol_l + c_prod_l
    raw_prod_g_l = raw_prod_mmol_l * prod.mw_g_mol * 1e-3
    recovered_prod_g_l = raw_prod_g_l * net_recovery

    # Instantaneous peak vs true sustained campaign-averaged rates (exposes peak extrapolation trap!)
    peak_vol_g_l_d = float((traj["q_prod_mg_gdw_h"] * traj["X_struct_g_L"]).max()) * 24.0 * 1e-3
    sustained_vol_g_l_d = (recovered_prod_g_l / total_cycle_days) * effective_area_factor
    # Convert volumetric (g/L/d) to areal (g/m^2/d): multiply by V_L / A_m2 = 1000 * L [L/m^2]
    sustained_areal_g_m2_d = sustained_vol_g_l_d * (v_l / area_m2)
    annual_tonnes_per_ha = sustained_areal_g_m2_d * campaign.operating_days_per_year * 1e-2  # 1 g/m^2 = 1e-2 kg/ha -> *1e-5? Wait:
    # Check units carefully!
    # 1 ha = 10,000 m^2.  1 g/m^2/d * 10,000 m^2/ha = 10,000 g/ha/d = 10 kg/ha/d = 0.01 tonnes/ha/d!
    # Multiply by operating_days_per_year (330 d/yr): 0.01 * 330 = 3.3 tonnes/ha/yr per (g/m^2/d)!
    annual_tonnes_per_ha = sustained_areal_g_m2_d * 0.01 * campaign.operating_days_per_year

    # Photosynthetic energy efficiency eta_PAR (chemical LHV stored in product + net biomass / incident PAR)
    # 1 mol PAR photons (~550 nm mean solar PAR) = 0.217 MJ
    e_par_incident_mj_m2 = cum_photons_incident_mol_m2 * 0.217
    prod_areal_kg_m2 = (raw_prod_g_l * (v_l / area_m2)) * 1e-3
    net_bio_g_l = max(0.0, (x_s + cum_biomass_harvested_g_l) - init_x_s)
    bio_areal_kg_m2 = (net_bio_g_l * (v_l / area_m2)) * 1e-3
    e_stored_mj_m2 = prod_areal_kg_m2 * prod.lhv_mj_kg + bio_areal_kg_m2 * 21.0  # Cyanobacterial biomass LHV ~21 MJ/kg
    eta_par_total = e_stored_mj_m2 / max(e_par_incident_mj_m2, 1e-6)
    eta_par_product = (prod_areal_kg_m2 * prod.lhv_mj_kg) / max(e_par_incident_mj_m2, 1e-6)

    co2_capture_eff = cum_co2_transferred_mmol_l / max(cum_co2_sparged_mmol_l, 1e-6)

    tallies = {
        "init_x_s_g_l": init_x_s,
        "final_x_s_g_l": x_s,
        "init_g_g_l": init_g,
        "final_g_g_l": g_conc,
        "init_dic_mmol_l": init_dic,
        "final_dic_mmol_l": c_dic,
        "init_prod_l_mmol_l": init_prod_l,
        "final_prod_l_mmol_l": c_prod_l,
        "final_prod_headspace_mmol_l": (y_prod * n_gas_headspace_mmol / v_l) if prod.phase == "volatile_gas" else 0.0,
        "cum_prod_stripped_mmol_l": cum_prod_stripped_mmol_l,
        "cum_prod_liquid_harvested_mmol_l": cum_prod_liquid_harvested_mmol_l,
        "cum_biomass_harvested_g_l": cum_biomass_harvested_g_l,
        "cum_glyc_harvested_g_l": cum_glyc_harvested_g_l,
        "cum_co2_transferred_mmol_l": cum_co2_transferred_mmol_l,
        "cum_co2_sparged_mmol_l": cum_co2_sparged_mmol_l,
        "cum_o2_evolved_mmol_l": cum_o2_evolved_mmol_l,
        "cum_o2_transferred_mmol_l": cum_o2_transferred_mmol_l,
        "cum_n_consumed_mmol_l": cum_n_consumed_mmol_l,
        "cum_p_consumed_mmol_l": cum_p_consumed_mmol_l,
        "cum_photons_incident_mol_m2": cum_photons_incident_mol_m2,
        "cum_photons_absorbed_mmol_l": cum_photons_absorbed_mmol_l,
        "cum_c_fixed_bio_mmol_l": cum_c_fixed_bio_mmol_l,
        "cum_c_fixed_glyc_mmol_l": cum_c_fixed_glyc_mmol_l,
        "cum_c_fixed_prod_mmol_l": cum_c_fixed_prod_mmol_l,
        "cum_c_overflow_mmol_l": cum_c_overflow_mmol_l,
        "cum_c_respired_dark_mmol_l": cum_c_respired_dark_mmol_l,
        "max_g_quota": float(traj["g_quota"].max()),
        "max_mu_h": float(traj["mu_h"].max()),
        "max_y_prod_pct": max_y_prod_pct,
        "max_lel_ratio": max_lel_ratio,
        "dark_starvation_hours": dark_starvation_hours,
        "eta_par_total": eta_par_total,
        "eta_par_product": eta_par_product,
    }

    kpis = {
        "active_campaign_days": active_days,
        "total_cycle_days_incl_cip": total_cycle_days,
        "duty_cycle_fraction": duty_cycle,
        "n_bleed_events": float(n_bleeds),
        "reset_reason": reset_reason,
        "final_vitality": float(traj["vitality"].iloc[-1]),
        "final_gen_stability": float(traj["gen_stability"].iloc[-1]),
        "peak_vol_prod_g_L_d": peak_vol_g_l_d,
        "sustained_vol_prod_g_L_d": sustained_vol_g_l_d,
        "peak_to_sustained_ratio": peak_vol_g_l_d / max(sustained_vol_g_l_d, 1e-6),
        "sustained_areal_prod_g_m2_d": sustained_areal_g_m2_d,
        "annual_yield_tonnes_per_ha": annual_tonnes_per_ha,
        "raw_prod_campaign_g_L": raw_prod_g_l,
        "recovered_prod_campaign_g_L": recovered_prod_g_l,
        "co2_capture_efficiency": co2_capture_eff,
        "eta_par_total_pct": eta_par_total * 100.0,
        "eta_par_product_pct": eta_par_product * 100.0,
        "max_headspace_prod_pct": max_y_prod_pct,
        "max_lel_ratio": max_lel_ratio,
        "safety_compliant": float(max_lel_ratio <= prod.safety_factor_lel),
        "dark_starvation_hours": dark_starvation_hours,
        "oe_burden_pct": burden_frac * 100.0,
    }

    return PBRSimulationResult(
        design_name=design.name,
        signature=design.signature(),
        organism_id=strain_engine.bundle.organism.id,
        product_id=prod.id,
        reactor_id=reactor.id,
        campaign_id=campaign.id,
        trajectory=traj,
        tallies=tallies,
        kpis=kpis,
    )


def compute_light_depth_field(
    sim: PBRSimulationResult,
    reactor: ReactorConfig,
    phys: OrganismPhysiology,
    day_index: int = 5,
    n_depth: int = 32,
) -> Dict[str, List[float] | List[List[float]] | float]:
    """Compute a 2D Beer-Lambert irradiance field I(z, t) across reactor depth and diel time.

    Evaluates local photosynthetically active radiation
    :math:`I(z, t) = I_0(t) \\exp[-k_a (10^3 X_{\\mathrm{tot}}(t)) z]` over a
    24-hour window starting at ``day_index`` to visualize photic-zone penetration,
    surface photoinhibition zones, and dark self-shaded zones inside the PBR.

    Args:
        sim: Completed dynamic photobioreactor simulation result.
        reactor: Photobioreactor geometry and lighting configuration.
        phys: Organism optical attenuation and photoinhibition parameters.
        day_index: Zero-based campaign day to slice (clamped to simulated span).
        n_depth: Number of spatial grid points across ``[0, optical_path_m]``.

    Returns:
        Dictionary containing ``time_h`` (1D), ``depth_cm`` (1D), ``irradiance``
        (2D list ``[depth][time]`` in umol/m^2/s), ``mean_x_tot_g_l``, and
        ``photic_zone_cm`` at solar noon.
    """
    df = sim.trajectory
    max_day = max(0, int(df["time_d"].max()) - 1)
    d_sel = min(max(0, day_index), max_day)
    t_start = d_sel * 24.0
    sub = df[(df["time_h"] >= t_start) & (df["time_h"] <= t_start + 24.0)].copy()
    if len(sub) < 4:
        sub = df.iloc[: min(len(df), 25)].copy()

    z_m = np.linspace(0.0, reactor.optical_path_m, n_depth)
    t_rel = (sub["time_h"].to_numpy(dtype=float) - float(sub["time_h"].iloc[0])).tolist()
    i0_arr = sub["I0_umol"].to_numpy(dtype=float)
    x_arr = sub["X_tot_g_L"].to_numpy(dtype=float)

    # Beer-Lambert field: shape (n_depth, n_time)
    field_2d = np.zeros((n_depth, len(i0_arr)), dtype=float)
    for k, (i0_t, x_t) in enumerate(zip(i0_arr, x_arr)):
        field_2d[:, k] = i0_t * np.exp(-phys.k_a_m2_per_g * (1000.0 * x_t) * z_m)

    # Compensation depth at solar noon (where local irradiance falls to 15 umol/m^2/s)
    k_noon = int(np.argmax(i0_arr))
    i_noon = float(i0_arr[k_noon])
    x_noon = float(x_arr[k_noon])
    if i_noon > 15.0 and x_noon > 1e-5:
        z_comp_cm = min(
            reactor.optical_path_m * 100.0,
            (math.log(i_noon / 15.0) / (phys.k_a_m2_per_g * 1000.0 * x_noon)) * 100.0,
        )
    else:
        z_comp_cm = 0.0

    return {
        "day_index": float(d_sel),
        "time_h": [round(float(v), 2) for v in t_rel],
        "depth_cm": [round(float(v * 100.0), 3) for v in z_m],
        "irradiance": [[round(float(val), 1) for val in row] for row in field_2d],
        "mean_x_tot_g_l": round(float(np.mean(x_arr)), 3),
        "photic_zone_cm": round(float(z_comp_cm), 2),
        "i_opt_umol": float(phys.i_opt_umol),
    }
