"""Typed configuration dataclasses for CyanoTwin.

Defines the plug-in schema decoupling organism genome-scale models, target
biochemical products, genetic perturbations, photobioreactor physics, and
multi-cycle operational campaigns from the core simulation engines.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Literal, Optional


@dataclass
class OrganismPhysiology:
    """Literature-grounded physiological & biophysical constants for a cyanobacterial chassis."""

    p_met_g_per_gdw: float = 0.38          # Metabolic proteome budget (g protein / gDW_s)
    k_a_m2_per_g: float = 0.22             # Specific PAR attenuation coefficient (m^2 / gDW)
    atpm_light: float = 1.5                # Non-growth ATP maintenance in light (mmol ATP / gDW / h)
    atpm_dark: float = 0.8                 # Non-growth ATP maintenance in dark (mmol ATP / gDW / h)
    mu_max_lit_h: float = 0.11             # Literature upper bound on growth rate (h^-1)
    g_max_g_per_g: float = 0.50            # Max intracellular glycogen quota (g_glyc / gDW_s)
    g_dusk_target_g_per_g: float = 0.18    # Target dusk glycogen quota for diel survival (g_glyc / gDW_s)
    # Cardinal Temperature Model with Inflection (Rosso et al., 1993)
    t_min_c: float = 12.0
    t_opt_c: float = 32.0
    t_max_c: float = 44.0
    # Light-response / photoinhibition (Peeters-Eilers / Haldane)
    i_opt_umol: float = 450.0              # Optimal irradiance (umol photons / m^2 / s)
    beta_photoinhib: float = 0.35          # Photoinhibition shape factor (dimensionless)
    d1_repair_atp_coeff: float = 0.0025    # Extra ATPM per (umol/m^2/s above i_opt)
    # Nutrient uptake Monod affinities (mM)
    km_dic_mm: float = 0.05                # Dissolved inorganic carbon half-saturation (mM)
    km_n_mm: float = 0.10                  # Nitrogen source half-saturation (mM)
    km_p_mm: float = 0.02                  # Phosphate half-saturation (mM)
    v_max_dic: float = 12.0                # Max DIC uptake (mmol C / gDW / h)
    v_max_n: float = 2.0                   # Max N uptake (mmol N / gDW / h)
    v_max_p: float = 0.3                   # Max P uptake (mmol P / gDW / h)
    # Carbon Concentrating Mechanism (CCM) & RuBisCO selectivity
    ccm_factor: float = 150.0              # Carboxysome [CO2]_local / [CO2]_bulk ratio
    rubisco_sco: float = 55.0              # Cyanobacterial Form IB RuBisCO specificity S_c/o
    # Elemental biomass composition (g element / gDW_s)
    carbon_content_g_per_g: float = 0.48
    nitrogen_content_g_per_g: float = 0.095
    phosphorus_content_g_per_g: float = 0.012
    # Culture lifecycle & senescence parameters
    tau_lag_h: float = 6.0                 # Inoculum acclimation time constant (h)
    k_d_basal_h: float = 0.0012            # Basal cell lysis/death rate (h^-1)
    k_d_starve_h: float = 0.035            # Death rate when dark ATPM fails (glycogen exhausted) (h^-1)
    k_d_senescence_h: float = 0.0045       # Additional mortality rate at old culture age (h^-1)
    tau_senescence_d: float = 18.0         # Characteristic onset age for senescence (days)
    senescence_hill_n: float = 3.0         # Sharpness of age-driven senescence transition
    k_revert_per_gen: float = 0.004        # Genetic instability / reversion per generation * burden


@dataclass
class OrganismConfig:
    """Adapter mapping canonical biological roles onto a curated SBML genome-scale model."""

    id: str
    name: str
    model_id: str
    sbml_url: str
    sbml_local_path: str
    roles: Dict[str, str]
    physiology: OrganismPhysiology = field(default_factory=OrganismPhysiology)
    # Maps human-readable target names (e.g. 'dxs', 'glgC', 'phaEC') to lists of reaction IDs
    known_targets: Dict[str, List[str]] = field(default_factory=dict)
    # Optional custom exchange bounds to enforce strict photoautotrophy
    photoauto_medium_overrides: Dict[str, float] = field(default_factory=dict)
    notes: str = ""


@dataclass
class HeterologousReactionSpec:
    """Definition of a single enzymatic reaction to add for a target product pathway."""

    rxn_id: str
    name: str
    # Metabolite IDs (resolved via OrganismConfig.roles or literal BiGG IDs) -> stoichiometry
    stoichiometry: Dict[str, float]
    lower_bound: float = 0.0
    upper_bound: float = 1000.0
    gene_id: str = "het_gene"
    enzyme_name: str = ""
    enzyme_mw_kda: float = 65.0
    kcat_s_inv: float = 1.0
    kcat_log10_sd: float = 0.35            # CatPred-style epistemic+aleatoric uncertainty (log10)
    km_mm: float = 1.0
    dg0_prime_kj_mol: float = -20.0        # Fallback if equilibrator-api is unavailable
    source_organism: str = ""
    uniprot_id: str = ""
    smiles_substrate: str = ""
    protein_sequence_hint: str = ""        # Optional sequence snippet / ID for CatPred export


@dataclass
class ProductConfig:
    """Biochemical, thermodynamic, phase-equilibrium, safety, and economic properties of a product."""

    id: str
    name: str
    formula: str
    mw_g_mol: float
    n_carbons: int
    degree_of_reduction: float             # e- equivalents per mole product
    lhv_mj_kg: float                       # Lower heating value (MJ/kg) for eta_PAR check
    phase: Literal["volatile_gas", "secreted_liquid", "intracellular"]
    boiling_point_c: float
    # Henry's law constant H_cp(25 C) in bar * L / mol  (p_i = H * C_L_mol_L)
    henry_const_25c_bar_l_mol: float
    henry_dh_r_k: float                    # -d(ln H)/d(1/T) in K (positive = higher H at higher T)
    diffusivity_ratio_to_o2: float = 0.55  # D_product / D_O2 in water -> kLa scales as sqrt(ratio)
    # Process safety & inhibition
    lel_vol_pct: Optional[float] = None    # Lower explosive limit in air (vol%), None if non-flammable
    safety_factor_lel: float = 0.25        # Max allowable headspace fraction = 0.25 * LEL
    toxicity_ic50_g_l: float = 50.0        # Liquid concentration causing 50% growth inhibition (g/L)
    # Downstream recovery & economics
    recovery_efficiency: float = 0.85      # Condenser/adsorber or extraction recovery fraction
    recovery_energy_mj_per_kg: float = 8.0 # Separation energy intensity (MJ / kg recovered product)
    market_price_usd_per_kg: float = 2.50
    # Target exchange reaction ID added to GEM
    exchange_rxn_id: str = "EX_product_e"
    product_met_id: str = "product_c"
    pathway_reactions: List[HeterologousReactionSpec] = field(default_factory=list)
    # Alternative orthologs for the key heterologous enzyme (CatPred ortholog-swap screening!)
    ortholog_library: Dict[str, Dict[str, float | str]] = field(default_factory=dict)


@dataclass
class GeneticEdit:
    """Single CatPred/ecFBA-compatible genetic modification."""

    target: str                            # Key in OrganismConfig.known_targets or heterologous rxn_id
    mode: Literal["KO", "KD", "OE", "ORTHOLOG"]
    factor: float = 1.0                    # KD: fraction remaining (0..1); OE: fold-change (>1); KO: 0.0
    ortholog_key: Optional[str] = None     # Used when mode == "ORTHOLOG"

    def label(self) -> str:
        """Format a compact human-readable notation for this genetic edit.

        Returns:
            Compact biological notation (e.g., ``ΔphaEC``, ``glgC↓(55%)``,
            ``dxs↑(2.5x)``, or ``ispS[EgIspS]``).
        """
        if self.mode == "KO":
            return f"Δ{self.target}"
        if self.mode == "KD":
            return f"{self.target}↓({int(self.factor*100)}%)"
        if self.mode == "OE":
            return f"{self.target}↑({self.factor:.1f}x)"
        if self.mode == "ORTHOLOG":
            return f"{self.target}[{self.ortholog_key}]"
        return f"{self.target}:{self.mode}"


@dataclass
class StrainDesign:
    """A complete candidate genetic configuration composed of one or more GeneticEdits."""

    name: str
    edits: List[GeneticEdit] = field(default_factory=list)
    description: str = ""
    # Target carbon partitioning weight in ecFBA objective (product_weight in [0, 1])
    # Represents engineered metabolic pull / regulatory rewiring toward product vs growth
    product_pull_weight: float = 0.35

    def signature(self) -> str:
        """Concatenate all genetic edits into a canonical strain signature.

        Returns:
            ``+``-joined edit labels, or ``"WT_base"`` when unmodified.
        """
        if not self.edits:
            return "WT_base"
        return "+".join(e.label() for e in self.edits)


@dataclass
class ReactorConfig:
    """Physical geometry, lighting, gas-liquid transport, and climate settings for a PBR."""

    id: str
    name: str
    geometry: Literal["flat_panel", "tubular"] = "flat_panel"
    volume_l: float = 1000.0               # Liquid working volume per module (L)
    optical_path_m: float = 0.05           # Optical depth / tube diameter (m)
    headspace_fraction: float = 0.15       # V_G / V_L ratio
    # Lighting
    light_mode: Literal["diel", "continuous"] = "diel"
    i_max_umol: float = 1200.0             # Peak solar noon PAR (umol photons / m^2 / s)
    photoperiod_h: float = 14.0            # Daylight duration (h / 24 h)
    # Thermal regime
    t_day_c: float = 32.0
    t_night_c: float = 22.0
    # Gas sparging & mass transfer
    sparge_vvm: float = 0.25               # Gas flowrate (L_gas / L_liq / min)
    y_co2_in: float = 0.025                # Inlet CO2 mole fraction (e.g. 2.5% enriched / flue mix)
    y_o2_in: float = 0.205                 # Inlet O2 mole fraction
    kla_o2_h: float = 45.0                 # Volumetric O2 mass transfer coefficient (h^-1)
    pressure_bar: float = 1.05
    # Aqueous chemistry / pH
    ph_control: Literal["co2_stat", "buffered", "uncontrolled"] = "co2_stat"
    ph_setpoint: float = 7.8
    alkalinity_meq_l: float = 15.0         # Carbonate alkalinity (mM charge eq)
    # Initial conditions (BG-11 style medium)
    initial_x_g_l: float = 0.15            # Initial structural biomass (gDW_s / L)
    initial_g_quota: float = 0.10          # Initial glycogen quota (g_glyc / gDW_s)
    initial_n_mm: float = 17.6             # BG-11 NaNO3 concentration (17.6 mM)
    initial_p_mm: float = 0.23             # BG-11 K2HPO4 concentration (0.23 mM, or boosted fed-batch)
    # Power consumption
    blower_power_w_per_m3: float = 35.0    # Sparging / airlift pneumatic power (W / m^3)
    mixing_power_w_per_m3: float = 15.0    # Aux circulation / thermal control power (W / m^3)

    @property
    def illuminated_area_m2(self) -> float:
        """Compute illuminated reactor surface area from volume and optical path.

        Uses the geometric relation :math:`A = V / L` with working volume
        converted from liters to cubic meters.

        Returns:
            Illuminated surface area in square meters.
        """
        return (self.volume_l * 1e-3) / self.optical_path_m


@dataclass
class CampaignConfig:
    """Multi-cycle operational & scale-up campaign parameters (no peak-rate extrapolation!)."""

    id: str
    name: str
    mode: Literal["batch", "semi_continuous"] = "semi_continuous"
    cycle_days: float = 21.0               # Length of a single batch or total campaign before full CIP
    operating_days_per_year: float = 330.0 # Calendar days accounting for seasonal/maintenance outages
    turnaround_downtime_days: float = 1.5  # Drain, CIP cleaning, sterilization, refill downtime (days)
    seed_train_volume_fraction: float = 0.08  # Fraction of plant area/volume dedicated to inoculum train
    bleed_fraction: float = 0.35           # Fraction of liquid replaced during semi-continuous harvest
    bleed_interval_days: float = 3.0       # Days between semi-continuous bleed-and-feed events
    bleed_x_trigger_g_l: float = 2.2       # Trigger bleed when X_tot exceeds this density (light optimum)
    vitality_reset_threshold: float = 0.55 # Force full culture reset if physiological vitality drops below
    harvest_loss_fraction: float = 0.03    # Operational fugitive/sampling loss fraction
    target_plant_tonnes_per_year: float = 100.0
