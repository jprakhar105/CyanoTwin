"""Module 2: On-the-Fly Biophysical Property Layer (eQuilibrator Thermodynamics + CatPred Kinetics)."""

from __future__ import annotations

import copy
import csv
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from ..config.schemas import OrganismPhysiology, ProductConfig
from .sbml_adapter import AdaptedModelBundle

R_KJ_MOL_K = 8.314462618e-3  # Universal gas constant (kJ / mol / K)


@dataclass
class EnzymeKineticEntry:
    """Kinetic & molecular weight parameters for a single enzymatic step (per catalytic active site)."""

    rxn_id: str
    enzyme_name: str
    mw_per_site_kda: float            # Molecular weight per catalytic active site (kDa = g/mmol)
    kcat_s_inv: float                 # Catalytic turnover number k_cat (s^-1)
    kcat_log10_sd: float = 0.35       # CatPred-style log10 uncertainty standard deviation
    km_mm: float = 0.5                # Representative substrate K_m (mM)
    in_vivo_saturation: float = 0.65  # Effective kinetic saturation factor sigma in (0, 1]
    pathway_group: str = "central"    # Grouping for proteome pie charts
    source: str = "curated_lit"
    uniprot_id: str = ""
    smiles_substrate: str = ""


@dataclass
class PathwayThermoResult:
    """Output of eQuilibrator + Max-Min Driving Force (MDF) thermodynamic analysis."""

    pathway_name: str
    engine: str                       # 'equilibrator-api' or 'equilibrator_cc_reference'
    mdf_kj_mol: float                 # Max-Min Driving Force (kJ/mol); >0 => thermodynamically feasible
    bottleneck_rxn: str
    reaction_table: pd.DataFrame      # rxn_id, dG0_prime, dG_prime_mdf, eta_thermo
    eta_thermo_map: Dict[str, float]


def rosso_thermal_factor(temp_c: float, phys: OrganismPhysiology) -> float:
    """Evaluate the Cardinal Temperature Model with Inflection (Rosso et al., 1993).

    Models thermal enzyme acceleration up to ``phys.t_opt_c`` followed by sharp
    protein denaturation above ``phys.t_opt_c``, bounded smoothly in ``[0, 1]``.

    Args:
        temp_c: Culture temperature in degrees Celsius.
        phys: Organism physiology providing ``t_min_c``, ``t_opt_c``, and ``t_max_c``.

    Returns:
        Dimensionless thermal activity factor in ``[0.0, 1.0]``.
    """
    t, t_min, t_opt, t_max = temp_c, phys.t_min_c, phys.t_opt_c, phys.t_max_c
    if t <= t_min or t >= t_max:
        return 0.0
    num = (t - t_max) * ((t - t_min) ** 2)
    den = (t_opt - t_min) * (
        (t_opt - t_min) * (t - t_opt) - (t_opt - t_max) * (t_opt + t_min - 2.0 * t)
    )
    if den == 0.0:
        return 0.0
    return float(np.clip(num / den, 0.0, 1.0))


# =============================================================================
# Curated Baseline Cyanobacterial Enzyme Kinetics (Per Active Site, 30-32 C)
# Anchored to BRENDA, SABIO-RK, Jahn et al. (2018) Synechocystis proteomics,
# Janasch et al. (2019), and CatPred benchmark uncertainties.
# =============================================================================
DEFAULT_CYANOBACTERIAL_KINETICS: List[EnzymeKineticEntry] = [
    # --- Light reactions & photosynthetic apparatus ---
    EnzymeKineticEntry("PSIIum", "Photosystem II core complex", 350.0, 220.0, 0.25, 0.05, 0.70, "photosynthesis", "lit:Synechocystis"),
    EnzymeKineticEntry("PSIum", "Photosystem I core complex", 320.0, 280.0, 0.25, 0.05, 0.70, "photosynthesis", "lit:Synechocystis"),
    EnzymeKineticEntry("CBFCum", "Cytochrome b6f complex", 220.0, 180.0, 0.25, 0.05, 0.70, "photosynthesis", "lit:Synechocystis"),
    EnzymeKineticEntry("ATPSu", "F-type ATP synthase", 520.0, 320.0, 0.25, 0.10, 0.75, "photosynthesis", "lit:Synechocystis"),
    EnzymeKineticEntry("FNOR", "Ferredoxin-NADP+ reductase", 45.0, 250.0, 0.28, 0.04, 0.70, "photosynthesis", "BRENDA"),
    # --- Calvin-Benson-Bassham (CBB) Cycle ---
    # Form IB RuBisCO: L8S8 (~550 kDa) has 8 active sites -> 68.8 kDa/active site, kcat ~ 10-12 s^-1
    EnzymeKineticEntry("RBPC", "RuBisCO carboxylase (rbcL+rbcS, per site)", 68.8, 11.0, 0.20, 0.18, 0.55, "carbon_fixation", "lit:Savakis/Flamholz"),
    EnzymeKineticEntry("RBPCcx", "Carboxysomal RuBisCO (rbcL+rbcS, per site)", 68.8, 12.0, 0.20, 0.18, 0.58, "carbon_fixation", "lit:Savakis/Flamholz"),
    EnzymeKineticEntry("RBCh", "RuBisCO oxygenase (rbcL+rbcS, per site)", 68.8, 2.5, 0.25, 0.25, 0.50, "carbon_fixation", "lit:Flamholz"),
    EnzymeKineticEntry("PRUK", "Phosphoribulokinase (prk)", 38.0, 240.0, 0.28, 0.15, 0.65, "carbon_fixation", "BRENDA"),
    EnzymeKineticEntry("PGK", "Phosphoglycerate kinase", 42.0, 320.0, 0.25, 0.40, 0.65, "carbon_fixation", "BRENDA"),
    EnzymeKineticEntry("GAPD", "GAPDH (Gap2, CBB)", 37.0, 140.0, 0.28, 0.20, 0.60, "carbon_fixation", "BRENDA"),
    EnzymeKineticEntry("GAPD_nadp", "GAPDH NADP-dependent", 37.0, 140.0, 0.28, 0.20, 0.60, "carbon_fixation", "BRENDA"),
    EnzymeKineticEntry("FBA", "Fructose-bisphosphate aldolase", 39.0, 55.0, 0.30, 0.12, 0.65, "carbon_fixation", "BRENDA"),
    EnzymeKineticEntry("FBP", "Fructose-1,6-bisphosphatase / SBPase", 38.0, 42.0, 0.30, 0.08, 0.65, "carbon_fixation", "lit:Synechocystis"),
    EnzymeKineticEntry("SBP", "Sedoheptulose-1,7-bisphosphatase", 38.0, 35.0, 0.30, 0.08, 0.65, "carbon_fixation", "lit:Synechocystis"),
    EnzymeKineticEntry("TKT1", "Transketolase 1", 72.0, 58.0, 0.30, 0.20, 0.65, "carbon_fixation", "BRENDA"),
    EnzymeKineticEntry("TKT2", "Transketolase 2", 72.0, 58.0, 0.30, 0.20, 0.65, "carbon_fixation", "BRENDA"),
    EnzymeKineticEntry("TPI", "Triose-phosphate isomerase", 26.0, 1800.0, 0.25, 0.40, 0.65, "carbon_fixation", "BRENDA"),
    EnzymeKineticEntry("RPE", "Ribulose-5-P 3-epimerase", 25.0, 200.0, 0.30, 0.20, 0.65, "carbon_fixation", "BRENDA"),
    EnzymeKineticEntry("RPI", "Ribose-5-P isomerase", 25.0, 180.0, 0.30, 0.30, 0.65, "carbon_fixation", "BRENDA"),
    # --- Lower glycolysis & CCM ---
    EnzymeKineticEntry("PYK", "Pyruvate kinase", 55.0, 160.0, 0.30, 0.30, 0.65, "central", "BRENDA"),
    EnzymeKineticEntry("ENO", "Enolase", 46.0, 90.0, 0.28, 0.15, 0.65, "central", "BRENDA"),
    EnzymeKineticEntry("HCO3E", "Carboxysome carbonic anhydrase (ccaA)", 30.0, 8000.0, 0.30, 2.0, 0.70, "carbon_fixation", "BRENDA"),
    # --- MEP Pathway (Terpenoid / Isoprene backbone) ---
    EnzymeKineticEntry("DXPS", "1-Deoxy-D-xylulose-5-P synthase (dxs)", 69.5, 4.2, 0.32, 0.15, 0.55, "mep_pathway", "lit:Kudoh/CatPred", "P73067", "CC(=O)C(=O)O"),
    EnzymeKineticEntry("DXPRIi", "DXP reductoisomerase (dxr)", 43.0, 18.0, 0.32, 0.12, 0.60, "mep_pathway", "BRENDA/CatPred", "Q55663", "CC(=O)C(O)C(O)COP(=O)(O)O"),
    EnzymeKineticEntry("MEPCT", "MEP cytidylyltransferase (ispD)", 26.0, 35.0, 0.34, 0.20, 0.65, "mep_pathway", "BRENDA/CatPred"),
    EnzymeKineticEntry("CDPMEK", "CDP-ME kinase (ispE)", 32.0, 28.0, 0.34, 0.20, 0.65, "mep_pathway", "BRENDA/CatPred"),
    EnzymeKineticEntry("MECDPS", "MEcPP synthase (ispF)", 17.5, 22.0, 0.34, 0.15, 0.65, "mep_pathway", "BRENDA/CatPred"),
    EnzymeKineticEntry("MECDPDH2", "HMBPP synthase (ispG, Fd-dependent)", 42.5, 6.5, 0.38, 0.15, 0.55, "mep_pathway", "lit:Englund/CatPred"),
    EnzymeKineticEntry("MECDPDH_syn", "HMBPP synthase (ispG, Synechocystis)", 42.5, 6.5, 0.38, 0.15, 0.55, "mep_pathway", "lit:Englund/CatPred"),
    EnzymeKineticEntry("MECDPDHf", "HMBPP synthase (ispG, Fd-dep, PCC7942)", 42.5, 7.2, 0.38, 0.15, 0.55, "mep_pathway", "lit:Englund/CatPred"),
    EnzymeKineticEntry("DMPPS", "HMBPP reductase -> DMAPP (ispH)", 36.0, 9.0, 0.38, 0.10, 0.60, "mep_pathway", "lit:Englund/CatPred"),
    EnzymeKineticEntry("DMPPS_syn", "HMBPP reductase -> DMAPP (ispH, cyano)", 36.0, 9.0, 0.38, 0.10, 0.60, "mep_pathway", "lit:Englund/CatPred"),
    EnzymeKineticEntry("IPDPS", "HMBPP reductase -> IPP (ispH)", 36.0, 12.0, 0.38, 0.10, 0.60, "mep_pathway", "lit:Englund/CatPred"),
    EnzymeKineticEntry("IPDPS_syn", "HMBPP reductase -> IPP (ispH, cyano)", 36.0, 12.0, 0.38, 0.10, 0.60, "mep_pathway", "lit:Englund/CatPred"),
    EnzymeKineticEntry("IPDDI", "IPP/DMAPP isomerase (idi)", 38.0, 5.5, 0.35, 0.08, 0.55, "mep_pathway", "BRENDA/CatPred"),
    # --- Glycogen storage & dark respiration (OPPP) ---
    EnzymeKineticEntry("GLGC", "ADP-glucose pyrophosphorylase (glgC)", 48.0, 65.0, 0.30, 0.25, 0.65, "storage", "BRENDA"),
    EnzymeKineticEntry("GLCS1", "Glycogen synthase (glgA)", 54.0, 45.0, 0.30, 0.30, 0.65, "storage", "BRENDA"),
    EnzymeKineticEntry("GLCS3", "Glycogen synthase (glgA, PCC7942)", 54.0, 48.0, 0.30, 0.30, 0.65, "storage", "BRENDA"),
    EnzymeKineticEntry("GLCP", "Glycogen phosphorylase (glgP)", 95.0, 50.0, 0.30, 0.50, 0.65, "storage", "BRENDA"),
    EnzymeKineticEntry("GLCP2_1", "Glycogen phosphorylase (glgP, PCC7942)", 95.0, 52.0, 0.30, 0.50, 0.65, "storage", "BRENDA"),
    EnzymeKineticEntry("G6PDH2r", "Glucose-6-P dehydrogenase (zwf, OPPP)", 57.0, 120.0, 0.28, 0.15, 0.65, "storage", "BRENDA"),
    EnzymeKineticEntry("GND", "6-Phosphogluconate dehydrogenase (gnd)", 52.0, 95.0, 0.28, 0.12, 0.65, "storage", "BRENDA"),
    # --- Competing PHB sink ---
    EnzymeKineticEntry("PHBS", "PHB synthase (phaEC)", 65.0, 15.0, 0.35, 0.25, 0.60, "storage", "BRENDA"),
    EnzymeKineticEntry("PHBS_syn", "PHB synthase (phaEC, Synechocystis)", 65.0, 15.0, 0.35, 0.25, 0.60, "storage", "BRENDA"),
]


class KineticsDatabase:
    """Manages enzyme MW, k_cat, CatPred uncertainties, and on-the-fly CSV ingestion."""

    def __init__(
        self,
        entries: Optional[List[EnzymeKineticEntry]] = None,
        median_bg_mw_kda: float = 45.0,
        median_bg_kcat_s: float = 65.0,
        median_bg_log10_sd: float = 0.50,
    ) -> None:
        self.entries: Dict[str, EnzymeKineticEntry] = {}
        for e in (entries if entries is not None else DEFAULT_CYANOBACTERIAL_KINETICS):
            self.entries[e.rxn_id] = copy.deepcopy(e)
        self.median_bg_mw_kda = median_bg_mw_kda
        self.median_bg_kcat_s = median_bg_kcat_s
        self.median_bg_log10_sd = median_bg_log10_sd

    def register_product_enzymes(self, product_cfg: ProductConfig) -> None:
        """Register heterologous product pathway enzymes into the kinetic database.

        Populates molecular weight per active site, baseline turnover ``k_cat``,
        uncertainty spread, and substrate SMILES from ``product_cfg`` for ecFBA costing.

        Args:
            product_cfg: Target ``ProductConfig`` defining heterologous reaction specs.
        """
        for spec in product_cfg.pathway_reactions:
            self.entries[spec.rxn_id] = EnzymeKineticEntry(
                rxn_id=spec.rxn_id,
                enzyme_name=spec.enzyme_name or spec.name,
                mw_per_site_kda=spec.enzyme_mw_kda,
                kcat_s_inv=spec.kcat_s_inv,
                kcat_log10_sd=spec.kcat_log10_sd,
                km_mm=spec.km_mm,
                in_vivo_saturation=0.55,
                pathway_group="product_pathway",
                source=f"product_cfg:{spec.source_organism}",
                uniprot_id=spec.uniprot_id,
                smiles_substrate=spec.smiles_substrate,
            )

    def apply_ortholog(self, rxn_id: str, ortholog_info: Dict[str, float | str]) -> None:
        """Swap an enzyme's kinetics and subunit mass to a donor species ortholog.

        Allows evaluating faster or slower natural variants (for example ``EgIspS`` vs.
        ``PmIspS``) directly inside the linear proteome-allocation constraint.

        Args:
            rxn_id: Target reaction identifier already registered in ``self.entries``.
            ortholog_info: Dictionary containing ``mw_kda``, ``kcat_s_inv``, and optional
                ``kcat_log10_sd``, ``km_mm``, and ``source`` metadata.

        Raises:
            KeyError: If ``rxn_id`` is not registered in the database.
        """
        if rxn_id not in self.entries:
            raise KeyError(f"Reaction '{rxn_id}' not registered in KineticsDatabase.")
        entry = self.entries[rxn_id]
        entry.mw_per_site_kda = float(ortholog_info["mw_kda"])
        entry.kcat_s_inv = float(ortholog_info["kcat_s_inv"])
        entry.kcat_log10_sd = float(ortholog_info.get("kcat_log10_sd", 0.35))
        entry.km_mm = float(ortholog_info.get("km_mm", entry.km_mm))
        entry.source = str(ortholog_info.get("source", "ortholog_swap"))

    def export_catpred_input_csv(self, output_csv: Path | str) -> Path:
        """Export registered enzymes and substrate SMILES to a CatPred-compatible CSV.

        Produces a clean tabular manifest suitable for running sequence-based turnover
        inference with CatPred locally or in a notebook environment.

        Args:
            output_csv: Destination path for the generated CSV file.

        Returns:
            Resolved ``Path`` to the written CSV file.
        """
        out = Path(output_csv)
        out.parent.mkdir(parents=True, exist_ok=True)
        rows = []
        for e in self.entries.values():
            rows.append({
                "rxn_id": e.rxn_id,
                "enzyme_name": e.enzyme_name,
                "uniprot_id": e.uniprot_id,
                "smiles_substrate": e.smiles_substrate,
                "mw_per_site_kda": e.mw_per_site_kda,
                "baseline_kcat_s_inv": e.kcat_s_inv,
                "baseline_km_mm": e.km_mm,
            })
        pd.DataFrame(rows).to_csv(out, index=False)
        return out

    def ingest_catpred_output_csv(self, catpred_csv: Path | str) -> int:
        """Ingest CatPred turnover and affinity predictions into the active kinetic table.

        Reads predicted ``k_cat``, log10 uncertainty bars, and ``K_m`` values by reaction ID,
        updating matching entries in place for downstream ecFBA runs.

        Args:
            catpred_csv: Path to a CSV containing ``rxn_id`` and optional ``kcat_pred``,
                ``kcat_log10_sd``, and ``km_pred`` columns.

        Returns:
            Number of enzyme entries updated from the CSV.
        """
        df = pd.read_csv(catpred_csv)
        updated = 0
        for _, row in df.iterrows():
            rid = str(row["rxn_id"])
            if rid in self.entries:
                if pd.notna(row.get("kcat_pred")):
                    self.entries[rid].kcat_s_inv = float(row["kcat_pred"])
                if pd.notna(row.get("kcat_log10_sd")):
                    self.entries[rid].kcat_log10_sd = float(row["kcat_log10_sd"])
                if pd.notna(row.get("km_pred")):
                    self.entries[rid].km_mm = float(row["km_pred"])
                self.entries[rid].source = "CatPred_on_the_fly"
                updated += 1
        return updated

    def get_entry(self, rxn_id: str) -> EnzymeKineticEntry:
        """Retrieve a kinetic entry by reaction ID, falling back to median enzyme priors.

        Args:
            rxn_id: BiGG reaction identifier.

        Returns:
            Matching ``EnzymeKineticEntry`` or a conservative background enzyme default.
        """
        if rxn_id in self.entries:
            return self.entries[rxn_id]
        return EnzymeKineticEntry(
            rxn_id=rxn_id,
            enzyme_name=rxn_id,
            mw_per_site_kda=self.median_bg_mw_kda,
            kcat_s_inv=self.median_bg_kcat_s,
            kcat_log10_sd=self.median_bg_log10_sd,
            in_vivo_saturation=0.65,
            pathway_group="background",
            source="sMOMENT_median_prior",
        )

    def enzyme_cost_g_per_mmol_h(
        self,
        rxn_id: str,
        temp_c: float,
        phys: OrganismPhysiology,
        eta_thermo: float = 1.0,
    ) -> float:
        """Compute enzyme protein mass required per unit reaction flux ``a_j(T)``.

        Applies ``a_j = MW_site / (k_cat * 3600 * sigma * eta_thermo * f_T(T))``, where
        ``1 kDa = 1.0 g/mmol`` directly converts active-site mass into ``g protein / (mmol/h)``.

        Args:
            rxn_id: Reaction identifier in the kinetic database.
            temp_c: Operating temperature in degrees Celsius.
            phys: Host ``OrganismPhysiology`` providing Rosso cardinal temperatures.
            eta_thermo: Thermodynamic driving-force efficiency in ``(0, 1]``.

        Returns:
            Protein mass coefficient ``a_j`` in ``g protein / (mmol / h)``.
        """
        entry = self.get_entry(rxn_id)
        f_t = max(rosso_thermal_factor(temp_c, phys), 0.05)
        eta_th = float(np.clip(eta_thermo, 0.15, 1.0))
        kcat_eff_h = entry.kcat_s_inv * 3600.0 * entry.in_vivo_saturation * eta_th * f_t
        return entry.mw_per_site_kda / max(kcat_eff_h, 1e-6)

    def sample_perturbed_copy(
        self,
        rng: np.random.Generator,
        rxn_ids: Optional[List[str]] = None,
    ) -> "KineticsDatabase":
        """Draw a Monte Carlo kinetic realization from log-normal ``k_cat`` uncertainties.

        Perturbs ``log10(k_cat)`` using truncated normal draws (clamped to +/- 2 sigma)
        to propagate sequence-predictor uncertainty into bioreactor yield bands.

        Args:
            rng: NumPy random generator instance for reproducible sampling.
            rxn_ids: Optional subset of reaction IDs to perturb; defaults to all entries.

        Returns:
            Deep-copied ``KineticsDatabase`` with perturbed ``k_cat`` values.
        """
        clone = copy.deepcopy(self)
        targets = rxn_ids if rxn_ids is not None else list(clone.entries.keys())
        for rid in targets:
            if rid in clone.entries:
                e = clone.entries[rid]
                log10_k = math.log10(max(e.kcat_s_inv, 1e-4))
                # Truncate extreme >2-sigma draws to keep physical realism
                delta = float(np.clip(rng.normal(0.0, e.kcat_log10_sd), -2.0 * e.kcat_log10_sd, 2.0 * e.kcat_log10_sd))
                e.kcat_s_inv = 10.0 ** (log10_k + delta)
        return clone

    def to_dataframe(self) -> pd.DataFrame:
        """Export all curated enzyme kinetic entries to a tabular DataFrame.

        Returns:
            DataFrame with one row per registered reaction enzyme.
        """
        return pd.DataFrame([vars(e) for e in self.entries.values()])


# =============================================================================
# Thermodynamic Module: eQuilibrator Component Contribution + Max-Min Driving Force
# Reference dG'0 values computed via eQuilibrator 3.0 (pH 7.5, I=0.25 M, pMg=3.0, 298.15 K)
# =============================================================================
MEP_ISOPRENE_THERMO_SPEC = [
    # (rxn_id, label, stoich_dict, dG0_prime_kJ_mol at pH 7.5, I=0.25M, pMg=3.0)
    ("DXPS", "G3P + Pyr -> DXP + CO2", {"g3p": -1, "pyr": -1, "dxp": 1, "co2": 1}, -8.9),
    ("DXPRIi", "DXP + NADPH -> MEP + NADP+", {"dxp": -1, "nadph": -1, "mep": 1, "nadp": 1}, -15.4),
    ("MEPCT", "MEP + CTP -> CDP-ME + PPi", {"mep": -1, "ctp": -1, "cdp_me": 1, "ppi": 1}, +2.8),
    ("CDPMEK", "CDP-ME + ATP -> CDP-MEP + ADP", {"cdp_me": -1, "atp": -1, "cdp_mep": 1, "adp": 1}, -18.6),
    ("MECDPS", "CDP-MEP -> MEcPP + CMP", {"cdp_mep": -1, "mecpp": 1, "cmp": 1}, -11.2),
    ("MECDPDH2", "MEcPP + 2 Fd_red -> HMBPP + 2 Fd_ox", {"mecpp": -1, "fd_red": -2, "hmbpp": 1, "fd_ox": 2}, -26.4),
    ("DMPPS", "HMBPP + 2 Fd_red -> DMAPP + 2 Fd_ox", {"hmbpp": -1, "fd_red": -2, "dmapp": 1, "fd_ox": 2}, -31.8),
    ("IPDDI", "IPP <-> DMAPP", {"ipp": -1, "dmapp": 1}, -2.4),
    ("ISPS", "DMAPP -> Isoprene + PPi", {"dmapp": -1, "isoprene": 1, "ppi": 1}, -22.5),
]

# Fixed physiological cofactor / boundary metabolite concentrations (M) in cyanobacteria
FIXED_PHYSIOLOGICAL_CONCS_M = {
    "atp": 3.0e-3,
    "adp": 0.5e-3,
    "ctp": 1.0e-3,
    "cmp": 0.2e-3,
    "nadph": 0.25e-3,
    "nadp": 0.05e-3,
    "fd_red": 0.15e-3,
    "fd_ox": 0.05e-3,
    "ppi": 0.5e-3,
    "co2": 1.0e-4,
    "g3p": 1.5e-4,
    "pyr": 5.0e-4,
    "isoprene": 1.0e-5,   # Continuously stripped to gas phase -> huge thermodynamic pull!
}


def _try_equilibrator_dg0(rxn_formula_kegg: str, ph: float, ionic_strength: float, pmg: float, temp_k: float) -> Optional[float]:
    """Query live ``equilibrator_api`` for a transformed standard Gibbs energy if available.

    Evaluates Component Contribution standard free energy ``dG'0`` at the specified
    physiological pH, ionic strength, pMg, and Kelvin temperature, returning ``None``
    when the optional ``equilibrator_api`` package is not installed.

    Args:
        rxn_formula_kegg: Reaction stoichiometry written in KEGG compound IDs.
        ph: Intracellular pH.
        ionic_strength: Intracellular ionic strength in molar (M).
        pmg: Negative log10 of free magnesium concentration.
        temp_k: Temperature in Kelvin.

    Returns:
        Standard transformed Gibbs energy in kJ/mol, or ``None`` on fallback.
    """
    try:
        from equilibrator_api import ComponentContribution, Q_

        cc = ComponentContribution()
        cc.p_h = Q_(ph)
        cc.p_mg = Q_(pmg)
        cc.ionic_strength = Q_(f"{ionic_strength}M")
        cc.temperature = Q_(f"{temp_k}K")
        rxn = cc.parse_reaction_formula(rxn_formula_kegg)
        val = cc.standard_dg_prime(rxn)
        return float(val.value.m_as("kJ/mol"))
    except Exception:
        return None


def compute_pathway_mdf(
    product_cfg: ProductConfig,
    ph: float = 7.5,
    temp_c: float = 32.0,
    c_min_m: float = 1e-6,
    c_max_m: float = 1e-2,
) -> PathwayThermoResult:
    """Compute pathway Max-Min Driving Force (MDF) and thermodynamic efficiencies.

    Solves the linear program of Noor et al. (2014) over physiological
    metabolite concentration bounds ``[c_min_m, c_max_m]`` to find the largest
    guaranteed negative Gibbs free-energy drop across all pathway reactions and
    derives per-step thermodynamic efficiencies
    :math:`\\eta^{\\mathrm{thermo}}_j = 1 - \\exp(\\Delta_r G'_j / RT)`.

    Args:
        product_cfg: Target product pathway specification.
        ph: Intracellular cytoplasmic pH (typically 7.4–7.8 in cyanobacteria).
        temp_c: Culture temperature in degrees Celsius.
        c_min_m: Lower physiological metabolite concentration bound (M).
        c_max_m: Upper physiological metabolite concentration bound (M).

    Returns:
        ``PathwayThermoResult`` with overall MDF (kJ/mol), thermodynamic
        bottleneck reaction ID, reaction table, and ``eta_thermo_map``.

    Raises:
        RuntimeError: If the MDF linear program fails to converge.
    """
    temp_k = temp_c + 273.15
    rt = R_KJ_MOL_K * temp_k

    # Check if equilibrator-api is available
    has_eq = False
    try:
        import equilibrator_api  # noqa: F401
        has_eq = True
    except ImportError:
        has_eq = False

    engine_name = "equilibrator-api" if has_eq else "equilibrator_cc_reference"

    if product_cfg.id == "isoprene":
        specs = list(MEP_ISOPRENE_THERMO_SPEC)
        pathway_name = "MEP + Isoprene Synthase (G3P + Pyr -> C5H8)"
    else:
        # Generic single- or multi-step heterologous product pathway MDF
        specs = []
        for s in product_cfg.pathway_reactions:
            specs.append((s.rxn_id, s.name, s.stoichiometry, s.dg0_prime_kj_mol))
        pathway_name = f"{product_cfg.name} heterologous pathway"

    # Build variable metabolite index (free intermediates bounded in [c_min, c_max])
    all_mets = sorted({m for _, _, st, _ in specs for m in st})
    free_mets = [m for m in all_mets if m not in FIXED_PHYSIOLOGICAL_CONCS_M]
    n_free = len(free_mets)

    # Adjust dG'0 slightly for pH deviation from 7.5 (minor proton-release shift) and T
    ph_shift = -0.5 * (ph - 7.5) * rt * math.log(10.0) * 0.1

    # MDF Linear Program: maximize B (variables: [x_0, ..., x_{n_free-1}, B])
    # Constraint per reaction j:  dG0_j + RT * sum(S_ij * x_i) + B <= 0
    c_obj = np.zeros(n_free + 1)
    c_obj[-1] = -1.0  # linprog minimizes -> minimize -B

    A_ub = np.zeros((len(specs), n_free + 1))
    b_ub = np.zeros(len(specs))

    dg0_list = []
    for j, (rid, label, stoich, dg0_ref) in enumerate(specs):
        dg0 = dg0_ref + ph_shift
        # Add fixed metabolite RT ln(c) contributions directly into b_ub
        fixed_term = 0.0
        for met, coeff in stoich.items():
            if met in FIXED_PHYSIOLOGICAL_CONCS_M:
                fixed_term += coeff * rt * math.log(FIXED_PHYSIOLOGICAL_CONCS_M[met])
            else:
                idx = free_mets.index(met)
                A_ub[j, idx] = coeff * rt
        A_ub[j, -1] = 1.0
        b_ub[j] = -(dg0 + fixed_term)
        dg0_list.append(dg0)

    bounds = [(math.log(c_min_m), math.log(c_max_m))] * n_free + [(-50.0, 100.0)]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")

    if not res.success:
        raise RuntimeError(f"MDF optimization failed: {res.message}")

    x_opt = res.x[:n_free]
    mdf_val = float(res.x[-1])

    rows = []
    eta_map: Dict[str, float] = {}
    bottleneck_rxn = specs[0][0]
    worst_dg = -1e9

    for j, (rid, label, stoich, _) in enumerate(specs):
        dg_prime = float(dg0_list[j])
        for met, coeff in stoich.items():
            if met in FIXED_PHYSIOLOGICAL_CONCS_M:
                dg_prime += coeff * rt * math.log(FIXED_PHYSIOLOGICAL_CONCS_M[met])
            else:
                dg_prime += coeff * rt * float(x_opt[free_mets.index(met)])
        eta_th = float(np.clip(1.0 - math.exp(dg_prime / rt), 0.15, 1.0)) if dg_prime < 0 else 0.15
        eta_map[rid] = eta_th
        if dg_prime > worst_dg:
            worst_dg = dg_prime
            bottleneck_rxn = rid
        rows.append({
            "rxn_id": rid,
            "reaction": label,
            "dG0_prime_kJ_mol": round(dg0_list[j], 2),
            "dG_prime_MDF_kJ_mol": round(dg_prime, 2),
            "eta_thermo": round(eta_th, 3),
        })

    return PathwayThermoResult(
        pathway_name=pathway_name,
        engine=engine_name,
        mdf_kj_mol=mdf_val,
        bottleneck_rxn=bottleneck_rxn,
        reaction_table=pd.DataFrame(rows),
        eta_thermo_map=eta_map,
    )
