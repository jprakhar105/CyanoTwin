"""Module 8: Generalizable Species Feasibility Audit, Gene Recommendation, and Small-Reactor Verification.

Provides a unified, species-agnostic workflow that accepts either a registered
cyanobacterial host or any arbitrary genome-scale SBML (.xml) model, audits
whether photoautotrophic CO2-to-isoprene production is biochemically feasible,
determines which genetic edit targets actually exist and are viable in that
species, recommends the best proteome-constrained edit set, and verifies the
recommendation inside a practical small-scale photobioreactor.
"""

from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import cobra
import numpy as np
import pandas as pd

from ..config.organisms import ORGANISM_REGISTRY, get_organism_config
from ..config.products import get_product_config
from ..config.reactors import get_campaign_config, get_reactor_config
from ..config.schemas import (
    CampaignConfig,
    GeneticEdit,
    OrganismConfig,
    OrganismPhysiology,
    ProductConfig,
    ReactorConfig,
    StrainDesign,
)
from .audit import ConservationAuditReport, audit_pbr_simulation
from .ecfba import EnzymeConstrainedEngine, InfeasibleEditError
from .pbr_diel import PBRSimulationResult, simulate_pbr_campaign
from .properties import (
    KineticsDatabase,
    PathwayThermoResult,
    compute_pathway_mdf,
)
from .sbml_adapter import (
    AdaptedModelBundle,
    SanityGateReport,
    load_and_prepare_model,
    run_sanity_gate,
)
from .screening import (
    generate_combinatorial_library,
    rank_candidates_topsis,
    screen_strain_library,
)


# Canonical engineering metadata for candidate gene targets across cyanobacterial GEMs
CANDIDATE_GENE_SPECS: List[Dict[str, Any]] = [
    {
        "target": "ispS",
        "plain_name": "Isoprene Synthase (Final Cleavage)",
        "category": "heterologous",
        "rxn_patterns": ["ISPS"],
        "allowed_modes": ["ORTHOLOG", "OE"],
        "default_role": "Converts DMAPP to volatile isoprene gas; required heterologous insertion.",
    },
    {
        "target": "dxs",
        "plain_name": "Pathway Entry (DXP Synthase)",
        "category": "pathway_boost",
        "rxn_patterns": ["DXPS"],
        "allowed_modes": ["OE"],
        "default_role": "Rate-controlling entry into the terpenoid (MEP) backbone.",
    },
    {
        "target": "dxr",
        "plain_name": "Step 2 Reductoisomerase (DXR)",
        "category": "pathway_boost",
        "rxn_patterns": ["DXPRIi", "DXPR"],
        "allowed_modes": ["OE"],
        "default_role": "Second committed step of the MEP precursor pathway.",
    },
    {
        "target": "idi",
        "plain_name": "Precursor Isomerase (IPP/DMAPP)",
        "category": "pathway_boost",
        "rxn_patterns": ["IPDDI", "IDI"],
        "allowed_modes": ["OE"],
        "default_role": "Balances IPP and DMAPP precursor pools upstream of isoprene release.",
    },
    {
        "target": "ispG",
        "plain_name": "Mid-Pathway Reductase 1 (IspG)",
        "category": "pathway_boost",
        "rxn_patterns": ["MECDPDH_syn", "MECDPDHf", "MECDPDH2", "MECDPDH"],
        "allowed_modes": ["OE"],
        "default_role": "Ferredoxin-linked reductive ring opening in MEP synthesis.",
    },
    {
        "target": "ispH",
        "plain_name": "Mid-Pathway Reductase 2 (IspH)",
        "category": "pathway_boost",
        "rxn_patterns": ["DMPPS_syn", "IPDPS_syn", "DMPPS", "IPDPS"],
        "allowed_modes": ["OE"],
        "default_role": "Final reductase generating DMAPP and IPP precursors.",
    },
    {
        "target": "rbcLS",
        "plain_name": "CO2 Fixation (RuBisCO)",
        "category": "carbon_fixation",
        "rxn_patterns": ["RBPC", "RBPCcx", "RBPCh"],
        "allowed_modes": ["OE"],
        "default_role": "Primary carbon capture enzyme; high protein mass cost if over-pushed.",
    },
    {
        "target": "phaEC",
        "plain_name": "PHB Polymer Competing Sink",
        "category": "competing_sink",
        "rxn_patterns": ["PHBS_syn", "PHBS", "PHB"],
        "allowed_modes": ["KO"],
        "default_role": "Native bioplastic storage sink; knockout redirects overflow carbon.",
    },
    {
        "target": "ldh",
        "plain_name": "Lactate Overflow Sink",
        "category": "competing_sink",
        "rxn_patterns": ["LDH_D", "LDH_L"],
        "allowed_modes": ["KO"],
        "default_role": "Fermentative overflow branch; knockout prevents organic acid leakage.",
    },
    {
        "target": "glgC",
        "plain_name": "Night Energy Reserve (Glycogen)",
        "category": "night_reserve",
        "rxn_patterns": ["GLGC", "GLCS1", "GLCS3"],
        "allowed_modes": ["WT", "KD", "KO"],
        "default_role": "Daytime starch storage burned at night; full knockout causes dark collapse outdoors.",
    },
]


@dataclass
class GeneFeasibilityEntry:
    """Feasibility assessment for a single candidate gene edit in a specific host GEM."""

    target: str
    plain_name: str
    category: str
    exists_in_species: bool
    matched_reactions: List[str]
    allowed_modes: List[str]
    status: str          # "required", "recommended", "feasible", "caution_diel", "not_present"
    feasible_outdoor: bool
    reason: str
    kcat_s_inv: Optional[float] = None
    protein_cost_pct: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        """Serialize entry into a plain JSON-compatible dictionary."""
        return {
            "target": self.target,
            "plain_name": self.plain_name,
            "category": self.category,
            "exists_in_species": self.exists_in_species,
            "matched_reactions": list(self.matched_reactions),
            "allowed_modes": list(self.allowed_modes),
            "status": self.status,
            "feasible_outdoor": self.feasible_outdoor,
            "reason": self.reason,
            "kcat_s_inv": self.kcat_s_inv,
            "protein_cost_pct": self.protein_cost_pct,
        }


@dataclass
class SpeciesFeasibilityReport:
    """Complete species-level and gene-level feasibility audit for CO2-to-product synthesis."""

    species_id: str
    species_name: str
    model_id: str
    product_id: str
    product_feasible: bool
    photoautotrophic_ok: bool
    precursor_present: bool
    thermodynamics_ok: bool
    mdf_kj_mol: float
    max_theoretical_prod_flux: float
    sanity_gate: SanityGateReport
    gene_catalog: List[GeneFeasibilityEntry] = field(default_factory=list)
    blockers: List[str] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)

    def valid_targets(self) -> List[GeneFeasibilityEntry]:
        """Return only targets that exist in this species (or are required insertions)."""
        return [g for g in self.gene_catalog if g.exists_in_species or g.category == "heterologous"]

    def missing_targets(self) -> List[GeneFeasibilityEntry]:
        """Return candidate targets absent from this species' metabolic network."""
        return [g for g in self.gene_catalog if not g.exists_in_species and g.category != "heterologous"]


@dataclass
class RecommendationResult:
    """End-to-end result of species audit, gene edit recommendation, and small-reactor verification."""

    feasibility: SpeciesFeasibilityReport
    recommended_design: StrainDesign
    baseline_design: StrainDesign
    ranked_table: pd.DataFrame
    recommended_reasons: List[str]
    rejected_notes: List[str]
    reactor: ReactorConfig
    campaign: CampaignConfig
    sim_recommended: PBRSimulationResult
    sim_baseline: PBRSimulationResult
    audit_recommended: ConservationAuditReport
    audit_baseline: ConservationAuditReport
    bench_metrics: Dict[str, Any] = field(default_factory=dict)


def _find_first_rxn(model: cobra.Model, patterns: Sequence[str], substr_fallback: Optional[str] = None) -> Optional[str]:
    """Return the first reaction ID in ``model`` matching exact patterns or a substring.

    Args:
        model: Loaded genome-scale ``cobra.Model``.
        patterns: Ordered candidate BiGG reaction IDs checked for exact membership.
        substr_fallback: Optional case-insensitive substring matched against reaction IDs
            and names if no exact candidate is found.

    Returns:
        Matched reaction ID string, or ``None`` if absent.
    """
    for pat in patterns:
        if pat in model.reactions:
            return pat
    if substr_fallback:
        low = substr_fallback.lower()
        for r in model.reactions:
            if low in r.id.lower() or low in (r.name or "").lower():
                return r.id
    return None


def _find_first_met(model: cobra.Model, patterns: Sequence[str]) -> Optional[str]:
    """Return the first metabolite ID in ``model`` matching an ordered pattern list.

    Args:
        model: Loaded genome-scale ``cobra.Model``.
        patterns: Ordered candidate metabolite IDs.

    Returns:
        Matched metabolite ID string, or ``None`` if none exist.
    """
    for pat in patterns:
        if pat in model.metabolites:
            return pat
    return None


def auto_discover_organism_from_sbml(
    sbml_path: Path | str,
    species_name: Optional[str] = None,
) -> OrganismConfig:
    """Construct an ``OrganismConfig`` automatically from any cyanobacterial SBML XML file.

    Inspects reaction IDs, metabolite pools, exchanges, and biomass objective
    functions so users can point the CLI at any custom SBML model without manual
    boilerplate configuration.

    Args:
        sbml_path: Path to a local SBML ``.xml`` file.
        species_name: Optional human-readable display name.

    Returns:
        Auto-configured ``OrganismConfig`` ready for feasibility auditing and screening.

    Raises:
        FileNotFoundError: If ``sbml_path`` does not exist.
    """
    path = Path(sbml_path)
    if not path.exists():
        raise FileNotFoundError(f"SBML model file not found: {path}")

    model = cobra.io.read_sbml_model(str(path))
    model_id = model.id or path.stem
    org_id = f"custom_{path.stem.lower().replace(' ', '_')}"

    # Detect biomass reaction from active objective or naming convention
    biomass_id = None
    for rxn in model.reactions:
        if abs(rxn.objective_coefficient) > 0:
            biomass_id = rxn.id
            break
    if not biomass_id:
        biomass_id = _find_first_rxn(
            model,
            ["BIOMASS_Ec_SynAuto", "BIOMASS__1", "BIOMASS_auto", "BOF"],
            substr_fallback="biomass",
        ) or model.reactions[0].id

    glyc_met = _find_first_met(model, ["glycogen_c", "14glucan_c", "glycgn_c"]) or "glycogen_c"
    roles: Dict[str, str] = {
        "biomass": biomass_id,
        "atpm": _find_first_rxn(model, ["ATPM", "NGAM"], substr_fallback="atpm") or "ATPM",
        "photon_ex": _find_first_rxn(model, ["EX_photon_e", "EX_photon410_e", "EX_photon550_e"], substr_fallback="photon") or "EX_photon_e",
        "co2_ex": _find_first_rxn(model, ["EX_co2_e"], substr_fallback="ex_co2") or "EX_co2_e",
        "hco3_ex": _find_first_rxn(model, ["EX_hco3_e"], substr_fallback="ex_hco3") or "EX_hco3_e",
        "o2_ex": _find_first_rxn(model, ["EX_o2_e"], substr_fallback="ex_o2") or "EX_o2_e",
        "n_ex": _find_first_rxn(model, ["EX_no3_e"], substr_fallback="ex_no3") or "EX_no3_e",
        "nh4_ex": _find_first_rxn(model, ["EX_nh4_e"], substr_fallback="ex_nh4") or "EX_nh4_e",
        "p_ex": _find_first_rxn(model, ["EX_pi_e"], substr_fallback="ex_pi") or "EX_pi_e",
        "rubisco_carb": _find_first_rxn(model, ["RBPC", "RBPCcx", "RBPCh"]) or "RBPC",
        "rubisco_ox": _find_first_rxn(model, ["RBCh", "RBPCcx", "RBPO"]) or "RBCh",
        "glycogen_met": glyc_met,
        "glycogen_synth": _find_first_rxn(model, ["GLCS1", "GLCS3", "GLCS"]) or "GLCS1",
        "glycogen_deg": _find_first_rxn(model, ["GLCP", "GLCP2"]) or "GLCP",
        "dmapp_met": _find_first_met(model, ["dmpp_c", "dmapp_c"]) or "dmpp_c",
        "ipdp_met": _find_first_met(model, ["ipdp_c", "ipp_c"]) or "ipdp_c",
        "ppi_met": _find_first_met(model, ["ppi_c"]) or "ppi_c",
        "pyr_met": _find_first_met(model, ["pyr_c"]) or "pyr_c",
        "g3p_met": _find_first_met(model, ["g3p_c"]) or "g3p_c",
        "h_met": _find_first_met(model, ["h_c"]) or "h_c",
        "h2o_met": _find_first_met(model, ["h2o_c"]) or "h2o_c",
        "atp_met": _find_first_met(model, ["atp_c"]) or "atp_c",
        "adp_met": _find_first_met(model, ["adp_c"]) or "adp_c",
        "nadph_met": _find_first_met(model, ["nadph_c"]) or "nadph_c",
        "nadp_met": _find_first_met(model, ["nadp_c"]) or "nadp_c",
        "nadh_met": _find_first_met(model, ["nadh_c"]) or "nadh_c",
        "nad_met": _find_first_met(model, ["nad_c"]) or "nad_c",
        "co2_met": _find_first_met(model, ["co2_c"]) or "co2_c",
    }
    if glyc_met == "14glucan_c" and "amylose_c" in model.metabolites:
        roles["glycogen_acceptor_met"] = "amylose_c"

    # Auto-detect candidate editable genes present in this SBML model
    known_targets: Dict[str, List[str]] = {}
    for spec in CANDIDATE_GENE_SPECS:
        if spec["category"] == "heterologous":
            continue
        matched = [rid for rid in spec["rxn_patterns"] if rid in model.reactions]
        if matched:
            known_targets[spec["target"]] = matched

    return OrganismConfig(
        id=org_id,
        name=species_name or f"Custom SBML Host ({model_id})",
        model_id=model_id,
        sbml_url="",
        sbml_local_path=str(path),
        roles=roles,
        physiology=OrganismPhysiology(),
        known_targets=known_targets,
        notes=f"Auto-discovered from arbitrary SBML file: {path.name}",
    )


def resolve_organism_spec(species: str, base_dir: Path | str = ".") -> OrganismConfig:
    """Resolve either a built-in registry species ID or a local SBML XML file path.

    Args:
        species: Built-in organism ID (e.g. ``"synechocystis_pcc6803"``) or path
            to an SBML ``.xml`` file.
        base_dir: Workspace root directory.

    Returns:
        Resolved ``OrganismConfig`` instance.
    """
    if species in ORGANISM_REGISTRY:
        return get_organism_config(species)
    candidate_path = Path(species)
    if not candidate_path.is_absolute():
        rel = Path(base_dir) / candidate_path
        if rel.exists():
            candidate_path = rel
    if candidate_path.exists() and candidate_path.suffix.lower() in {".xml", ".sbml"}:
        return auto_discover_organism_from_sbml(candidate_path)
    raise KeyError(
        f"Unknown species or missing SBML file '{species}'. "
        f"Registered hosts: {list(ORGANISM_REGISTRY.keys())} (or pass path/to/model.xml)."
    )


def audit_species_and_genes(
    species: str,
    product_id: str = "isoprene",
    check_genes: Optional[Sequence[str]] = None,
    base_dir: Path | str = ".",
) -> Tuple[
    SpeciesFeasibilityReport,
    Optional[OrganismConfig],
    Optional[ProductConfig],
    Optional[AdaptedModelBundle],
    Optional[PathwayThermoResult],
    Optional[KineticsDatabase],
]:
    """Audit whether a species can make the target product and which gene edits exist.

    Works for both built-in cyanobacterial hosts and arbitrary user-supplied SBML
    models. Explicitly flags missing precursors, absent genes (for example, PHB
    synthase absent in *Synechococcus* PCC 7942), and outdoor day/night hazards.

    Args:
        species: Registered host ID or path to a local SBML ``.xml`` file.
        product_id: Target product ID (default ``"isoprene"``).
        check_genes: Optional extra gene or reaction names requested by the user
            to verify existence and feasibility inside the model.
        base_dir: Project root directory.

    Returns:
        Tuple ``(report, org_cfg, prod_cfg, bundle, thermo, kinetics)``.
    """
    org_cfg = resolve_organism_spec(species, base_dir=base_dir)
    prod_cfg = get_product_config(product_id)

    blockers: List[str] = []
    notes: List[str] = []

    try:
        bundle = load_and_prepare_model(org_cfg, prod_cfg, base_dir=base_dir)
    except Exception as exc:
        empty_gate = SanityGateReport(passed=False, checks={"model_adaptation": False}, messages=[str(exc)])
        report = SpeciesFeasibilityReport(
            species_id=org_cfg.id,
            species_name=org_cfg.name,
            model_id=org_cfg.model_id,
            product_id=prod_cfg.id,
            product_feasible=False,
            photoautotrophic_ok=False,
            precursor_present=False,
            thermodynamics_ok=False,
            mdf_kj_mol=0.0,
            max_theoretical_prod_flux=0.0,
            sanity_gate=empty_gate,
            gene_catalog=[],
            blockers=[f"Could not insert {prod_cfg.name} pathway into {org_cfg.model_id}: {exc}"],
        )
        return report, org_cfg, prod_cfg, None, None, None

    sanity = run_sanity_gate(bundle)
    thermo = compute_pathway_mdf(prod_cfg, ph=7.5, temp_c=org_cfg.physiology.t_opt_c)
    kinetics = KineticsDatabase()
    kinetics.register_product_enzymes(prod_cfg)

    photo_ok = bool(sanity.checks.get("2_strict_photoautotrophy", False))
    precursor_ok = bool(sanity.metrics.get("max_product_flux_test", 0.0) > 1e-4)
    stoich_ok = bool(sanity.checks.get("4_product_stoichiometric_closure", False))
    thermo_ok = bool(thermo.mdf_kj_mol > 0.0)
    product_feasible = photo_ok and precursor_ok and stoich_ok and thermo_ok

    if not photo_ok:
        blockers.append("Model failed strict photoautotrophy check (cannot sustain light-only CO2 fixation).")
    if not precursor_ok:
        blockers.append(f"Precursor pathway cannot carry positive flux to {prod_cfg.name}.")
    if not stoich_ok:
        blockers.append("Product synthesis failed carbon/oxygen stoichiometric closure check.")
    if not thermo_ok:
        blockers.append(f"Pathway thermodynamics stalled (MDF = {thermo.mdf_kj_mol:.2f} kJ/mol <= 0).")

    # Build verified gene feasibility catalog strictly from the loaded SBML model
    gene_catalog: List[GeneFeasibilityEntry] = []
    model = bundle.model
    known_seen = set()

    for spec in CANDIDATE_GENE_SPECS:
        t_id = spec["target"]
        known_seen.add(t_id.lower())
        is_het = spec["category"] == "heterologous"
        if is_het:
            matched = [r.rxn_id for r in prod_cfg.pathway_reactions if r.rxn_id in model.reactions]
            exists = True
        else:
            # Check both resolved_targets and raw SBML reaction patterns
            matched = list(bundle.resolved_targets.get(t_id, []))
            if not matched:
                matched = [rid for rid in spec["rxn_patterns"] if rid in model.reactions]
            exists = len(matched) > 0

        # Lookup representative kinetics & protein cost
        kcat_val = None
        prot_pct = None
        for rid in matched:
            if rid in kinetics.entries:
                ent = kinetics.get_entry(rid)
                kcat_val = round(ent.kcat_s_inv, 2)
                eta = thermo.eta_thermo_map.get(rid, 0.85)
                cost = kinetics.enzyme_cost_g_per_mmol_h(rid, org_cfg.physiology.t_opt_c, org_cfg.physiology, eta_thermo=eta)
                prot_pct = round((cost / org_cfg.physiology.p_met_g_per_gdw) * 100.0, 2)
                break

        if is_het:
            status = "required"
            feas_out = True
            reason = "Required heterologous insertion; use fast donor variant (EgIspS, 1.70 s^-1) to cut protein load 3.8x."
        elif not exists:
            status = "not_present"
            feas_out = False
            reason = f"Not present in {org_cfg.model_id} genome-scale model; skipped automatically."
        elif t_id == "glgC":
            status = "caution_diel"
            feas_out = True
            reason = "Present. Keep intact (or >=55% knockdown) outdoors; full knockout causes overnight starvation collapse."
        elif t_id == "dxs":
            status = "recommended"
            feas_out = True
            reason = "Present. Slow MEP entry step (4.2 s^-1); moderate 2.5x to 3.5x boost unlocks downstream flux."
        elif t_id == "phaEC":
            status = "recommended"
            feas_out = True
            reason = "Present native PHB sink. Safe knockout redirects overflow carbon without harming night survival."
        elif t_id == "rbcLS":
            status = "feasible"
            feas_out = True
            reason = "Present. High molecular weight per site; moderate boosts help only when light and CO2 are abundant."
        else:
            status = "feasible"
            feas_out = True
            reason = f"Present in {org_cfg.model_id} ({', '.join(matched)}); valid engineering target."

        gene_catalog.append(
            GeneFeasibilityEntry(
                target=t_id,
                plain_name=spec["plain_name"],
                category=spec["category"],
                exists_in_species=exists,
                matched_reactions=matched,
                allowed_modes=list(spec["allowed_modes"]) if exists else [],
                status=status,
                feasible_outdoor=feas_out,
                reason=reason,
                kcat_s_inv=kcat_val,
                protein_cost_pct=prot_pct,
            )
        )

    # Check any custom gene/reaction names passed via --check-genes
    if check_genes:
        gene_ids_lower = {g.id.lower(): g for g in model.genes}
        rxn_ids_lower = {r.id.lower(): r for r in model.reactions}
        for raw_q in check_genes:
            q = raw_q.strip()
            if not q or q.lower() in known_seen:
                continue
            known_seen.add(q.lower())
            matched_rxns: List[str] = []
            if q.lower() in rxn_ids_lower:
                matched_rxns.append(rxn_ids_lower[q.lower()].id)
            elif q.lower() in gene_ids_lower:
                matched_rxns = [r.id for r in gene_ids_lower[q.lower()].reactions]
            else:
                # Substring search across reaction IDs and names
                matched_rxns = [
                    r.id for r in model.reactions
                    if q.lower() in r.id.lower() or q.lower() in (r.name or "").lower()
                ][:5]

            exists = len(matched_rxns) > 0
            gene_catalog.append(
                GeneFeasibilityEntry(
                    target=q,
                    plain_name=f"Custom Query ({q})",
                    category="custom_query",
                    exists_in_species=exists,
                    matched_reactions=matched_rxns,
                    allowed_modes=["OE", "KD", "KO"] if exists else [],
                    status="feasible" if exists else "not_present",
                    feasible_outdoor=exists,
                    reason=(
                        f"Found in {org_cfg.model_id} via reactions: {', '.join(matched_rxns)}."
                        if exists
                        else f"Gene/reaction '{q}' does not exist in {org_cfg.model_id}; edit is infeasible."
                    ),
                )
            )

    if product_feasible:
        notes.append(
            f"{org_cfg.name} can synthesize {prod_cfg.name} from CO2 (max flux {sanity.metrics.get('max_product_flux_test', 0.0):.2f} mmol/gDW/h, MDF = {thermo.mdf_kj_mol:.1f} kJ/mol)."
        )

    report = SpeciesFeasibilityReport(
        species_id=org_cfg.id,
        species_name=org_cfg.name,
        model_id=org_cfg.model_id,
        product_id=prod_cfg.id,
        product_feasible=product_feasible,
        photoautotrophic_ok=photo_ok,
        precursor_present=precursor_ok,
        thermodynamics_ok=thermo_ok,
        mdf_kj_mol=round(thermo.mdf_kj_mol, 2),
        max_theoretical_prod_flux=round(float(sanity.metrics.get("max_product_flux_test", 0.0)), 4),
        sanity_gate=sanity,
        gene_catalog=gene_catalog,
        blockers=blockers,
        notes=notes,
    )
    return report, org_cfg, prod_cfg, bundle, thermo, kinetics


def make_small_bench_reactor(
    base_reactor_id: str = "flat_panel_diel",
    volume_l: float = 10.0,
    optical_path_cm: float = 2.2,
    sparge_vvm: float = 0.22,
    co2_pct: float = 3.0,
    temp_day_c: Optional[float] = None,
) -> Tuple[ReactorConfig, CampaignConfig]:
    """Create a practical smaller-scale bench/mini-pilot PBR configuration.

    Uses a thin optical path (default ``2.2 cm`` on a ``10 L`` flat panel) and
    moderate bleed-and-feed biomass control (``bleed_x_trigger_g_l = 1.15 g/L``)
    so light penetrates cleanly across the bulk reactor volume rather than
    confining photosynthesis to a thin front boundary layer.

    Args:
        base_reactor_id: Base reactor archetype ID.
        volume_l: Vessel liquid volume in liters (default ``10.0 L``).
        optical_path_cm: Optical path depth or tube inner diameter in cm (default ``2.2 cm``).
        sparge_vvm: Gas sparging rate in vvm (default ``0.22``).
        co2_pct: Inlet CO2 gas percentage (default ``3.0%``).
        temp_day_c: Optional daytime temperature override (defaults to host optimum).

    Returns:
        Tuple ``(reactor_cfg, campaign_cfg)`` tuned for practical small-reactor testing.
    """
    reactor = get_reactor_config(base_reactor_id)
    reactor.volume_l = float(volume_l)
    reactor.optical_path_m = float(optical_path_cm) / 100.0
    reactor.sparge_vvm = float(sparge_vvm)
    reactor.y_co2_in = float(co2_pct) / 100.0
    if temp_day_c is not None:
        reactor.t_day_c = float(temp_day_c)
        reactor.t_night_c = float(temp_day_c) if reactor.light_mode == "continuous" else max(16.0, float(temp_day_c) - 9.0)

    campaign = get_campaign_config("semi_continuous_21d")
    campaign.bleed_x_trigger_g_l = 1.15   # Keeps culture optically active across bulk depth
    campaign.bleed_fraction = 0.35
    campaign.bleed_interval_days = 2.5
    return reactor, campaign


def recommend_and_verify_species(
    species: str,
    product_id: str = "isoprene",
    reactor_id: str = "flat_panel_diel",
    volume_l: float = 10.0,
    optical_path_cm: float = 2.2,
    sparge_vvm: float = 0.22,
    co2_pct: float = 3.0,
    max_candidates: int = 180,
    check_genes: Optional[Sequence[str]] = None,
    dt_h: float = 1.0,
    base_dir: Path | str = ".",
    progress_cb: Optional[Callable[[str], None]] = None,
) -> RecommendationResult:
    """Execute the full CLI framework pipeline for any species and verify in a small reactor.

    Steps:
        1. Species & gene feasibility audit (verifies photoautotrophy, precursor
           availability, thermodynamics, and valid gene targets in the SBML).
        2. Proteome-constrained combinatorial screening strictly over valid genes.
        3. Multi-objective TOPSIS selection of the top balanced recommendation.
        4. Real-time verification of Recommended vs. Baseline inside a practical
           small-scale photobioreactor (default ``10 L``, ``2.2 cm`` path) with
           exact conservation audit and photic-zone coverage check.

    Args:
        species: Built-in host ID or path to an arbitrary SBML ``.xml`` file.
        product_id: Target product ID (default ``"isoprene"``).
        reactor_id: Base reactor archetype (``flat_panel_diel``, ``flat_panel_continuous``, ``tubular_diel``).
        volume_l: Reactor volume in liters (default ``10.0 L``).
        optical_path_cm: Optical path depth in cm (default ``2.2 cm``).
        sparge_vvm: Gas sparging rate in vvm.
        co2_pct: Inlet CO2 mole percentage.
        max_candidates: Maximum edit combinations to evaluate in ecFBA screening.
        check_genes: Optional list of custom gene/reaction names to verify.
        dt_h: Dynamic integration timestep in hours.
        base_dir: Workspace root directory.
        progress_cb: Optional callback invoked with live status lines.

    Returns:
        Completed ``RecommendationResult`` bundle.

    Raises:
        RuntimeError: If the species fails fundamental product feasibility checks.
    """
    def _emit(msg: str) -> None:
        """Forward a progress line to the optional caller callback.

        Args:
            msg: Human-readable status update string.
        """
        if progress_cb:
            progress_cb(msg)

    _emit(f"[1/4] Auditing species '{species}' for photoautotrophic {product_id} synthesis...")
    feas, org_cfg, prod_cfg, bundle, thermo, kinetics = audit_species_and_genes(
        species=species,
        product_id=product_id,
        check_genes=check_genes,
        base_dir=base_dir,
    )

    if not feas.product_feasible or bundle is None or org_cfg is None or prod_cfg is None or thermo is None or kinetics is None:
        raise RuntimeError(
            f"Species '{feas.species_name}' is NOT feasible for {product_id} production: "
            + "; ".join(feas.blockers)
        )

    _emit(
        f"      Feasibility PASSED | MDF = {feas.mdf_kj_mol:.1f} kJ/mol | "
        f"Valid targets: {len(feas.valid_targets())} | Absent targets: {len(feas.missing_targets())}"
    )

    reactor, campaign = make_small_bench_reactor(
        base_reactor_id=reactor_id,
        volume_l=volume_l,
        optical_path_cm=optical_path_cm,
        sparge_vvm=sparge_vvm,
        co2_pct=co2_pct,
        temp_day_c=org_cfg.physiology.t_opt_c,
    )

    _emit(f"[2/4] Screening up to {max_candidates} valid gene-edit combinations under proteome cap...")
    engine = EnzymeConstrainedEngine(bundle, kinetics, thermo, temp_c=org_cfg.physiology.t_opt_c)
    library = generate_combinatorial_library(engine, max_candidates=max_candidates)
    diel_req = reactor.light_mode == "diel"
    screened = screen_strain_library(engine, library, diel_required=diel_req)
    ranked = rank_candidates_topsis(screened, penalize_diel_inviable=diel_req)

    # Pick balanced top viable recommendation and baseline reference
    viable_df = ranked[ranked["diel_viable"] & (ranked["mu_h"] > 0.005)] if diel_req else ranked[ranked["mu_h"] > 0.005]
    top_row = viable_df.iloc[0] if len(viable_df) > 0 else ranked.iloc[0]
    base_rows = ranked[ranked["design_name"] == "S000_WT_Baseline"]
    base_row = base_rows.iloc[0] if len(base_rows) > 0 else ranked.iloc[-1]

    rec_design: StrainDesign = copy.deepcopy(top_row["_design_obj"])
    rec_design.name = "Recommended_Optimal"
    base_design: StrainDesign = copy.deepcopy(base_row["_design_obj"])
    base_design.name = "Unedited_Baseline"

    # Build plain-English rationale for recommended and rejected edits
    recommended_reasons = [
        f"Top multi-objective rank (TOPSIS {top_row['topsis_score']:.3f}) with {top_row['carbon_yield']*100:.1f}% carbon yield and {top_row['genetic_stability']*100:.1f}% stability.",
        f"Uses fast catalyst variant ({top_row['ortholog']}) to minimize protein load ({top_row['oe_burden_frac']*100:.1f}% overhead).",
        "Preserves daytime night-reserve capacity so the culture survives dark periods without starvation collapse.",
    ]
    rejected_notes: List[str] = []
    for m in feas.missing_targets():
        rejected_notes.append(f"{m.target} ({m.plain_name}): absent from {org_cfg.model_id}, excluded.")
    if diel_req:
        rejected_notes.append("glgC full knockout (0% reserve): rejected for outdoor day/night operation (causes overnight collapse).")
    rejected_notes.append("Extreme >15x overexpression: rejected because synthetic protein crowding slows cell growth and accelerates drift.")

    _emit(f"[3/4] Recommended strategy: {rec_design.signature()}")
    _emit(f"[4/4] Verifying in {volume_l:.0f} L practical photobioreactor ({optical_path_cm:.1f} cm path, {reactor.light_mode})...")

    sim_rec = simulate_pbr_campaign(engine, rec_design, reactor, campaign, dt_h=dt_h)
    sim_base = simulate_pbr_campaign(engine, base_design, reactor, campaign, dt_h=dt_h)
    audit_rec = audit_pbr_simulation(sim_rec, org_cfg, prod_cfg)
    audit_base = audit_pbr_simulation(sim_base, org_cfg, prod_cfg)

    # Compute bulk photic coverage to verify reactions are NOT trapped in a thin boundary layer
    tr = sim_rec.trajectory
    mean_x = float(tr["X_tot_g_L"].mean())
    peak_i = max(reactor.i_max_umol, 20.0)
    z_photic_cm = (math.log(peak_i / 15.0) / max(org_cfg.physiology.k_a_m2_per_g * 1000.0 * max(mean_x, 0.05), 1e-6)) * 100.0
    photic_coverage_pct = min(100.0, (z_photic_cm / max(optical_path_cm, 0.5)) * 100.0)

    daily_rec_g = sim_rec.kpis["sustained_vol_prod_g_L_d"] * volume_l
    daily_base_g = sim_base.kpis["sustained_vol_prod_g_L_d"] * volume_l
    gain_pct = ((daily_rec_g - daily_base_g) / max(daily_base_g, 1e-6)) * 100.0

    bench_metrics = {
        "volume_l": volume_l,
        "optical_path_cm": optical_path_cm,
        "illuminated_area_m2": round((volume_l * 1e-3) / reactor.optical_path_m, 3),
        "mean_biomass_g_l": round(mean_x, 3),
        "photic_depth_cm": round(z_photic_cm, 2),
        "photic_coverage_pct": round(photic_coverage_pct, 1),
        "rec_daily_g": round(daily_rec_g, 3),
        "base_daily_g": round(daily_base_g, 3),
        "yield_gain_vs_baseline_pct": round(gain_pct, 1),
        "rec_annual_kg": round((daily_rec_g * campaign.operating_days_per_year) / 1000.0, 3),
        "co2_capture_pct": round(sim_rec.kpis["co2_capture_efficiency"] * 100.0, 1),
        "peak_lel_pct": round(sim_rec.kpis["max_lel_ratio"] * 100.0, 2),
        "audit_passed": audit_rec.passed,
    }

    return RecommendationResult(
        feasibility=feas,
        recommended_design=rec_design,
        baseline_design=base_design,
        ranked_table=ranked,
        recommended_reasons=recommended_reasons,
        rejected_notes=rejected_notes,
        reactor=reactor,
        campaign=campaign,
        sim_recommended=sim_rec,
        sim_baseline=sim_base,
        audit_recommended=audit_rec,
        audit_baseline=audit_base,
        bench_metrics=bench_metrics,
    )


def parse_edit_spec(spec_str: str) -> List[GeneticEdit]:
    """Parse a comma-separated CLI genetic edit string into ``GeneticEdit`` objects.

    Supported token formats:
        - ``target:KO`` (knockout, factor 0.0)
        - ``target:KD:0.5`` (knockdown, factor in [0, 1])
        - ``target:OE:3.0`` (overexpression, factor >= 1.0)
        - ``ispS:ORTHOLOG:EgIspS`` (heterologous enzyme ortholog swap)

    Args:
        spec_str: Comma-separated edit specification string passed on the command line.

    Returns:
        List of parsed ``GeneticEdit`` instances ready for strict genome validation.

    Raises:
        InfeasibleEditError: If a token syntax or edit mode is invalid.
    """
    edits: List[GeneticEdit] = []
    for raw_tok in spec_str.split(","):
        tok = raw_tok.strip()
        if not tok:
            continue
        parts = [p.strip() for p in tok.split(":")]
        if len(parts) < 2:
            raise InfeasibleEditError(
                f"Malformed edit token '{tok}'. Expected 'target:MODE[:value]' (e.g. 'dxs:OE:3.0' or 'phaEC:KO').",
                code="INVALID_EDIT_SYNTAX",
            )
        target = parts[0]
        mode = parts[1].upper()
        if mode == "KO":
            edits.append(GeneticEdit(target=target, mode="KO", factor=0.0))
        elif mode == "KD":
            val = float(parts[2]) if len(parts) >= 3 else 0.5
            edits.append(GeneticEdit(target=target, mode="KD", factor=val))
        elif mode == "OE":
            val = float(parts[2]) if len(parts) >= 3 else 2.5
            edits.append(GeneticEdit(target=target, mode="OE", factor=val))
        elif mode == "ORTHOLOG":
            if len(parts) < 3 or not parts[2]:
                raise InfeasibleEditError(
                    f"ORTHOLOG edit for '{target}' requires a variant name (e.g. 'ispS:ORTHOLOG:EgIspS').",
                    code="INVALID_EDIT_SYNTAX",
                )
            edits.append(GeneticEdit(target=target, mode="ORTHOLOG", factor=1.0, ortholog_key=parts[2]))
        else:
            raise InfeasibleEditError(
                f"Unsupported edit mode '{mode}' for target '{target}'. Use KO, KD, OE, or ORTHOLOG.",
                code="INVALID_EDIT_MODE",
            )
    return edits
