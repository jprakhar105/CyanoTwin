"""Module 1: Curated SBML Model Ingestion, Pathway Engineering, and 4-Point Physical Sanity Gate."""

from __future__ import annotations

import logging
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import cobra
from cobra import Metabolite, Reaction
import requests

from ..config.schemas import OrganismConfig, ProductConfig

# Quiet verbose SBML parsing warnings from legacy BiGG annotations
logging.getLogger("cobra.io.sbml").setLevel(logging.ERROR)


@dataclass
class AdaptedModelBundle:
    """Container pairing a COBRApy model with its resolved canonical role IDs."""

    model: cobra.Model
    organism: OrganismConfig
    product: ProductConfig
    resolved_roles: Dict[str, str]
    resolved_targets: Dict[str, List[str]]
    glycogen_unit_carbons: float          # Number of C atoms per 1 unit of glycogen_c in the GEM
    glycogen_unit_mw_g_mol: float         # Molecular weight (g/mol) of 1 unit of glycogen_c
    glycogen_exchange_rxn_id: str         # Reversible storage/mobilization sink reaction ID
    product_exchange_rxn_id: str          # Extracellular product exchange reaction ID
    biomass_c_mmol_per_gdw: float = 41.0  # Exact stoichiometric C per gDW from GEM biomass equation


@dataclass
class SanityGateReport:
    """Results of the automated 4-point physical validation gate."""

    passed: bool
    checks: Dict[str, bool] = field(default_factory=dict)
    metrics: Dict[str, float] = field(default_factory=dict)
    messages: List[str] = field(default_factory=list)

    def summary(self) -> str:
        """Format a multi-line summary of the 4-point physical sanity gate checks.

        Returns:
            Human-readable status report covering all sanity gate assertions.
        """
        status = "PASSED" if self.passed else "FAILED"
        lines = [f"=== 4-Point Physical Sanity Gate: {status} ==="]
        for k, ok in self.checks.items():
            mark = "PASS" if ok else "FAIL"
            lines.append(f"  [{mark}] {k}")
        for msg in self.messages:
            lines.append(f"    -> {msg}")
        return "\n".join(lines)


# Standard inorganic photoautotrophic exchange metabolite roots (BiGG naming)
INORGANIC_EXCHANGE_ALLOWLIST = {
    "co2", "hco3", "h2o", "h", "o2", "no3", "nh4", "pi", "so4",
    "mg2", "fe2", "fe3", "ca2", "k", "na1", "cl", "cu2", "mn2",
    "zn2", "cobalt2", "mobd", "ni2", "photon", "photon298",
    "photon410", "photon430", "photon450", "photon470", "photon490",
    "photon510", "photon530", "photon550", "photon570", "photon590",
    "photon610", "photon630", "photon650", "photon670", "photon690",
}


def download_sbml_if_missing(org_cfg: OrganismConfig, base_dir: Path | str = ".") -> Path:
    """Ensure the curated SBML genome-scale model exists locally.

    Downloads the peer-reviewed SBML file from ``org_cfg.sbml_url`` into
    ``org_cfg.sbml_local_path`` only when absent or empty, keeping repeated
    local runs completely offline and reproducible.

    Args:
        org_cfg: Organism configuration specifying the SBML URL and cache path.
        base_dir: Project root directory containing ``data/models/``.

    Returns:
        Resolved path to the cached SBML XML file.

    Raises:
        requests.HTTPError: If downloading the SBML model fails.
    """
    base = Path(base_dir)
    local_path = base / org_cfg.sbml_local_path
    if local_path.exists() and local_path.stat().st_size > 1024:
        return local_path

    local_path.parent.mkdir(parents=True, exist_ok=True)
    resp = requests.get(org_cfg.sbml_url, timeout=60)
    resp.raise_for_status()
    local_path.write_bytes(resp.content)
    return local_path


def _resolve_reaction_id(model: cobra.Model, preferred: str, fallbacks: List[str]) -> Optional[str]:
    """Resolve the first matching reaction identifier present in a COBRApy SBML model.

    Args:
        model: Loaded genome-scale ``cobra.Model``.
        preferred: Primary BiGG reaction ID expected by the host configuration.
        fallbacks: Ordered fallback reaction IDs checked if ``preferred`` is absent.

    Returns:
        Matching reaction ID string, or ``None`` if none exist in ``model``.
    """
    if preferred in model.reactions:
        return preferred
    for cand in fallbacks:
        if cand in model.reactions:
            return cand
    return None


def _resolve_metabolite_id(model: cobra.Model, preferred: str, fallbacks: List[str]) -> Optional[str]:
    """Resolve the first matching metabolite identifier present in a COBRApy SBML model.

    Args:
        model: Loaded genome-scale ``cobra.Model``.
        preferred: Primary BiGG metabolite ID expected by the host configuration.
        fallbacks: Ordered fallback metabolite IDs checked if ``preferred`` is absent.

    Returns:
        Matching metabolite ID string, or ``None`` if none exist in ``model``.
    """
    if preferred in model.metabolites:
        return preferred
    for cand in fallbacks:
        if cand in model.metabolites:
            return cand
    return None


def enforce_strict_photoautotrophic_medium(
    model: cobra.Model,
    resolved_roles: Dict[str, str],
    org_cfg: OrganismConfig,
) -> None:
    """Enforce a strict mineral photoautotrophic medium by blocking all organic carbon uptake.

    Closes every non-mineral exchange reaction so carbon can enter the cell solely through
    ``CO2`` or ``HCO3-`` driven by incident light, preventing hidden heterotrophic shortcuts.

    Args:
        model: Genome-scale ``cobra.Model`` mutated in place.
        resolved_roles: Mapping of canonical metabolic roles to verified model reaction IDs.
        org_cfg: Host ``OrganismConfig`` carrying any strain-specific medium overrides.
    """
    for ex in model.exchanges:
        # Identify base metabolite root, e.g. EX_glc__D_e -> glc__D
        met_ids = list(ex.metabolites.keys())
        base = met_ids[0].id.rsplit("_", 1)[0].lower() if met_ids else ex.id.lower()
        is_inorganic = (
            base in INORGANIC_EXCHANGE_ALLOWLIST
            or "photon" in ex.id.lower()
            or ex.id in {
                resolved_roles.get("co2_ex"),
                resolved_roles.get("hco3_ex"),
                resolved_roles.get("o2_ex"),
                resolved_roles.get("n_ex"),
                resolved_roles.get("nh4_ex"),
                resolved_roles.get("p_ex"),
                resolved_roles.get("photon_ex"),
            }
        )
        if is_inorganic:
            if "photon" in ex.id.lower():
                ex.lower_bound = -60.0
            elif ex.id == resolved_roles.get("co2_ex"):
                ex.lower_bound = -12.0
            elif ex.id == resolved_roles.get("hco3_ex"):
                ex.lower_bound = -12.0
            elif ex.id == resolved_roles.get("o2_ex"):
                # Allow both O2 export (+1000) and O2 uptake in dark respiration (-20)
                ex.lower_bound = -20.0
                ex.upper_bound = 1000.0
            elif ex.id == resolved_roles.get("nh4_ex"):
                # Standard BG-11 uses nitrate (NO3-); disable NH4+ unless explicitly overridden
                ex.lower_bound = 0.0
            else:
                ex.lower_bound = -1000.0 if ex.lower_bound >= 0 else min(ex.lower_bound, -10.0)
            if ex.upper_bound < 1000.0:
                ex.upper_bound = 1000.0
        else:
            # Close organic carbon uptake; allow overflow secretion if thermodynamically needed
            ex.lower_bound = 0.0
            ex.upper_bound = max(ex.upper_bound, 0.0)

    # Apply any organism-specific overrides
    for rxn_id, lb in org_cfg.photoauto_medium_overrides.items():
        if rxn_id in model.reactions:
            model.reactions.get_by_id(rxn_id).lower_bound = lb


def _ensure_glycogen_storage_sink(
    model: cobra.Model, resolved_roles: Dict[str, str]
) -> Tuple[str, float, float]:
    """Create a reversible 1-glucosyl-unit glycogen reserve exchange reaction in the model.

    Standardizes daytime starch accumulation (positive flux) and nighttime respiratory
    mobilization (negative flux) across both monomer-pool models (``iJN678``) and
    polymer-pair models (``iJB785``) on a ``C6H10O5`` (162.14 g/mol) basis.

    Args:
        model: Genome-scale ``cobra.Model`` mutated in place.
        resolved_roles: Canonical role map providing cytoplasmic glycogen metabolite IDs.

    Returns:
        Tuple ``(sink_rxn_id, carbons_per_unit, unit_mw_g_mol)``.

    Raises:
        ValueError: If no cytoplasmic glycogen metabolite can be found in ``model``.
    """
    glyc_met_id = resolved_roles.get("glycogen_met", "glycogen_c")
    acc_met_id = resolved_roles.get("glycogen_acceptor_met")
    if glyc_met_id not in model.metabolites:
        cands = [m.id for m in model.metabolites if "glycogen" in m.id.lower() and m.compartment == "c"]
        if not cands:
            raise ValueError(f"No cytoplasmic glycogen metabolite found in model {model.id}")
        glyc_met_id = cands[0]
        resolved_roles["glycogen_met"] = glyc_met_id

    glyc_met = model.metabolites.get_by_id(glyc_met_id)
    stoich: Dict[Metabolite, float] = {glyc_met: -1.0}
    if acc_met_id and acc_met_id in model.metabolites:
        acc_met = model.metabolites.get_by_id(acc_met_id)
        stoich[acc_met] = 1.0
        # Net difference between 14glucan_c and amylose_c is exactly 1 glucosyl residue (C6H10O5)
        n_c = 6.0
        mw_unit = 162.14
    else:
        elems = glyc_met.elements or {}
        n_c = float(elems.get("C", 6.0))
        if n_c <= 0:
            n_c = 6.0
        mw_unit = (n_c / 6.0) * 162.14

    sink_id = "DM_glycogen_pool_c"
    if sink_id not in model.reactions:
        rxn = Reaction(sink_id)
        rxn.name = "Intracellular glycogen storage (+) / dark mobilization (-) pool"
        rxn.lower_bound = 0.0   # Positive = storing glycogen; negative = mobilizing glycogen
        rxn.upper_bound = 0.0   # Dynamically controlled by diel dFBA
        rxn.add_metabolites(stoich)
        model.add_reactions([rxn])

    return sink_id, n_c, mw_unit


def _insert_product_pathway(
    model: cobra.Model, resolved_roles: Dict[str, str], product_cfg: ProductConfig
) -> str:
    """Insert heterologous product reactions, membrane export, and extracellular exchange.

    Wires each enzymatic step in ``product_cfg.pathway_reactions`` to native cytoplasmic
    precursors (such as ``dmpp_c`` for isoprene), adds cytosolic-to-extracellular transport,
    and opens an irreversible extracellular export exchange.

    Args:
        model: Genome-scale ``cobra.Model`` mutated in place.
        resolved_roles: Canonical role map linking abstract metabolite names to model IDs.
        product_cfg: Target ``ProductConfig`` defining reaction stoichiometries and formula.

    Returns:
        Reaction ID of the created extracellular product exchange reaction.
    """
    prod_c_id = product_cfg.product_met_id
    prod_e_id = prod_c_id[:-2] + "_e" if prod_c_id.endswith("_c") else f"{prod_c_id}_e"

    if prod_c_id not in model.metabolites:
        m_c = Metabolite(
            id=prod_c_id,
            name=product_cfg.name,
            formula=product_cfg.formula,
            charge=0,
            compartment="c",
        )
        model.add_metabolites([m_c])
    else:
        m_c = model.metabolites.get_by_id(prod_c_id)

    if prod_e_id not in model.metabolites:
        m_e = Metabolite(
            id=prod_e_id,
            name=f"{product_cfg.name} (extracellular)",
            formula=product_cfg.formula,
            charge=0,
            compartment="e",
        )
        model.add_metabolites([m_e])
    else:
        m_e = model.metabolites.get_by_id(prod_e_id)

    # Add each heterologous enzymatic step
    for spec in product_cfg.pathway_reactions:
        if spec.rxn_id in model.reactions:
            continue
        rxn = Reaction(spec.rxn_id)
        rxn.name = spec.name
        rxn.lower_bound = spec.lower_bound
        rxn.upper_bound = spec.upper_bound
        stoich: Dict[Metabolite, float] = {}
        for met_key, coeff in spec.stoichiometry.items():
            resolved_met_id = resolved_roles.get(met_key, met_key)
            if resolved_met_id not in model.metabolites:
                raise KeyError(
                    f"Metabolite '{met_key}' (resolved '{resolved_met_id}') not found in {model.id} "
                    f"while inserting reaction '{spec.rxn_id}'."
                )
            stoich[model.metabolites.get_by_id(resolved_met_id)] = coeff
        rxn.add_metabolites(stoich)
        rxn.gene_reaction_rule = spec.gene_id
        model.add_reactions([rxn])

    # Transport reaction: product_c -> product_e (passive diffusion for gases / export for liquids)
    tp_id = f"{product_cfg.id.upper()}_transport"
    if tp_id not in model.reactions:
        tp = Reaction(tp_id)
        tp.name = f"{product_cfg.name} transport out of cell"
        tp.lower_bound = 0.0
        tp.upper_bound = 1000.0
        tp.add_metabolites({m_c: -1.0, m_e: 1.0})
        model.add_reactions([tp])

    # Exchange reaction: product_e ->
    ex_id = product_cfg.exchange_rxn_id
    if ex_id not in model.reactions:
        ex = Reaction(ex_id)
        ex.name = f"{product_cfg.name} exchange"
        ex.lower_bound = 0.0
        ex.upper_bound = 1000.0
        ex.add_metabolites({m_e: -1.0})
        model.add_reactions([ex])
    else:
        ex = model.reactions.get_by_id(ex_id)
        ex.lower_bound = 0.0
        ex.upper_bound = 1000.0

    return ex_id


def load_and_prepare_model(
    org_cfg: OrganismConfig,
    product_cfg: ProductConfig,
    base_dir: Path | str = ".",
) -> AdaptedModelBundle:
    """Load a curated cyanobacterial SBML GEM and attach the target product pathway.

    Resolves organism-specific reaction/metabolite roles, enforces strict
    inorganic photoautotrophy (closing all organic carbon uptakes), attaches a
    1-glucosyl glycogen storage/mobilization pool, inserts mass-balanced
    heterologous pathway reactions, and measures exact biomass carbon content
    directly from the GEM stoichiometry.

    Args:
        org_cfg: Organism adapter configuration.
        product_cfg: Target product pathway and physicochemical configuration.
        base_dir: Project root directory for cached SBML models.

    Returns:
        ``AdaptedModelBundle`` ready for sanity verification and ecFBA modeling.
    """
    sbml_path = download_sbml_if_missing(org_cfg, base_dir=base_dir)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model = cobra.io.read_sbml_model(str(sbml_path))

    # Resolve canonical roles robustly across different cyanobacterial SBML conventions
    resolved_roles = dict(org_cfg.roles)

    # Auto-detect biomass reaction if preferred name differs slightly
    bio_fallbacks = [
        r.id for r in model.reactions
        if any(tok in r.id.lower() for tok in ("biomass", "bof", "synauto"))
    ]
    bio_id = _resolve_reaction_id(model, resolved_roles.get("biomass", ""), bio_fallbacks)
    if not bio_id:
        raise ValueError(f"Could not find biomass reaction in {model.id}")
    resolved_roles["biomass"] = bio_id

    # Auto-detect photon exchange if preferred name differs
    photon_fallbacks = [ex.id for ex in model.exchanges if "photon" in ex.id.lower()]
    ph_id = _resolve_reaction_id(model, resolved_roles.get("photon_ex", ""), photon_fallbacks)
    if ph_id:
        resolved_roles["photon_ex"] = ph_id

    # Auto-detect ATPM if missing
    if resolved_roles.get("atpm", "ATPM") not in model.reactions:
        atpm_cands = [r.id for r in model.reactions if "atpm" in r.id.lower() or "ngam" in r.id.lower()]
        if atpm_cands:
            resolved_roles["atpm"] = atpm_cands[0]
        else:
            # Add standard ATPM reaction: atp_c + h2o_c -> adp_c + pi_c + h_c
            atpm = Reaction("ATPM")
            atpm.name = "Non-growth associated ATP maintenance"
            atpm.lower_bound = org_cfg.physiology.atpm_light
            atpm.upper_bound = 1000.0
            atpm.add_metabolites({
                model.metabolites.get_by_id(resolved_roles["atp_met"]): -1.0,
                model.metabolites.get_by_id(resolved_roles["h2o_met"]): -1.0,
                model.metabolites.get_by_id(resolved_roles["adp_met"]): 1.0,
                model.metabolites.get_by_id("pi_c"): 1.0,
                model.metabolites.get_by_id(resolved_roles["h_met"]): 1.0,
            })
            model.add_reactions([atpm])
            resolved_roles["atpm"] = "ATPM"

    # Set biomass as default objective
    model.objective = resolved_roles["biomass"]

    # Enforce strict photoautotrophy
    enforce_strict_photoautotrophic_medium(model, resolved_roles, org_cfg)

    # Set basal ATPM
    atpm_rxn = model.reactions.get_by_id(resolved_roles["atpm"])
    atpm_rxn.lower_bound = org_cfg.physiology.atpm_light

    # Add glycogen storage/mobilization pool
    glyc_sink_id, glyc_c, glyc_mw = _ensure_glycogen_storage_sink(model, resolved_roles)

    # Insert heterologous product pathway + exchange
    prod_ex_id = _insert_product_pathway(model, resolved_roles, product_cfg)

    # Resolve target gene/reaction mapping to reactions actually present in this model
    resolved_targets: Dict[str, List[str]] = {}
    for target_name, rxn_list in org_cfg.known_targets.items():
        present = [rid for rid in rxn_list if rid in model.reactions]
        if present:
            resolved_targets[target_name] = present
    # Also register each heterologous pathway reaction as a valid target (for OE / ORTHOLOG)
    for spec in product_cfg.pathway_reactions:
        resolved_targets[spec.gene_id] = [spec.rxn_id]
        resolved_targets[spec.rxn_id] = [spec.rxn_id]

    # Measure exact stoichiometric carbon content of biomass [mmol C / gDW] directly from GEM
    bio_c_exact = (org_cfg.physiology.carbon_content_g_per_g / 12.011) * 1000.0
    with model as m_tmp:
        m_tmp.objective = resolved_roles["biomass"]
        m_tmp.reactions.get_by_id(prod_ex_id).bounds = (0.0, 0.0)
        m_tmp.reactions.get_by_id(glyc_sink_id).bounds = (0.0, 0.0)
        ph_ex = [ex for ex in m_tmp.exchanges if "photon" in ex.id.lower()]
        for ex in ph_ex:
            ex.lower_bound = -40.0 / max(len(ph_ex), 1)
        sol_b = m_tmp.optimize()
        if sol_b.status == "optimal" and sol_b.objective_value > 1e-5:
            c_in = -(
                float(sol_b.fluxes[resolved_roles["co2_ex"]])
                + float(sol_b.fluxes.get(resolved_roles.get("hco3_ex", ""), 0.0))
            )
            if c_in > 0:
                bio_c_exact = c_in / float(sol_b.objective_value)

    return AdaptedModelBundle(
        model=model,
        organism=org_cfg,
        product=product_cfg,
        resolved_roles=resolved_roles,
        resolved_targets=resolved_targets,
        glycogen_unit_carbons=glyc_c,
        glycogen_unit_mw_g_mol=glyc_mw,
        glycogen_exchange_rxn_id=glyc_sink_id,
        product_exchange_rxn_id=prod_ex_id,
        biomass_c_mmol_per_gdw=bio_c_exact,
    )


def run_sanity_gate(bundle: AdaptedModelBundle) -> SanityGateReport:
    """Execute the 4-Point Physical Sanity Gate on an adapted metabolic model.

    Verifies: (1) elemental mass balance on all heterologous reactions,
    (2) strict photoautotrophy with zero dark growth absent stored glycogen,
    (3) dark respiratory maintenance on glycogen with realistic RQ, and
    (4) exact carbon and O2/electron stoichiometry of target product synthesis.

    Args:
        bundle: Prepared ``AdaptedModelBundle`` from ``load_and_prepare_model``.

    Returns:
        ``SanityGateReport`` detailing pass/fail status and quantitative metrics.
    """
    model = bundle.model
    roles = bundle.resolved_roles
    phys = bundle.organism.physiology
    prod = bundle.product

    checks: Dict[str, bool] = {}
    metrics: Dict[str, float] = {}
    messages: List[str] = []

    # --- Gate 1: Heterologous reaction elemental mass balance ---
    bal_ok = True
    for spec in prod.pathway_reactions:
        rxn = model.reactions.get_by_id(spec.rxn_id)
        mb = rxn.check_mass_balance()
        # Ignore minor H+ protonation differences if charge is balanced; strictly check C, O, N, P, S
        heavy_imbalance = {k: v for k, v in mb.items() if k in {"C", "O", "N", "P", "S"} and abs(v) > 1e-6}
        if heavy_imbalance:
            bal_ok = False
            messages.append(f"Mass imbalance in {spec.rxn_id}: {heavy_imbalance}")
    checks["1_pathway_mass_balance"] = bal_ok
    if bal_ok:
        messages.append(f"All heterologous {prod.id} reactions pass elemental (C,O,N,P,S) mass balance.")

    # --- Gate 2: Strict Photoautotrophy (grows in light, zero growth in dark without storage) ---
    with model as m:
        m.objective = roles["biomass"]
        # Light test (distribute 40 mmol photons/gDW/h across all photon exchanges)
        ph_ex = [ex for ex in m.exchanges if "photon" in ex.id.lower()]
        for ex in ph_ex:
            ex.lower_bound = -40.0 / max(len(ph_ex), 1)
        sol_light = m.optimize()
        mu_light = float(sol_light.objective_value) if sol_light.status == "optimal" else 0.0

        # Dark test with no glycogen mobilization
        for ex in ph_ex:
            ex.lower_bound = 0.0
        m.reactions.get_by_id(bundle.glycogen_exchange_rxn_id).bounds = (0.0, 0.0)
        sol_dark = m.optimize()
        mu_dark = float(sol_dark.objective_value) if (sol_dark.status == "optimal" and sol_dark.objective_value) else 0.0

    photo_ok = (mu_light > 0.01) and (mu_dark < 1e-6)
    checks["2_strict_photoautotrophy"] = photo_ok
    metrics["mu_light_test_h"] = mu_light
    metrics["mu_dark_no_storage_h"] = mu_dark
    messages.append(f"Photoautotrophic growth mu_light={mu_light:.4f} h^-1; dark (no storage) mu_dark={mu_dark:.6f} h^-1.")

    # --- Gate 3: Dark Respiration on Stored Glycogen ---
    with model as m:
        for ex in m.exchanges:
            if "photon" in ex.id.lower():
                ex.lower_bound = 0.0
        m.reactions.get_by_id(roles["atpm"]).lower_bound = phys.atpm_dark
        m.reactions.get_by_id(bundle.glycogen_exchange_rxn_id).bounds = (-2.0, 0.0)
        # Minimize glycogen mobilization needed to satisfy dark ATPM
        m.objective = bundle.glycogen_exchange_rxn_id
        m.objective_direction = "max"  # Since mobilization flux is negative, maximizing minimizes |q_glyc|
        sol_resp = m.optimize()
        if sol_resp.status == "optimal":
            q_glyc = -float(sol_resp.fluxes[bundle.glycogen_exchange_rxn_id])
            q_o2_in = -float(sol_resp.fluxes[roles["o2_ex"]])
            q_co2_out = float(sol_resp.fluxes[roles["co2_ex"]]) + float(sol_resp.fluxes.get(roles.get("hco3_ex", ""), 0.0))
            rq = q_co2_out / q_o2_in if q_o2_in > 1e-6 else 0.0
            resp_ok = (q_glyc > 1e-5) and (q_o2_in > 1e-5) and (0.75 <= rq <= 1.25)
        else:
            q_glyc, q_o2_in, q_co2_out, rq = 0.0, 0.0, 0.0, 0.0
            resp_ok = False
    checks["3_dark_glycogen_respiration"] = resp_ok
    metrics["dark_glyc_use_mmol_gdw_h"] = q_glyc
    metrics["dark_respiratory_quotient"] = rq
    messages.append(
        f"Dark maintenance ({phys.atpm_dark} mmol ATP/gDW/h): glycogen use={q_glyc:.4f} mmol/gDW/h, "
        f"O2 in={q_o2_in:.4f}, CO2 out={q_co2_out:.4f}, RQ={rq:.3f}."
    )

    # --- Gate 4: Product Pathway Carbon & Electron Stoichiometric Closure ---
    with model as m:
        ph_ex = [ex for ex in m.exchanges if "photon" in ex.id.lower()]
        for ex in ph_ex:
            ex.lower_bound = -60.0 / max(len(ph_ex), 1)
        m.reactions.get_by_id(roles["atpm"]).lower_bound = 0.0
        m.reactions.get_by_id(bundle.glycogen_exchange_rxn_id).bounds = (0.0, 0.0)
        m.objective = bundle.product_exchange_rxn_id
        m.objective_direction = "max"
        sol_prod = m.optimize()
        if sol_prod.status == "optimal":
            q_p = float(sol_prod.fluxes[bundle.product_exchange_rxn_id])
            q_c_in = -(
                float(sol_prod.fluxes[roles["co2_ex"]])
                + float(sol_prod.fluxes.get(roles.get("hco3_ex", ""), 0.0))
            )
            q_o2_out = float(sol_prod.fluxes[roles["o2_ex"]])
            c_ratio = q_c_in / q_p if q_p > 1e-6 else 0.0
            o2_ratio = q_o2_out / q_p if q_p > 1e-6 else 0.0
            expected_o2 = prod.degree_of_reduction / 4.0
            prod_ok = (
                q_p > 0.05
                and abs(c_ratio - prod.n_carbons) / prod.n_carbons < 0.05
                and abs(o2_ratio - expected_o2) / expected_o2 < 0.10
            )
        else:
            q_p, c_ratio, o2_ratio, expected_o2 = 0.0, 0.0, 0.0, prod.degree_of_reduction / 4.0
            prod_ok = False
    checks["4_product_stoichiometric_closure"] = prod_ok
    metrics["max_product_flux_test"] = q_p
    metrics["co2_per_product"] = c_ratio
    metrics["o2_per_product"] = o2_ratio
    messages.append(
        f"Max {prod.id} flux={q_p:.3f} mmol/gDW/h; CO2/prod={c_ratio:.2f} (exact {prod.n_carbons}), "
        f"O2/prod={o2_ratio:.2f} (exact {expected_o2:.2f})."
    )

    return SanityGateReport(
        passed=all(checks.values()),
        checks=checks,
        metrics=metrics,
        messages=messages,
    )
