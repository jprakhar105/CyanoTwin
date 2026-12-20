"""Command-line interface for CyanoTwin multi-scale cyanobacterial simulations.

Provides reproducible pure-Python execution for physical sanity verification,
combinatorial ecFBA Pareto screening, coupled diel lifecycle photobioreactor
campaigns, industrial plant scale-up, and static web-workbench data export.

Example:
    Run the 4-point sanity gate on Synechocystis PCC 6803 producing isoprene::

        python -m cyanotwin.cli sanity --organism synechocystis_pcc6803 --product isoprene

    Run a 300-strain combinatorial screen and export ranked CSV::

        python -m cyanotwin.cli screen --organism synechocystis_pcc6803 --product isoprene --out outputs/screen.csv

    Export the precomputed JSON bundle for the GitHub Pages web workbench::

        python -m cyanotwin.cli export-web --out gui/static/precomputed_data.json
"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd

from .config import (
    CAMPAIGN_REGISTRY,
    ORGANISM_REGISTRY,
    PRODUCT_REGISTRY,
    REACTOR_REGISTRY,
    GeneticEdit,
    StrainDesign,
    get_campaign_config,
    get_organism_config,
    get_product_config,
    get_reactor_config,
)
from .core.audit import audit_pbr_simulation
from .core.ecfba import EnzymeConstrainedEngine, InfeasibleEditError
from .core.pbr_diel import compute_light_depth_field, simulate_pbr_campaign
from .core.properties import KineticsDatabase, compute_pathway_mdf
from .core.recommender import (
    audit_species_and_genes,
    parse_edit_spec,
    recommend_and_verify_species,
)
from .core.sbml_adapter import load_and_prepare_model, run_sanity_gate
from .core.scaleup import (
    compute_scaleup_design,
    optimize_campaign_cycle_length,
    run_catpred_uncertainty_monte_carlo,
    run_oat_sensitivity,
)
from .core.screening import generate_combinatorial_library, rank_candidates_topsis, screen_strain_library

warnings.filterwarnings("ignore", category=UserWarning)

ROOT_DIR = Path(__file__).resolve().parents[1]


def build_engine(organism_id: str, product_id: str, temp_c: float = 32.0):
    """Instantiate validated SBML bundle, thermodynamics, kinetics, and ecFBA engine.

    Args:
        organism_id: Key in ``ORGANISM_REGISTRY``.
        product_id: Key in ``PRODUCT_REGISTRY``.
        temp_c: Reference operating temperature in degrees Celsius.

    Returns:
        Tuple ``(org_cfg, prod_cfg, bundle, sanity, thermo, kinetics, engine)``.
    """
    org_cfg = get_organism_config(organism_id)
    prod_cfg = get_product_config(product_id)
    bundle = load_and_prepare_model(org_cfg, prod_cfg, base_dir=ROOT_DIR)
    sanity = run_sanity_gate(bundle)
    thermo = compute_pathway_mdf(prod_cfg, ph=7.5, temp_c=temp_c)
    kinetics = KineticsDatabase()
    kinetics.register_product_enzymes(prod_cfg)
    engine = EnzymeConstrainedEngine(bundle, kinetics, thermo=thermo, temp_c=temp_c)
    return org_cfg, prod_cfg, bundle, sanity, thermo, kinetics, engine


def cmd_sanity(args: argparse.Namespace) -> int:
    """Execute the Module 1 4-point physical sanity gate and Module 2 MDF check.

    Args:
        args: Parsed CLI namespace containing ``organism`` and ``product``.

    Returns:
        Exit code ``0`` if every stoichiometry and thermodynamics check passes, else ``1``.
    """
    org_cfg, prod_cfg, bundle, sanity, thermo, kinetics, _ = build_engine(args.organism, args.product)
    print(f"Organism : {org_cfg.name} ({org_cfg.model_id})")
    print(f"Product  : {prod_cfg.name} [{prod_cfg.formula}, phase={prod_cfg.phase}]")
    print(sanity.summary())
    print(f"\nPathway MDF ({thermo.engine}): {thermo.mdf_kj_mol:.2f} kJ/mol | Bottleneck: {thermo.bottleneck_rxn}")
    print(thermo.reaction_table.to_string(index=False))
    return 0 if sanity.passed else 1


def cmd_screen(args: argparse.Namespace) -> int:
    """Run Tier-1 combinatorial ecFBA screening and TOPSIS multi-objective ranking.

    Args:
        args: Parsed CLI namespace with ``organism``, ``product``, ``max_candidates``,
            ``top_n``, ``continuous_light``, and optional ``out`` CSV path.

    Returns:
        Exit code ``0`` on success, or ``1`` if the host SBML fails the sanity gate.
    """
    org_cfg, prod_cfg, bundle, sanity, thermo, kinetics, engine = build_engine(args.organism, args.product)
    if not sanity.passed:
        print(sanity.summary(), file=sys.stderr)
        return 1

    library = generate_combinatorial_library(engine, max_candidates=args.max_candidates)
    screened = screen_strain_library(engine, library, diel_required=not args.continuous_light)
    ranked = rank_candidates_topsis(screened, penalize_diel_inviable=not args.continuous_light)

    cols = [
        "rank", "design_name", "signature", "mu_h", "q_product_mg_gdw_h",
        "carbon_yield", "oe_burden_frac", "genetic_stability", "diel_viable",
        "is_pareto", "topsis_score",
    ]
    print(f"Screened {len(ranked)} combinatorial designs | Pareto-optimal: {int(ranked['is_pareto'].sum())}")
    print(ranked[cols].head(args.top_n).round(4).to_string(index=False))

    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        ranked.drop(columns=["_design_obj"], errors="ignore").to_csv(out_path, index=False)
        print(f"\nSaved full ranked screen to {out_path}")
    return 0


def cmd_simulate(args: argparse.Namespace) -> int:
    """Run a coupled diel lifecycle PBR simulation, conservation audit, and sizing calculation.

    Supports both preset strains and explicit manual ``--edits`` strings validated strictly
    against the host genome, proteome ceiling, night reserve survival, and thermal limits.

    Args:
        args: Parsed CLI namespace with organism, product, reactor, campaign, strain or
            ``edits``, ``pull_weight``, ``dt_h``, and optional ``out_dir``.

    Returns:
        Exit code ``0`` on valid simulation completion, or ``1`` if sanity or edit checks fail.
    """
    reactor = get_reactor_config(args.reactor)
    campaign = get_campaign_config(args.campaign)
    org_cfg, prod_cfg, bundle, sanity, thermo, kinetics, engine = build_engine(
        args.organism, args.product, temp_c=reactor.t_day_c
    )
    if not sanity.passed:
        print(sanity.summary(), file=sys.stderr)
        return 1

    # Select strain preset or parse explicit manual --edits string
    try:
        if getattr(args, "edits", ""):
            parsed_edits = parse_edit_spec(args.edits)
            design = StrainDesign(
                "Custom_Manual_Edits",
                parsed_edits,
                product_pull_weight=float(getattr(args, "pull_weight", 0.45)),
            )
            engine.validate_strain_design(design, reactor=reactor)
        elif args.strain == "wt":
            primary = prod_cfg.pathway_reactions[0].gene_id
            default_orth = next(iter(prod_cfg.ortholog_library.keys()), None)
            edits = [GeneticEdit(primary, "ORTHOLOG", 1.0, default_orth)] if default_orth else []
            design = StrainDesign("WT_Baseline", edits, product_pull_weight=0.35)
        elif args.strain == "top_balanced":
            if prod_cfg.id == "isoprene":
                edits = [
                    GeneticEdit("ispS", "ORTHOLOG", 1.0, "EgIspS"),
                    GeneticEdit("ispS", "OE", 2.5),
                    GeneticEdit("dxs", "OE", 2.5),
                ]
                if "phaEC" in bundle.resolved_targets:
                    edits.append(GeneticEdit("phaEC", "KO", 0.0))
            else:
                primary = prod_cfg.pathway_reactions[0].gene_id
                default_orth = next(iter(prod_cfg.ortholog_library.keys()), None)
                edits = ([GeneticEdit(primary, "ORTHOLOG", 1.0, default_orth)] if default_orth else []) + [
                    GeneticEdit(primary, "OE", 2.5)
                ]
            design = StrainDesign("Top1_Balanced", edits, product_pull_weight=0.45)
        elif args.strain == "delta_glgc":
            primary = prod_cfg.pathway_reactions[0].gene_id
            default_orth = next(iter(prod_cfg.ortholog_library.keys()), None)
            edits = ([GeneticEdit(primary, "ORTHOLOG", 1.0, default_orth)] if default_orth else []) + [
                GeneticEdit(primary, "OE", 2.5),
                GeneticEdit("glgC", "KO", 0.0),
            ]
            design = StrainDesign("Control_Delta_glgC", edits, product_pull_weight=0.45)
        else:
            raise ValueError(f"Unknown strain preset: {args.strain}")
    except InfeasibleEditError as exc:
        print(f"[INFEASIBLE EDIT ERROR | {exc.code}] {exc}", file=sys.stderr)
        return 1

    sim = simulate_pbr_campaign(engine, design, reactor, campaign, dt_h=args.dt_h)
    audit = audit_pbr_simulation(sim, org_cfg, prod_cfg)
    scaleup = compute_scaleup_design(sim, org_cfg, prod_cfg, reactor, campaign)

    print(f"=== {design.name} ({design.signature()}) ===")
    print(audit.summary())
    print("\n=== Industrial Scale-Up Summary (True Sustained Basis) ===")
    for k, v in scaleup.items():
        print(f"  {k:30s}: {v}")

    if args.out_dir:
        out_dir = Path(args.out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        sim.trajectory.to_csv(out_dir / f"trajectory_{args.organism}_{args.product}_{args.strain}.csv", index=False)
        (out_dir / f"scaleup_{args.organism}_{args.product}_{args.strain}.json").write_text(
            json.dumps({"kpis": sim.kpis, "audit": audit.metrics, "scaleup": scaleup}, indent=2),
            encoding="utf-8",
        )
        print(f"\nExported trajectory CSV and scale-up JSON to {out_dir}")
    return 0


def _export_single_combo_bundle(
    organism_id: str,
    product_id: str,
    max_candidates: int = 300,
    run_sensitivity: bool = False,
) -> Dict[str, Any]:
    """Compute precomputed ecFBA screening, thermodynamics, and gene feasibility for one pair.

    Args:
        organism_id: Key in ``ORGANISM_REGISTRY``.
        product_id: Key in ``PRODUCT_REGISTRY``.
        max_candidates: Maximum number of combinatorial gene-edit designs to screen.
        run_sensitivity: When True, also runs cycle-length, OAT, and Monte Carlo sweeps.

    Returns:
        JSON-serializable scenario dictionary embedded into ``precomputed_data.json``.
    """
    reactor = get_reactor_config("flat_panel_diel")
    campaign = get_campaign_config("semi_continuous_21d")
    t_screen = get_organism_config(organism_id).physiology.t_opt_c
    org_cfg, prod_cfg, bundle, sanity, thermo, kinetics, engine = build_engine(
        organism_id, product_id, temp_c=t_screen
    )

    library = generate_combinatorial_library(engine, max_candidates=max_candidates)
    screened = screen_strain_library(engine, library, diel_required=True)
    ranked = rank_candidates_topsis(screened, penalize_diel_inviable=True)

    # Export clean compact screening points for interactive Pareto + TOPSIS table
    pareto_rows = []
    for _, row in ranked.iterrows():
        pareto_rows.append({
            "rank": int(row["rank"]),
            "name": str(row["design_name"]),
            "signature": str(row["signature"]),
            "ortholog": str(row["ortholog"]),
            "mu_h": round(float(row["mu_h"]), 5),
            "q_p_mg": round(float(row["q_product_mg_gdw_h"]), 3),
            "q_p_mmol": round(float(row["q_product_mmol_gdw_h"]), 5),
            "c_yield": round(float(row["carbon_yield"]), 4),
            "oe_burden": round(float(row["oe_burden_frac"]), 4),
            "gen_stab": round(float(row["genetic_stability"]), 4),
            "glg_cap": round(float(row["glg_capacity_factor"]), 3),
            "diel_viable": bool(row["diel_viable"]),
            "is_pareto": bool(row["is_pareto"]),
            "topsis": round(float(row["topsis_score"]), 4),
            "edits": [
                {"target": e.target, "mode": e.mode, "factor": e.factor, "ortholog_key": e.ortholog_key}
                for e in row["_design_obj"].edits
            ],
            "pull_weight": float(row["_design_obj"].product_pull_weight),
        })

    # Archetype proteome breakdowns + exact Python reference simulations
    wt_design = ranked[ranked["design_name"] == "S000_WT_Baseline"].iloc[0]["_design_obj"]
    top1_raw = ranked.iloc[0]["_design_obj"]
    top1_design = StrainDesign("Top1_TOPSIS", top1_raw.edits, "Highest TOPSIS multi-objective rank", top1_raw.product_pull_weight)
    glgc_ko = StrainDesign(
        "Control_Delta_glgC",
        [e for e in top1_design.edits if e.target != "glgC"] + [GeneticEdit("glgC", "KO", 0.0)],
        "Full glycogen knockout (exposes diel night collapse)",
        top1_design.product_pull_weight,
    )
    primary_het = prod_cfg.pathway_reactions[0].gene_id
    slowest_orth = min(prod_cfg.ortholog_library.items(), key=lambda kv: kv[1]["kcat_s_inv"])[0] if prod_cfg.ortholog_library else None
    g_edits = [GeneticEdit(primary_het, "OE", 20.0), GeneticEdit("rbcLS", "OE", 12.0)]
    if slowest_orth:
        g_edits.insert(0, GeneticEdit(primary_het, "ORTHOLOG", 1.0, slowest_orth))
    if "dxs" in bundle.resolved_targets and prod_cfg.id == "isoprene":
        g_edits.append(GeneticEdit("dxs", "OE", 18.0))
    greedy = StrainDesign("Control_Greedy_OE", g_edits, "Extreme 20x overexpression crowding control", 0.50)

    archetypes = [wt_design, top1_design, glgc_ko, greedy]
    proteome_cards = []
    for d in archetypes:
        se, meta = engine.prepare_strain_context(d)
        sol = se.solve_instantaneous(
            q_photon_max=32.0,
            q_dic_max=10.0,
            q_n_max=2.0,
            q_p_max=0.3,
            atpm_req=org_cfg.physiology.atpm_light + meta["atpm_surcharge_mmol_gdw_h"],
            product_pull_weight=d.product_pull_weight,
            oe_burden_g=meta["oe_burden_g_per_gdw"],
        )
        bd = {k: round(v / org_cfg.physiology.p_met_g_per_gdw * 100.0, 2) for k, v in sol.proteome_breakdown.items()}
        bd["oe_overhead"] = round(meta["fixed_oe_overhead_g_per_gdw"] / org_cfg.physiology.p_met_g_per_gdw * 100.0, 2)
        proteome_cards.append({
            "name": d.name,
            "signature": d.signature(),
            "mu_h": round(sol.mu_h, 5),
            "q_p_mg": round(sol.q_product_mmol * prod_cfg.mw_g_mol, 3),
            "q_p_mmol": round(sol.q_product_mmol, 5),
            "oe_burden_pct": round(meta["proteome_burden_fraction"] * 100.0, 2),
            "glg_cap": meta["glg_capacity_factor"],
            "breakdown_pct": bd,
        })

    # Compute reference Python cycle-length curve, OAT sensitivity, and CatPred MC for primary benchmark
    cycle_rows = []
    sens_rows = []
    mc_rows = []
    if run_sensitivity:
        cyc_df = optimize_campaign_cycle_length(
            engine, top1_design, reactor, campaign,
            cycle_days_grid=[7.0, 10.0, 14.0, 21.0, 28.0, 35.0],
            dt_h=2.0,
        )
        cycle_rows = cyc_df.to_dict(orient="records")

        sens_df = run_oat_sensitivity(engine, top1_design, reactor, campaign, perturbation_frac=0.25, dt_h=2.0)
        sens_rows = sens_df.to_dict(orient="records")

        mc_df = run_catpred_uncertainty_monte_carlo(engine, top1_design, reactor, campaign, n_samples=16, seed=42, dt_h=2.0)
        mc_rows = mc_df.round(4).to_dict(orient="records")

    # Export key enzyme table (for Module 2 display)
    key_rxns = list(dict.fromkeys(
        ["RBPC", "RBPCcx", "PRUK", "DXPS", "DXPRIi", "IPDDI", "MECDPDH_syn", "MECDPDHf", "DMPPS_syn"]
        + [s.rxn_id for s in prod_cfg.pathway_reactions]
    ))
    enzyme_table = []
    for rid in key_rxns:
        if rid in kinetics.entries and rid in bundle.model.reactions:
            e = kinetics.get_entry(rid)
            eta = thermo.eta_thermo_map.get(rid, 0.85)
            cost = kinetics.enzyme_cost_g_per_mmol_h(rid, reactor.t_day_c, org_cfg.physiology, eta_thermo=eta)
            enzyme_table.append({
                "rxn_id": rid,
                "enzyme": e.enzyme_name,
                "mw_kda": e.mw_per_site_kda,
                "kcat_s": e.kcat_s_inv,
                "log10_sd": e.kcat_log10_sd,
                "eta_thermo": round(eta, 3),
                "pct_pmet_per_mmol_h": round(cost / org_cfg.physiology.p_met_g_per_gdw * 100.0, 2),
            })

    # Export verified species & gene feasibility catalog (strictly valid genes per species)
    feas_report, _, _, _, _, _ = audit_species_and_genes(
        species=organism_id, product_id=product_id, base_dir=ROOT_DIR
    )
    gene_catalog = [g.to_dict() for g in feas_report.gene_catalog]

    return {
        "organism": {
            "id": org_cfg.id,
            "name": org_cfg.name,
            "model_id": org_cfg.model_id,
            "notes": org_cfg.notes,
            "biomass_c_mmol_per_gdw": round(bundle.biomass_c_mmol_per_gdw, 3),
            "glycogen_mw": bundle.glycogen_unit_mw_g_mol,
            "physiology": vars(org_cfg.physiology),
        },
        "feasibility": {
            "product_feasible": feas_report.product_feasible,
            "photoautotrophic_ok": feas_report.photoautotrophic_ok,
            "precursor_present": feas_report.precursor_present,
            "thermodynamics_ok": feas_report.thermodynamics_ok,
            "mdf_kj_mol": feas_report.mdf_kj_mol,
            "valid_gene_count": len(feas_report.valid_targets()),
            "missing_gene_count": len(feas_report.missing_targets()),
            "gene_catalog": gene_catalog,
        },
        "product": {
            "id": prod_cfg.id,
            "name": prod_cfg.name,
            "formula": prod_cfg.formula,
            "mw_g_mol": prod_cfg.mw_g_mol,
            "n_carbons": prod_cfg.n_carbons,
            "degree_of_reduction": prod_cfg.degree_of_reduction,
            "lhv_mj_kg": prod_cfg.lhv_mj_kg,
            "phase": prod_cfg.phase,
            "boiling_point_c": prod_cfg.boiling_point_c,
            "henry_25c": prod_cfg.henry_const_25c_bar_l_mol,
            "henry_dh_r": prod_cfg.henry_dh_r_k,
            "diffusivity_ratio": prod_cfg.diffusivity_ratio_to_o2,
            "lel_vol_pct": prod_cfg.lel_vol_pct,
            "safety_factor_lel": prod_cfg.safety_factor_lel,
            "toxicity_ic50_g_l": prod_cfg.toxicity_ic50_g_l,
            "recovery_efficiency": prod_cfg.recovery_efficiency,
            "recovery_energy_mj_per_kg": prod_cfg.recovery_energy_mj_per_kg,
            "market_price_usd_per_kg": prod_cfg.market_price_usd_per_kg,
            "ortholog_library": prod_cfg.ortholog_library,
        },
        "sanity_gate": {
            "passed": sanity.passed,
            "checks": sanity.checks,
            "metrics": {k: round(float(v), 4) for k, v in sanity.metrics.items()},
        },
        "thermodynamics": {
            "pathway_name": thermo.pathway_name,
            "engine": thermo.engine,
            "mdf_kj_mol": round(thermo.mdf_kj_mol, 2),
            "bottleneck_rxn": thermo.bottleneck_rxn,
            "reactions": thermo.reaction_table.to_dict(orient="records"),
        },
        "enzyme_table": enzyme_table,
        "pareto_screen": pareto_rows,
        "archetypes": proteome_cards,
        "cycle_optimization": cycle_rows,
        "oat_sensitivity": sens_rows,
        "catpred_mc": mc_rows,
    }


def cmd_export_web(args: argparse.Namespace) -> int:
    """Export precomputed Python ecFBA libraries and benchmarks for the static web workbench.

    Args:
        args: Parsed CLI namespace containing output path ``out``.

    Returns:
        Exit code ``0`` after writing the JSON bundle.
    """
    combos = [
        ("synechocystis_pcc6803", "isoprene", 260, True),
        ("synechococcus_pcc7942", "isoprene", 240, False),
        ("synechococcus_pcc7002", "isoprene", 240, False),
        ("thermosynechococcus_bp1", "isoprene", 240, False),
        ("synechocystis_pcc6803", "l_lactate", 100, False),
    ]
    payload: Dict[str, Any] = {
        "meta": {
            "framework": "CyanoTwin",
            "version": "1.0.0",
            "description": "Precomputed genome-scale ecFBA libraries + exact stoichiometry for live web workbench",
        },
        "reactors": {k: vars(v) for k, v in REACTOR_REGISTRY.items()},
        "campaigns": {k: vars(v) for k, v in CAMPAIGN_REGISTRY.items()},
        "scenarios": {},
    }

    for oid, pid, max_c, do_sens in combos:
        key = f"{oid}__{pid}"
        print(f"Exporting exact ecFBA bundle for {key} (max_candidates={max_c}, sens={do_sens})...", flush=True)
        payload["scenarios"][key] = _export_single_combo_bundle(oid, pid, max_candidates=max_c, run_sensitivity=do_sens)

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, separators=(",", ":")), encoding="utf-8")
    size_kb = out_path.stat().st_size / 1024.0
    print(f"Successfully wrote {out_path} ({size_kb:.1f} KB)")
    return 0


def _print_gene_catalog(feas) -> None:
    """Print an aligned console table summarizing valid, cautious, and absent gene targets.

    Args:
        feas: ``SpeciesFeasibilityReport`` returned by ``audit_species_and_genes``.
    """
    print("\n--- Gene Target Existence & Feasibility Table ---")
    print(f"  {'Target':<10} {'Exists':<8} {'Status':<14} {'Modes':<14} {'Assessment'}")
    print("  " + "-" * 92)
    for g in feas.gene_catalog:
        ex = "YES" if g.exists_in_species else "NO"
        modes = ",".join(g.allowed_modes) if g.allowed_modes else "none"
        print(f"  {g.target:<10} {ex:<8} {g.status:<14} {modes:<14} {g.reason}")


def cmd_feasibility(args: argparse.Namespace) -> int:
    """Audit whether any species (registry ID or SBML file) can produce the target product.

    Args:
        args: Parsed CLI namespace containing ``species``, ``product``, and optional
            comma-separated ``check_genes``.

    Returns:
        Exit code ``0`` if the species is feasible for the product, else ``1``.
    """
    check_list = [g.strip() for g in args.check_genes.split(",") if g.strip()] if args.check_genes else None
    feas, _, _, _, _, _ = audit_species_and_genes(
        species=args.species,
        product_id=args.product,
        check_genes=check_list,
        base_dir=ROOT_DIR,
    )
    verdict = "FEASIBLE" if feas.product_feasible else "INFEASIBLE"
    print(f"\n=== Species Feasibility Audit: {verdict} ===")
    print(f"  Species         : {feas.species_name} ({feas.model_id})")
    print(f"  Target Product  : {feas.product_id}")
    print(f"  Photoautotrophy : {'PASS' if feas.photoautotrophic_ok else 'FAIL'}")
    print(f"  Precursor Path  : {'PASS' if feas.precursor_present else 'FAIL'} (max flux {feas.max_theoretical_prod_flux:.3f} mmol/gDW/h)")
    print(f"  Thermodynamics  : {'PASS' if feas.thermodynamics_ok else 'FAIL'} (MDF = {feas.mdf_kj_mol:.2f} kJ/mol)")
    if feas.blockers:
        print("\n  Blockers:")
        for b in feas.blockers:
            print(f"    - {b}")
    _print_gene_catalog(feas)
    return 0 if feas.product_feasible else 1


def cmd_recommend(args: argparse.Namespace) -> int:
    """Audit a species, recommend proteome-balanced valid gene edits, and verify in a bench PBR.

    Args:
        args: Parsed CLI namespace containing species, product, reactor dimensions,
            screening budget, optional ``check_genes``, ``out_dir``, and ``open_gui``.

    Returns:
        Exit code ``0`` on success, or ``1`` if the species is product-infeasible.
    """
    check_list = [g.strip() for g in args.check_genes.split(",") if g.strip()] if args.check_genes else None
    try:
        res = recommend_and_verify_species(
            species=args.species,
            product_id=args.product,
            reactor_id=args.reactor,
            volume_l=args.volume,
            optical_path_cm=args.path_cm,
            sparge_vvm=args.vvm,
            co2_pct=args.co2_pct,
            max_candidates=args.max_candidates,
            check_genes=check_list,
            dt_h=args.dt_h,
            base_dir=ROOT_DIR,
            progress_cb=lambda m: print(m, flush=True),
        )
    except RuntimeError as exc:
        print(f"\n[INFEASIBLE] {exc}")
        return 1

    feas = res.feasibility
    _print_gene_catalog(feas)

    print("\n=== Recommended Genetic Engineering Strategy ===")
    print(f"  Recommended Edits : {res.recommended_design.signature()}")
    print(f"  Baseline Reference: {res.baseline_design.signature()}")
    print("\n  Why Recommended:")
    for r in res.recommended_reasons:
        print(f"    + {r}")
    print("\n  Excluded / Infeasible Edits:")
    for n in res.rejected_notes:
        print(f"    - {n}")

    # Real-time bioreactor verification timeline (day-by-day snapshot)
    tr = res.sim_recommended.trajectory
    print(f"\n=== Real-Time Bioreactor Verification ({res.reactor.volume_l:.0f} L, {res.reactor.optical_path_m*100:.1f} cm path) ===")
    print(f"  {'Day':>4} {'Biomass(g/L)':>13} {'Reserve(%)':>11} {'Prod(g/L)':>10} {'O2(mM)':>8} {'Vitality(%)':>12} {'LEL(%)':>8}")
    print("  " + "-" * 72)
    max_day = int(tr["time_d"].max())
    sample_days = sorted(set([1, 3, 6, 9, 12, 15, 18, max_day]))
    for d in sample_days:
        sub = tr[(tr["time_d"] >= max(0.0, d - 0.5)) & (tr["time_d"] <= d + 0.5)]
        if len(sub) == 0:
            continue
        row = sub.iloc[len(sub) // 2]
        print(
            f"  {d:>4d} {row['X_tot_g_L']:>13.2f} {row['g_quota']*100:>11.1f} "
            f"{row['cum_prod_g_L']:>10.2f} {row['C_o2_mM']:>8.3f} "
            f"{row['vitality']*100:>12.1f} {row['lel_ratio']*100:>8.1f}"
        )

    bm = res.bench_metrics
    print("\n=== Small-Reactor Performance & Safety Summary ===")
    print(f"  Vessel Geometry      : {bm['volume_l']:.0f} L ({bm['optical_path_cm']:.1f} cm path, {bm['illuminated_area_m2']:.2f} m^2 lit)")
    print(f"  Bulk Photic Coverage : {bm['photic_coverage_pct']:.1f}% of depth actively lit (photic depth {bm['photic_depth_cm']:.2f} cm at mean X={bm['mean_biomass_g_l']:.2f} g/L)")
    print(f"  Sustained Output     : {bm['rec_daily_g']:.2f} g/day ({bm['rec_annual_kg']:.2f} kg/yr) vs. Baseline {bm['base_daily_g']:.2f} g/day ({bm['yield_gain_vs_baseline_pct']:+.1f}%)")
    print(f"  CO2 Capture / LEL    : {bm['co2_capture_pct']:.1f}% captured | Peak off-gas {bm['peak_lel_pct']:.1f}% of LEL")
    print(f"  6-Point Mass Audit   : {'PASSED' if bm['audit_passed'] else 'FAILED'}")

    if args.out_dir:
        out_dir = Path(args.out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        res.sim_recommended.trajectory.to_csv(out_dir / f"verify_{feas.species_id}_recommended.csv", index=False)
        res.ranked_table.drop(columns=["_design_obj"], errors="ignore").to_csv(
            out_dir / f"ranked_genes_{feas.species_id}.csv", index=False
        )
        summary_payload = {
            "species": feas.species_name,
            "model_id": feas.model_id,
            "product": feas.product_id,
            "product_feasible": feas.product_feasible,
            "recommended_signature": res.recommended_design.signature(),
            "gene_catalog": [g.to_dict() for g in feas.gene_catalog],
            "bench_metrics": bm,
            "audit_metrics": res.audit_recommended.metrics,
        }
        (out_dir / f"recommendation_{feas.species_id}.json").write_text(
            json.dumps(summary_payload, indent=2), encoding="utf-8"
        )
        print(f"\nSaved recommendation JSON, gene table, and trajectory CSV to {out_dir}")

    if args.open_gui:
        import subprocess
        print("\nLaunching interactive Web Workbench for real-time 2D/3D inspection...")
        subprocess.run([sys.executable, str(ROOT_DIR / "gui" / "server.py"), "--port", "8080", "--open"], check=False)

    return 0


def build_parser() -> argparse.ArgumentParser:
    """Construct the top-level CLI argument parser."""
    parser = argparse.ArgumentParser(
        prog="python -m cyanotwin.cli",
        description="CyanoTwin: Generalizable CO2-to-isoprene gene recommender & photobioreactor verifier.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_rec = sub.add_parser(
        "recommend",
        help="Audit any species (registry ID or SBML .xml), recommend valid gene edits, and verify in a small PBR.",
    )
    p_rec.add_argument(
        "--species",
        default="synechocystis_pcc6803",
        help="Built-in species ID (e.g. synechocystis_pcc6803, synechococcus_pcc7942) or path to any SBML .xml file.",
    )
    p_rec.add_argument("--product", default="isoprene", choices=list(PRODUCT_REGISTRY.keys()))
    p_rec.add_argument("--reactor", default="flat_panel_diel", choices=list(REACTOR_REGISTRY.keys()))
    p_rec.add_argument("--volume", type=float, default=10.0, help="Small reactor volume in L (default 10 L).")
    p_rec.add_argument("--path-cm", type=float, default=2.2, help="Optical path depth in cm (default 2.2 cm).")
    p_rec.add_argument("--vvm", type=float, default=0.22, help="Gas sparging rate in vvm (default 0.22).")
    p_rec.add_argument("--co2-pct", type=float, default=3.0, help="Inlet CO2 percentage (default 3.0%).")
    p_rec.add_argument("--max-candidates", type=int, default=180)
    p_rec.add_argument("--check-genes", default="", help="Comma-separated extra gene/reaction names to check for existence.")
    p_rec.add_argument("--dt-h", type=float, default=1.0)
    p_rec.add_argument("--out-dir", default="", help="Optional directory for JSON/CSV verification outputs.")
    p_rec.add_argument("--open-gui", action="store_true", help="Launch live Web GUI after CLI verification.")
    p_rec.set_defaults(func=cmd_recommend)

    p_feas = sub.add_parser(
        "feasibility",
        help="Check if a species (registry ID or SBML .xml) can produce isoprene and which genes exist.",
    )
    p_feas.add_argument("--species", default="synechocystis_pcc6803", help="Built-in species ID or path to SBML .xml.")
    p_feas.add_argument("--product", default="isoprene", choices=list(PRODUCT_REGISTRY.keys()))
    p_feas.add_argument("--check-genes", default="", help="Comma-separated gene/reaction names to verify.")
    p_feas.set_defaults(func=cmd_feasibility)

    p_san = sub.add_parser("sanity", help="Run 4-Point Physical Sanity Gate and MDF thermodynamics.")
    p_san.add_argument("--organism", default="synechocystis_pcc6803", choices=list(ORGANISM_REGISTRY.keys()))
    p_san.add_argument("--product", default="isoprene", choices=list(PRODUCT_REGISTRY.keys()))
    p_san.set_defaults(func=cmd_sanity)

    p_scr = sub.add_parser("screen", help="Run combinatorial ecFBA screening & TOPSIS ranking.")
    p_scr.add_argument("--organism", default="synechocystis_pcc6803", choices=list(ORGANISM_REGISTRY.keys()))
    p_scr.add_argument("--product", default="isoprene", choices=list(PRODUCT_REGISTRY.keys()))
    p_scr.add_argument("--max-candidates", type=int, default=300)
    p_scr.add_argument("--top-n", type=int, default=12)
    p_scr.add_argument("--continuous-light", action="store_true")
    p_scr.add_argument("--out", default="", help="Optional CSV path for full ranked results.")
    p_scr.set_defaults(func=cmd_screen)

    p_sim = sub.add_parser("simulate", help="Run coupled diel lifecycle PBR campaign, audit, and scale-up.")
    p_sim.add_argument("--organism", default="synechocystis_pcc6803", choices=list(ORGANISM_REGISTRY.keys()))
    p_sim.add_argument("--product", default="isoprene", choices=list(PRODUCT_REGISTRY.keys()))
    p_sim.add_argument("--reactor", default="flat_panel_diel", choices=list(REACTOR_REGISTRY.keys()))
    p_sim.add_argument("--campaign", default="semi_continuous_21d", choices=list(CAMPAIGN_REGISTRY.keys()))
    p_sim.add_argument("--strain", default="top_balanced", choices=["wt", "top_balanced", "delta_glgc"])
    p_sim.add_argument(
        "--edits",
        default="",
        help="Optional explicit manual edits (e.g. 'ispS:ORTHOLOG:EgIspS,ispS:OE:3.0,dxs:OE:2.5,phaEC:KO'). Raises error if infeasible.",
    )
    p_sim.add_argument("--pull-weight", type=float, default=0.45, help="Product carbon pull weight (0.15 to 0.80).")
    p_sim.add_argument("--dt-h", type=float, default=1.0)
    p_sim.add_argument("--out-dir", default="", help="Optional directory to save CSV trajectory and JSON summary.")
    p_sim.set_defaults(func=cmd_simulate)

    p_web = sub.add_parser("export-web", help="Export precomputed ecFBA JSON bundle for GitHub Pages web workbench.")
    p_web.add_argument("--out", default="gui/static/precomputed_data.json")
    p_web.set_defaults(func=cmd_export_web)

    return parser


def main(argv: List[str] | None = None) -> int:
    """Entry point for the CyanoTwin command-line interface.

    Args:
        argv: Optional list of CLI argument tokens; defaults to ``sys.argv[1:]``.

    Returns:
        Integer process exit code returned by the selected subcommand.
    """
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
