"""Module 3B: Large-Scale Combinatorial Genetic Screening, Pareto Front & TOPSIS Multi-Objective Ranking."""

from __future__ import annotations

import itertools
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from ..config.schemas import GeneticEdit, StrainDesign
from .ecfba import (
    DEFAULT_BASAL_PROTEOME_G_PER_GDW,
    PROTEIN_TURNOVER_ATPM_PER_G_PROT,
    EnzymeConstrainedEngine,
)


def generate_combinatorial_library(
    engine: EnzymeConstrainedEngine,
    orthologs: Optional[List[str]] = None,
    oe_grid: Optional[Dict[str, List[float]]] = None,
    ko_kd_grid: Optional[Dict[str, List[Tuple[str, float]]]] = None,
    pull_weights: Optional[List[float]] = None,
    max_candidates: int = 300,
) -> List[StrainDesign]:
    """Generate a structured combinatorial library of CatPred-compatible strain designs.

    Constructs combinations of heterologous enzyme ortholog swaps, promoter/RBS
    overexpressions (OE), competing-sink knockouts (KO), and glycogen storage
    knockdowns (KD) filtered automatically to targets present in the active GEM.

    Args:
        engine: Initialized ``EnzymeConstrainedEngine`` for the active organism/product.
        orthologs: Optional list of ortholog keys from ``ProductConfig.ortholog_library``.
        oe_grid: Optional mapping of target names to overexpression fold-change lists.
        ko_kd_grid: Optional mapping of target names to ``(mode, factor)`` tuples.
        pull_weights: Optional list of carbon-partitioning objective weights in ``[0, 1]``.
        max_candidates: Upper cap on generated ``StrainDesign`` objects.

    Returns:
        List of ``StrainDesign`` instances starting with ``S000_WT_Baseline``.
    """
    prod = engine.prod
    targets = engine.bundle.resolved_targets
    primary_het = prod.pathway_reactions[0].gene_id if prod.pathway_reactions else None

    # Default ortholog choices: include all available variants (fast, medium, slow)
    if orthologs is None:
        if prod.ortholog_library:
            sorted_orths = sorted(prod.ortholog_library.items(), key=lambda kv: -float(kv[1]["kcat_s_inv"]))
            orthologs = [kv[0] for kv in sorted_orths[:3]]
        else:
            orthologs = [None]

    # Default OE search grid balanced to sweep a smooth Pareto frontier (240 complete combos, zero truncation)
    if oe_grid is None:
        if prod.id == "isoprene":
            oe_grid = {
                "ispS": [1.0, 2.5, 8.0, 18.0],
                "dxs": [1.0, 3.5],
            }
        else:
            oe_grid = {
                primary_het: [1.0, 2.5, 8.0, 18.0],
                "rbcLS": [1.0, 3.5],
            }
    # Filter OE targets to those actually present in the adapted model
    oe_grid = {k: v for k, v in oe_grid.items() if k and k in targets}

    # Default KO / KD search grid (only include targets present in this organism)
    if ko_kd_grid is None:
        ko_kd_grid = {
            "glgC": [("WT", 1.0), ("KO", 0.0)],
        }
    ko_kd_grid = {k: v for k, v in ko_kd_grid.items() if k in targets}

    # Sweep carbon-partitioning pull weights to trace a smooth growth-vs-yield Pareto frontier
    if pull_weights is None:
        pull_weights = [0.16, 0.30, 0.45, 0.62, 0.78]

    oe_keys = list(oe_grid.keys())
    oe_vals = [oe_grid[k] for k in oe_keys]
    kokd_keys = list(ko_kd_grid.keys())
    kokd_vals = [ko_kd_grid[k] for k in kokd_keys]

    designs: List[StrainDesign] = []
    idx = 0

    # Always include clean WT + base heterologous pathway reference first
    default_orth = orthologs[0] if orthologs and orthologs[0] is not None else None
    base_edits = [GeneticEdit(primary_het, "ORTHOLOG", 1.0, default_orth)] if (primary_het and default_orth) else []
    designs.append(
        StrainDesign(
            name="S000_WT_Baseline",
            edits=base_edits,
            description="Unmodified chassis + baseline heterologous pathway",
            product_pull_weight=0.35,
        )
    )

    for orth, oe_combo, kokd_combo, pw in itertools.product(
        orthologs,
        itertools.product(*oe_vals) if oe_vals else [()],
        itertools.product(*kokd_vals) if kokd_vals else [()],
        pull_weights,
    ):
        edits: List[GeneticEdit] = []
        if primary_het and orth is not None:
            edits.append(GeneticEdit(primary_het, "ORTHOLOG", 1.0, orth))

        for k, fc in zip(oe_keys, oe_combo):
            if fc > 1.001:
                edits.append(GeneticEdit(k, "OE", float(fc)))

        for k, (mode, val) in zip(kokd_keys, kokd_combo):
            if mode == "KO":
                edits.append(GeneticEdit(k, "KO", 0.0))
            elif mode == "KD":
                edits.append(GeneticEdit(k, "KD", float(val)))

        # Avoid duplicate pure baseline
        if not any(e.mode != "ORTHOLOG" for e in edits) and orth == default_orth and abs(pw - 0.35) < 1e-3:
            continue

        idx += 1
        sig_short = f"S{idx:03d}"
        designs.append(
            StrainDesign(
                name=sig_short,
                edits=edits,
                description=f"pull={pw:.2f}",
                product_pull_weight=pw,
            )
        )
        if len(designs) >= max_candidates:
            break

    return designs


def screen_strain_library(
    base_engine: EnzymeConstrainedEngine,
    designs: Sequence[StrainDesign],
    q_photon_ref: float = 32.0,
    q_dic_ref: float = 10.0,
    diel_required: bool = True,
) -> pd.DataFrame:
    """Run fast Tier-1 genome-scale ecFBA screening across a library of strain designs.

    Groups candidate designs by enzyme ortholog so each ortholog builds one COBRApy
    solver template and mutates reaction bounds and proteome caps in place (<2 ms per
    candidate), enforcing daytime glycogen reserve charging when ``diel_required=True``.

    Args:
        base_engine: Initialized ``EnzymeConstrainedEngine`` for the target host and product.
        designs: Sequence of candidate ``StrainDesign`` objects to evaluate.
        q_photon_ref: Reference daytime photon uptake cap in mmol photons/gDW/h.
        q_dic_ref: Reference dissolved inorganic carbon uptake cap in mmol C/gDW/h.
        diel_required: Whether outdoor day/night survival requires minimum glycogen charging.

    Returns:
        DataFrame with growth rate, product flux, carbon yield, proteome burden, genetic
        stability, and diel viability metrics for every evaluated candidate.
    """
    prod = base_engine.prod
    phys = base_engine.phys
    primary_het = prod.pathway_reactions[0].gene_id if prod.pathway_reactions else None

    # Group designs by ortholog key to avoid rebuilding the COBRA model repeatedly
    grouped: Dict[Optional[str], List[StrainDesign]] = {}
    for d in designs:
        orth = None
        for e in d.edits:
            if e.mode == "ORTHOLOG":
                orth = e.ortholog_key
        grouped.setdefault(orth, []).append(d)

    # Minimum daytime glycogen storage rate needed to cover a 10h dark period:
    # Dark ATPM ~ 0.8 mmol ATP/gDW/h -> ~0.025-0.035 mmol glucosyl/gDW/h * 10h / 14h daylight
    dark_glyc_reserve_rate = 0.035

    rows = []
    for orth_key, group_designs in grouped.items():
        # Build one engine clone per ortholog
        orth_design = StrainDesign(
            name="_orth_template",
            edits=[GeneticEdit(primary_het, "ORTHOLOG", 1.0, orth_key)] if (primary_het and orth_key) else [],
        )
        orth_engine, _ = base_engine.prepare_strain_context(orth_design)
        m = orth_engine.model

        # Snapshot baseline bounds of all reactions & proteome constraint
        orig_bounds = {r.id: (r.lower_bound, r.upper_bound) for r in m.reactions}
        orig_p_ub = m.constraints[orth_engine._proteome_constraint_name].ub

        # Precompute basal caps for targetable MEP / product reactions
        basal_caps: Dict[str, float] = {}
        for target_name, basal_mass in DEFAULT_BASAL_PROTEOME_G_PER_GDW.items():
            if target_name in {"dxs", "dxr", "idi", "ispG", "ispH", "ispS", "ISPS", "ldh_L", "LDH_L_het", "kivd_alsS", "IBUTA_SYN"}:
                for rid in orth_engine.bundle.resolved_targets.get(target_name, []):
                    if rid in orth_engine.cost_map and orth_engine.cost_map[rid] > 0:
                        basal_caps[rid] = basal_mass / orth_engine.cost_map[rid]

        for d in group_designs:
            # Apply edits in-place
            oe_burden_g = 0.0
            glg_cap_factor = 1.0
            competing_blocked = False
            cap_mults: Dict[str, float] = {}
            ko_rxns: set = set()

            for e in d.edits:
                rids = orth_engine.bundle.resolved_targets.get(e.target, [])
                if e.mode == "KO":
                    ko_rxns.update(rids)
                    if e.target in {"glgC", "glgA"}:
                        glg_cap_factor = 0.0
                    if e.target in {"phaEC", "ldh", "pta_ack"}:
                        competing_blocked = True
                elif e.mode == "KD":
                    frac = float(np.clip(e.factor, 0.0, 1.0))
                    if e.target in {"glgC", "glgA"}:
                        glg_cap_factor = min(glg_cap_factor, frac)
                    for rid in rids:
                        cap_mults[rid] = min(cap_mults.get(rid, 1.0), frac)
                elif e.mode == "OE":
                    fc = max(1.0, float(e.factor))
                    oe_burden_g += (fc - 1.0) * DEFAULT_BASAL_PROTEOME_G_PER_GDW.get(e.target, 0.0015)
                    for rid in rids:
                        cap_mults[rid] = max(cap_mults.get(rid, 1.0), fc)

            touched = set()
            for rid, base_vcap in basal_caps.items():
                rxn = m.reactions.get_by_id(rid)
                mult = cap_mults.get(rid, 1.0)
                rxn.upper_bound = min(1000.0, base_vcap * mult)
                touched.add(rid)
            for rid in ko_rxns:
                if rid in m.reactions:
                    m.reactions.get_by_id(rid).bounds = (0.0, 0.0)
                    touched.add(rid)

            prot_savings = 0.0015 if competing_blocked else 0.0
            fixed_overhead = max(0.0, 0.88 * oe_burden_g - prot_savings)
            p_met_eff = max(0.015, phys.p_met_g_per_gdw - fixed_overhead)
            m.constraints[orth_engine._proteome_constraint_name].ub = p_met_eff

            atpm_req = phys.atpm_light + PROTEIN_TURNOVER_ATPM_PER_G_PROT * oe_burden_g

            # If diel_required and glycogen pathway intact, require minimal daytime glycogen charging
            glyc_req = dark_glyc_reserve_rate if (diel_required and glg_cap_factor > 0.05) else 0.0
            if glg_cap_factor <= 0.05:
                glyc_bounds = (0.0, 0.0)
            else:
                glyc_bounds = (glyc_req, 0.5 * glg_cap_factor)

            sol = orth_engine.solve_instantaneous(
                q_photon_max=q_photon_ref,
                q_dic_max=q_dic_ref,
                q_n_max=2.0,
                q_p_max=0.3,
                atpm_req=atpm_req,
                q_glyc_bounds=glyc_bounds,
                product_pull_weight=d.product_pull_weight,
                mode="light",
                oe_burden_g=oe_burden_g,
                compute_breakdown=False,
            )

            # Restore modified bounds cleanly
            for rid in touched:
                m.reactions.get_by_id(rid).bounds = orig_bounds[rid]
            m.constraints[orth_engine._proteome_constraint_name].ub = orig_p_ub

            # Compute screening metrics
            q_prod_mg = sol.q_product_mmol * prod.mw_g_mol
            photon_yield = (q_prod_mg / sol.q_photon_mmol) if sol.q_photon_mmol > 1e-6 else 0.0
            proteome_margin = max(0.0, 1.0 - (fixed_overhead / phys.p_met_g_per_gdw))
            burden_frac = oe_burden_g / phys.p_met_g_per_gdw
            # Genetic stability declines exponentially with excessive proteome burden
            stability_score = float(np.exp(-2.5 * burden_frac))
            diel_viable = (glg_cap_factor >= 0.30) and (sol.status == "optimal") and (sol.mu_h > 0.01)

            rows.append({
                "design_name": d.name,
                "signature": d.signature(),
                "ortholog": orth_key or "default",
                "pull_weight": d.product_pull_weight,
                "status": sol.status,
                "mu_h": sol.mu_h,
                "q_product_mmol_gdw_h": sol.q_product_mmol,
                "q_product_mg_gdw_h": q_prod_mg,
                "q_co2_mmol_gdw_h": sol.q_co2_net_mmol,
                "carbon_yield": sol.carbon_yield_to_product,
                "photon_yield_mg_per_mol": photon_yield * 1000.0,
                "oe_burden_frac": burden_frac,
                "proteome_margin": proteome_margin,
                "genetic_stability": stability_score,
                "glg_capacity_factor": glg_cap_factor,
                "diel_viable": diel_viable,
                "bottleneck_enzyme": sol.bottleneck_enzyme,
                "_design_obj": d,
            })

    return pd.DataFrame(rows)


def identify_pareto_front(
    df: pd.DataFrame,
    objectives: Sequence[str] = ("q_product_mg_gdw_h", "mu_h", "proteome_margin", "carbon_yield"),
    filter_diel_viable: bool = True,
) -> pd.Series:
    """Identify non-dominated (Pareto-optimal) strain candidates across multiple objectives.

    A candidate is marked Pareto-optimal if no other feasible design improves or matches
    every objective in ``objectives`` while strictly exceeding it in at least one.

    Args:
        df: Screened strain DataFrame produced by ``screen_strain_library``.
        objectives: Column names to maximize simultaneously.
        filter_diel_viable: When True, excludes designs that fail overnight glycogen survival.

    Returns:
        Boolean ``pd.Series`` aligned with ``df.index`` indicating Pareto-optimal rows.
    """
    is_pareto = np.zeros(len(df), dtype=bool)
    mask = (df["status"] == "optimal") & (df["q_product_mg_gdw_h"] > 1e-6)
    if filter_diel_viable and "diel_viable" in df.columns:
        mask = mask & df["diel_viable"]

    valid_idx = np.where(mask.to_numpy())[0]
    if len(valid_idx) == 0:
        return pd.Series(is_pareto, index=df.index)

    pts = df.iloc[valid_idx][list(objectives)].to_numpy(dtype=float)
    n = len(valid_idx)
    nd = np.ones(n, dtype=bool)
    for i in range(n):
        if not nd[i]:
            continue
        # Point j dominates point i if all obj_j >= obj_i and at least one >
        dom = np.all(pts >= pts[i] - 1e-9, axis=1) & np.any(pts > pts[i] + 1e-9, axis=1)
        if np.any(dom):
            nd[i] = False

    is_pareto[valid_idx[nd]] = True
    return pd.Series(is_pareto, index=df.index)


def rank_candidates_topsis(
    df: pd.DataFrame,
    weights: Optional[Dict[str, float]] = None,
    penalize_diel_inviable: bool = True,
) -> pd.DataFrame:
    """Rank screened strain candidates using multi-objective TOPSIS and Pareto sorting.

    Applies vector-normalized Technique for Order Preference by Similarity to Ideal
    Solution (TOPSIS) across product flux, structural growth, carbon yield,
    proteome margin, and genetic stability while marking non-dominated Pareto designs.

    Args:
        df: Screening results DataFrame returned by ``screen_strain_library``.
        weights: Optional dictionary mapping objective column names to relative weights.
        penalize_diel_inviable: If ``True``, down-weight strains unable to sustain
            overnight dark glycogen respiration (e.g., full ``glgC`` knockouts).

    Returns:
        DataFrame sorted by descending ``topsis_score`` with ``is_pareto`` and
        1-indexed ``rank`` columns appended.
    """
    if weights is None:
        weights = {
            "q_product_mg_gdw_h": 0.30,
            "mu_h": 0.20,
            "carbon_yield": 0.15,
            "proteome_margin": 0.15,
            "genetic_stability": 0.20,
        }

    out = df.copy()
    cols = list(weights.keys())
    w_vec = np.array([weights[c] for c in cols], dtype=float)
    w_vec = w_vec / w_vec.sum()

    mat = out[cols].to_numpy(dtype=float)
    # Vector normalization (standard TOPSIS)
    norms = np.linalg.norm(mat, axis=0)
    norms[norms < 1e-12] = 1.0
    norm_mat = mat / norms
    weighted = norm_mat * w_vec

    ideal_best = np.max(weighted, axis=0)
    ideal_worst = np.min(weighted, axis=0)

    d_plus = np.linalg.norm(weighted - ideal_best, axis=1)
    d_minus = np.linalg.norm(weighted - ideal_worst, axis=1)
    denom = d_plus + d_minus
    score = np.where(denom > 1e-12, d_minus / denom, 0.0)

    # Zero out infeasible or non-growing strains; apply heavy penalty if diel-inviable
    score = np.where((out["status"] == "optimal") & (out["mu_h"] > 0.005), score, 0.0)
    if penalize_diel_inviable and "diel_viable" in out.columns:
        score = np.where(out["diel_viable"], score, score * 0.25)

    out["is_pareto"] = identify_pareto_front(out, filter_diel_viable=penalize_diel_inviable)
    out["topsis_score"] = score
    out = out.sort_values("topsis_score", ascending=False).reset_index(drop=True)
    out["rank"] = np.arange(1, len(out) + 1)
    return out
