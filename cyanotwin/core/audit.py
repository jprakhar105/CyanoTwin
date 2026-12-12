"""Module 5: Automated Conservation, Thermodynamic Realism, and Process Safety Audit."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List

from ..config.schemas import OrganismConfig, ProductConfig
from .pbr_diel import PBRSimulationResult


@dataclass
class ConservationAuditReport:
    """Automated post-simulation verification of mass conservation, thermodynamics, and safety."""

    passed: bool
    checks: Dict[str, bool] = field(default_factory=dict)
    metrics: Dict[str, float] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)

    def summary(self) -> str:
        """Format a concise multi-line audit report of checks, metrics, and warnings.

        Returns:
            Human-readable summary string suitable for CLI or log output.
        """
        status = "PASSED" if self.passed else "WARNING / FAILED"
        lines = [f"=== Conservation & Realism Audit: {status} ==="]
        for k, ok in self.checks.items():
            mark = "PASS" if ok else "FAIL"
            lines.append(f"  [{mark}] {k}")
        for k, v in self.metrics.items():
            lines.append(f"    {k}: {v:.4f}")
        for w in self.warnings:
            lines.append(f"    [!] {w}")
        return "\n".join(lines)


def audit_pbr_simulation(
    sim: PBRSimulationResult,
    org_cfg: OrganismConfig,
    prod_cfg: ProductConfig,
) -> ConservationAuditReport:
    """Verify elemental conservation, thermodynamic bounds, and process safety.

    Enforces six physical invariants on any dynamic PBR campaign:
      1. Carbon mass-balance closure (net interfacial CO2 transfer vs. biological sinks).
      2. Intracellular glycogen storage quota bound (``g <= g_max``).
      3. Literature-grounded maximum specific growth rate ceiling.
      4. Photosynthetic PAR thermodynamic efficiency ceiling (``eta_PAR <= 12%``).
      5. Off-gas headspace flammability margin (``y_prod / LEL <= safety_factor``).
      6. Product mass conservation across gas stripping, headspace, and liquid phase.

    Args:
        sim: Completed dynamic PBR campaign simulation result.
        org_cfg: Organism adapter providing physiological ceiling bounds.
        prod_cfg: Product configuration providing stoichiometry and LEL parameters.

    Returns:
        ``ConservationAuditReport`` containing per-check booleans, closure errors,
        and diagnostic warnings.
    """
    t = sim.tallies
    phys = org_cfg.physiology

    checks: Dict[str, bool] = {}
    metrics: Dict[str, float] = {}
    warnings: List[str] = []

    # 1. Carbon balance closure:
    # Net inorganic C supplied to biology = cum_co2_transferred - (final_dic - init_dic)
    # Biological C sinks = biomass C + net glycogen C (already negative during dark respiration!) + product C + organic overflow
    c_supplied = t["cum_co2_transferred_mmol_l"] - (t["final_dic_mmol_l"] - t["init_dic_mmol_l"])
    c_sinks = (
        t["cum_c_fixed_bio_mmol_l"]
        + t["cum_c_fixed_glyc_mmol_l"]
        + t["cum_c_fixed_prod_mmol_l"]
        + t.get("cum_c_overflow_mmol_l", 0.0)
    )
    c_err_pct = abs(c_supplied - c_sinks) / max(abs(c_supplied), abs(c_sinks), 1e-6) * 100.0
    checks["1_carbon_balance_closure"] = c_err_pct <= 2.0
    metrics["carbon_supplied_mmol_L"] = c_supplied
    metrics["carbon_biological_sinks_mmol_L"] = c_sinks
    metrics["carbon_closure_error_pct"] = c_err_pct
    if c_err_pct > 2.0:
        warnings.append(f"Carbon closure discrepancy of {c_err_pct:.2f}% exceeds 2% tolerance.")

    # 2. Intracellular storage ceiling
    max_g = t["max_g_quota"]
    checks["2_intracellular_quota_bound"] = max_g <= phys.g_max_g_per_g + 1e-3
    metrics["max_glycogen_quota_g_per_g"] = max_g
    if not checks["2_intracellular_quota_bound"]:
        warnings.append(f"Glycogen quota {max_g:.3f} exceeded biological cap {phys.g_max_g_per_g}.")

    # 3. Growth rate bound
    max_mu = t["max_mu_h"]
    checks["3_physiological_mu_bound"] = max_mu <= phys.mu_max_lit_h + 1e-4
    metrics["peak_mu_h"] = max_mu

    # 4. Photosynthetic PAR efficiency thermodynamic ceiling (theoretical max ~11-12% on PAR)
    eta_tot = t["eta_par_total"]
    checks["4_thermodynamic_eta_PAR_bound"] = 0.0 <= eta_tot <= 0.12
    metrics["eta_par_total_pct"] = eta_tot * 100.0
    metrics["eta_par_product_pct"] = t["eta_par_product"] * 100.0
    if eta_tot > 0.12:
        warnings.append(f"Total PAR efficiency {eta_tot*100:.2f}% exceeds theoretical 12% photosynthetic ceiling!")

    # 5. Gas-phase flammability / LEL safety check
    lel_ratio = t["max_lel_ratio"]
    if prod_cfg.lel_vol_pct is not None:
        checks["5_headspace_LEL_safety"] = lel_ratio <= prod_cfg.safety_factor_lel
        metrics["max_lel_fraction"] = lel_ratio
        if not checks["5_headspace_LEL_safety"]:
            warnings.append(
                f"Headspace {prod_cfg.id} reached {lel_ratio*100:.1f}% of LEL "
                f"(exceeds {prod_cfg.safety_factor_lel*100:.0f}% safety limit) -> increase sparge_vvm!"
            )
    else:
        checks["5_headspace_LEL_safety"] = True
        metrics["max_lel_fraction"] = 0.0

    # 6. Product mass conservation (gas-stripped + headspace holdup + residual liquid == total produced)
    prod_fixed_mmol = t["cum_c_fixed_prod_mmol_l"] / max(prod_cfg.n_carbons, 1)
    if prod_cfg.phase == "volatile_gas":
        prod_accounted_mmol = (
            t["cum_prod_stripped_mmol_l"]
            + t.get("final_prod_headspace_mmol_l", 0.0)
            + t["final_prod_l_mmol_l"]
        )
    else:
        prod_accounted_mmol = t["cum_prod_liquid_harvested_mmol_l"] + t["final_prod_l_mmol_l"]
    prod_err_pct = abs(prod_fixed_mmol - prod_accounted_mmol) / max(prod_fixed_mmol, 1e-6) * 100.0
    checks["6_product_mass_closure"] = prod_err_pct <= 2.0
    metrics["product_closure_error_pct"] = prod_err_pct

    return ConservationAuditReport(
        passed=all(checks.values()),
        checks=checks,
        metrics=metrics,
        warnings=warnings,
    )
