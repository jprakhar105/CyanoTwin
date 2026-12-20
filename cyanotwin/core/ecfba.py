"""Module 3: Enzyme-Constrained FBA (ecFBA / sMOMENT) Engine & Genetic Perturbation Operators."""

from __future__ import annotations

import copy
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import cobra
import numpy as np
import pandas as pd

from ..config.schemas import GeneticEdit, StrainDesign
from .properties import KineticsDatabase, PathwayThermoResult
from .sbml_adapter import AdaptedModelBundle


# Baseline (WT / un-engineered) enzyme allocation fractions (g protein / gDW_s)
# for key targetable pathways when overexpressed from basal promoter levels.
# Grounded in Synechocystis quantitative proteomics (Jahn et al., Cell Reports 2018):
# RuBisCO ~4-8% of proteome (~0.025 g/gDW); native MEP enzymes ~0.05-0.2% (~0.0004-0.001 g/gDW);
# baseline single-copy heterologous ispS ~0.5% (~0.002 g/gDW).
DEFAULT_BASAL_PROTEOME_G_PER_GDW: Dict[str, float] = {
    "rbcLS": 0.022,
    "prk": 0.004,
    "dxs": 0.0012,
    "dxr": 0.0008,
    "idi": 0.0007,
    "ispG": 0.0010,
    "ispH": 0.0010,
    "ispS": 0.0025,
    "ISPS": 0.0025,
    "ldh_L": 0.0020,
    "LDH_L_het": 0.0020,
    "kivd_alsS": 0.0025,
    "IBUTA_SYN": 0.0025,
    "glgC": 0.0015,
    "glgA": 0.0015,
    "phaEC": 0.0012,
}

# ATP maintenance cost of overexpressed protein synthesis/turnover (mmol ATP / g_prot / h)
# ~4.3 mol ATP per mol peptide bond (~110 g/mol AA) -> ~39 mmol ATP/g_prot; at ~3%/h turnover -> ~1.2-2.0
PROTEIN_TURNOVER_ATPM_PER_G_PROT = 3.5

# Maximum fraction of metabolic proteome budget P_met that synthetic overexpression may occupy
# before leaving insufficient catalytic capacity for photosystems, Calvin cycle, and growth.
MAX_SAFE_OE_PROTEOME_FRAC = 0.65


class InfeasibleEditError(ValueError):
    """Raised when a requested genetic modification is impossible in the target species or reactor."""

    def __init__(self, message: str, code: str = "INFEASIBLE_EDIT", details: Optional[Dict[str, object]] = None) -> None:
        super().__init__(message)
        self.code = code
        self.details = details or {}


@dataclass
class EcFBASolution:
    """Structured result of a single enzyme-constrained FBA solve."""

    status: str
    mu_h: float                                   # Structural specific growth rate (h^-1)
    q_product_mmol: float                         # Product export flux (mmol / gDW_s / h)
    q_glycogen_mmol: float                        # Glycogen net flux (+ store, - mobilize) (mmol_unit / gDW_s / h)
    q_co2_net_mmol: float                         # Net inorganic C uptake (mmol C / gDW_s / h, positive = uptake)
    q_o2_net_mmol: float                          # Net O2 evolution (mmol O2 / gDW_s / h, positive = export)
    q_photon_mmol: float                          # Photon uptake (mmol photons / gDW_s / h, positive = uptake)
    q_n_mmol: float                               # Nitrogen uptake (mmol N / gDW_s / h, positive = uptake)
    q_p_mmol: float                               # Phosphate uptake (mmol P / gDW_s / h, positive = uptake)
    proteome_used_g_per_gdw: float                # Active + forced OE proteome mass (g / gDW_s)
    proteome_budget_g_per_gdw: float              # Total metabolic proteome budget P_met (g / gDW_s)
    oe_burden_g_per_gdw: float                    # Mandatory synthetic overexpression mass (g / gDW_s)
    proteome_breakdown: Dict[str, float] = field(default_factory=dict)
    bottleneck_enzyme: str = "none"
    carbon_yield_to_product: float = 0.0          # Fraction of fixed C routed into product
    q_overflow_c_mmol: float = 0.0                # Carbon in secreted organic byproducts (e.g. glycolate)


class EnzymeConstrainedEngine:
    """
    Fast, reusable sMOMENT / GECKO-style Enzyme-Constrained FBA engine.

    Adds a single linear proteome-allocation constraint directly on COBRApy's
    native non-negative forward/reverse flux variables:
        sum_j a_j(T) * (v_j^fwd + v_j^rev) <= P_met_available

    where a_j(T) = MW_j / (k_cat,j * 3600 * sigma_j * eta_thermo,j * f_T(T)).
    Genetic modifications (KO, KD, OE, ORTHOLOG) are applied cleanly via context/copy
    without rebuilding the underlying SBML model.
    """

    def __init__(
        self,
        bundle: AdaptedModelBundle,
        kinetics: KineticsDatabase,
        thermo: Optional[PathwayThermoResult] = None,
        temp_c: float = 32.0,
    ) -> None:
        self.bundle = bundle
        self.base_kinetics = copy.deepcopy(kinetics)
        self.thermo = thermo
        self.temp_c = temp_c
        self.eta_map = thermo.eta_thermo_map if thermo is not None else {}

        # Work on a dedicated model copy with the proteome pool constraint attached
        self.model = bundle.model.copy()
        self.roles = bundle.resolved_roles
        self.phys = bundle.organism.physiology
        self.prod = bundle.product

        # Pre-identify exchange & pseudo reactions excluded from enzyme mass cost
        self._non_enzymatic_ids = self._find_non_enzymatic_rxns()
        self._proteome_constraint_name = "CYANO_PROTEOME_POOL"

        # Pre-cache organic carbon boundary reactions (for exact carbon balance tracking)
        self._organic_c_boundaries: List[Tuple[str, float]] = []
        excluded_c_ids = {
            self.roles["co2_ex"],
            self.roles.get("hco3_ex", ""),
            self.bundle.product_exchange_rxn_id,
            self.bundle.glycogen_exchange_rxn_id,
        }
        for r in self.model.boundary:
            if r.id in excluded_c_ids:
                continue
            mets = list(r.metabolites.keys())
            if mets and mets[0].elements and mets[0].elements.get("C", 0) > 0:
                self._organic_c_boundaries.append((r.id, float(mets[0].elements["C"])))

        # Enforce physiological upper bound on biomass growth INSIDE the LP
        # so all stoichiometric uptake fluxes (CO2, O2, N, P, photons) stay 100% consistent!
        self.model.reactions.get_by_id(self.roles["biomass"]).upper_bound = self.phys.mu_max_lit_h

        # Compute enzyme mass cost coefficients at organism's optimal temperature (f_T = 1.0)
        # Temperature scaling f_T(T) is applied algebraically to the proteome RHS:
        #   sum_j (a_j(T_opt) / f_T(T)) |v_j| <= P_met  <==>  sum_j a_j(T_opt) |v_j| <= P_met * f_T(T)
        # which is mathematically identical and ~50x faster inside dynamic dFBA loops!
        self.cost_map: Dict[str, float] = {}
        self._thermal_factor: float = 1.0
        self._rebuild_proteome_constraint(self.base_kinetics, temp_c=self.phys.t_opt_c)
        self.update_temperature(self.temp_c)

        # Cache last objective & photorespiration ratio to avoid expensive sympy rebuilds on every dFBA step
        self._last_obj_key: Optional[Tuple[str, float]] = None
        self._last_pr_ratio: float = 0.0

        # Pre-create a single reusable photorespiration constraint (if model has separate RBPC & RBCh)
        self._pr_cons_name = "CYANO_PHOTORESP_RATIO"
        self._has_sep_photoresp = (
            self.roles.get("rubisco_carb") in self.model.reactions
            and self.roles.get("rubisco_ox") in self.model.reactions
            and self.roles.get("rubisco_carb") != self.roles.get("rubisco_ox")
        )
        if self._has_sep_photoresp:
            r_carb = self.model.reactions.get_by_id(self.roles["rubisco_carb"])
            r_ox = self.model.reactions.get_by_id(self.roles["rubisco_ox"])
            pr_cons = self.model.problem.Constraint(
                r_ox.flux_expression - 0.0 * r_carb.flux_expression,
                lb=0.0,
                name=self._pr_cons_name,
            )
            self.model.add_cons_vars([pr_cons])
            self.model.solver.update()

    def _find_non_enzymatic_rxns(self) -> set:
        """Identify boundary, transport, and non-enzymatic reactions excluded from proteome costs.

        Exchange, demand, sink, biomass assembly, and gene-less diffusion steps do not
        consume catalytic protein mass inside the sMOMENT proteome allocation constraint.

        Returns:
            Set of reaction IDs excluded from the linear proteome mass sum.
        """
        excluded = set()
        for r in self.model.reactions:
            rid = r.id
            if (
                r in self.model.exchanges
                or r in self.model.demands
                or r in self.model.sinks
                or rid in {
                    self.roles["biomass"],
                    self.roles["atpm"],
                    self.bundle.glycogen_exchange_rxn_id,
                    self.bundle.product_exchange_rxn_id,
                }
                or rid.startswith("EX_")
                or rid.startswith("DM_")
                or rid.endswith("_transport")
                or (len(r.genes) == 0 and rid not in self.base_kinetics.entries)
            ):
                excluded.add(rid)
        return excluded

    def _rebuild_proteome_constraint(self, kinetics: KineticsDatabase, temp_c: float) -> None:
        """Build or replace the linear proteome mass constraint on ``self.model``.

        Enforces ``sum_j a_j(T) * (v_j^fwd + v_j^rev) <= P_met`` directly on COBRApy's
        non-negative flux variables, coupling every enzymatic reaction to finite protein space.

        Args:
            kinetics: Enzyme kinetic database supplying active-site molecular weights and ``k_cat``.
            temp_c: Reference temperature in degrees Celsius used to scale enzyme turnover.
        """
        # Remove existing constraint if present
        if self._proteome_constraint_name in self.model.constraints:
            self.model.remove_cons_vars([self.model.constraints[self._proteome_constraint_name]])

        self.cost_map = {}
        terms = {}
        for rxn in self.model.reactions:
            if rxn.id in self._non_enzymatic_ids:
                continue
            eta_th = self.eta_map.get(rxn.id, 0.85)
            a_j = kinetics.enzyme_cost_g_per_mmol_h(rxn.id, temp_c, self.phys, eta_thermo=eta_th)
            self.cost_map[rxn.id] = a_j
            terms[rxn.forward_variable] = a_j
            terms[rxn.reverse_variable] = a_j

        cons = self.model.problem.Constraint(
            0,
            lb=0.0,
            ub=self.phys.p_met_g_per_gdw,
            name=self._proteome_constraint_name,
        )
        self.model.add_cons_vars([cons])
        self.model.solver.update()
        cons.set_linear_coefficients(terms)

    def update_temperature(self, temp_c: float, kinetics: Optional[KineticsDatabase] = None) -> None:
        """Update the effective Rosso thermal scaling factor ``f_T(T)`` in O(1) time.

        Because every reaction shares the same host thermal factor, scaling the upper bound
        of the proteome constraint by ``f_T(T)`` is algebraically identical to dividing
        every enzyme turnover coefficient by ``f_T(T)``.

        Args:
            temp_c: Current broth temperature in degrees Celsius.
            kinetics: Optional updated ``KineticsDatabase`` triggering a full constraint rebuild.
        """
        from .properties import rosso_thermal_factor

        self.temp_c = temp_c
        self._thermal_factor = max(rosso_thermal_factor(temp_c, self.phys), 0.05)
        if kinetics is not None:
            self._rebuild_proteome_constraint(kinetics, temp_c=self.phys.t_opt_c)

    def validate_strain_design(
        self,
        design: StrainDesign,
        reactor: Optional[object] = None,
    ) -> Dict[str, object]:
        """Strictly validate that every genetic edit in ``design`` is possible in this species and reactor.

        Args:
            design: Candidate ``StrainDesign`` containing genetic perturbations.
            reactor: Optional ``ReactorConfig`` to check diel glycogen viability and thermal bounds.

        Returns:
            Dictionary summarizing validated proteome burden and night reserve capacity.

        Raises:
            InfeasibleEditError: If any edited gene does not exist in the host GEM,
                an unknown ortholog is requested, synthetic overexpression exceeds
                the cellular proteome ceiling, night glycogen reserve is eliminated
                under day/night operation, or daytime temperature is lethal.
        """
        oe_burden_g = 0.0
        glg_cap_factor = 1.0
        competing_sink_blocked = False

        for edit in design.edits:
            if edit.mode == "ORTHOLOG":
                if not edit.ortholog_key or edit.ortholog_key not in self.prod.ortholog_library:
                    valid_keys = ", ".join(sorted(self.prod.ortholog_library.keys()))
                    raise InfeasibleEditError(
                        f"Unknown enzyme variant '{edit.ortholog_key}' for target '{edit.target}'. "
                        f"Valid variants: {valid_keys}.",
                        code="UNKNOWN_ORTHOLOG",
                        details={"target": edit.target, "ortholog_key": edit.ortholog_key},
                    )

            rxn_ids = self.bundle.resolved_targets.get(edit.target, [])
            if not rxn_ids and edit.target in self.model.reactions:
                rxn_ids = [edit.target]
            if not rxn_ids:
                raise InfeasibleEditError(
                    f"Gene/target '{edit.target}' does not exist in {self.bundle.organism.name} "
                    f"({self.bundle.organism.model_id}); edit '{edit.label()}' is not possible.",
                    code="GENE_NOT_IN_SPECIES",
                    details={"target": edit.target, "model_id": self.bundle.organism.model_id},
                )

            if edit.mode == "KO":
                if edit.target in {"glgC", "glgA"}:
                    glg_cap_factor = 0.0
                if edit.target in {"phaEC", "ldh", "pta_ack"}:
                    competing_sink_blocked = True
            elif edit.mode == "KD":
                if not (0.0 <= float(edit.factor) <= 1.0):
                    raise InfeasibleEditError(
                        f"Knockdown factor for '{edit.target}' must be between 0 and 1 (got {edit.factor}).",
                        code="INVALID_FACTOR",
                    )
                if edit.target in {"glgC", "glgA"}:
                    glg_cap_factor = min(glg_cap_factor, float(edit.factor))
            elif edit.mode == "OE":
                fc = float(edit.factor)
                if fc < 1.0:
                    raise InfeasibleEditError(
                        f"Overexpression factor for '{edit.target}' must be >= 1.0 (got {fc}).",
                        code="INVALID_FACTOR",
                    )
                basal_m = DEFAULT_BASAL_PROTEOME_G_PER_GDW.get(edit.target, 0.0015)
                oe_burden_g += (fc - 1.0) * basal_m

        proteome_savings = 0.0015 if competing_sink_blocked else 0.0
        fixed_oe_overhead = max(0.0, 0.88 * oe_burden_g - proteome_savings)
        burden_frac = fixed_oe_overhead / max(self.phys.p_met_g_per_gdw, 1e-6)
        if burden_frac >= MAX_SAFE_OE_PROTEOME_FRAC:
            raise InfeasibleEditError(
                f"Overexpression exceeds cellular proteome ceiling ({burden_frac * 100.0:.1f}% of P_met, "
                f"limit {MAX_SAFE_OE_PROTEOME_FRAC * 100.0:.0f}%). Reduce fold-change or choose a faster catalyst.",
                code="PROTEOME_OVERLOAD",
                details={"burden_frac": round(burden_frac, 4), "limit": MAX_SAFE_OE_PROTEOME_FRAC},
            )

        if reactor is not None:
            light_mode = getattr(reactor, "light_mode", "diel")
            t_day = float(getattr(reactor, "t_day_c", self.phys.t_opt_c))
            if light_mode != "continuous" and glg_cap_factor <= 0.10:
                raise InfeasibleEditError(
                    f"Night glycogen reserve is {glg_cap_factor * 100.0:.0f}% under Day/Night Solar mode. "
                    f"Cyanobacteria require > 10% glycogen reserve to survive overnight respiration, "
                    f"or switch to 24h Continuous LED lighting.",
                    code="NIGHT_STARVATION",
                    details={"glg_cap_factor": glg_cap_factor, "light_mode": light_mode},
                )
            if t_day <= self.phys.t_min_c or t_day >= self.phys.t_max_c:
                raise InfeasibleEditError(
                    f"Daytime temperature {t_day:.1f} C is outside the viable range "
                    f"({self.phys.t_min_c:.0f} C to {self.phys.t_max_c:.0f} C) for {self.bundle.organism.name}.",
                    code="THERMAL_LETHAL",
                    details={"t_day_c": t_day, "t_min_c": self.phys.t_min_c, "t_max_c": self.phys.t_max_c},
                )

        return {
            "valid": True,
            "burden_frac": round(burden_frac, 4),
            "glg_capacity_factor": glg_cap_factor,
        }

    def prepare_strain_context(
        self,
        design: StrainDesign,
        kinetics_override: Optional[KineticsDatabase] = None,
        strict: bool = False,
        reactor: Optional[object] = None,
    ) -> Tuple["EnzymeConstrainedEngine", Dict[str, float]]:
        """
        Create a lightweight strain-configured clone of the engine with KO/KD/OE/ORTHOLOG edits applied.

        Args:
            design: Genetic modification strategy to apply.
            kinetics_override: Optional custom kinetics database.
            strict: When True, raises ``InfeasibleEditError`` if any edit is invalid or lethal.
            reactor: Optional reactor config checked when ``strict=True``.

        Returns:
            (strain_engine, metadata_dict) with oe_burden, atpm_surcharge, glg_capacity_factor, etc.
        """
        if strict:
            self.validate_strain_design(design, reactor=reactor)

        kin = copy.deepcopy(kinetics_override if kinetics_override is not None else self.base_kinetics)
        # Apply ORTHOLOG swaps first before computing costs
        for edit in design.edits:
            if edit.mode == "ORTHOLOG" and edit.ortholog_key:
                rxn_ids = self.bundle.resolved_targets.get(edit.target, [edit.target])
                orth_info = self.prod.ortholog_library.get(edit.ortholog_key)
                if orth_info is not None:
                    for rid in rxn_ids:
                        if rid in kin.entries:
                            kin.apply_ortholog(rid, orth_info)

        # Create strain engine instance sharing structure with updated kinetics
        eng = EnzymeConstrainedEngine(self.bundle, kin, thermo=self.thermo, temp_c=self.temp_c)

        # Compute basal flux caps for key targetable pathway enzymes (so WT isn't infinitely fast
        # on MEP/ispS without overexpression, reflecting real basal promoter expression).
        basal_caps: Dict[str, float] = {}
        for target_name, basal_mass in DEFAULT_BASAL_PROTEOME_G_PER_GDW.items():
            rxn_ids = eng.bundle.resolved_targets.get(target_name, [])
            for rid in rxn_ids:
                if rid in eng.cost_map and eng.cost_map[rid] > 0:
                    # v_cap = basal_mass [g/gDW] / a_j [g/(mmol/h)]
                    v_cap = basal_mass / eng.cost_map[rid]
                    # Apply realistic basal expression cap to MEP & heterologous product steps
                    # (Core CBB/growth enzymes scale dynamically in WT; MEP & heterologous steps are tightly regulated)
                    if target_name in {"dxs", "dxr", "idi", "ispG", "ispH", "ispS", "ISPS", "ldh_L", "LDH_L_het", "kivd_alsS", "IBUTA_SYN"}:
                        basal_caps[rid] = v_cap

        # Track edit fold-changes, KO/KD multipliers, and mandatory synthetic OE mass burden
        oe_burden_g = 0.0
        glg_cap_factor = 1.0
        competing_sink_blocked = False
        reaction_cap_multipliers: Dict[str, float] = {}
        ko_rxns: set = set()

        for edit in design.edits:
            rxn_ids = eng.bundle.resolved_targets.get(edit.target, [])
            if not rxn_ids and edit.target in eng.model.reactions:
                rxn_ids = [edit.target]

            if edit.mode == "KO":
                for rid in rxn_ids:
                    ko_rxns.add(rid)
                if edit.target in {"glgC", "glgA"}:
                    glg_cap_factor = 0.0
                if edit.target in {"phaEC", "ldh", "pta_ack"}:
                    competing_sink_blocked = True

            elif edit.mode == "KD":
                frac = float(np.clip(edit.factor, 0.0, 1.0))
                if edit.target in {"glgC", "glgA"}:
                    glg_cap_factor = min(glg_cap_factor, frac)
                for rid in rxn_ids:
                    reaction_cap_multipliers[rid] = min(reaction_cap_multipliers.get(rid, 1.0), frac)

            elif edit.mode == "OE":
                fc = max(1.0, float(edit.factor))
                basal_m = DEFAULT_BASAL_PROTEOME_G_PER_GDW.get(edit.target, 0.0015)
                # Mandatory synthetic protein mass overhead beyond WT basal level:
                # Overexpressing by factor FC allocates (FC - 1) * basal_m of proteome mass!
                # Even if the reaction doesn't use all of that capacity, the cell still paid to synthesize it.
                extra_mass = (fc - 1.0) * basal_m
                oe_burden_g += extra_mass
                for rid in rxn_ids:
                    reaction_cap_multipliers[rid] = max(reaction_cap_multipliers.get(rid, 1.0), fc)

        # Apply reaction caps and KOs to the strain model
        for rid, base_vcap in basal_caps.items():
            mult = reaction_cap_multipliers.get(rid, 1.0)
            rxn = eng.model.reactions.get_by_id(rid)
            if rxn.upper_bound > 0:
                rxn.upper_bound = min(rxn.upper_bound, base_vcap * mult)
            if rxn.lower_bound < 0:
                rxn.lower_bound = max(rxn.lower_bound, -base_vcap * mult)

        for rid in ko_rxns:
            if rid in eng.model.reactions:
                eng.model.reactions.get_by_id(rid).bounds = (0.0, 0.0)

        # If a competing sink (PHB/overflow) is NOT knocked out, reserve a realistic small carbon leak
        # (~0.02-0.04 mmol/gDW/h under high light/overflow) or unlock slight proteome savings when KO'd
        proteome_savings = 0.0015 if competing_sink_blocked else 0.0

        # Mandatory synthetic overexpression physically occupies proteome mass regardless of saturation.
        # Deducting 0.88 * oe_burden_g from P_met (plus active flux mass inside the LP) cleanly
        # captures the non-linear ribosome/crowding cliff when total OE exceeds ~50% of P_met.
        fixed_oe_overhead = max(0.0, 0.88 * oe_burden_g - proteome_savings)
        p_met_eff = max(0.015, eng.phys.p_met_g_per_gdw - fixed_oe_overhead)
        eng.model.constraints[eng._proteome_constraint_name].ub = p_met_eff

        atpm_surcharge = PROTEIN_TURNOVER_ATPM_PER_G_PROT * oe_burden_g

        meta = {
            "oe_burden_g_per_gdw": oe_burden_g,
            "fixed_oe_overhead_g_per_gdw": fixed_oe_overhead,
            "p_met_effective_g_per_gdw": p_met_eff,
            "atpm_surcharge_mmol_gdw_h": atpm_surcharge,
            "glg_capacity_factor": glg_cap_factor,
            "proteome_burden_fraction": oe_burden_g / eng.phys.p_met_g_per_gdw,
        }
        return eng, meta

    def solve_instantaneous(
        self,
        q_photon_max: float,
        q_dic_max: float,
        q_n_max: float,
        q_p_max: float,
        atpm_req: float,
        q_glyc_bounds: Tuple[float, float] = (0.0, 0.0),
        rubisco_ox_ratio: float = 0.0,
        product_pull_weight: float = 0.35,
        mode: str = "light",
        oe_burden_g: float = 0.0,
        vitality_scale: float = 1.0,
        product_expression_scale: float = 1.0,
        compute_breakdown: bool = True,
    ) -> EcFBASolution:
        """
        Solve instantaneous ecFBA for a given reactor state (light or dark phase).

        Args:
            q_photon_max: Max specific photon uptake (mmol photons / gDW / h)
            q_dic_max: Max total inorganic carbon uptake (mmol C / gDW / h)
            q_n_max: Max nitrogen uptake (mmol N / gDW / h)
            q_p_max: Max phosphate uptake (mmol P / gDW / h)
            atpm_req: Required non-growth ATP maintenance (mmol ATP / gDW / h)
            q_glyc_bounds: (lb, ub) on DM_glycogen_pool_c (+ store, - mobilize)
            rubisco_ox_ratio: Photorespiration ratio v_ox / v_carb (>= 0)
            product_pull_weight: Objective weight on product vs biomass in [0, 1]
            mode: 'light' (photosynthetic) or 'dark' (respiratory maintenance)
            oe_burden_g: Mandatory OE protein mass for reporting
            vitality_scale: Physiological vitality factor in (0, 1] (culture age / lag)
            product_expression_scale: Genetic stability factor in (0, 1] (reversion decay)
        """
        m = self.model
        roles = self.roles

        # Set photon uptake bounds (conserves total photons across multi-wavelength models like iJB785!)
        ph_ex = [ex for ex in m.exchanges if "photon" in ex.id.lower()]
        if mode == "dark" or q_photon_max <= 1e-6:
            for ex in ph_ex:
                ex.lower_bound = 0.0
        else:
            per_bin = -float(q_photon_max) / max(len(ph_ex), 1)
            for ex in ph_ex:
                ex.lower_bound = per_bin

        # Set DIC uptake (split across CO2 and HCO3- with combined cap via CO2 primary + HCO3 secondary)
        co2_ex = m.reactions.get_by_id(roles["co2_ex"])
        co2_ex.lower_bound = -float(max(0.0, q_dic_max))
        if roles.get("hco3_ex") in m.reactions:
            # Avoid double-counting DIC: route uptake through CO2 exchange or cap HCO3 to 0
            # while accounting for CCM ATP transport energy via atpm_req/CCM cost
            m.reactions.get_by_id(roles["hco3_ex"]).lower_bound = 0.0

        # Set N and P uptake bounds
        if roles.get("n_ex") in m.reactions:
            m.reactions.get_by_id(roles["n_ex"]).lower_bound = -float(max(0.0, q_n_max))
        if roles.get("p_ex") in m.reactions:
            m.reactions.get_by_id(roles["p_ex"]).lower_bound = -float(max(0.0, q_p_max))

        # Set ATPM lower bound (including photoinhibition repair & OE turnover costs)
        m.reactions.get_by_id(roles["atpm"]).lower_bound = float(max(0.0, atpm_req))

        # Set glycogen pool bounds
        glyc_rxn = m.reactions.get_by_id(self.bundle.glycogen_exchange_rxn_id)
        glyc_rxn.bounds = (float(q_glyc_bounds[0]), float(q_glyc_bounds[1]))

        # Scale effective proteome capacity by physiological vitality AND thermal factor f_T(T)
        cons = m.constraints[self._proteome_constraint_name]
        orig_p_ub = cons.ub
        cons.ub = max(0.01, orig_p_ub * float(np.clip(vitality_scale, 0.05, 1.0)) * self._thermal_factor)

        # Apply genetic reversion scaling to product exchange if < 1.0
        prod_ex = m.reactions.get_by_id(self.bundle.product_exchange_rxn_id)
        orig_prod_ub = prod_ex.upper_bound
        orig_het_ubs = {}
        if mode == "dark":
            prod_ex.upper_bound = 0.0
        elif product_expression_scale < 0.999:
            for spec in self.prod.pathway_reactions:
                if spec.rxn_id in m.reactions:
                    r = m.reactions.get_by_id(spec.rxn_id)
                    orig_het_ubs[spec.rxn_id] = r.upper_bound
                    r.upper_bound = r.upper_bound * product_expression_scale

        # Update reusable photorespiration constraint ONLY when ratio changes meaningfully
        if self._has_sep_photoresp:
            ratio = float(rubisco_ox_ratio) if (mode == "light" and rubisco_ox_ratio > 1e-4) else 0.0
            if abs(ratio - self._last_pr_ratio) > 1e-4:
                pr_cons = m.constraints[self._pr_cons_name]
                r_carb = m.reactions.get_by_id(roles["rubisco_carb"])
                pr_cons.set_linear_coefficients({r_carb.forward_variable: -ratio, r_carb.reverse_variable: ratio})
                self._last_pr_ratio = ratio

        # Set objective ONLY when mode or pull weight changes (avoids expensive sympy rebuild every step!)
        bio_rxn = m.reactions.get_by_id(roles["biomass"])
        w = round(float(np.clip(product_pull_weight, 0.0, 1.0)), 4) if mode != "dark" else -1.0
        obj_key = (mode, w)
        if obj_key != self._last_obj_key:
            if mode == "dark":
                m.objective = {glyc_rxn: 1.0}
                m.objective_direction = "max"
            else:
                c_per_gdw = self.bundle.biomass_c_mmol_per_gdw
                m.objective = {
                    bio_rxn: (1.0 - w) * c_per_gdw,
                    prod_ex: w * float(self.prod.n_carbons) * 1.15,
                }
                m.objective_direction = "max"
            self._last_obj_key = obj_key

        # Use fast slim/native optimize; only extract full proteome breakdown when requested
        sol = m.optimize()

        # Restore modified bounds cleanly
        cons.ub = orig_p_ub
        prod_ex.upper_bound = orig_prod_ub
        for rid, ub_old in orig_het_ubs.items():
            m.reactions.get_by_id(rid).upper_bound = ub_old

        if sol.status != "optimal":
            return EcFBASolution(
                status=str(sol.status),
                mu_h=0.0,
                q_product_mmol=0.0,
                q_glycogen_mmol=0.0,
                q_co2_net_mmol=0.0,
                q_o2_net_mmol=0.0,
                q_photon_mmol=0.0,
                q_n_mmol=0.0,
                q_p_mmol=0.0,
                proteome_used_g_per_gdw=oe_burden_g,
                proteome_budget_g_per_gdw=self.phys.p_met_g_per_gdw,
                oe_burden_g_per_gdw=oe_burden_g,
            )

        fluxes = sol.fluxes
        mu = max(0.0, float(fluxes[roles["biomass"]]))
        q_p = max(0.0, float(fluxes[self.bundle.product_exchange_rxn_id]))
        q_g = float(fluxes[self.bundle.glycogen_exchange_rxn_id])
        q_co2 = -(
            float(fluxes[roles["co2_ex"]])
            + float(fluxes.get(roles.get("hco3_ex", ""), 0.0))
        )
        q_o2 = float(fluxes[roles["o2_ex"]])
        q_ph = sum(-float(fluxes[ex.id]) for ex in m.exchanges if "photon" in ex.id.lower() and fluxes[ex.id] < 0)
        q_n = -float(fluxes.get(roles.get("n_ex", ""), 0.0))
        q_phos = -float(fluxes.get(roles.get("p_ex", ""), 0.0))
        q_ovf_c = sum(float(fluxes[rid]) * nc for rid, nc in self._organic_c_boundaries if abs(float(fluxes[rid])) > 1e-8)

        # Proteome allocation breakdown by pathway group (skip inside tight dFBA loops for 2x speedup)
        breakdown: Dict[str, float] = {}
        active_prot = 0.0
        top_rxn = "none"
        top_mass = 0.0
        if compute_breakdown:
            for rid, a_j in self.cost_map.items():
                v_abs = abs(float(fluxes[rid]))
                if v_abs > 1e-8:
                    mass = a_j * v_abs
                    active_prot += mass
                    grp = self.base_kinetics.get_entry(rid).pathway_group
                    breakdown[grp] = breakdown.get(grp, 0.0) + mass
                    if mass > top_mass:
                        top_mass = mass
                        top_rxn = rid

        c_yield = (q_p * self.prod.n_carbons) / q_co2 if q_co2 > 1e-6 else 0.0

        return EcFBASolution(
            status="optimal",
            mu_h=mu,
            q_product_mmol=q_p,
            q_glycogen_mmol=q_g,
            q_co2_net_mmol=q_co2,
            q_o2_net_mmol=q_o2,
            q_photon_mmol=q_ph,
            q_n_mmol=q_n,
            q_p_mmol=q_phos,
            proteome_used_g_per_gdw=active_prot + 0.65 * oe_burden_g,
            proteome_budget_g_per_gdw=self.phys.p_met_g_per_gdw,
            oe_burden_g_per_gdw=oe_burden_g,
            proteome_breakdown=breakdown,
            bottleneck_enzyme=top_rxn,
            carbon_yield_to_product=float(np.clip(c_yield, 0.0, 1.0)),
            q_overflow_c_mmol=q_ovf_c,
        )

    def compute_pareto_envelope(
        self,
        q_photon_max: float = 35.0,
        q_dic_max: float = 10.0,
        n_points: int = 15,
        oe_burden_g: float = 0.0,
    ) -> pd.DataFrame:
        """Compute the exact growth-versus-product Pareto envelope under enzyme constraints.

        Sweeps minimum biomass growth fractions from 0 to 99% of ``mu_max`` while maximizing
        product export flux to map the fundamental metabolic tradeoff of the strain.

        Args:
            q_photon_max: Maximum specific photon uptake in mmol photons/gDW/h.
            q_dic_max: Maximum specific dissolved inorganic carbon uptake in mmol C/gDW/h.
            n_points: Number of evenly spaced growth-rate grid points along the frontier.
            oe_burden_g: Fixed overexpression protein mass reserved in g/gDW.

        Returns:
            DataFrame with growth rate, product flux, carbon yield, and proteome utilization
            at each optimal Pareto point.
        """
        # First find max growth
        sol_max_mu = self.solve_instantaneous(
            q_photon_max=q_photon_max,
            q_dic_max=q_dic_max,
            q_n_max=2.0,
            q_p_max=0.3,
            atpm_req=self.phys.atpm_light,
            product_pull_weight=0.0,
            oe_burden_g=oe_burden_g,
        )
        mu_max = sol_max_mu.mu_h
        bio_rxn = self.model.reactions.get_by_id(self.roles["biomass"])
        orig_lb = bio_rxn.lower_bound

        rows = []
        for frac in np.linspace(0.0, 0.99, n_points):
            bio_rxn.lower_bound = frac * mu_max
            sol = self.solve_instantaneous(
                q_photon_max=q_photon_max,
                q_dic_max=q_dic_max,
                q_n_max=2.0,
                q_p_max=0.3,
                atpm_req=self.phys.atpm_light,
                product_pull_weight=1.0,
                oe_burden_g=oe_burden_g,
            )
            if sol.status == "optimal":
                rows.append({
                    "mu_fraction": round(float(frac), 3),
                    "mu_h": sol.mu_h,
                    "q_product_mmol_gdw_h": sol.q_product_mmol,
                    "q_product_mg_gdw_h": sol.q_product_mmol * self.prod.mw_g_mol,
                    "q_co2_mmol_gdw_h": sol.q_co2_net_mmol,
                    "carbon_yield": sol.carbon_yield_to_product,
                    "proteome_utilization": sol.proteome_used_g_per_gdw / sol.proteome_budget_g_per_gdw,
                    "bottleneck_enzyme": sol.bottleneck_enzyme,
                })
        bio_rxn.lower_bound = orig_lb
        return pd.DataFrame(rows)
