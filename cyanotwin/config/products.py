"""Built-in target product definitions (gas-stripping and secreted-liquid archetypes)."""

from __future__ import annotations

import copy
from typing import Dict

from .schemas import HeterologousReactionSpec, ProductConfig


ISOPRENE_CONFIG = ProductConfig(
    id="isoprene",
    name="Isoprene (2-methyl-1,3-butadiene)",
    formula="C5H8",
    mw_g_mol=68.117,
    n_carbons=5,
    degree_of_reduction=28.0,        # 5*4 + 8*1 = 28 e- / mol -> 7 mol O2 / mol C5H8
    lhv_mj_kg=43.8,                  # Lower heating value of isoprene (MJ/kg)
    phase="volatile_gas",
    boiling_point_c=34.07,
    # NIST / Sander (2023) Henry solubility: H_cp = 1.3e-4 mol/(m^3 Pa) -> H = 76.9 bar*L/mol at 25 C
    henry_const_25c_bar_l_mol=76.9,
    henry_dh_r_k=4000.0,             # Strong positive temperature dependence -> strips rapidly at 32 C
    diffusivity_ratio_to_o2=0.45,
    lel_vol_pct=1.5,                 # LEL in air ~1.5 vol% (adjusted dynamically for O2 enrichment)
    safety_factor_lel=0.25,          # Industrial 4x safety margin (<0.375 vol%)
    toxicity_ic50_g_l=10.0,          # Virtually never reached because gas-stripping keeps C_L < 0.01 g/L
    recovery_efficiency=0.85,        # Chilled condensation + activated-carbon polishing recovery
    recovery_energy_mj_per_kg=7.5,   # Estimated gas cooling + adsorption/desorption energy (MJ/kg)
    market_price_usd_per_kg=2.60,
    exchange_rxn_id="EX_isop_e",
    product_met_id="isop_c",
    pathway_reactions=[
        HeterologousReactionSpec(
            rxn_id="ISPS",
            name="Isoprene synthase (DMAPP -> Isoprene + PPi)",
            stoichiometry={"dmapp_met": -1.0, "isop_c": 1.0, "ppi_met": 1.0},
            lower_bound=0.0,
            upper_bound=1000.0,
            gene_id="ispS",
            enzyme_name="Isoprene synthase (Eucalyptus globulus, EgIspS)",
            enzyme_mw_kda=64.5,
            kcat_s_inv=1.70,          # High-activity Eucalyptus globulus IspS (Gao et al., 2016)
            kcat_log10_sd=0.32,       # CatPred uncertainty band
            km_mm=0.50,
            dg0_prime_kj_mol=-22.5,   # Strongly exergonic cleavage releasing PPi + volatile gas
            source_organism="Eucalyptus globulus",
            uniprot_id="A0A0D3R1N2",
            smiles_substrate="CC(=CCOP(=O)(O)OP(=O)(O)O)C",
        ),
    ],
    # Ortholog library for CatPred-compatible ortholog swapping
    ortholog_library={
        "EgIspS": {
            "organism": "Eucalyptus globulus",
            "mw_kda": 64.5,
            "kcat_s_inv": 1.70,
            "kcat_log10_sd": 0.32,
            "km_mm": 0.50,
            "source": "Gao et al. 2016 / CatPred benchmark",
        },
        "PmIspS": {
            "organism": "Pueraria montana (Kudzu)",
            "mw_kda": 65.0,
            "kcat_s_inv": 0.45,
            "kcat_log10_sd": 0.35,
            "km_mm": 1.20,
            "source": "Lindberg et al. 2010 / Sharkey et al.",
        },
        "PaIspS": {
            "organism": "Populus alba (White poplar)",
            "mw_kda": 65.8,
            "kcat_s_inv": 1.15,
            "kcat_log10_sd": 0.34,
            "km_mm": 0.85,
            "source": "Sasaki et al. 2005 / CatPred benchmark",
        },
    },
)


LACTATE_CONFIG = ProductConfig(
    id="l_lactate",
    name="L-Lactate (secreted organic acid)",
    formula="C3H6O3",
    mw_g_mol=90.08,
    n_carbons=3,
    degree_of_reduction=12.0,        # 3*4 + 6*1 - 3*2 = 12 e- / mol -> 3 mol O2 / mol
    lhv_mj_kg=15.1,
    phase="secreted_liquid",
    boiling_point_c=122.0,
    henry_const_25c_bar_l_mol=1e-6,  # Non-volatile ionic lactate at culture pH 7.5-9
    henry_dh_r_k=0.0,
    diffusivity_ratio_to_o2=0.40,
    lel_vol_pct=None,
    safety_factor_lel=1.0,
    toxicity_ic50_g_l=18.0,          # Mild osmotic/acid stress threshold
    recovery_efficiency=0.88,        # Electrodialysis / reactive extraction
    recovery_energy_mj_per_kg=11.0,
    market_price_usd_per_kg=1.80,
    exchange_rxn_id="EX_lac__L_e",
    product_met_id="lac__L_c",
    pathway_reactions=[
        HeterologousReactionSpec(
            rxn_id="LDH_L_het",
            name="L-Lactate dehydrogenase (NADPH-coupled engineered)",
            stoichiometry={
                "pyr_met": -1.0,
                "nadph_met": -1.0,
                "h_met": -1.0,
                "lac__L_c": 1.0,
                "nadp_met": 1.0,
            },
            lower_bound=0.0,
            upper_bound=1000.0,
            gene_id="ldh_L",
            enzyme_name="L-lactate dehydrogenase (Lactococcus lactis / B. subtilis)",
            enzyme_mw_kda=35.5,
            kcat_s_inv=180.0,
            kcat_log10_sd=0.28,
            km_mm=1.1,
            dg0_prime_kj_mol=-25.1,
            source_organism="Lactococcus lactis",
            uniprot_id="Q01462",
            smiles_substrate="CC(=O)C(=O)O",
        ),
    ],
    ortholog_library={
        "LlLDH": {
            "organism": "Lactococcus lactis",
            "mw_kda": 35.5,
            "kcat_s_inv": 180.0,
            "kcat_log10_sd": 0.28,
            "km_mm": 1.1,
            "source": "Angermayr et al. 2014",
        },
        "BsLDH": {
            "organism": "Bacillus subtilis",
            "mw_kda": 34.8,
            "kcat_s_inv": 120.0,
            "kcat_log10_sd": 0.30,
            "km_mm": 1.5,
            "source": "BRENDA / Angermayr et al. 2012",
        },
    },
)


ISOBUTYRALDEHYDE_CONFIG = ProductConfig(
    id="isobutyraldehyde",
    name="Isobutyraldehyde (2-methylpropanal)",
    formula="C4H8O",
    mw_g_mol=72.106,
    n_carbons=4,
    degree_of_reduction=22.0,        # 4*4 + 8*1 - 1*2 = 22 e- / mol -> 5.5 mol O2 / mol
    lhv_mj_kg=33.8,
    phase="volatile_gas",
    boiling_point_c=63.0,
    henry_const_25c_bar_l_mol=0.18,  # Moderate-high volatility (strips continuously into trap)
    henry_dh_r_k=4600.0,
    diffusivity_ratio_to_o2=0.48,
    lel_vol_pct=1.6,
    safety_factor_lel=0.25,
    toxicity_ic50_g_l=1.5,           # Aldehyde toxicity if stripping lags
    recovery_efficiency=0.90,        # Very easy chilled condensation at bp 63 C
    recovery_energy_mj_per_kg=5.5,
    market_price_usd_per_kg=2.20,
    exchange_rxn_id="EX_ibuta_e",
    product_met_id="ibuta_c",
    pathway_reactions=[
        # Lumped heterologous branch from 2-ketoisovalerate (native valine intermediate 3mob_c)
        # Or direct 2 Pyr + NADPH + 2 H+ -> Isobutyraldehyde + 2 CO2 + H2O + NADP+
        HeterologousReactionSpec(
            rxn_id="IBUTA_SYN",
            name="Isobutyraldehyde pathway (alsS-ilvC-ilvD-kivd lumped)",
            stoichiometry={
                "pyr_met": -2.0,
                "nadph_met": -1.0,
                "h_met": -2.0,
                "ibuta_c": 1.0,
                "co2_met": 2.0,
                "h2o_met": 1.0,
                "nadp_met": 1.0,
            },
            lower_bound=0.0,
            upper_bound=1000.0,
            gene_id="kivd_alsS",
            enzyme_name="2-ketoisovalerate decarboxylase (Lactococcus lactis KivD)",
            enzyme_mw_kda=60.9,
            kcat_s_inv=28.0,
            kcat_log10_sd=0.35,
            km_mm=2.5,
            dg0_prime_kj_mol=-55.0,
            source_organism="Lactococcus lactis",
            uniprot_id="Q684J7",
            smiles_substrate="CC(C)C(=O)C(=O)O",
        ),
    ],
    ortholog_library={
        "LlKivD": {
            "organism": "Lactococcus lactis",
            "mw_kda": 60.9,
            "kcat_s_inv": 28.0,
            "kcat_log10_sd": 0.35,
            "km_mm": 2.5,
            "source": "Atsumi et al., Nature Biotechnology 2009",
        },
    },
)


PRODUCT_REGISTRY: Dict[str, ProductConfig] = {
    ISOPRENE_CONFIG.id: ISOPRENE_CONFIG,
    LACTATE_CONFIG.id: LACTATE_CONFIG,
    ISOBUTYRALDEHYDE_CONFIG.id: ISOBUTYRALDEHYDE_CONFIG,
}


def get_product_config(product_id: str) -> ProductConfig:
    """Return a deep copy of a registered target product configuration.

    Args:
        product_id: Registry key (e.g., ``"isoprene"``, ``"l_lactate"``,
            or ``"isobutyraldehyde"``).

    Returns:
        Independent copy of the requested ``ProductConfig``.

    Raises:
        KeyError: If ``product_id`` is not in ``PRODUCT_REGISTRY``.
    """
    if product_id not in PRODUCT_REGISTRY:
        raise KeyError(
            f"Unknown product '{product_id}'. Available: {list(PRODUCT_REGISTRY.keys())}"
        )
    return copy.deepcopy(PRODUCT_REGISTRY[product_id])
