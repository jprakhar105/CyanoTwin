"""Built-in curated cyanobacterial organism adapters (easily extensible to any SBML GEM)."""

from __future__ import annotations

from typing import Dict

from .schemas import OrganismConfig, OrganismPhysiology


SYNECHOCYSTIS_PCC6803 = OrganismConfig(
    id="synechocystis_pcc6803",
    name="Synechocystis sp. PCC 6803",
    model_id="iJN678",
    sbml_url="http://bigg.ucsd.edu/static/models/iJN678.xml",
    sbml_local_path="data/models/iJN678.xml",
    roles={
        "biomass": "BIOMASS_Ec_SynAuto",
        "atpm": "ATPM",
        "photon_ex": "EX_photon_e",
        "co2_ex": "EX_co2_e",
        "hco3_ex": "EX_hco3_e",
        "o2_ex": "EX_o2_e",
        "n_ex": "EX_no3_e",
        "nh4_ex": "EX_nh4_e",
        "p_ex": "EX_pi_e",
        "rubisco_carb": "RBPC",
        "rubisco_ox": "RBCh",
        "glycogen_met": "glycogen_c",
        "glycogen_synth": "GLCS1",
        "glycogen_deg": "GLCP",
        "dmapp_met": "dmpp_c",
        "ipdp_met": "ipdp_c",
        "ppi_met": "ppi_c",
        "pyr_met": "pyr_c",
        "g3p_met": "g3p_c",
        "h_met": "h_c",
        "h2o_met": "h2o_c",
        "atp_met": "atp_c",
        "adp_met": "adp_c",
        "nadph_met": "nadph_c",
        "nadp_met": "nadp_c",
        "nadh_met": "nadh_c",
        "nad_met": "nad_c",
        "co2_met": "co2_c",
    },
    physiology=OrganismPhysiology(
        p_met_g_per_gdw=0.38,
        k_a_m2_per_g=0.22,
        atpm_light=1.5,
        atpm_dark=0.8,
        mu_max_lit_h=0.10,
        g_max_g_per_g=0.50,
        g_dusk_target_g_per_g=0.18,
        t_min_c=12.0,
        t_opt_c=32.0,
        t_max_c=44.0,
        i_opt_umol=450.0,
        beta_photoinhib=0.35,
        d1_repair_atp_coeff=0.0025,
        km_dic_mm=0.05,
        km_n_mm=0.10,
        km_p_mm=0.02,
        v_max_dic=11.0,
        v_max_n=1.8,
        v_max_p=0.25,
        ccm_factor=150.0,
        rubisco_sco=55.0,
        carbon_content_g_per_g=0.48,
        nitrogen_content_g_per_g=0.095,
        phosphorus_content_g_per_g=0.012,
        tau_lag_h=6.0,
        k_d_basal_h=0.0012,
        k_d_starve_h=0.035,
        k_d_senescence_h=0.0045,
        tau_senescence_d=18.0,
        senescence_hill_n=3.0,
        k_revert_per_gen=0.004,
    ),
    known_targets={
        # MEP pathway
        "dxs": ["DXPS"],
        "dxr": ["DXPRIi"],
        "idi": ["IPDDI"],
        "ispG": ["MECDPDH_syn"],
        "ispH": ["DMPPS_syn", "IPDPS_syn"],
        # Carbon fixation
        "rbcLS": ["RBPC"],
        "prk": ["PRUK"],
        # Competing storage / overflow sinks
        "glgC": ["GLGC"],
        "glgA": ["GLCS1"],
        "phaEC": ["PHBS_syn"],
        "ldh": ["LDH_D"],
        "pta_ack": ["PTAr", "ACKr"],
    },
    notes="Gold-standard unicellular freshwater cyanobacterium (Nogales et al., PNAS 2012, iJN678). Native PHB & glycogen pathways.",
)


SYNECHOCOCCUS_PCC7942 = OrganismConfig(
    id="synechococcus_pcc7942",
    name="Synechococcus elongatus PCC 7942",
    model_id="iJB785",
    sbml_url="http://bigg.ucsd.edu/static/models/iJB785.xml",
    sbml_local_path="data/models/iJB785.xml",
    roles={
        "biomass": "BIOMASS__1",
        "atpm": "ATPM",
        "photon_ex": "EX_photon410_e",
        "co2_ex": "EX_co2_e",
        "hco3_ex": "EX_hco3_e",
        "o2_ex": "EX_o2_e",
        "n_ex": "EX_no3_e",
        "nh4_ex": "EX_nh4_e",
        "p_ex": "EX_pi_e",
        "rubisco_carb": "RBPCcx",
        "rubisco_ox": "RBPCcx",
        "glycogen_met": "14glucan_c",
        "glycogen_acceptor_met": "amylose_c",
        "glycogen_synth": "GLCS3",
        "glycogen_deg": "GLCP2_1",
        "dmapp_met": "dmpp_c",
        "ipdp_met": "ipdp_c",
        "ppi_met": "ppi_c",
        "pyr_met": "pyr_c",
        "g3p_met": "g3p_c",
        "h_met": "h_c",
        "h2o_met": "h2o_c",
        "atp_met": "atp_c",
        "adp_met": "adp_c",
        "nadph_met": "nadph_c",
        "nadp_met": "nadp_c",
        "nadh_met": "nadh_c",
        "nad_met": "nad_c",
        "co2_met": "co2_c",
    },
    physiology=OrganismPhysiology(
        p_met_g_per_gdw=0.40,
        k_a_m2_per_g=0.20,
        atpm_light=1.8,
        atpm_dark=0.9,
        mu_max_lit_h=0.14,
        g_max_g_per_g=0.45,
        g_dusk_target_g_per_g=0.16,
        t_min_c=14.0,
        t_opt_c=35.0,
        t_max_c=45.0,
        i_opt_umol=600.0,
        beta_photoinhib=0.28,
        d1_repair_atp_coeff=0.0020,
        km_dic_mm=0.04,
        km_n_mm=0.08,
        km_p_mm=0.02,
        v_max_dic=14.5,
        v_max_n=2.4,
        v_max_p=0.30,
        ccm_factor=200.0,
        rubisco_sco=56.0,
        carbon_content_g_per_g=0.48,
        nitrogen_content_g_per_g=0.098,
        phosphorus_content_g_per_g=0.012,
        tau_lag_h=5.0,
        k_d_basal_h=0.0014,
        k_d_starve_h=0.040,
        k_d_senescence_h=0.0050,
        tau_senescence_d=16.0,
        senescence_hill_n=3.0,
        k_revert_per_gen=0.0045,
    ),
    known_targets={
        "dxs": ["DXPS"],
        "dxr": ["DXPRIi"],
        "idi": ["IPDDI"],
        "ispG": ["MECDPDHf"],
        "ispH": ["DMPPS_syn", "IPDPS_syn"],
        "rbcLS": ["RBPCcx"],
        "prk": ["PRUK"],
        "glgC": ["GLGC"],
        "glgA": ["GLCS3"],
        "ldh": ["LDH_D"],
    },
    notes="Faster-growing model cyanobacterium (Broddrick et al., PNAS 2016, iJB785). Higher light tolerance; lacks native PHB sink.",
)


SYNECHOCOCCUS_PCC7002 = OrganismConfig(
    id="synechococcus_pcc7002",
    name="Synechococcus sp. PCC 7002 (High-Light Coastal)",
    model_id="iJB785",
    sbml_url="http://bigg.ucsd.edu/static/models/iJB785.xml",
    sbml_local_path="data/models/iJB785.xml",
    roles=dict(SYNECHOCOCCUS_PCC7942.roles),
    physiology=OrganismPhysiology(
        p_met_g_per_gdw=0.44,
        k_a_m2_per_g=0.20,
        atpm_light=2.0,
        atpm_dark=1.0,
        mu_max_lit_h=0.16,
        g_max_g_per_g=0.48,
        g_dusk_target_g_per_g=0.17,
        t_min_c=16.0,
        t_opt_c=38.0,
        t_max_c=47.0,
        i_opt_umol=720.0,
        beta_photoinhib=0.18,
        d1_repair_atp_coeff=0.0016,
        km_dic_mm=0.035,
        km_n_mm=0.08,
        km_p_mm=0.02,
        v_max_dic=16.5,
        v_max_n=2.6,
        v_max_p=0.32,
        ccm_factor=220.0,
        rubisco_sco=56.0,
        carbon_content_g_per_g=0.48,
        nitrogen_content_g_per_g=0.098,
        phosphorus_content_g_per_g=0.012,
        tau_lag_h=4.0,
        k_d_basal_h=0.0013,
        k_d_starve_h=0.038,
        k_d_senescence_h=0.0046,
        tau_senescence_d=17.0,
        senescence_hill_n=3.0,
        k_revert_per_gen=0.0042,
    ),
    known_targets=dict(SYNECHOCOCCUS_PCC7942.known_targets),
    notes="Fast-growing coastal marine cyanobacterium with high light and thermal tolerance (T_opt = 38 C, I_opt = 720 umol/m^2/s).",
)


THERMOSYNECHOCOCCUS_BP1 = OrganismConfig(
    id="thermosynechococcus_bp1",
    name="Thermosynechococcus elongatus BP-1 (Thermophilic)",
    model_id="iJB785",
    sbml_url="http://bigg.ucsd.edu/static/models/iJB785.xml",
    sbml_local_path="data/models/iJB785.xml",
    roles=dict(SYNECHOCOCCUS_PCC7942.roles),
    physiology=OrganismPhysiology(
        p_met_g_per_gdw=0.41,
        k_a_m2_per_g=0.21,
        atpm_light=2.2,
        atpm_dark=1.1,
        mu_max_lit_h=0.13,
        g_max_g_per_g=0.46,
        g_dusk_target_g_per_g=0.17,
        t_min_c=24.0,
        t_opt_c=45.0,
        t_max_c=56.0,
        i_opt_umol=650.0,
        beta_photoinhib=0.22,
        d1_repair_atp_coeff=0.0018,
        km_dic_mm=0.04,
        km_n_mm=0.09,
        km_p_mm=0.02,
        v_max_dic=15.0,
        v_max_n=2.2,
        v_max_p=0.28,
        ccm_factor=210.0,
        rubisco_sco=54.0,
        carbon_content_g_per_g=0.48,
        nitrogen_content_g_per_g=0.096,
        phosphorus_content_g_per_g=0.012,
        tau_lag_h=5.5,
        k_d_basal_h=0.0012,
        k_d_starve_h=0.036,
        k_d_senescence_h=0.0040,
        tau_senescence_d=20.0,
        senescence_hill_n=3.0,
        k_revert_per_gen=0.0038,
    ),
    known_targets=dict(SYNECHOCOCCUS_PCC7942.known_targets),
    notes="Thermophilic cyanobacterium operating above isoprene boiling point (T_opt = 45 C) for rapid gas stripping and reduced reactor cooling.",
)


ORGANISM_REGISTRY: Dict[str, OrganismConfig] = {
    SYNECHOCYSTIS_PCC6803.id: SYNECHOCYSTIS_PCC6803,
    SYNECHOCOCCUS_PCC7942.id: SYNECHOCOCCUS_PCC7942,
    SYNECHOCOCCUS_PCC7002.id: SYNECHOCOCCUS_PCC7002,
    THERMOSYNECHOCOCCUS_BP1.id: THERMOSYNECHOCOCCUS_BP1,
}


def get_organism_config(organism_id: str) -> OrganismConfig:
    """Return a deep copy of a registered cyanobacterial organism adapter.

    Args:
        organism_id: Registry key (e.g., ``"synechocystis_pcc6803"`` or
            ``"synechococcus_pcc7942"``).

    Returns:
        Independent copy of the requested ``OrganismConfig``.

    Raises:
        KeyError: If ``organism_id`` is not in ``ORGANISM_REGISTRY``.
    """
    import copy

    if organism_id not in ORGANISM_REGISTRY:
        raise KeyError(
            f"Unknown organism '{organism_id}'. Available: {list(ORGANISM_REGISTRY.keys())}"
        )
    return copy.deepcopy(ORGANISM_REGISTRY[organism_id])
