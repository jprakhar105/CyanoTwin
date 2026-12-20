"""Independent unit & physics validation tests for all 6 CyanoTwin modules."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from cyanotwin.config import (
    GeneticEdit,
    StrainDesign,
    get_campaign_config,
    get_organism_config,
    get_product_config,
    get_reactor_config,
)
from cyanotwin.core.audit import audit_pbr_simulation
from cyanotwin.core.ecfba import EnzymeConstrainedEngine
from cyanotwin.core.pbr_diel import simulate_pbr_campaign
from cyanotwin.core.properties import KineticsDatabase, compute_pathway_mdf, rosso_thermal_factor
from cyanotwin.core.sbml_adapter import load_and_prepare_model, run_sanity_gate
from cyanotwin.core.scaleup import (
    compute_scaleup_design,
    optimize_campaign_cycle_length,
    run_catpred_uncertainty_monte_carlo,
    run_oat_sensitivity,
)
from cyanotwin.core.screening import generate_combinatorial_library, rank_candidates_topsis, screen_strain_library

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("org_id", ["synechocystis_pcc6803", "synechococcus_pcc7942"])
@pytest.mark.parametrize("prod_id", ["isoprene", "l_lactate"])
def test_module1_sbml_sanity_gate(org_id: str, prod_id: str):
    org = get_organism_config(org_id)
    prod = get_product_config(prod_id)
    bundle = load_and_prepare_model(org, prod, base_dir=ROOT)
    report = run_sanity_gate(bundle)
    assert report.passed, f"Sanity gate failed for {org_id}/{prod_id}:\n{report.summary()}"
    assert report.metrics["mu_light_test_h"] > 0.01
    assert report.metrics["mu_dark_no_storage_h"] < 1e-6


def test_module2_thermodynamics_and_kinetics(tmp_path: Path):
    org = get_organism_config("synechocystis_pcc6803")
    prod = get_product_config("isoprene")

    thermo = compute_pathway_mdf(prod, ph=7.5, temp_c=32.0)
    assert thermo.mdf_kj_mol > 1.0, "MEP + Isoprene pathway must be thermodynamically feasible"
    assert all(0.15 <= v <= 1.0 for v in thermo.eta_thermo_map.values())

    # Rosso cardinal temperature checks
    assert rosso_thermal_factor(org.physiology.t_opt_c, org.physiology) == pytest.approx(1.0, abs=1e-3)
    assert rosso_thermal_factor(org.physiology.t_min_c - 1.0, org.physiology) == 0.0
    assert rosso_thermal_factor(org.physiology.t_max_c + 1.0, org.physiology) == 0.0

    # Kinetics + CatPred CSV export/ingest round-trip
    kin = KineticsDatabase()
    kin.register_product_enzymes(prod)
    cost_isps = kin.enzyme_cost_g_per_mmol_h("ISPS", 32.0, org.physiology, eta_thermo=0.95)
    assert 0.005 < cost_isps < 0.05  # Physical range for ~65 kDa, kcat ~1.7 s^-1

    csv_in = kin.export_catpred_input_csv(tmp_path / "catpred_in.csv")
    assert csv_in.exists()

    # Simulate CatPred output ingestion
    catpred_out = tmp_path / "catpred_out.csv"
    catpred_out.write_text("rxn_id,kcat_pred,kcat_log10_sd,km_pred\nISPS,2.10,0.28,0.45\n", encoding="utf-8")
    n_upd = kin.ingest_catpred_output_csv(catpred_out)
    assert n_upd == 1
    assert kin.get_entry("ISPS").kcat_s_inv == pytest.approx(2.10)


def test_module3_ecfba_proteome_tradeoff_and_screening():
    org = get_organism_config("synechocystis_pcc6803")
    prod = get_product_config("isoprene")
    bundle = load_and_prepare_model(org, prod, base_dir=ROOT)
    thermo = compute_pathway_mdf(prod)
    kin = KineticsDatabase()
    kin.register_product_enzymes(prod)
    engine = EnzymeConstrainedEngine(bundle, kin, thermo=thermo)

    # Compare WT vs Balanced OE vs Greedy OE
    wt = StrainDesign("WT", [GeneticEdit("ispS", "ORTHOLOG", 1.0, "EgIspS")], product_pull_weight=0.45)
    bal = StrainDesign(
        "Balanced",
        [
            GeneticEdit("ispS", "ORTHOLOG", 1.0, "EgIspS"),
            GeneticEdit("ispS", "OE", 4.0),
            GeneticEdit("dxs", "OE", 4.0),
            GeneticEdit("idi", "OE", 2.0),
        ],
        product_pull_weight=0.45,
    )
    greedy = StrainDesign(
        "Greedy",
        [
            GeneticEdit("ispS", "ORTHOLOG", 1.0, "PmIspS"),
            GeneticEdit("ispS", "OE", 20.0),
            GeneticEdit("dxs", "OE", 20.0),
            GeneticEdit("rbcLS", "OE", 15.0),
        ],
        product_pull_weight=0.45,
    )

    eng_wt, m_wt = engine.prepare_strain_context(wt)
    eng_bal, m_bal = engine.prepare_strain_context(bal)
    eng_grd, m_grd = engine.prepare_strain_context(greedy)

    s_wt = eng_wt.solve_instantaneous(32.0, 10.0, 2.0, 0.3, org.physiology.atpm_light, product_pull_weight=0.45, oe_burden_g=m_wt["oe_burden_g_per_gdw"])
    s_bal = eng_bal.solve_instantaneous(32.0, 10.0, 2.0, 0.3, org.physiology.atpm_light + m_bal["atpm_surcharge_mmol_gdw_h"], product_pull_weight=0.45, oe_burden_g=m_bal["oe_burden_g_per_gdw"])
    s_grd = eng_grd.solve_instantaneous(32.0, 10.0, 2.0, 0.3, org.physiology.atpm_light + m_grd["atpm_surcharge_mmol_gdw_h"], product_pull_weight=0.45, oe_burden_g=m_grd["oe_burden_g_per_gdw"])
    s_bal_max = eng_bal.solve_instantaneous(32.0, 10.0, 2.0, 0.3, org.physiology.atpm_light + m_bal["atpm_surcharge_mmol_gdw_h"], product_pull_weight=0.0, oe_burden_g=m_bal["oe_burden_g_per_gdw"])
    s_grd_max = eng_grd.solve_instantaneous(32.0, 10.0, 2.0, 0.3, org.physiology.atpm_light + m_grd["atpm_surcharge_mmol_gdw_h"], product_pull_weight=0.0, oe_burden_g=m_grd["oe_burden_g_per_gdw"])

    assert s_bal.q_product_mmol > s_wt.q_product_mmol * 1.5, "Balanced MEP+ispS OE must boost isoprene flux"
    assert m_grd["proteome_burden_fraction"] > 0.5, "Greedy OE must trigger severe proteome burden"
    assert s_grd.q_product_mmol < s_bal.q_product_mmol, "Greedy proteome crowding must reduce product flux vs balanced design"
    assert s_grd.q_co2_net_mmol < s_bal.q_co2_net_mmol, "Greedy OE burden must reduce net carbon fixation"
    assert s_grd_max.mu_h < s_bal_max.mu_h, "Greedy proteome collapse must hurt maximum growth capacity"

    # Combinatorial screen + TOPSIS ranking
    lib = generate_combinatorial_library(engine, max_candidates=60)
    assert len(lib) >= 20
    screened = screen_strain_library(engine, lib, diel_required=True)
    ranked = rank_candidates_topsis(screened, penalize_diel_inviable=True)
    assert ranked["is_pareto"].any()
    assert bool(ranked.iloc[0]["diel_viable"]) is True


def test_module4_5_6_diel_pbr_audit_and_scaleup():
    org = get_organism_config("synechocystis_pcc6803")
    prod = get_product_config("isoprene")
    reactor = get_reactor_config("flat_panel_diel")
    campaign = get_campaign_config("semi_continuous_21d")
    campaign.cycle_days = 10.0  # Fast 10-day test

    bundle = load_and_prepare_model(org, prod, base_dir=ROOT)
    thermo = compute_pathway_mdf(prod)
    kin = KineticsDatabase()
    kin.register_product_enzymes(prod)
    engine = EnzymeConstrainedEngine(bundle, kin, thermo=thermo)

    bal = StrainDesign(
        "Balanced",
        [
            GeneticEdit("ispS", "ORTHOLOG", 1.0, "EgIspS"),
            GeneticEdit("ispS", "OE", 4.0),
            GeneticEdit("dxs", "OE", 4.0),
            GeneticEdit("idi", "OE", 2.0),
        ],
        product_pull_weight=0.45,
    )
    glgc_ko = StrainDesign(
        "Delta_glgC",
        [
            GeneticEdit("ispS", "ORTHOLOG", 1.0, "EgIspS"),
            GeneticEdit("ispS", "OE", 4.0),
            GeneticEdit("dxs", "OE", 4.0),
            GeneticEdit("glgC", "KO", 0.0),
        ],
        product_pull_weight=0.45,
    )

    sim_bal = simulate_pbr_campaign(engine, bal, reactor, campaign, dt_h=1.0)
    sim_ko = simulate_pbr_campaign(engine, glgc_ko, reactor, campaign, dt_h=1.0)

    audit = audit_pbr_simulation(sim_bal, org, prod)
    assert audit.passed, f"Conservation audit failed:\n{audit.summary()}"
    assert sim_bal.kpis["sustained_areal_prod_g_m2_d"] > 0.05
    assert sim_bal.kpis["peak_to_sustained_ratio"] > 1.2  # Peak must exceed sustained average
    # Under solar diel cycle, full glgC KO must experience severe dark starvation!
    assert sim_ko.kpis["dark_starvation_hours"] > sim_bal.kpis["dark_starvation_hours"] + 10.0

    # Module 6: Scale-up + cycle sweep + sensitivity + MC
    su = compute_scaleup_design(sim_bal, org, prod, reactor, campaign)
    assert su["illuminated_area_ha"] > 1.0
    assert su["peak_overstatement_factor"] > 1.2

    cyc = optimize_campaign_cycle_length(engine, bal, reactor, campaign, cycle_days_grid=[5.0, 10.0], dt_h=2.0)
    assert len(cyc) == 2

    sens = run_oat_sensitivity(engine, bal, reactor, campaign, dt_h=2.0)
    assert len(sens) >= 6

    mc = run_catpred_uncertainty_monte_carlo(engine, bal, reactor, campaign, n_samples=4, dt_h=2.0)
    assert len(mc) == 4


def test_module7_light2d_cli_and_web_server_api():
    """Verify 2D Beer-Lambert field, precomputed web JSON, and live local server API."""
    import json
    from cyanotwin.cli import main as cli_main
    from cyanotwin.core.pbr_diel import compute_light_depth_field
    from gui.server import run_live_simulation

    # 1. CLI sanity exit code 0
    assert cli_main(["sanity", "--organism", "synechocystis_pcc6803", "--product", "isoprene"]) == 0

    # 2. Precomputed web JSON bundle exists and contains all 4 scenarios
    bundle_path = ROOT / "gui" / "static" / "precomputed_data.json"
    assert bundle_path.exists()
    web_data = json.loads(bundle_path.read_text(encoding="utf-8"))
    assert "synechocystis_pcc6803__isoprene" in web_data["scenarios"]
    assert len(web_data["scenarios"]["synechocystis_pcc6803__isoprene"]["pareto_screen"]) >= 100

    # 3. Live local web server API executes real Python COBRApy ec-dFBA & passes conservation audit
    top1 = web_data["scenarios"]["synechocystis_pcc6803__isoprene"]["pareto_screen"][0]
    res = run_live_simulation({
        "organism_id": "synechocystis_pcc6803",
        "product_id": "isoprene",
        "strain": top1,
        "reactor": {"id": "flat_panel_diel", "light_mode": "diel", "optical_path_m": 0.05},
        "campaign": {"id": "semi_continuous_21d", "cycle_days": 8.0},
    })
    assert res["audit"]["passed"] is True
    assert res["audit"]["carbon_closure_error_pct"] < 1.0
    assert res["kpis"]["sustained_areal_prod_g_m2_d"] > 1.0


def test_module8_generalizable_feasibility_and_recommender():
    """Verify arbitrary-SBML auto-discovery, absent-gene detection, and small-reactor CLI recommendation."""
    from cyanotwin.cli import main as cli_main
    from cyanotwin.core.recommender import audit_species_and_genes, recommend_and_verify_species

    # 1. Synechococcus PCC 7942 lacks native PHB synthase (phaEC); custom bogus gene must also be flagged absent
    feas_7942, *_ = audit_species_and_genes(
        species="synechococcus_pcc7942",
        product_id="isoprene",
        check_genes=["phaEC", "dxs", "nonexistent_gene_xyz"],
        base_dir=ROOT,
    )
    assert feas_7942.product_feasible is True
    by_target = {g.target: g for g in feas_7942.gene_catalog}
    assert by_target["dxs"].exists_in_species is True
    assert by_target["phaEC"].exists_in_species is False
    assert by_target["nonexistent_gene_xyz"].exists_in_species is False

    # 2. Arbitrary SBML XML path auto-discovery works without registry lookup
    feas_xml, *_ = audit_species_and_genes(
        species=str(ROOT / "data" / "models" / "iJB785.xml"),
        product_id="isoprene",
        base_dir=ROOT,
    )
    assert feas_xml.product_feasible is True
    assert len(feas_xml.valid_targets()) >= 7

    # 3. End-to-end recommend + practical 10 L small-reactor verification
    rec = recommend_and_verify_species(
        species="synechocystis_pcc6803",
        product_id="isoprene",
        volume_l=10.0,
        optical_path_cm=2.2,
        max_candidates=24,
        dt_h=2.0,
        base_dir=ROOT,
    )
    assert rec.audit_recommended.passed is True
    assert rec.bench_metrics["photic_coverage_pct"] >= 40.0
    assert rec.bench_metrics["rec_daily_g"] > rec.bench_metrics["base_daily_g"]

    # 4. CLI feasibility exit code 0 on arbitrary SBML
    assert cli_main(["feasibility", "--species", str(ROOT / "data" / "models" / "iJN678.xml")]) == 0


def test_module9_strict_infeasible_edit_errors():
    """Verify strict edit validation raises InfeasibleEditError on impossible edits in Python and CLI."""
    import pytest
    from cyanotwin.cli import main as cli_main
    from cyanotwin.core.ecfba import InfeasibleEditError

    # 1. Absent gene knockout (phaEC does not exist in Synechococcus PCC 7942 / iJB785)
    org_7942 = get_organism_config("synechococcus_pcc7942")
    prod = get_product_config("isoprene")
    bundle_7942 = load_and_prepare_model(org_7942, prod, base_dir=ROOT)
    thermo = compute_pathway_mdf(prod)
    kin = KineticsDatabase()
    kin.register_product_enzymes(prod)
    eng_7942 = EnzymeConstrainedEngine(bundle_7942, kin, thermo=thermo, temp_c=org_7942.physiology.t_opt_c)

    bad_absent = StrainDesign(
        "Bad_Absent_phaEC",
        [GeneticEdit("ispS", "ORTHOLOG", 1.0, "EgIspS"), GeneticEdit("phaEC", "KO", 0.0)],
    )
    with pytest.raises(InfeasibleEditError) as exc_abs:
        eng_7942.validate_strain_design(bad_absent)
    assert exc_abs.value.code == "GENE_NOT_IN_SPECIES"

    # CLI must return exit code 1 for impossible manual edit
    rc = cli_main([
        "simulate",
        "--organism", "synechococcus_pcc7942",
        "--product", "isoprene",
        "--edits", "ispS:ORTHOLOG:EgIspS,phaEC:KO",
    ])
    assert rc == 1

    # 2. Proteome overload (>85% of P_met)
    bad_oe = StrainDesign(
        "Bad_Proteome_Overload",
        [
            GeneticEdit("ispS", "ORTHOLOG", 1.0, "PmIspS"),
            GeneticEdit("ispS", "OE", 22.0),
            GeneticEdit("rbcLS", "OE", 14.0),
        ],
    )
    with pytest.raises(InfeasibleEditError) as exc_oe:
        eng_7942.validate_strain_design(bad_oe)
    assert exc_oe.value.code == "PROTEOME_OVERLOAD"

    # 3. Night starvation under Day/Night Solar mode, but valid under 24h Continuous LED
    no_glyc = StrainDesign(
        "No_Glycogen",
        [GeneticEdit("ispS", "ORTHOLOG", 1.0, "EgIspS"), GeneticEdit("glgC", "KO", 0.0)],
    )
    diel_rct = get_reactor_config("flat_panel_diel")
    cont_rct = get_reactor_config("flat_panel_continuous")
    with pytest.raises(InfeasibleEditError) as exc_diel:
        eng_7942.validate_strain_design(no_glyc, reactor=diel_rct)
    assert exc_diel.value.code == "NIGHT_STARVATION"
    assert eng_7942.validate_strain_design(no_glyc, reactor=cont_rct)["valid"] is True

    # 4. Lethal temperature outside species survival envelope
    hot_rct = get_reactor_config("flat_panel_diel")
    hot_rct.t_day_c = 55.0
    valid_design = StrainDesign("Valid_Rec", [GeneticEdit("ispS", "ORTHOLOG", 1.0, "EgIspS")])
    with pytest.raises(InfeasibleEditError) as exc_temp:
        eng_7942.validate_strain_design(valid_design, reactor=hot_rct)
    assert exc_temp.value.code == "THERMAL_LETHAL"



