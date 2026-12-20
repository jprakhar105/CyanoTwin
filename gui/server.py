"""Local HTTP server for the CyanoTwin interactive web workbench.

Serves the static Plotly.js interface from ``gui/static/`` and exposes a
JSON API backed by the live Python COBRApy ``cyanotwin`` engine so users can
run full genome-scale enzyme-constrained dFBA simulations locally before
publishing static assets to GitHub Pages.

Example:
    Launch the local workbench and open it in the default browser::

        python gui/server.py --port 8080 --open
"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
import webbrowser
from http import HTTPStatus
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict, Tuple

# Ensure workspace root is importable when launched via `python gui/server.py`
ROOT_DIR = Path(__file__).resolve().parents[1]
STATIC_DIR = Path(__file__).resolve().parent / "static"
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from cyanotwin.config import (
    CAMPAIGN_REGISTRY,
    ORGANISM_REGISTRY,
    PRODUCT_REGISTRY,
    REACTOR_REGISTRY,
    CampaignConfig,
    GeneticEdit,
    ReactorConfig,
    StrainDesign,
    get_campaign_config,
    get_organism_config,
    get_product_config,
    get_reactor_config,
)
from cyanotwin.core.audit import audit_pbr_simulation
from cyanotwin.core.ecfba import EnzymeConstrainedEngine
from cyanotwin.core.pbr_diel import simulate_pbr_campaign
from cyanotwin.core.properties import KineticsDatabase, compute_pathway_mdf
from cyanotwin.core.sbml_adapter import load_and_prepare_model
from cyanotwin.core.scaleup import compute_scaleup_design

warnings.filterwarnings("ignore", category=UserWarning)

# Whitelisted registries protecting local interactive sessions from invalid payloads.
ALLOWED_ORGANISMS = set(ORGANISM_REGISTRY.keys())
ALLOWED_PRODUCTS = set(PRODUCT_REGISTRY.keys())

# In-memory cache of prepared ecFBA engines keyed by (organism_id, product_id).
_ENGINE_CACHE: Dict[Tuple[str, str], Tuple[Any, Any, EnzymeConstrainedEngine]] = {}


def get_cached_engine(organism_id: str, product_id: str) -> Tuple[Any, Any, EnzymeConstrainedEngine]:
    """Return a cached ``EnzymeConstrainedEngine`` for ``(organism_id, product_id)``.

    Args:
        organism_id: Validated key in ``ORGANISM_REGISTRY``.
        product_id: Validated key in ``PRODUCT_REGISTRY``.

    Returns:
        Tuple ``(org_cfg, prod_cfg, engine)``.
    """
    key = (organism_id, product_id)
    if key not in _ENGINE_CACHE:
        org_cfg = get_organism_config(organism_id)
        prod_cfg = get_product_config(product_id)
        bundle = load_and_prepare_model(org_cfg, prod_cfg, base_dir=ROOT_DIR)
        thermo = compute_pathway_mdf(prod_cfg, ph=7.5, temp_c=32.0)
        kinetics = KineticsDatabase()
        kinetics.register_product_enzymes(prod_cfg)
        engine = EnzymeConstrainedEngine(bundle, kinetics, thermo=thermo, temp_c=32.0)
        _ENGINE_CACHE[key] = (org_cfg, prod_cfg, engine)
    return _ENGINE_CACHE[key]


def run_live_simulation(payload: Dict[str, Any]) -> Dict[str, Any]:
    """Execute a live Python COBRApy ec-dFBA campaign from a JSON UI request.

    Args:
        payload: Deserialized JSON request body containing ``organism_id``,
            ``product_id``, ``strain``, ``reactor``, and ``campaign``.

    Returns:
        JSON-serializable dictionary with ``trajectory``, ``kpis``, ``audit``,
        and ``scaleup`` matching the frontend contract.

    Raises:
        ValueError: If requested organism or product is outside the allowlist.
    """
    org_id = str(payload.get("organism_id", "synechocystis_pcc6803"))
    prod_id = str(payload.get("product_id", "isoprene"))
    if org_id not in ALLOWED_ORGANISMS or prod_id not in ALLOWED_PRODUCTS:
        raise ValueError(f"Unsupported organism/product pair: {org_id} / {prod_id}")

    org_cfg, prod_cfg, engine = get_cached_engine(org_id, prod_id)

    # Reconstruct ReactorConfig and CampaignConfig safely with clamped bounds
    r_in = payload.get("reactor", {})
    reactor = get_reactor_config(r_in.get("id", "flat_panel_diel") if r_in.get("id") in REACTOR_REGISTRY else "flat_panel_diel")
    if r_in.get("geometry") in {"flat_panel", "tubular", "raceway"}:
        reactor.geometry = str(r_in["geometry"])
    reactor.light_mode = "continuous" if r_in.get("light_mode") == "continuous" else "diel"
    reactor.optical_path_m = float(min(max(float(r_in.get("optical_path_m", reactor.optical_path_m)), 0.015), 0.25))
    reactor.i_max_umol = float(min(max(float(r_in.get("i_max_umol", reactor.i_max_umol)), 100.0), 2500.0))
    reactor.photoperiod_h = float(min(max(float(r_in.get("photoperiod_h", reactor.photoperiod_h)), 6.0), 22.0))
    reactor.sparge_vvm = float(min(max(float(r_in.get("sparge_vvm", reactor.sparge_vvm)), 0.02), 2.0))
    reactor.kla_o2_h = float(min(max(float(r_in.get("kla_o2_h", reactor.kla_o2_h)), 2.0), 200.0))
    reactor.y_co2_in = float(min(max(float(r_in.get("y_co2_in", reactor.y_co2_in)), 0.0004), 0.20))
    if "t_day_c" in r_in:
        reactor.t_day_c = float(min(max(float(r_in["t_day_c"]), 15.0), 45.0))
        default_night = reactor.t_day_c if reactor.light_mode == "continuous" else max(10.0, reactor.t_day_c - 8.0)
        reactor.t_night_c = float(min(max(float(r_in.get("t_night_c", default_night)), 8.0), 42.0))
    if "ph_setpoint" in r_in:
        reactor.ph_setpoint = float(min(max(float(r_in["ph_setpoint"]), 6.5), 9.2))
    if r_in.get("ph_control") in {"co2_stat", "fixed"}:
        reactor.ph_control = str(r_in["ph_control"])
    if "initial_x_g_l" in r_in:
        reactor.initial_x_g_l = float(min(max(float(r_in["initial_x_g_l"]), 0.03), 2.5))
    if "initial_n_mm" in r_in:
        reactor.initial_n_mm = float(min(max(float(r_in["initial_n_mm"]), 1.0), 60.0))
    if "initial_p_mm" in r_in:
        reactor.initial_p_mm = float(min(max(float(r_in["initial_p_mm"]), 0.1), 10.0))
    if "volume_l" in r_in:
        reactor.volume_l = float(min(max(float(r_in["volume_l"]), 5.0), 20000.0))
    if "headspace_fraction" in r_in:
        reactor.headspace_fraction = float(min(max(float(r_in["headspace_fraction"]), 0.08), 0.70))
    if "pressure_bar" in r_in:
        reactor.pressure_bar = float(min(max(float(r_in["pressure_bar"]), 0.8), 3.5))
    if "blower_power_w_per_m3" in r_in:
        reactor.blower_power_w_per_m3 = float(min(max(float(r_in["blower_power_w_per_m3"]), 1.0), 200.0))
    if "mixing_power_w_per_m3" in r_in:
        reactor.mixing_power_w_per_m3 = float(min(max(float(r_in["mixing_power_w_per_m3"]), 0.0), 100.0))

    c_in = payload.get("campaign", {})
    campaign = get_campaign_config(c_in.get("id", "semi_continuous_21d") if c_in.get("id") in CAMPAIGN_REGISTRY else "semi_continuous_21d")
    if c_in.get("mode") in {"semi_continuous", "batch"}:
        campaign.mode = str(c_in["mode"])
    campaign.cycle_days = float(min(max(float(c_in.get("cycle_days", campaign.cycle_days)), 5.0), 45.0))
    campaign.bleed_fraction = float(min(max(float(c_in.get("bleed_fraction", campaign.bleed_fraction)), 0.0), 0.70))
    if "bleed_interval_days" in c_in:
        campaign.bleed_interval_days = float(min(max(float(c_in["bleed_interval_days"]), 1.0), 14.0))
    if "bleed_x_trigger_g_l" in c_in:
        campaign.bleed_x_trigger_g_l = float(min(max(float(c_in["bleed_x_trigger_g_l"]), 0.3), 6.0))
    campaign.turnaround_downtime_days = float(min(max(float(c_in.get("turnaround_downtime_days", campaign.turnaround_downtime_days)), 0.25), 7.0))
    if "seed_train_volume_fraction" in c_in:
        campaign.seed_train_volume_fraction = float(min(max(float(c_in["seed_train_volume_fraction"]), 0.0), 0.25))
    if "harvest_loss_fraction" in c_in:
        campaign.harvest_loss_fraction = float(min(max(float(c_in["harvest_loss_fraction"]), 0.0), 0.25))
    if "operating_days_per_year" in c_in:
        campaign.operating_days_per_year = float(min(max(float(c_in["operating_days_per_year"]), 150.0), 365.0))
    campaign.target_plant_tonnes_per_year = float(min(max(float(c_in.get("target_plant_tonnes_per_year", 100.0)), 1.0), 10000.0))

    # Optional downstream product & cell physiology overrides (safely restored after solve)
    import copy
    prod_run = copy.deepcopy(prod_cfg)
    if "recovery_efficiency" in c_in:
        prod_run.recovery_efficiency = float(min(max(float(c_in["recovery_efficiency"]), 0.40), 0.995))
    if "recovery_energy_mj_per_kg" in c_in:
        prod_run.recovery_energy_mj_per_kg = float(min(max(float(c_in["recovery_energy_mj_per_kg"]), 0.5), 60.0))
    if "market_price_usd_per_kg" in c_in:
        prod_run.market_price_usd_per_kg = float(min(max(float(c_in["market_price_usd_per_kg"]), 0.2), 100.0))

    p_in = payload.get("physiology", {})
    org_run = copy.deepcopy(org_cfg)
    if "k_a_m2_per_g" in p_in:
        org_run.physiology.k_a_m2_per_g = float(min(max(float(p_in["k_a_m2_per_g"]), 0.06), 0.35))
    if "tau_senescence_d" in p_in:
        org_run.physiology.tau_senescence_d = float(min(max(float(p_in["tau_senescence_d"]), 5.0), 50.0))
    if "k_revert_per_gen" in p_in:
        org_run.physiology.k_revert_per_gen = float(min(max(float(p_in["k_revert_per_gen"]), 0.0), 0.02))
    if "p_met_g_per_gdw" in p_in:
        org_run.physiology.p_met_g_per_gdw = float(min(max(float(p_in["p_met_g_per_gdw"]), 0.20), 0.55))

    # Reconstruct StrainDesign from edit descriptors
    s_in = payload.get("strain", {})
    edits = []
    for e in s_in.get("edits", []):
        edits.append(
            GeneticEdit(
                target=str(e["target"]),
                mode=str(e["mode"]),
                factor=float(e.get("factor", 1.0)),
                ortholog_key=e.get("ortholog_key"),
            )
        )
    design = StrainDesign(
        name=str(s_in.get("name", "Custom_Strain")),
        edits=edits,
        product_pull_weight=float(s_in.get("pull_weight", 0.45)),
    )

    # Use dt_h=1.0 for responsive interactive local runs (~2-3s full 21-day COBRApy dFBA)
    orig_rec = engine.prod.recovery_efficiency
    orig_phys = engine.phys
    orig_bundle_phys = engine.bundle.organism.physiology
    try:
        engine.prod.recovery_efficiency = prod_run.recovery_efficiency
        engine.phys = org_run.physiology
        engine.bundle.organism.physiology = org_run.physiology
        engine.validate_strain_design(design, reactor=reactor)
        sim = simulate_pbr_campaign(engine, design, reactor, campaign, dt_h=1.0)
    finally:
        engine.prod.recovery_efficiency = orig_rec
        engine.phys = orig_phys
        engine.bundle.organism.physiology = orig_bundle_phys
    audit = audit_pbr_simulation(sim, org_run, prod_run)
    scaleup = compute_scaleup_design(sim, org_run, prod_run, reactor, campaign)
    if "land_spacing_factor" in r_in:
        lf = float(min(max(float(r_in["land_spacing_factor"]), 1.05), 3.0))
        scaleup["total_land_footprint_ha"] = round(scaleup["illuminated_area_ha"] * lf, 2)

    df = sim.trajectory
    traj_dict = {col: [round(float(v), 5) for v in df[col].tolist()] for col in df.columns}

    kpis = dict(sim.kpis)
    kpis["peak_areal_extrap_g_m2_d"] = round(
        kpis["peak_vol_prod_g_L_d"] * (reactor.volume_l / reactor.illuminated_area_m2), 3
    )
    kpis["max_lel_pct"] = round(kpis["max_lel_ratio"] * 100.0, 2)

    return {
        "engine_mode": "Local Python COBRApy (Live ec-dFBA)",
        "strain_name": design.name,
        "signature": design.signature(),
        "trajectory": traj_dict,
        "kpis": kpis,
        "audit": {
            "passed": audit.passed,
            "carbon_closure_error_pct": round(audit.metrics["carbon_closure_error_pct"], 4),
            "product_closure_error_pct": round(audit.metrics["product_closure_error_pct"], 4),
            "max_glycogen_quota": round(audit.metrics["max_glycogen_quota_g_per_g"], 4),
            "peak_mu_h": round(audit.metrics["peak_mu_h"], 4),
            "eta_par_total_pct": round(audit.metrics["eta_par_total_pct"], 2),
            "eta_par_product_pct": round(audit.metrics["eta_par_product_pct"], 2),
            "max_lel_pct": round(audit.metrics["max_lel_fraction"] * 100.0, 2),
        },
        "scaleup": scaleup,
    }


class CyanoTwinRequestHandler(SimpleHTTPRequestHandler):
    """HTTP handler serving static workbench assets and live Python COBRApy endpoints."""

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        super().__init__(*args, directory=str(STATIC_DIR), **kwargs)

    def _send_json(self, status: int, data: Dict[str, Any]) -> None:
        """Serialize ``data`` as UTF-8 JSON and send an HTTP response.

        Args:
            status: HTTP status code (for example ``200`` or ``400``).
            data: JSON-serializable response payload dictionary.
        """
        raw = json.dumps(data).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        self.end_headers()
        self.wfile.write(raw)

    def do_GET(self) -> None:
        """Serve health-check JSON or static workbench files."""
        if self.path == "/api/health":
            self._send_json(HTTPStatus.OK, {"status": "ok", "backend": "python_cobrapy"})
            return
        if self.path == "/technical_report.pdf":
            pdf_path = ROOT_DIR / "docs" / "technical_report.pdf"
            if pdf_path.exists():
                data = pdf_path.read_bytes()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "application/pdf")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)
                return
        super().do_GET()

    def do_POST(self) -> None:
        """Handle live Python ec-dFBA simulation requests."""
        if self.path != "/api/simulate":
            self._send_json(HTTPStatus.NOT_FOUND, {"error": "Endpoint not found"})
            return
        try:
            length = int(self.headers.get("Content-Length", "0"))
            body = self.rfile.read(length).decode("utf-8")
            payload = json.loads(body) if body else {}
            result = run_live_simulation(payload)
            self._send_json(HTTPStatus.OK, result)
        except Exception as exc:
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})


def main() -> None:
    """Parse CLI arguments and launch the CyanoTwin local HTTP server."""
    parser = argparse.ArgumentParser(description="Launch the CyanoTwin local interactive web workbench.")
    parser.add_argument("--host", default="127.0.0.1", help="Bind host address (default: 127.0.0.1).")
    parser.add_argument("--port", type=int, default=8080, help="Bind port number (default: 8080).")
    parser.add_argument("--open", action="store_true", help="Open the workbench automatically in the default browser.")
    args = parser.parse_args()

    url = f"http://{args.host}:{args.port}"
    print(f"CyanoTwin Local Workbench listening at {url} (serving {STATIC_DIR})")
    print("Press Ctrl+C to stop.")
    if args.open:
        webbrowser.open(url)

    server = ThreadingHTTPServer((args.host, args.port), CyanoTwinRequestHandler)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down CyanoTwin server.")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
