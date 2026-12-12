"""Built-in photobioreactor geometry, lighting climate, and multi-cycle campaign presets."""

from __future__ import annotations

import copy
from typing import Dict

from .schemas import CampaignConfig, ReactorConfig


FLAT_PANEL_DIEL = ReactorConfig(
    id="flat_panel_diel",
    name="Outdoor Flat-Panel PBR (5 cm path, Solar Diel 14h/10h)",
    geometry="flat_panel",
    volume_l=1000.0,
    optical_path_m=0.05,
    headspace_fraction=0.15,
    light_mode="diel",
    i_max_umol=1200.0,
    photoperiod_h=14.0,
    t_day_c=32.0,
    t_night_c=22.0,
    sparge_vvm=0.25,
    y_co2_in=0.025,
    y_o2_in=0.205,
    kla_o2_h=45.0,
    pressure_bar=1.05,
    ph_control="co2_stat",
    ph_setpoint=7.8,
    alkalinity_meq_l=15.0,
    initial_x_g_l=0.15,
    initial_g_quota=0.12,
    initial_n_mm=17.6,
    initial_p_mm=1.0,        # Supplemented P so N/P match dense sustained growth
    blower_power_w_per_m3=35.0,
    mixing_power_w_per_m3=15.0,
)

FLAT_PANEL_CONTINUOUS = ReactorConfig(
    id="flat_panel_continuous",
    name="Indoor Artificial-Light Flat-Panel PBR (5 cm path, 24h Continuous)",
    geometry="flat_panel",
    volume_l=1000.0,
    optical_path_m=0.05,
    headspace_fraction=0.15,
    light_mode="continuous",
    i_max_umol=450.0,        # Moderate continuous LED irradiance (avoids severe photoinhibition)
    photoperiod_h=24.0,
    t_day_c=32.0,
    t_night_c=32.0,
    sparge_vvm=0.25,
    y_co2_in=0.025,
    y_o2_in=0.205,
    kla_o2_h=45.0,
    pressure_bar=1.05,
    ph_control="co2_stat",
    ph_setpoint=7.8,
    alkalinity_meq_l=15.0,
    initial_x_g_l=0.15,
    initial_g_quota=0.12,
    initial_n_mm=17.6,
    initial_p_mm=1.0,
    blower_power_w_per_m3=35.0,
    mixing_power_w_per_m3=15.0,
)

TUBULAR_DIEL = ReactorConfig(
    id="tubular_diel",
    name="Outdoor Tubular PBR (6 cm tube, Solar Diel 14h/10h, Higher O2 Accumulation)",
    geometry="tubular",
    volume_l=1000.0,
    optical_path_m=0.06,
    headspace_fraction=0.12,
    light_mode="diel",
    i_max_umol=1200.0,
    photoperiod_h=14.0,
    t_day_c=33.0,
    t_night_c=21.0,
    sparge_vvm=0.15,         # Lower degassing exchange per volume than flat-panel airlift
    y_co2_in=0.025,
    y_o2_in=0.205,
    kla_o2_h=22.0,           # Classic tubular PBR O2-buildup bottleneck!
    pressure_bar=1.15,
    ph_control="co2_stat",
    ph_setpoint=7.8,
    alkalinity_meq_l=15.0,
    initial_x_g_l=0.15,
    initial_g_quota=0.12,
    initial_n_mm=17.6,
    initial_p_mm=1.0,
    blower_power_w_per_m3=55.0,
    mixing_power_w_per_m3=40.0,
)

REACTOR_REGISTRY: Dict[str, ReactorConfig] = {
    FLAT_PANEL_DIEL.id: FLAT_PANEL_DIEL,
    FLAT_PANEL_CONTINUOUS.id: FLAT_PANEL_CONTINUOUS,
    TUBULAR_DIEL.id: TUBULAR_DIEL,
}


SEMI_CONTINUOUS_CAMPAIGN = CampaignConfig(
    id="semi_continuous_21d",
    name="Semi-Continuous Bleed-and-Feed (21-day campaign before CIP reset)",
    mode="semi_continuous",
    cycle_days=21.0,
    operating_days_per_year=330.0,
    turnaround_downtime_days=1.5,
    seed_train_volume_fraction=0.08,
    bleed_fraction=0.35,
    bleed_interval_days=3.0,
    bleed_x_trigger_g_l=1.8,
    vitality_reset_threshold=0.55,
    harvest_loss_fraction=0.03,
    target_plant_tonnes_per_year=100.0,
)

BATCH_CAMPAIGN = CampaignConfig(
    id="batch_14d",
    name="Repeated Batch Operation (14-day cycles + 1.5d CIP turnaround)",
    mode="batch",
    cycle_days=14.0,
    operating_days_per_year=330.0,
    turnaround_downtime_days=1.5,
    seed_train_volume_fraction=0.10,
    bleed_fraction=0.0,
    bleed_interval_days=999.0,
    bleed_x_trigger_g_l=99.0,
    vitality_reset_threshold=0.50,
    harvest_loss_fraction=0.03,
    target_plant_tonnes_per_year=100.0,
)

CAMPAIGN_REGISTRY: Dict[str, CampaignConfig] = {
    SEMI_CONTINUOUS_CAMPAIGN.id: SEMI_CONTINUOUS_CAMPAIGN,
    BATCH_CAMPAIGN.id: BATCH_CAMPAIGN,
}


def get_reactor_config(reactor_id: str) -> ReactorConfig:
    """Return a deep copy of a registered photobioreactor configuration.

    Args:
        reactor_id: Registry key (e.g., ``"flat_panel_diel"``,
            ``"flat_panel_continuous"``, or ``"tubular_diel"``).

    Returns:
        Independent copy of the requested ``ReactorConfig``.

    Raises:
        KeyError: If ``reactor_id`` is not in ``REACTOR_REGISTRY``.
    """
    if reactor_id not in REACTOR_REGISTRY:
        raise KeyError(
            f"Unknown reactor '{reactor_id}'. Available: {list(REACTOR_REGISTRY.keys())}"
        )
    return copy.deepcopy(REACTOR_REGISTRY[reactor_id])


def get_campaign_config(campaign_id: str) -> CampaignConfig:
    """Return a deep copy of a registered operational campaign configuration.

    Args:
        campaign_id: Registry key (e.g., ``"semi_continuous_21d"`` or
            ``"batch_14d"``).

    Returns:
        Independent copy of the requested ``CampaignConfig``.

    Raises:
        KeyError: If ``campaign_id`` is not in ``CAMPAIGN_REGISTRY``.
    """
    if campaign_id not in CAMPAIGN_REGISTRY:
        raise KeyError(
            f"Unknown campaign '{campaign_id}'. Available: {list(CAMPAIGN_REGISTRY.keys())}"
        )
    return copy.deepcopy(CAMPAIGN_REGISTRY[campaign_id])
