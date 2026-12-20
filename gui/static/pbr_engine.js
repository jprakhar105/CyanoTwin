/**
 * CyanoTwin Client-Side Diel Lifecycle & 3-Phase Photobioreactor Engine.
 *
 * Mirrors cyanotwin/core/pbr_diel.py, audit.py, and scaleup.py equation-for-equation
 * using the exact genome-scale ecFBA strain envelopes precomputed by Python COBRApy
 * (precomputed_data.json), enabling instant (<15 ms) interactive simulations on
 * GitHub Pages while gui/server.py provides live Python COBRApy solves locally.
 */

(function (global) {
  "use strict";

  const R_BAR_L_MOL_K = 0.08314462618;
  const ETA_OPTICAL = 0.64;

  /**
   * Cardinal Temperature Model with Inflection (Rosso et al., 1993) in [0, 1].
   */
  function rossoThermalFactor(tempC, phys) {
    const t = tempC;
    const tMin = phys.t_min_c;
    const tOpt = phys.t_opt_c;
    const tMax = phys.t_max_c;
    if (t <= tMin || t >= tMax) return 0.0;
    const num = (t - tMax) * Math.pow(t - tMin, 2);
    const den =
      (tOpt - tMin) *
      ((tOpt - tMin) * (t - tOpt) - (tOpt - tMax) * (tOpt + tMin - 2.0 * t));
    if (den === 0) return 0.0;
    return Math.max(0.0, Math.min(1.0, num / den));
  }

  /**
   * van 't Hoff Henry volatility constant H(T) [bar * L / mol], where p_i = H * C_L.
   */
  function henryConstant(h25, dhR, tempC) {
    const tK = tempC + 273.15;
    return h25 * Math.exp(-dhR * (1.0 / tK - 1.0 / 298.15));
  }

  /**
   * Carbonate speciation fractions (alpha0, alpha1, alpha2) for CO2(aq), HCO3-, CO3^2-.
   */
  function carbonateAlphas(ph, tempC) {
    const tK = tempC + 273.15;
    const pka1 = 3404.71 / tK + 0.032786 * tK - 14.8435;
    const pka2 = 2902.39 / tK + 0.02379 * tK - 6.498;
    const k1 = Math.pow(10, -pka1);
    const k2 = Math.pow(10, -pka2);
    const h = Math.pow(10, -ph);
    const denom = h * h + k1 * h + k1 * k2;
    return [(h * h) / denom, (k1 * h) / denom, (k1 * k2) / denom];
  }

  /**
   * Diurnal solar PAR irradiance and thermal lag temperature.
   */
  function diurnalEnv(tH, reactor) {
    if (reactor.light_mode === "continuous") {
      return { i0: reactor.i_max_umol, tempC: reactor.t_day_c, remDayH: 24.0 };
    }
    const tDay = tH % 24.0;
    const pH = reactor.photoperiod_h;
    if (tDay < pH) {
      const phase = (Math.PI * tDay) / pH;
      const s = Math.max(0.0, Math.sin(phase));
      return {
        i0: reactor.i_max_umol * s,
        tempC: reactor.t_night_c + (reactor.t_day_c - reactor.t_night_c) * s,
        remDayH: pH - tDay,
      };
    }
    return { i0: 0.0, tempC: reactor.t_night_c, remDayH: 0.0 };
  }

  /**
   * Coupled Diel Lifecycle + 3-Phase Photobioreactor Campaign Simulator.
   *
   * Uses the exact Python ecFBA strain capacity envelope (mu_h, q_p_mmol, oe_burden,
   * glg_cap) coupled to dynamic light, nutrient, O2/photorespiration, glycogen
   * dark respiration, senescence, genetic drift, bleed-and-feed, and implicit
   * mass-conserving gas stripping.
   */
  function simulateCampaignJS(scenario, strain, reactor, campaign, dtH, physOverride) {
    const dt = dtH || 0.5;
    const phys = Object.assign({}, scenario.organism.physiology, physOverride || {});
    const prod = scenario.product;
    const bioCPerG = scenario.organism.biomass_c_mmol_per_gdw || 41.88;
    const mwGlyc = scenario.organism.glycogen_mw || 162.14;
    const glycC = 6.0;

    // Reference ecFBA capacities (calibrated at q_photon = 32 mmol/gDW/h, T_opt)
    const muRef = Math.max(0.0, strain.mu_h);
    const qpRef = Math.max(0.0, strain.q_p_mmol);
    const glgCap = strain.glg_cap !== undefined ? strain.glg_cap : 1.0;
    const burdenFrac = strain.oe_burden || 0.0;
    const atpmSurcharge = 3.5 * burdenFrac * phys.p_met_g_per_gdw;

    // Quantum requirement per unit flux (derived from product degree of reduction & CBB)
    const photonsPerProd = (prod.degree_of_reduction / 4.0) * 9.0; // ~63 ph/mol isoprene, ~27 ph/mol lactate
    const photonsPerGdwBio = bioCPerG * 9.6; // ~402 mmol ph / gDW structural biomass
    const photonsPerGlycUnit = 6.0 * 9.3; // ~56 mmol ph / mmol glucosyl

    // Reactor geometry & transport constants
    const vL = reactor.volume_l;
    const vG = vL * reactor.headspace_fraction;
    const areaM2 = (vL * 1e-3) / reactor.optical_path_m;
    const qGasLH = reactor.sparge_vvm * vL * 60.0;
    const klaO2 = reactor.kla_o2_h;
    const klaCO2 = 0.9 * klaO2;
    const klaProd = Math.sqrt(Math.max(prod.diffusivity_ratio || 0.45, 0.05)) * klaO2;

    // Initial states
    let xS = reactor.initial_x_g_l;
    let gConc = xS * Math.min(reactor.initial_g_quota, phys.g_max_g_per_g * Math.max(glgCap, 0.1));
    let cN = reactor.initial_n_mm;
    let cP = reactor.initial_p_mm;
    let ph = reactor.ph_setpoint;

    const hCO2_0 = henryConstant(29.4, 2400.0, reactor.t_day_c);
    const hO2_0 = henryConstant(769.2, 1700.0, reactor.t_day_c);
    const co2Eq0 = ((reactor.y_co2_in * reactor.pressure_bar) / hCO2_0) * 1000.0;
    const [a0Init] = carbonateAlphas(ph, reactor.t_day_c);
    let cDic = Math.min(Math.max(co2Eq0 / Math.max(a0Init, 1e-4), 0.5), 25.0);
    let cO2 = ((reactor.y_o2_in * reactor.pressure_bar) / hO2_0) * 1000.0;
    let cProdL = 0.0;

    let yCO2 = reactor.y_co2_in;
    let yO2 = reactor.y_o2_in;
    let yProd = 0.0;

    let cultureAgeH = 0.0;
    let cumGenerations = 0.0;
    let starvationStress = 0.0;
    let lastBleedH = 0.0;
    let nBleeds = 0;

    // Exact conservation tallies
    const initXS = xS;
    const initDic = cDic;
    let cumProdStripped = 0.0;
    let cumProdLiqHarv = 0.0;
    let cumBioHarv = 0.0;
    let cumCO2Transferred = 0.0;
    let cumCO2Sparged = 0.0;
    let cumNConsumed = 0.0;
    let cumPConsumed = 0.0;
    let cumPhotonsIncMolM2 = 0.0;
    let cumCFixedBio = 0.0;
    let cumCFixedGlyc = 0.0;
    let cumCFixedProd = 0.0;
    let darkStarveH = 0.0;
    let maxGQuota = 0.0;
    let maxMu = 0.0;
    let maxLelRatio = 0.0;
    let maxYProdPct = 0.0;
    let peakVolProd = 0.0;

    const totalH = campaign.cycle_days * 24.0;
    const nSteps = Math.round(totalH / dt);
    let actualH = totalH;
    let resetReason = "scheduled_cycle_end";

    const traj = {
      time_h: [], time_d: [], I0_umol: [], I_avg_umol: [], temp_c: [],
      X_struct_g_L: [], G_glyc_g_L: [], X_tot_g_L: [], g_quota: [],
      mu_h: [], vitality: [], gen_stability: [],
      q_prod_mg_gdw_h: [], C_dic_mM: [], C_o2_mM: [], C_n_mM: [], pH: [],
      y_prod_pct: [], lel_ratio: [], cum_prod_g_L: [], bleed_event: [],
    };

    let lastNGasHeadspace = 1.0;

    for (let step = 0; step < nSteps; step++) {
      const tH = step * dt;
      const env = diurnalEnv(tH, reactor);
      const i0 = env.i0;
      const tempC = env.tempC;
      const remDayH = env.remDayH;
      const isLight = i0 > 1.0;
      const tK = tempC + 273.15;

      const xTot = Math.max(xS + gConc, 1e-4);
      const gQuota = gConc / Math.max(xS, 1e-6);

      // 1. Physiological vitality & burden-driven genetic stability
      const fLag = 1.0 - 0.6 * Math.exp(-tH / Math.max(phys.tau_lag_h, 0.5));
      const ageD = cultureAgeH / 24.0;
      const fAge = 1.0 / (1.0 + Math.pow(ageD / Math.max(phys.tau_senescence_d, 1.0), phys.senescence_hill_n));
      const cProdGL = cProdL * prod.mw_g_mol * 1e-3;
      const fTox = 1.0 / (1.0 + Math.pow(cProdGL / Math.max(prod.toxicity_ic50_g_l, 0.1), 2));
      const fStarve = Math.exp(-0.35 * starvationStress);
      const vitality = Math.max(0.05, Math.min(1.0, fLag * fAge * fTox * fStarve));
      const genStab = Math.exp(-phys.k_revert_per_gen * cumGenerations * (1.0 + 6.0 * burdenFrac));
      const fT = Math.max(rossoThermalFactor(tempC, phys), 0.05);

      if (tH > 48.0 && vitality < campaign.vitality_reset_threshold) {
        actualH = tH;
        resetReason = `vitality_collapse (${vitality.toFixed(2)} < ${campaign.vitality_reset_threshold.toFixed(2)})`;
        break;
      }

      // 2. Radiative transfer (exact Beer-Lambert photon absorption)
      const tau = phys.k_a_m2_per_g * (1000.0 * xTot) * reactor.optical_path_m;
      let iAvg = 0.0;
      let qPhUsable = 0.0;
      let atpmReq = phys.atpm_dark + 0.5 * atpmSurcharge;
      if (isLight) {
        const fracAbs = 1.0 - Math.exp(-tau);
        iAvg = i0 * (fracAbs / Math.max(tau, 1e-6));
        const qPhAbs = (3.6e-3 * i0 * fracAbs * ETA_OPTICAL) / (Math.max(xS, 1e-5) * reactor.optical_path_m);
        const excessI = Math.max(0.0, iAvg / phys.i_opt_umol - 1.0);
        const fPI = 1.0 / (1.0 + phys.beta_photoinhib * excessI * excessI);
        qPhUsable = qPhAbs * fPI;
        atpmReq = phys.atpm_light + atpmSurcharge + phys.d1_repair_atp_coeff * Math.max(0.0, iAvg - phys.i_opt_umol);
      }

      // 3. Carbonate speciation, nutrients & photorespiration
      ph =
        reactor.ph_control === "co2_stat"
          ? Math.max(6.8, Math.min(9.5, reactor.ph_setpoint + 0.35 * Math.max(0.0, 1.0 - cDic / 1.5)))
          : reactor.ph_setpoint;
      const [a0, a1] = carbonateAlphas(ph, tempC);
      const co2Aq = Math.max(cDic, 1e-5) * a0;
      const cDicBio = Math.max(cDic, 1e-5) * (a0 + a1);
      const fDic = cDicBio / (phys.km_dic_mm + cDicBio);
      const fN = Math.max(cN, 0.0) / (phys.km_n_mm + Math.max(cN, 0.0));
      const fP = Math.max(cP, 0.0) / (phys.km_p_mm + Math.max(cP, 0.0));

      const co2Local = Math.max(phys.ccm_factor * co2Aq, 1e-4);
      const prRatio = isLight ? Math.max(0.0, Math.min(0.35, cO2 / (phys.rubisco_sco * co2Local))) : 0.0;
      const prEfficiency = 1.0 / (1.0 + 1.5 * prRatio);

      // 4. Instantaneous cellular flux allocation (calibrated directly to ecFBA envelope)
      let mu = 0.0, qProd = 0.0, qGlyc = 0.0, qCO2 = 0.0, qO2 = 0.0, qN = 0.0, qP = 0.0;
      let starved = false;

      if (isLight) {
        const phMaint = atpmReq * 1.5; // ~1.5 photons per ATP via cyclic/linear flow
        let phAvail = qPhUsable * prEfficiency - phMaint;
        const gAvailMmol = ((Math.max(gConc, 0.0) * 1000.0) / mwGlyc) / Math.max(xS * dt, 1e-6);

        if (phAvail < 0) {
          // Dawn/dusk low light: burn a trace of glycogen to bridge ATPM if available
          const needGlyc = (-phAvail / 1.5) / 24.8; // ~24.8 ATP per glucosyl respired
          if (needGlyc <= gAvailMmol * 0.95) {
            qGlyc = -needGlyc;
            qCO2 = 6.0 * qGlyc; // Negative uptake = CO2 emitted
            qO2 = 6.0 * qGlyc;  // Negative export = O2 consumed (RQ=1)
          } else {
            starved = true;
          }
        } else {
          // Daytime glycogen charging requirement in diel mode
          let qGReq = 0.0;
          if (reactor.light_mode === "diel" && glgCap > 0.05) {
            const gTarget = Math.min(phys.g_dusk_target_g_per_g, phys.g_max_g_per_g) * glgCap;
            const gRoom = Math.max(0.0, ((phys.g_max_g_per_g * glgCap - gQuota) * 1000.0) / mwGlyc);
            if (gQuota < gTarget) {
              qGReq = Math.min(((gTarget - gQuota) * 1000.0) / mwGlyc / Math.max(remDayH, 2.0), 0.35 * glgCap, gRoom / dt);
            }
          }
          const phForGlyc = Math.min(phAvail * 0.65, qGReq * photonsPerGlycUnit);
          qGlyc = phForGlyc / photonsPerGlycUnit;
          phAvail -= phForGlyc;

          // Enzyme-constrained product & structural growth scaling
          const capScale = vitality * fT * fDic;
          const qProdCap = qpRef * capScale * genStab;
          const phForProd = Math.min(phAvail, qProdCap * photonsPerProd);
          qProd = phForProd / photonsPerProd;
          phAvail -= phForProd;

          // Remaining photons drive structural biomass growth (capped by ecFBA muRef & N/P)
          const muCap = Math.min(phys.mu_max_lit_h, (muRef > 1e-4 ? muRef * 1.85 : 0.0) * capScale * Math.min(fN, fP));
          const muPh = phAvail / photonsPerGdwBio;
          const muNLim = ((0.9 * Math.max(cN, 0.0)) / Math.max(xS * dt, 1e-6)) / ((phys.nitrogen_content_g_per_g / 14.007) * 1000.0);
          const muPLim = ((0.9 * Math.max(cP, 0.0)) / Math.max(xS * dt, 1e-6)) / ((phys.phosphorus_content_g_per_g / 30.974) * 1000.0);
          mu = Math.max(0.0, Math.min(muCap, muPh, muNLim, muPLim));

          // Excess photons after mu & prod cap can top up glycogen up to g_max (overflow sink)
          const phLeft = Math.max(0.0, phAvail - mu * photonsPerGdwBio);
          if (phLeft > 0.1 && glgCap > 0.05) {
            const gRoomRem = Math.max(0.0, ((phys.g_max_g_per_g * glgCap - gQuota) * 1000.0) / mwGlyc / dt - qGlyc);
            qGlyc += Math.min(gRoomRem, 0.25 * glgCap, phLeft / photonsPerGlycUnit);
          }

          // Exact elemental & electron stoichiometry
          qCO2 = mu * bioCPerG + qGlyc * glycC + qProd * prod.n_carbons;
          qO2 = mu * bioCPerG * 1.12 + qGlyc * 6.0 + qProd * (prod.degree_of_reduction / 4.0);
          qN = mu * ((phys.nitrogen_content_g_per_g / 14.007) * 1000.0);
          qP = mu * ((phys.phosphorus_content_g_per_g / 30.974) * 1000.0);
        }
      } else {
        // Nighttime dark respiration: burn intracellular glycogen to satisfy ATPM_dark
        const needGlyc = atpmReq / 24.8; // Exact iJN678 dark ATP yield ~24.8 mol ATP / mol glucosyl
        const gAvailMmol = ((Math.max(gConc, 0.0) * 1000.0) / mwGlyc) / Math.max(xS * dt, 1e-6);
        if (needGlyc <= gAvailMmol * 0.95) {
          qGlyc = -needGlyc;
          qCO2 = 6.0 * qGlyc;
          qO2 = 6.0 * qGlyc;
        } else {
          starved = true;
        }
      }

      let kD = phys.k_d_basal_h + phys.k_d_senescence_h * (1.0 - fAge);
      if (starved) {
        darkStarveH += dt;
        starvationStress += dt * 0.12;
        kD = phys.k_d_basal_h + phys.k_d_starve_h;
      } else if (isLight && mu > 0.01) {
        starvationStress = Math.max(0.0, starvationStress - 0.03 * dt);
      }

      // 5. Implicit mass-conserving gas-liquid transfer & volatile stripping (20 sub-steps)
      const hCO2 = henryConstant(29.4, 2400.0, tempC);
      const hO2 = henryConstant(769.2, 1700.0, tempC);
      const hProd = henryConstant(prod.henry_25c, prod.henry_dh_r, tempC);
      const fGIn = ((reactor.pressure_bar * qGasLH) / (R_BAR_L_MOL_K * tK)) * 1000.0;
      const nGas = ((reactor.pressure_bar * vG) / (R_BAR_L_MOL_K * tK)) * 1000.0;
      lastNGasHeadspace = nGas;

      const nSub = Math.max(20, Math.ceil(dt / 0.05));
      const subDt = dt / nSub;
      const alphaG = (fGIn / nGas) * subDt;
      const denomG = 1.0 + alphaG;
      const rLG = vL / nGas;
      const khCO2 = (reactor.pressure_bar / hCO2) * 1000.0;
      const khO2 = (reactor.pressure_bar / hO2) * 1000.0;
      const khProd = (reactor.pressure_bar / hProd) * 1000.0;
      let stepCO2Tr = 0.0;
      let stepProdStripped = 0.0;

      for (let s = 0; s < nSub; s++) {
        // Exact coupled 2x2 implicit CO2 / DIC step (unconditionally stable)
        const kC = klaCO2 * subDt;
        const rhsC = cDic - qCO2 * xS * subDt;
        const rhsYC = yCO2 + alphaG * reactor.y_co2_in;
        const cDicNew = Math.max(
          0.0,
          (rhsC + ((kC * khCO2) / denomG) * (rhsYC + rLG * rhsC)) / (1.0 + kC * a0 + (kC * khCO2 * rLG) / denomG)
        );
        const trCO2Dt = cDicNew - cDic + qCO2 * xS * subDt;
        cDic = cDicNew;
        yCO2 = Math.max(0.0, (rhsYC - rLG * trCO2Dt) / denomG);
        stepCO2Tr += trCO2Dt;

        // Exact coupled 2x2 implicit O2 step
        const kO = klaO2 * subDt;
        const rhsO = cO2 + qO2 * xS * subDt;
        const rhsYO = yO2 + alphaG * reactor.y_o2_in;
        const cO2New = Math.max(
          0.0,
          (rhsO + ((kO * khO2) / denomG) * (rhsYO + rLG * rhsO)) / (1.0 + kO + (kO * khO2 * rLG) / denomG)
        );
        const trO2Dt = cO2New - cO2 - qO2 * xS * subDt;
        cO2 = cO2New;
        yO2 = Math.max(0.0, Math.min(0.95, (rhsYO - rLG * trO2Dt) / denomG));

        // Exact coupled 2x2 implicit volatile product stripping
        if (prod.phase === "volatile_gas") {
          const kP = klaProd * subDt;
          const rhsP = cProdL + qProd * xS * subDt;
          const cPNew = Math.max(
            0.0,
            (rhsP + ((kP * khProd) / denomG) * (yProd + rLG * rhsP)) / (1.0 + kP + (kP * khProd * rLG) / denomG)
          );
          const stripDt = cProdL - cPNew + qProd * xS * subDt;
          cProdL = cPNew;
          yProd = Math.max(0.0, (yProd + rLG * stripDt) / denomG);
          stepProdStripped += (fGIn * yProd * subDt) / vL;
        } else {
          cProdL = Math.max(0.0, cProdL + qProd * xS * subDt);
          yProd = 0.0;
        }
      }

      // 6. State & tally updates
      const xSNew = Math.max(1e-4, xS + (mu - kD) * xS * dt);
      const gNew = Math.max(0.0, Math.min(gConc + qGlyc * mwGlyc * 1e-3 * xS * dt - kD * gConc * dt, phys.g_max_g_per_g * xSNew));
      cN = Math.max(0.0, cN - qN * xS * dt);
      cP = Math.max(0.0, cP - qP * xS * dt);

      cumProdStripped += stepProdStripped;
      cumCO2Transferred += stepCO2Tr;
      cumCO2Sparged += (fGIn * reactor.y_co2_in * dt) / vL;
      cumNConsumed += qN * xS * dt;
      cumPConsumed += qP * xS * dt;
      cumPhotonsIncMolM2 += i0 * 1e-6 * 3600.0 * dt;
      cumCFixedBio += mu * xS * dt * bioCPerG;
      cumCFixedGlyc += qGlyc * xS * dt * glycC;
      cumCFixedProd += qProd * xS * dt * prod.n_carbons;

      cultureAgeH += dt;
      if (mu > 0) cumGenerations += (mu * dt) / Math.LN2;
      peakVolProd = Math.max(peakVolProd, qProd * prod.mw_g_mol * xS * 24.0 * 1e-3);

      xS = xSNew;
      gConc = gNew;
      maxGQuota = Math.max(maxGQuota, gConc / Math.max(xS, 1e-6));
      maxMu = Math.max(maxMu, mu);

      // LEL flammability check
      const yProdPct = yProd * 100.0;
      let lelRatio = 0.0;
      if (prod.lel_vol_pct) {
        const o2Derate = Math.min(1.0, 0.21 / Math.max(yO2, 0.21));
        lelRatio = yProdPct / (prod.lel_vol_pct * o2Derate);
      }
      maxYProdPct = Math.max(maxYProdPct, yProdPct);
      maxLelRatio = Math.max(maxLelRatio, lelRatio);

      // 7. Semi-continuous bleed-and-feed event
      let bled = 0;
      if (
        campaign.mode === "semi_continuous" &&
        campaign.bleed_fraction > 0 &&
        tH - lastBleedH >= campaign.bleed_interval_days * 24.0 &&
        xS + gConc >= campaign.bleed_x_trigger_g_l &&
        isLight
      ) {
        const bf = campaign.bleed_fraction;
        cumBioHarv += bf * xS;
        if (prod.phase === "secreted_liquid") cumProdLiqHarv += bf * cProdL;
        xS *= 1.0 - bf;
        gConc *= 1.0 - bf;
        cProdL *= 1.0 - bf;
        cN = (1.0 - bf) * cN + bf * reactor.initial_n_mm;
        cP = (1.0 - bf) * cP + bf * reactor.initial_p_mm;
        cultureAgeH *= 1.0 - 0.35 * bf;
        lastBleedH = tH;
        nBleeds += 1;
        bled = 1;
      }

      const cumProdGL =
        (prod.phase === "volatile_gas" ? cumProdStripped : cumProdLiqHarv + cProdL) * prod.mw_g_mol * 1e-3;

      traj.time_h.push(+tH.toFixed(2));
      traj.time_d.push(+(tH / 24.0).toFixed(3));
      traj.I0_umol.push(+i0.toFixed(1));
      traj.I_avg_umol.push(+iAvg.toFixed(1));
      traj.temp_c.push(+tempC.toFixed(2));
      traj.X_struct_g_L.push(+xS.toFixed(4));
      traj.G_glyc_g_L.push(+gConc.toFixed(4));
      traj.X_tot_g_L.push(+(xS + gConc).toFixed(4));
      traj.g_quota.push(+(gConc / Math.max(xS, 1e-6)).toFixed(4));
      traj.mu_h.push(+mu.toFixed(5));
      traj.vitality.push(+vitality.toFixed(4));
      traj.gen_stability.push(+genStab.toFixed(4));
      traj.q_prod_mg_gdw_h.push(+(qProd * prod.mw_g_mol).toFixed(3));
      traj.C_dic_mM.push(+cDic.toFixed(3));
      traj.C_o2_mM.push(+cO2.toFixed(4));
      traj.C_n_mM.push(+cN.toFixed(3));
      traj.pH.push(+ph.toFixed(2));
      traj.y_prod_pct.push(+yProdPct.toFixed(5));
      traj.lel_ratio.push(+lelRatio.toFixed(5));
      traj.cum_prod_g_L.push(+cumProdGL.toFixed(4));
      traj.bleed_event.push(bled);
    }

    // 8. Sustained KPIs, Conservation Audit, and Industrial Scale-Up
    const activeDays = Math.max(actualH / 24.0, 0.5);
    const totalCycleDays = activeDays + campaign.turnaround_downtime_days;
    const dutyCycle = activeDays / totalCycleDays;
    const effAreaFactor = 1.0 - campaign.seed_train_volume_fraction;
    const recEff = campaign.recovery_efficiency !== undefined ? campaign.recovery_efficiency : prod.recovery_efficiency;
    const netRec = recEff * (1.0 - campaign.harvest_loss_fraction);

    const rawProdMmolL = prod.phase === "volatile_gas" ? cumProdStripped + cProdL : cumProdLiqHarv + cProdL;
    const rawProdGL = rawProdMmolL * prod.mw_g_mol * 1e-3;
    const recProdGL = rawProdGL * netRec;

    const sustainedVol = (recProdGL / totalCycleDays) * effAreaFactor;
    const sustainedAreal = sustainedVol * (vL / areaM2);
    const annualTHaYr = sustainedAreal * 0.01 * campaign.operating_days_per_year;
    const peakAreal = peakVolProd * (vL / areaM2);
    const naivePeakTHaYr = peakAreal * 0.01 * campaign.operating_days_per_year;

    const eParInc = cumPhotonsIncMolM2 * 0.217;
    const prodArealKg = rawProdGL * (vL / areaM2) * 1e-3;
    const bioArealKg = Math.max(0.0, xS + cumBioHarv - initXS) * (vL / areaM2) * 1e-3;
    const etaParTotal = (prodArealKg * prod.lhv_mj_kg + bioArealKg * 21.0) / Math.max(eParInc, 1e-6);
    const etaParProd = (prodArealKg * prod.lhv_mj_kg) / Math.max(eParInc, 1e-6);

    // Conservation audit
    const cSupplied = cumCO2Transferred - (cDic - initDic);
    const cSinks = cumCFixedBio + cumCFixedGlyc + cumCFixedProd;
    const cErrPct = (Math.abs(cSupplied - cSinks) / Math.max(Math.abs(cSupplied), Math.abs(cSinks), 1e-6)) * 100.0;
    const prodFixed = cumCFixedProd / Math.max(prod.n_carbons, 1);
    const prodAcc =
      prod.phase === "volatile_gas"
        ? cumProdStripped + (yProd * lastNGasHeadspace) / vL + cProdL
        : cumProdLiqHarv + cProdL;
    const pErrPct = (Math.abs(prodFixed - prodAcc) / Math.max(prodFixed, 1e-6)) * 100.0;

    const audit = {
      passed:
        cErrPct <= 2.0 &&
        pErrPct <= 2.0 &&
        maxGQuota <= phys.g_max_g_per_g + 1e-3 &&
        maxMu <= phys.mu_max_lit_h + 1e-4 &&
        etaParTotal <= 0.125 &&
        (!prod.lel_vol_pct || maxLelRatio <= prod.safety_factor_lel),
      carbon_closure_error_pct: +cErrPct.toFixed(4),
      product_closure_error_pct: +pErrPct.toFixed(4),
      max_glycogen_quota: +maxGQuota.toFixed(4),
      peak_mu_h: +maxMu.toFixed(4),
      eta_par_total_pct: +(etaParTotal * 100.0).toFixed(2),
      eta_par_product_pct: +(etaParProd * 100.0).toFixed(2),
      max_lel_pct: +(maxLelRatio * 100.0).toFixed(2),
    };

    // Scale-up sizing for target_plant_tonnes_per_year
    const targetT = campaign.target_plant_tonnes_per_year;
    const illumHa = annualTHaYr > 1e-6 ? targetT / annualTHaYr : 0.0;
    const defaultLandFactor = reactor.geometry === "flat_panel" ? 1.6 : reactor.geometry === "raceway" ? 1.2 : 1.3;
    const landFactor = reactor.land_spacing_factor !== undefined ? reactor.land_spacing_factor : defaultLandFactor;
    const landHa = illumHa * landFactor;
    const nMod = (illumHa * 10000.0) / areaM2;
    const liqM3 = nMod * (vL * 1e-3);
    const cyclesYr = campaign.operating_days_per_year / totalCycleDays;
    const actLiqLYr = liqM3 * 1000.0 * cyclesYr;
    const co2CapTYr = cumCO2Transferred * 44.01e-6 * actLiqLYr * 1e-3;
    const co2SpargTYr = cumCO2Sparged * 44.01e-6 * actLiqLYr * 1e-3;
    const no3TYr = cumNConsumed * 84.99e-6 * actLiqLYr * 1e-3;
    const po4TYr = cumPConsumed * 174.18e-6 * actLiqLYr * 1e-3;

    const actHrsYr = campaign.operating_days_per_year * 24.0 * dutyCycle;
    const pbrMJ = ((liqM3 * (reactor.blower_power_w_per_m3 + reactor.mixing_power_w_per_m3) * 1e-6) * actHrsYr * 3600.0) / (targetT * 1000.0);
    const ledMJ =
      reactor.light_mode === "continuous"
        ? ((reactor.i_max_umol * 1e-6 * 3600.0 * actHrsYr * (illumHa * 10000.0)) / 2.8) / (targetT * 1000.0)
        : 0.0;
    const recMJ = campaign.recovery_energy_mj_per_kg !== undefined ? campaign.recovery_energy_mj_per_kg : prod.recovery_energy_mj_per_kg;
    const sellPrice = campaign.market_price_usd_per_kg !== undefined ? campaign.market_price_usd_per_kg : prod.market_price_usd_per_kg;
    const totMJ = pbrMJ + ledMJ + recMJ;
    const eroi = prod.lhv_mj_kg / Math.max(totMJ, 1e-6);

    const scaleup = {
      target_plant_t_yr: targetT,
      sustained_areal_g_m2_d: +sustainedAreal.toFixed(3),
      sustained_t_ha_yr: +annualTHaYr.toFixed(2),
      naive_peak_extrap_t_ha_yr: +naivePeakTHaYr.toFixed(2),
      peak_overstatement_factor: +(naivePeakTHaYr / Math.max(annualTHaYr, 1e-6)).toFixed(2),
      illuminated_area_ha: +illumHa.toFixed(2),
      total_land_footprint_ha: +landHa.toFixed(2),
      n_reactor_modules: Math.round(nMod),
      total_liquid_volume_m3: +liqM3.toFixed(1),
      cycles_per_year: +cyclesYr.toFixed(1),
      co2_captured_t_yr: +co2CapTYr.toFixed(1),
      co2_capture_eff_pct: +((cumCO2Transferred / Math.max(cumCO2Sparged, 1e-6)) * 100.0).toFixed(1),
      nano3_demand_t_yr: +no3TYr.toFixed(1),
      k2hpo4_demand_t_yr: +po4TYr.toFixed(2),
      pbr_pumping_MJ_per_kg: +pbrMJ.toFixed(2),
      led_lighting_MJ_per_kg: +ledMJ.toFixed(2),
      recovery_MJ_per_kg: recMJ,
      total_energy_MJ_per_kg: +totMJ.toFixed(2),
      energy_return_EROI: +eroi.toFixed(3),
      gross_revenue_M_USD_yr: +(targetT * 1000.0 * sellPrice * 1e-6).toFixed(3),
    };

    const kpis = {
      active_campaign_days: +activeDays.toFixed(2),
      total_cycle_days_incl_cip: +totalCycleDays.toFixed(2),
      duty_cycle_fraction: +dutyCycle.toFixed(4),
      n_bleed_events: nBleeds,
      reset_reason: resetReason,
      final_vitality: traj.vitality[traj.vitality.length - 1] || 0,
      final_gen_stability: traj.gen_stability[traj.gen_stability.length - 1] || 0,
      peak_vol_prod_g_L_d: +peakVolProd.toFixed(4),
      sustained_vol_prod_g_L_d: +sustainedVol.toFixed(4),
      peak_to_sustained_ratio: +(peakVolProd / Math.max(sustainedVol, 1e-6)).toFixed(2),
      raw_prod_campaign_g_L: +rawProdGL.toFixed(3),
      recovered_prod_campaign_g_L: +recProdGL.toFixed(3),
      co2_capture_eff_pct: +((cumCO2Transferred / Math.max(cumCO2Sparged, 1e-6)) * 100.0).toFixed(1),
      sustained_areal_prod_g_m2_d: +sustainedAreal.toFixed(3),
      peak_areal_extrap_g_m2_d: +peakAreal.toFixed(3),
      annual_yield_tonnes_per_ha: +annualTHaYr.toFixed(2),
      eta_par_product_pct: +(etaParProd * 100.0).toFixed(2),
      eta_par_total_pct: +(etaParTotal * 100.0).toFixed(2),
      max_lel_pct: +(maxLelRatio * 100.0).toFixed(2),
      max_headspace_prod_pct: +maxYProdPct.toFixed(4),
      dark_starvation_hours: +darkStarveH.toFixed(1),
    };

    const tallies = {
      cum_co2_transferred_mmol_l: +cumCO2Transferred.toFixed(3),
      cum_co2_sparged_mmol_l: +cumCO2Sparged.toFixed(3),
      cum_n_consumed_mmol_l: +cumNConsumed.toFixed(3),
      cum_p_consumed_mmol_l: +cumPConsumed.toFixed(3),
      cum_prod_stripped_mmol_l: +cumProdStripped.toFixed(3),
      cum_biomass_harvested_g_l: +cumBioHarv.toFixed(3),
    };

    return {
      engine_mode: "Client-Side JS (Precomputed ecFBA)",
      strain_name: strain.name,
      signature: strain.signature,
      trajectory: traj,
      tallies,
      kpis,
      audit,
      scaleup,
    };
  }

  /**
   * Compute 2D Beer-Lambert light attenuation field I(z, t) for a selected campaign day.
   */
  function computeLightDepthFieldJS(traj, reactor, phys, dayIndex, nDepth) {
    const nZ = nDepth || 32;
    const maxDay = Math.max(0, Math.floor(traj.time_d[traj.time_d.length - 1] || 1) - 1);
    const dSel = Math.min(Math.max(0, dayIndex), maxDay);
    const t0 = dSel * 24.0;
    const idx = [];
    for (let i = 0; i < traj.time_h.length; i++) {
      if (traj.time_h[i] >= t0 && traj.time_h[i] <= t0 + 24.0) idx.push(i);
    }
    if (idx.length < 4) {
      for (let i = 0; i < Math.min(traj.time_h.length, 48); i++) idx.push(i);
    }

    const depthCm = [];
    const zM = [];
    for (let j = 0; j < nZ; j++) {
      const z = (reactor.optical_path_m * j) / (nZ - 1);
      zM.push(z);
      depthCm.push(+(z * 100.0).toFixed(2));
    }

    const timeH = idx.map((k) => +(traj.time_h[k] - traj.time_h[idx[0]]).toFixed(2));
    const field = [];
    let meanX = 0.0;
    let maxI0 = 0.0;
    let xNoon = 0.1;
    idx.forEach((k) => {
      meanX += traj.X_tot_g_L[k];
      if (traj.I0_umol[k] >= maxI0) {
        maxI0 = traj.I0_umol[k];
        xNoon = traj.X_tot_g_L[k];
      }
    });
    meanX /= Math.max(idx.length, 1);

    for (let j = 0; j < nZ; j++) {
      const row = [];
      for (let m = 0; m < idx.length; m++) {
        const k = idx[m];
        const val = traj.I0_umol[k] * Math.exp(-phys.k_a_m2_per_g * (1000.0 * traj.X_tot_g_L[k]) * zM[j]);
        row.push(+val.toFixed(1));
      }
      field.push(row);
    }

    let photicCm = 0.0;
    if (maxI0 > 15.0 && xNoon > 1e-5) {
      photicCm = Math.min(
        reactor.optical_path_m * 100.0,
        (Math.log(maxI0 / 15.0) / (phys.k_a_m2_per_g * 1000.0 * xNoon)) * 100.0
      );
    }

    return {
      day_index: dSel,
      time_h: timeH,
      depth_cm: depthCm,
      irradiance: field,
      mean_x_tot_g_l: +meanX.toFixed(3),
      photic_zone_cm: +photicCm.toFixed(2),
      i_opt_umol: phys.i_opt_umol,
    };
  }

  /**
   * Sweep campaign reset horizons [7, 10, 14, 21, 28, 35 days] instantaneously in JS.
   */
  function sweepCycleHorizonJS(scenario, strain, reactor, baseCampaign, physOverride) {
    const grid = [7, 10, 14, 21, 28, 35];
    return grid.map((cd) => {
      const camp = Object.assign({}, baseCampaign, { cycle_days: cd });
      const res = simulateCampaignJS(scenario, strain, reactor, camp, 1.0, physOverride);
      return {
        scheduled_cycle_days: cd,
        actual_active_days: res.kpis.active_campaign_days,
        duty_cycle_pct: +(res.kpis.duty_cycle_fraction * 100.0).toFixed(1),
        final_vitality: res.kpis.final_vitality,
        sustained_areal_g_m2_d: res.kpis.sustained_areal_prod_g_m2_d,
        annual_t_ha_yr: res.kpis.annual_yield_tonnes_per_ha,
      };
    });
  }

  /**
   * Normalize manual or preset edit configuration into a single canonical schema.
   */
  function normalizeEditCfg(cfg) {
    const raw = cfg || {};
    const orthologKey = raw.ortholog || raw.orthologKey || "EgIspS";
    const prodBoost =
      raw.ispS_oe !== undefined ? Number(raw.ispS_oe) : (raw.prodBoost !== undefined ? Number(raw.prodBoost) : 1.0);
    const upstreamBoost =
      raw.dxs_oe !== undefined ? Number(raw.dxs_oe) : (raw.upstreamBoost !== undefined ? Number(raw.upstreamBoost) : 1.0);
    const rubiscoBoost =
      raw.rbc_oe !== undefined ? Number(raw.rbc_oe) : (raw.rubiscoBoost !== undefined ? Number(raw.rubiscoBoost) : 1.0);
    const deletePha =
      raw.pha_ko !== undefined ? Boolean(raw.pha_ko) : Boolean(raw.deleteCompeting);
    const deleteLdh = Boolean(raw.ldh_ko);
    let glgCap = 1.0;
    if (raw.glg_cap !== undefined) {
      glgCap = Math.max(0.0, Math.min(1.0, Number(raw.glg_cap)));
    } else if (raw.glycogenMode === "half") {
      glgCap = 0.5;
    } else if (raw.glycogenMode === "none") {
      glgCap = 0.0;
    }
    const pullWeight =
      raw.pull_weight !== undefined
        ? Number(raw.pull_weight)
        : (raw.pullWeight !== undefined ? Number(raw.pullWeight) : 0.45);
    return {
      orthologKey,
      prodBoost: Number.isFinite(prodBoost) ? prodBoost : 1.0,
      upstreamBoost: Number.isFinite(upstreamBoost) ? upstreamBoost : 1.0,
      rubiscoBoost: Number.isFinite(rubiscoBoost) ? rubiscoBoost : 1.0,
      deletePha,
      deleteLdh,
      glgCap: Number.isFinite(glgCap) ? glgCap : 1.0,
      pullWeight: Number.isFinite(pullWeight) ? Math.min(0.85, Math.max(0.10, pullWeight)) : 0.45,
      strictThrow: Boolean(raw.strictThrow),
    };
  }

  /**
   * Build a custom StrainDesign object from interactive sidebar controls.
   *
   * Constructs both the exact GeneticEdit array (executed directly by the live
   * Python COBRApy backend) and an ecFBA-anchored browser-engine capacity
   * estimate using the scenario's ortholog kinetics and proteome budget.
   */
  function buildCustomStrainJS(scenario, cfgIn, physOverride) {
    const cfg = normalizeEditCfg(cfgIn);
    const prod = scenario.product;
    const phys = Object.assign({}, scenario.organism.physiology, physOverride || {});
    const primaryTarget =
      prod.id === "isoprene" ? "ispS" : prod.id === "l_lactate" ? "ldh_L" : "kivd_alsS";
    const upstreamTarget =
      prod.id === "isoprene" ? "dxs" : prod.id === "l_lactate" ? "prk" : "rbcLS";

    const edits = [];
    const sigParts = [];

    if (cfg.orthologKey && prod.ortholog_library && prod.ortholog_library[cfg.orthologKey]) {
      edits.push({ target: primaryTarget, mode: "ORTHOLOG", factor: 1.0, ortholog_key: cfg.orthologKey });
      sigParts.push(`${primaryTarget}[${cfg.orthologKey}]`);
    }
    if (cfg.prodBoost > 1.05) {
      edits.push({ target: primaryTarget, mode: "OE", factor: cfg.prodBoost, ortholog_key: null });
      sigParts.push(`${primaryTarget} ${cfg.prodBoost.toFixed(1)}x`);
    }
    if (cfg.upstreamBoost > 1.05) {
      edits.push({ target: upstreamTarget, mode: "OE", factor: cfg.upstreamBoost, ortholog_key: null });
      sigParts.push(`${upstreamTarget} ${cfg.upstreamBoost.toFixed(1)}x`);
    }
    if (cfg.rubiscoBoost > 1.05 && upstreamTarget !== "rbcLS") {
      edits.push({ target: "rbcLS", mode: "OE", factor: cfg.rubiscoBoost, ortholog_key: null });
      sigParts.push(`rbcLS ${cfg.rubiscoBoost.toFixed(1)}x`);
    }
    if (cfg.deletePha) {
      edits.push({ target: "phaEC", mode: "KO", factor: 0.0, ortholog_key: null });
      sigParts.push("\u0394phaEC");
    }
    if (cfg.deleteLdh) {
      edits.push({ target: "ldh", mode: "KO", factor: 0.0, ortholog_key: null });
      sigParts.push("\u0394ldh");
    }
    const glgCap = cfg.glgCap;
    if (glgCap <= 0.02) {
      edits.push({ target: "glgC", mode: "KO", factor: 0.0, ortholog_key: null });
      sigParts.push("\u0394glgC");
    } else if (glgCap < 0.98) {
      edits.push({ target: "glgC", mode: "KD", factor: glgCap, ortholog_key: null });
      sigParts.push(`glgC ${Math.round(glgCap * 100)}%`);
    }

    // Estimate proteome burden using the exact same basal mass weights as ecfba.py
    const orthLib = prod.ortholog_library || {};
    const orthKeys = Object.keys(orthLib);
    const bestKcat = Math.max(...orthKeys.map((k) => orthLib[k].kcat_s_inv || 1.0), 1.0);
    const selKcat = (orthLib[cfg.orthologKey] && orthLib[cfg.orthologKey].kcat_s_inv) || bestKcat;
    const orthMassFactor = Math.min(4.0, bestKcat / Math.max(selKcat, 0.1));

    const basalProd = (primaryTarget === "ispS" ? 0.0025 : primaryTarget === "ldh_L" ? 0.0020 : 0.0025) * Math.pow(orthMassFactor, 0.35);
    const basalUp = upstreamTarget === "dxs" ? 0.0012 : upstreamTarget === "prk" ? 0.0040 : 0.022;
    const basalRbc = 0.022;
    const oeMass =
      Math.max(0, cfg.prodBoost - 1.0) * basalProd +
      Math.max(0, cfg.upstreamBoost - 1.0) * basalUp +
      (upstreamTarget !== "rbcLS" ? Math.max(0, cfg.rubiscoBoost - 1.0) * basalRbc : 0.0);
    const savings = (cfg.deletePha || cfg.deleteLdh) ? 0.0015 : 0.0;
    const fixedOeOverhead = Math.max(0.0, 0.88 * oeMass - savings);
    const burdenFrac = Math.min(2.0, fixedOeOverhead / Math.max(phys.p_met_g_per_gdw, 1e-6));
    const pEffFrac = Math.max(0.0, 1.0 - burdenFrac);

    // Anchor baseline kinetics to scenario's top1 / WT precomputed ecFBA screen
    const refTop = scenario.pareto_screen[0] || { mu_h: 0.025, q_p_mmol: 0.2, q_p_mg: 14 };
    const refWt =
      scenario.pareto_screen.find((r) => r.name === "S000_WT_Baseline") ||
      scenario.pareto_screen[scenario.pareto_screen.length - 1] ||
      refTop;
    const orthScale = Math.pow(selKcat / bestKcat, 0.55);

    const pull = cfg.pullWeight;
    const rbcBonus = 1.0 + 0.08 * (1.0 - Math.exp(-0.45 * Math.max(0, cfg.rubiscoBoost - 1.0)));
    const sinkBonus = (cfg.deletePha ? 1.05 : 1.0) * (cfg.deleteLdh ? 1.02 : 1.0);
    const pathwayGain =
      (1.0 - Math.exp(-0.55 * Math.max(0.05, cfg.prodBoost))) *
      (0.70 + 0.30 * (1.0 - Math.exp(-0.55 * Math.max(0.05, cfg.upstreamBoost)))) *
      rbcBonus *
      sinkBonus;
    const crowdPenalty = Math.max(0.0, Math.min(1.0, pEffFrac / 0.35));

    const maxQp = Math.max(refTop.q_p_mmol * 1.18, refWt.q_p_mmol * 2.5);
    const qPMmol = Math.max(0.0, maxQp * orthScale * pathwayGain * (0.40 + 1.0 * pull) * crowdPenalty);
    const qPMg = qPMmol * prod.mw_g_mol;

    const muBase = Math.max(refWt.mu_h, refTop.mu_h * 1.35, 0.028);
    const muH = Math.max(
      0.0,
      Math.min(phys.mu_max_lit_h, muBase * (1.16 - 0.90 * pull) * Math.min(1.0, pEffFrac / 0.28))
    );

    const cBio = muH * (scenario.organism.biomass_c_mmol_per_gdw || 41.88);
    const cProd = qPMmol * (prod.n_carbons || 5);
    const cYield = cProd / Math.max(cBio + cProd, 1e-6);
    const genStab = Math.max(0.05, Math.min(1.0, Math.exp(-1.15 * burdenFrac)));

    return {
      name: "Custom_Design",
      signature: sigParts.length ? sigParts.join(" + ") : "Unedited Host",
      mu_h: +muH.toFixed(5),
      q_p_mmol: +qPMmol.toFixed(5),
      q_p_mg: +qPMg.toFixed(3),
      c_yield: +cYield.toFixed(4),
      oe_burden: +burdenFrac.toFixed(4),
      gen_stab: +genStab.toFixed(4),
      glg_cap: +glgCap.toFixed(3),
      diel_viable: glgCap > 0.10,
      edits,
      pull_weight: pull,
      edit_cfg: cfg,
    };
  }

  /**
   * Strictly validate user genetic edits against the selected species genome,
   * cellular proteome ceiling, day/night glycogen survival, growth floor, and
   * species thermal envelope. Returns { ok: true, strain } or { ok: false, code, title, message, suggestion }
   * (and throws an Error when cfg.strictThrow is true).
   */
  function validateAndBuildStrainJS(scenario, cfgIn, reactor, physOverride) {
    const cfg = normalizeEditCfg(cfgIn);
    const spName = (scenario.organism && scenario.organism.name) || "Selected species";
    const modelId = (scenario.organism && scenario.organism.model_id) || "GEM";
    const phys = Object.assign({}, scenario.organism.physiology, physOverride || {});
    const feas = scenario.feasibility || {};
    const catalog = feas.gene_catalog || [];

    const fail = (code, title, message, suggestion) => {
      if (cfg.strictThrow) {
        const err = new Error(`[${code}] ${title}: ${message}`);
        err.code = code;
        err.title = title;
        err.suggestion = suggestion;
        throw err;
      }
      return { ok: false, code, title, message, suggestion, strain: null };
    };

    // 1. Species-level product feasibility
    if (feas.product_feasible === false || (feas.mdf_kj_mol !== undefined && feas.mdf_kj_mol <= 0)) {
      return fail(
        "PRODUCT_INFEASIBLE",
        "Product Pathway Infeasible in Species",
        `${spName} (${modelId}) cannot photoautotrophically synthesize ${scenario.product.name} from CO2.`,
        "Select a feasible cyanobacterial host species."
      );
    }

    // 2. Check genome existence for every requested endogenous gene edit
    const findGene = (target) => catalog.find((g) => g.target === target);
    const checkExists = (target, active) => {
      if (!active) return null;
      const entry = findGene(target);
      if (entry && !entry.exists_in_species && entry.category !== "heterologous") {
        return fail(
          "GENE_NOT_IN_SPECIES",
          `Gene "${target}" Does Not Exist in ${spName}`,
          `The requested edit on "${target}" (${entry.plain_name}) is impossible because ${modelId} lacks this gene/reaction pathway.`,
          `Disable the ${target} edit or switch to a species whose genome contains ${target}.`
        );
      }
      return null;
    };

    const gErr =
      checkExists("phaEC", cfg.deletePha) ||
      checkExists("ldh", cfg.deleteLdh) ||
      checkExists("dxs", cfg.upstreamBoost > 1.05) ||
      checkExists("rbcLS", cfg.rubiscoBoost > 1.05) ||
      checkExists("glgC", cfg.glgCap < 0.98);
    if (gErr) return gErr;

    // 3. Required heterologous catalyst & ortholog validity
    const orthLib = (scenario.product && scenario.product.ortholog_library) || {};
    if (!orthLib[cfg.orthologKey]) {
      return fail(
        "UNKNOWN_ORTHOLOG",
        "Unknown Enzyme Variant",
        `Selected enzyme variant "${cfg.orthologKey}" is not defined for ${scenario.product.name}.`,
        "Choose EgIspS, PaIspS, or PmIspS."
      );
    }
    if (cfg.prodBoost <= 0.0) {
      return fail(
        "NO_PRODUCT_ENZYME",
        "Isoprene Synthase Disabled",
        "Cyanobacteria do not natively encode ispS; setting ispS expression to 0 disables isoprene synthesis completely.",
        "Set ispS expression to at least 1.0x."
      );
    }

    // 4. Build exact strain kinetics & proteome burden
    const strain = buildCustomStrainJS(scenario, cfg, physOverride);

    // 5. Proteome budget ceiling (matches ecfba.py MAX_SAFE_OE_PROTEOME_FRAC = 0.65)
    if (strain.oe_burden >= 0.65) {
      return fail(
        "PROTEOME_OVERLOAD",
        "Edit Infeasible: Cellular Proteome Ceiling Exceeded",
        `Your overexpression edits consume ${(strain.oe_burden * 100).toFixed(1)}% of the cell's catalytic proteome budget (limit: 65%). Core photosystems, ATP synthase, and growth enzymes are crowded out.`,
        "Lower rbcLS, ispS, or dxs expression fold-change, or switch to the faster EgIspS donor variant."
      );
    }

    // 6. Diel night starvation lethality under Day/Night Solar mode
    if (reactor && reactor.light_mode !== "continuous" && cfg.glgCap <= 0.10) {
      return fail(
        "NIGHT_STARVATION",
        "Edit Infeasible: Lethal Overnight Starvation",
        `Setting glgC night glycogen reserve to ${Math.round(cfg.glgCap * 100)}% under Day/Night Solar operation causes complete respiration collapse during the 12-hour dark period.`,
        "Raise glgC night reserve above 15%, or switch Reactor Configuration to 24h Continuous LED."
      );
    }

    // 7. Species thermal survival envelope
    if (reactor && (reactor.t_day_c <= phys.t_min_c || reactor.t_day_c >= phys.t_max_c)) {
      return fail(
        "THERMAL_LETHAL",
        "Operating Temperature Lethal for Species",
        `Daytime temperature (${reactor.t_day_c} \u00b0C) is outside ${spName}'s viable range (${phys.t_min_c} \u00b0C to ${phys.t_max_c} \u00b0C), causing zero enzyme activity.`,
        `Set Daytime Temperature strictly between ${phys.t_min_c + 1} \u00b0C and ${phys.t_max_c - 1} \u00b0C, or select a thermophilic host.`
      );
    }

    // 8. Lethal growth arrest (cannot outpace basal cellular decay)
    if (strain.mu_h < 0.004) {
      return fail(
        "GROWTH_COLLAPSE",
        "Edit Infeasible: Lethal Growth Arrest",
        `Predicted maximum growth rate (${strain.mu_h.toFixed(4)} h\u207b\u00b9) falls below cellular decay/washout threshold (0.004 h\u207b\u00b9). The culture cannot sustain division.`,
        "Reduce Product Carbon Pull or lower synthetic enzyme overexpression."
      );
    }

    return { ok: true, strain };
  }

  /**
   * Compute Stage 1 pathway thermodynamics (in-cell dG') and cellular proteome
   * allocation strictly for the active genetic edits and operating temperature.
   */
  function computeEditedKineticsAndThermoJS(scenario, strain, editCfgIn, reactor) {
    const cfg = normalizeEditCfg(editCfgIn || (strain && strain.edit_cfg) || {});
    const phys = scenario.organism.physiology;
    const prod = scenario.product;
    const thermo = scenario.thermodynamics;
    const tDay = reactor ? reactor.t_day_c : phys.t_opt_c;
    const fT = Math.max(0.05, rossoThermalFactor(tDay, phys));
    const tRatio = (tDay + 273.15) / (32.0 + 273.15);

    const orthLib = prod.ortholog_library || {};
    const orth = orthLib[cfg.orthologKey] || { kcat_s_inv: 1.70 };
    const baseKcat = 1.70;
    const kcatRatio = baseKcat / Math.max(orth.kcat_s_inv, 0.05);

    // Edit-adjusted in-cell Gibbs free energy staircase at T_day
    const reactions = thermo.reactions.map((r) => {
      const std = r.dG0_prime_kJ_mol;
      const baseCell = r.dG_prime_MDF_kJ_mol;
      // Scale entropic RT*ln(Q) difference with operating temperature T_day
      const rtTerm = (baseCell - std) * tRatio;
      // Metabolic pull from active genetic edits shifts local mass-action ratio Q
      let editShift = 0.0;
      let edited = false;
      let editNote = "Unmodified native step";

      if (r.rxn_id === "DXPS") {
        if (cfg.upstreamBoost > 1.05) {
          editShift = -1.6 * Math.log(cfg.upstreamBoost);
          edited = true;
          editNote = `Edited: dxs ${cfg.upstreamBoost.toFixed(1)}x`;
        }
      } else if (r.rxn_id === "ISPS") {
        editShift = -2.4 * Math.log(Math.max(1.0, cfg.prodBoost)) - 3.2 * (cfg.pullWeight - 0.35) + 1.4 * Math.log(kcatRatio);
        edited = true;
        editNote = `Edited: ${cfg.orthologKey} ${cfg.prodBoost.toFixed(1)}x`;
      } else if (cfg.upstreamBoost > 1.05 || cfg.prodBoost > 1.05) {
        // Mild downstream pull across intermediate MEP steps
        editShift = -0.35 * Math.log(Math.max(1.0, cfg.prodBoost * 0.5 + cfg.upstreamBoost * 0.5));
      }

      const dGCell = +(std + rtTerm + editShift).toFixed(2);
      return Object.assign({}, r, {
        dG_active_kJ_mol: dGCell,
        edited,
        editNote,
      });
    });

    // Compute active pathway MDF (minimum -dG' across all steps)
    let mdfActive = 999.0;
    let pinchRxn = thermo.bottleneck_rxn;
    for (const r of reactions) {
      const df = -r.dG_active_kJ_mol;
      if (df < mdfActive) {
        mdfActive = df;
        pinchRxn = r.rxn_id;
      }
    }

    // Active edited enzyme proteome allocation (%) and effective catalytic capacity
    const qP = Math.max(0.01, strain ? strain.q_p_mmol : 0.15);
    const muH = Math.max(0.004, strain ? strain.mu_h : 0.02);
    const cFixFlux = qP * (prod.n_carbons || 5) + muH * (scenario.organism.biomass_c_mmol_per_gdw || 41.88);
    const pMet = Math.max(0.15, phys.p_met_g_per_gdw || 0.35);

    const enzymes = scenario.enzyme_table.map((e) => {
      let kcat = e.kcat_s;
      let foldExpr = 1.0;
      let edited = false;
      let editTag = "";
      let activeFlux = qP; // MEP pathway carries 1:1 product flux (mmol/gDW/h)
      let extraOePct = 0.0;

      if (e.rxn_id === "ISPS") {
        kcat = orth.kcat_s_inv;
        foldExpr = cfg.prodBoost;
        edited = true;
        editTag = `${cfg.orthologKey} ${cfg.prodBoost.toFixed(1)}x`;
        extraOePct = ((Math.max(0, cfg.prodBoost - 1.0) * 0.0025 * Math.pow(kcatRatio, 0.35)) / pMet) * 100.0;
      } else if (e.rxn_id === "DXPS") {
        foldExpr = cfg.upstreamBoost;
        edited = cfg.upstreamBoost > 1.05;
        if (edited) editTag = `dxs ${cfg.upstreamBoost.toFixed(1)}x`;
        extraOePct = ((Math.max(0, cfg.upstreamBoost - 1.0) * 0.0012) / pMet) * 100.0;
      } else if (e.rxn_id === "RBPC" || e.rxn_id === "RBPCcx") {
        foldExpr = cfg.rubiscoBoost;
        activeFlux = cFixFlux;
        edited = cfg.rubiscoBoost > 1.05;
        if (edited) editTag = `rbcLS ${cfg.rubiscoBoost.toFixed(1)}x`;
        extraOePct = ((Math.max(0, cfg.rubiscoBoost - 1.0) * 0.022) / pMet) * 100.0;
      } else if (e.rxn_id === "PRUK") {
        activeFlux = cFixFlux;
      }

      const unitCostPct = (e.rxn_id === "ISPS" ? e.pct_pmet_per_mmol_h * kcatRatio : e.pct_pmet_per_mmol_h) / fT;
      const allocatedPct = +(unitCostPct * activeFlux + extraOePct).toFixed(2);
      const effSpeed = +(kcat * foldExpr * fT).toFixed(2);

      return Object.assign({}, e, {
        kcat_s: +kcat.toFixed(2),
        fold_expr: +foldExpr.toFixed(1),
        edited,
        edit_tag: editTag,
        unit_cost_pct: +unitCostPct.toFixed(2),
        allocated_pct_pmet: allocatedPct,
        eff_speed_s: effSpeed,
      });
    });

    return {
      mdf_kj_mol: +mdfActive.toFixed(2),
      bottleneck_rxn: pinchRxn,
      reactions,
      enzymes,
      oe_burden_pct: +((strain ? strain.oe_burden : 0) * 100.0).toFixed(1),
      thermal_factor: +fT.toFixed(3),
    };
  }

  /**
   * Compute a 2D Chemical Engineering Operating Envelope contour grid.
   *
   * Supports two 2D regime maps:
   * - "L_vvm": Light path depth L (2..18 cm) vs. Sparging rate (0.05..0.80 vvm),
   *   returning sustained yield, peak % LEL, peak dissolved O2, photic fraction,
   *   and the highest-yield safe operating point (LEL <= 25%).
   * - "cycle_bleed": Campaign cycle length (7..35 d) vs. Bleed fraction (0..60%),
   *   returning sustained yield, end vitality, and the optimal operating point.
   */
  function computeOperatingEnvelopeJS(scenario, strain, baseReactor, baseCampaign, mode) {
    const phys = scenario.organism.physiology;
    const isLelRelevant = !!scenario.product.lel_vol_pct;

    if (mode === "cycle_bleed") {
      const xVals = [7, 10, 14, 17, 21, 25, 28, 32, 35];
      const yVals = [0, 10, 20, 30, 40, 50, 60];
      const zYield = [];
      const zVitality = [];
      let best = { x: 21, y: 35, yieldVal: -1, vitality: 1 };

      for (let j = 0; j < yVals.length; j++) {
        const rowY = [];
        const rowV = [];
        const bleedFrac = yVals[j] / 100.0;
        for (let i = 0; i < xVals.length; i++) {
          const camp = Object.assign({}, baseCampaign, {
            cycle_days: xVals[i],
            bleed_fraction: bleedFrac,
          });
          const sim = simulateCampaignJS(scenario, strain, baseReactor, camp, 2.0);
          const yv = sim.kpis.sustained_areal_prod_g_m2_d;
          const vit = sim.kpis.final_vitality;
          rowY.push(+yv.toFixed(2));
          rowV.push(+vit.toFixed(3));
          if (yv > best.yieldVal) {
            best = { x: xVals[i], y: yVals[j], yieldVal: +yv.toFixed(2), vitality: +vit.toFixed(3) };
          }
        }
        zYield.push(rowY);
        zVitality.push(rowV);
      }
      return { mode: "cycle_bleed", xVals, yVals, zYield, zVitality, optPoint: best };
    }

    // Default: "L_vvm" (Light path L cm vs. Sparging rate vvm)
    const xVals = [2, 3.5, 5, 7, 9, 11, 14, 17, 20];
    const yVals = [0.05, 0.12, 0.20, 0.30, 0.42, 0.56, 0.72, 0.90];
    const zYield = [];
    const zLel = [];
    const zO2 = [];
    const zPhotic = [];
    let best = { x: 5.0, y: 0.25, yieldVal: -1, lel: 0, o2: 0 };

    for (let j = 0; j < yVals.length; j++) {
      const rowY = [];
      const rowL = [];
      const rowO = [];
      const rowP = [];
      const vvm = yVals[j];
      // Scale kLa smoothly with sparging rate (power law ~ vvm^0.75) around base reactor
      const klaScale = Math.pow(Math.max(vvm, 0.02) / Math.max(baseReactor.sparge_vvm, 0.05), 0.72);
      const klaEff = Math.max(6.0, Math.min(140.0, baseReactor.kla_o2_h * klaScale));

      for (let i = 0; i < xVals.length; i++) {
        const lM = xVals[i] / 100.0;
        const rct = Object.assign({}, baseReactor, {
          optical_path_m: lM,
          sparge_vvm: vvm,
          kla_o2_h: klaEff,
        });
        const sim = simulateCampaignJS(scenario, strain, rct, baseCampaign, 2.0);
        const yv = sim.kpis.sustained_areal_prod_g_m2_d;
        const lel = sim.kpis.max_lel_pct;
        const tr = sim.trajectory;
        let maxO2 = 0;
        let sumX = 0;
        for (let k = 0; k < tr.C_o2_mM.length; k++) {
          if (tr.C_o2_mM[k] > maxO2) maxO2 = tr.C_o2_mM[k];
          sumX += tr.X_tot_g_L[k];
        }
        const meanX = sumX / Math.max(tr.X_tot_g_L.length, 1);
        const iMax = Math.max(rct.i_max_umol, 20);
        const zPhoticM = Math.log(iMax / 15.0) / Math.max(phys.k_a_m2_per_g * 1000.0 * Math.max(meanX, 0.05), 1e-6);
        const photicPct = Math.min(100.0, Math.max(0.0, (zPhoticM / lM) * 100.0));

        rowY.push(+yv.toFixed(2));
        rowL.push(+lel.toFixed(2));
        rowO.push(+maxO2.toFixed(3));
        rowP.push(+photicPct.toFixed(1));

        const safe = !isLelRelevant || lel <= 25.0;
        if (safe && yv > best.yieldVal) {
          best = { x: xVals[i], y: vvm, yieldVal: +yv.toFixed(2), lel: +lel.toFixed(1), o2: +maxO2.toFixed(2) };
        }
      }
      zYield.push(rowY);
      zLel.push(rowL);
      zO2.push(rowO);
      zPhotic.push(rowP);
    }

    return { mode: "L_vvm", xVals, yVals, zYield, zLel, zO2, zPhotic, optPoint: best };
  }

  /**
   * Automatically find the best feasible genetic strategy + safe reactor operating
   * point (L, vvm, cycle_days) for the current species, product, and lighting mode.
   */
  function findGlobalOptimumJS(scenario, baseReactor, baseCampaign) {
    const isDiel = baseReactor.light_mode !== "continuous";
    const pool = scenario.pareto_screen.filter((r) => (!isDiel || r.diel_viable));
    const topCandidates = pool.slice(0, 6);
    if (!topCandidates.length) topCandidates.push(scenario.pareto_screen[0]);

    let bestStrain = topCandidates[0];
    let bestBaseYield = -1;
    for (const cand of topCandidates) {
      const sim = simulateCampaignJS(scenario, cand, baseReactor, baseCampaign, 2.0);
      if (sim.kpis.sustained_areal_prod_g_m2_d > bestBaseYield) {
        bestBaseYield = sim.kpis.sustained_areal_prod_g_m2_d;
        bestStrain = cand;
      }
    }

    // Optimize (L, vvm) subject to LEL <= 25%
    const envLV = computeOperatingEnvelopeJS(scenario, bestStrain, baseReactor, baseCampaign, "L_vvm");
    const optReactor = Object.assign({}, baseReactor, {
      optical_path_m: envLV.optPoint.x / 100.0,
      sparge_vvm: envLV.optPoint.y,
    });
    // Optimize cycle length at the optimal (L, vvm)
    const envCB = computeOperatingEnvelopeJS(scenario, bestStrain, optReactor, baseCampaign, "cycle_bleed");

    return {
      bestStrain,
      bestL_cm: envLV.optPoint.x,
      bestVvm: envLV.optPoint.y,
      bestCycleDays: envCB.optPoint.x,
      bestBleedPct: envCB.optPoint.y,
      bestYield: envCB.optPoint.yieldVal,
    };
  }

  /**
   * Compute temperature sweep for Rosso enzyme thermal kinetics and van 't Hoff
   * Henry gas-stripping volatility across the active host's survival span.
   */
  function computeThermalAndHenrySweepJS(scenario, reactor) {
    const phys = scenario.organism.physiology;
    const prod = scenario.product;
    const temps = [];
    const thermalPct = [];
    const henryVals = [];
    const strippingPct = [];
    const vvm = Math.max(0.05, reactor.sparge_vvm || 0.25);
    const tStart = Math.max(12, Math.floor(phys.t_min_c));
    const tEnd = Math.min(60, Math.ceil(phys.t_max_c + 2));

    for (let t = tStart; t <= tEnd; t += 1) {
      const fT = rossoThermalFactor(t, phys);
      const hT = henryConstant(prod.henry_25c, prod.henry_dh_r, t);
      const tK = t + 273.15;
      // Dimensionless gas-liquid partition factor S = (H / (R*T)) * (Q_gas / V_L * tau_mix)
      const kPart = (hT / (R_BAR_L_MOL_K * tK)) * (vvm * 0.45);
      const stripFrac = prod.phase === "volatile_gas" ? (kPart / (1.0 + kPart)) * 100.0 : 0.0;
      temps.push(t);
      thermalPct.push(+(fT * 100.0).toFixed(1));
      henryVals.push(+hT.toFixed(1));
      strippingPct.push(+stripFrac.toFixed(1));
    }
    return { temps, thermalPct, henryVals, strippingPct };
  }

  /**
   * Automatically detect standard microbial growth phases (Lag, Exponential,
   * Light-Limited Deceleration, Stationary/Aging or Semi-Continuous Bleed)
   * from a bioreactor trajectory for textbook Shuler & Kargi phase shading.
   */
  function detectGrowthPhasesJS(simResult, campaign) {
    const tr = simResult.trajectory;
    const tD = tr.time_d;
    const xArr = tr.X_tot_g_L;
    const muArr = tr.mu_h;
    const vitArr = tr.vitality;
    const n = tD.length;
    if (n < 4) return [];

    const tEnd = tD[n - 1];
    // Find peak specific growth rate during early growth
    let maxMu = 0;
    for (let i = 0; i < n; i++) {
      if (muArr[i] > maxMu) maxMu = muArr[i];
    }

    // 1. Lag end: first time biomass exceeds 1.18 * initial or 12h elapsed
    const x0 = xArr[0] || 0.15;
    let tLagEnd = Math.min(0.6, tEnd * 0.12);
    for (let i = 0; i < n; i++) {
      if (xArr[i] >= x0 * 1.18 && tD[i] >= 0.25) {
        tLagEnd = Math.min(tD[i], 1.5);
        break;
      }
    }

    // 2. Exponential end: time when rolling daytime mu drops below 55% of maxMu
    //    or first bleed event occurs
    let firstBleedT = null;
    for (let i = 0; i < n; i++) {
      if (tr.bleed_event[i] > 0) {
        firstBleedT = tD[i];
        break;
      }
    }

    let tExpEnd = Math.min(tLagEnd + 3.5, tEnd * 0.45);
    let peakSeen = false;
    for (let i = 0; i < n; i++) {
      if (tD[i] <= tLagEnd) continue;
      if (muArr[i] >= 0.75 * maxMu) peakSeen = true;
      if (peakSeen && tr.I0_umol[i] > 100 && muArr[i] < 0.50 * maxMu && xArr[i] > x0 * 3.0) {
        tExpEnd = tD[i];
        break;
      }
    }
    if (firstBleedT !== null) {
      tExpEnd = Math.min(tExpEnd, firstBleedT);
    }
    tExpEnd = Math.max(tLagEnd + 0.5, Math.min(tExpEnd, tEnd));

    const phases = [
      { id: "lag", label: "Lag", x0: 0, x1: +tLagEnd.toFixed(2), color: "rgba(148, 163, 184, 0.10)" },
      { id: "exp", label: "Exponential", x0: +tLagEnd.toFixed(2), x1: +tExpEnd.toFixed(2), color: "rgba(37, 99, 235, 0.08)" },
    ];

    if (campaign.mode === "semi_continuous" && firstBleedT !== null && firstBleedT < tEnd - 0.5) {
      if (firstBleedT > tExpEnd + 0.3) {
        phases.push({
          id: "decel",
          label: "Light-Limited",
          x0: +tExpEnd.toFixed(2),
          x1: +firstBleedT.toFixed(2),
          color: "rgba(217, 119, 6, 0.08)",
        });
      }
      phases.push({
        id: "bleed",
        label: "Semi-Continuous (Bleed & Feed)",
        x0: +(Math.max(tExpEnd, firstBleedT)).toFixed(2),
        x1: +tEnd.toFixed(2),
        color: "rgba(16, 185, 129, 0.08)",
      });
    } else {
      // Batch mode: Light-Limited Deceleration -> Stationary / Aging Decline
      let tStatStart = tEnd * 0.75;
      for (let i = 0; i < n; i++) {
        if (tD[i] > tExpEnd + 0.5 && (vitArr[i] < 0.80 || (i > 4 && xArr[i] <= xArr[i - 4] * 1.01 && tD[i] > tExpEnd + 2.0))) {
          tStatStart = tD[i];
          break;
        }
      }
      tStatStart = Math.max(tExpEnd + 0.5, Math.min(tStatStart, tEnd));
      if (tStatStart > tExpEnd + 0.2) {
        phases.push({
          id: "decel",
          label: "Light-Limited",
          x0: +tExpEnd.toFixed(2),
          x1: +tStatStart.toFixed(2),
          color: "rgba(217, 119, 6, 0.08)",
        });
      }
      if (tEnd > tStatStart + 0.2) {
        phases.push({
          id: "stat",
          label: "Stationary / Aging",
          x0: +tStatStart.toFixed(2),
          x1: +tEnd.toFixed(2),
          color: "rgba(220, 38, 38, 0.07)",
        });
      }
    }
    return phases;
  }

  /**
   * Compute realistic physical reactor dimensions [cm] for a given volume [L],
   * geometry ("flat_panel" or "tubular"), and optical path / tube diameter L [m].
   */
  function computeReactorDimensionsJS(reactor) {
    const vL = Math.max(1.0, reactor.volume_l || 10.0);
    const vM3 = vL * 1e-3;
    const L_m = Math.max(0.015, reactor.optical_path_m || 0.022);
    const L_cm = +(L_m * 100.0).toFixed(2);
    const geom = reactor.geometry || "flat_panel";

    if (geom === "tubular") {
      const maxSingleLoopL = 50.0;
      const nModules = Math.max(1, Math.ceil(vL / maxSingleLoopL));
      const vModM3 = vM3 / nModules;
      const areaCross = Math.PI * Math.pow(L_m * 0.5, 2);
      const lengthM = vModM3 / Math.max(areaCross, 1e-6);
      return {
        geometry: "tubular",
        nModules,
        moduleVolL: +(vL / nModules).toFixed(1),
        totalVolL: vL,
        D_cm: L_cm,
        L_cm: L_cm,
        length_m: +lengthM.toFixed(2),
        width_cm: +(lengthM * 100.0).toFixed(1),
        height_cm: L_cm,
        illumArea_m2: +((vM3 / L_m)).toFixed(2),
        summaryText:
          nModules > 1
            ? `${nModules} coils x ${lengthM.toFixed(1)} m long, ${L_cm.toFixed(1)} cm ID`
            : `1 coil, ${lengthM.toFixed(1)} m long, ${L_cm.toFixed(1)} cm ID`,
      };
    }

    // Flat-Panel PBR: single bench/mini-pilot panel up to 50 L, parallel panels above
    const maxModuleL = 50.0;
    const nModules = Math.max(1, Math.ceil(vL / maxModuleL));
    const vModM3 = vM3 / nModules;
    const areaMod = vModM3 / L_m;
    const H_m = Math.min(1.65, Math.max(0.28, Math.sqrt(areaMod * 1.25)));
    const W_m = areaMod / H_m;
    return {
      geometry: "flat_panel",
      nModules,
      moduleVolL: +(vL / nModules).toFixed(1),
      totalVolL: vL,
      L_cm: L_cm,
      width_cm: +(W_m * 100.0).toFixed(1),
      height_cm: +(H_m * 100.0).toFixed(1),
      illumArea_m2: +((vM3 / L_m)).toFixed(2),
      summaryText:
        nModules > 1
          ? `${nModules} panels x ${(W_m * 100).toFixed(0)} x ${(H_m * 100).toFixed(0)} x ${L_cm.toFixed(1)} cm`
          : `${(W_m * 100).toFixed(0)} cm W x ${(H_m * 100).toFixed(0)} cm H x ${L_cm.toFixed(1)} cm D`,
    };
  }

  /**
   * Solve the Scaled Reactor 2D Cross-Section AND 3D Volumetric Point-Coordinate
   * transport fields for both Flat-Panel and Tubular Photobioreactors.
   *
   * Every physical reactor coordinate carries coupled values for:
   * - conv_pct: Local CO2-to-product conversion (%)
   * - rP: Local volumetric productivity (mg / L / h)
   * - I: Local Beer-Lambert light irradiance (umol / m^2 / s)
   * - cO2: Dissolved O2 concentration (mM)
   * - pH: Broth pH from carbonate equilibrium
   * - dG: Local thermodynamic driving force (-Delta G_eff, kJ / mol)
   * - kin_pct: Combined local kinetic activity (% of V_max)
   */
  function solveScaledReactorCoordinatesJS(scenario, strain, reactor, simResult, opts) {
    const cfg = opts || {};
    const nz = cfg.nz || 36;
    const ny = cfg.ny || 28;
    const phys = scenario.organism.physiology;
    const prod = scenario.product;
    const dims = computeReactorDimensionsJS(reactor);
    const isTubular = dims.geometry === "tubular";

    const L_m = Math.max(0.02, reactor.optical_path_m);
    const L_cm = dims.L_cm;
    // Primary vertical/axial physical span [m]
    const H_m = isTubular ? Math.max(0.5, dims.length_m) : Math.max(0.32, dims.height_cm / 100.0);
    const W_cm = dims.width_cm;
    const H_cm = isTubular ? dims.length_m * 100.0 : dims.height_cm;
    const dz = L_m / (nz - 1);
    const dy = H_m / (ny - 1);

    const z_cm = [];
    const y_axis = []; // Height [cm] for flat-panel, Axial Length [m] for tubular
    for (let i = 0; i < nz; i++) z_cm.push(+((i * L_cm) / (nz - 1)).toFixed(2));
    for (let j = 0; j < ny; j++) {
      y_axis.push(isTubular ? +((j * H_m) / (ny - 1)).toFixed(2) : +((j * H_cm) / (ny - 1)).toFixed(1));
    }

    // Evaluate incident light & temperature at requested hourOfDay (default peak noon)
    const hr = cfg.hourOfDay !== undefined ? cfg.hourOfDay : 7.0;
    const env = diurnalEnv(hr, reactor);
    const I0 = Math.max(0.0, env.i0);
    const tempC = env.tempC;
    const fT = rossoThermalFactor(tempC, phys);

    // Sample biomass & vitality at selected campaign day (default mid-campaign)
    const tr = simResult.trajectory;
    const nPts = tr.X_tot_g_L.length;
    let sampleIdx = Math.min(nPts - 1, Math.floor(nPts * 0.45));
    if (cfg.dayIndex !== undefined && nPts > 1) {
      const targetD = cfg.dayIndex;
      let bestDist = 1e9;
      for (let k = 0; k < nPts; k++) {
        const d = Math.abs(tr.time_d[k] - targetD);
        if (d < bestDist) {
          bestDist = d;
          sampleIdx = k;
        }
      }
    }
    const X_s = Math.max(0.15, tr.X_struct_g_L[sampleIdx] || 0.8);
    const X_tot = Math.max(0.18, tr.X_tot_g_L[sampleIdx] || 1.0);
    const vitality = Math.max(0.05, tr.vitality[sampleIdx] || 0.9);
    const genStab = Math.max(0.05, tr.gen_stability[sampleIdx] || 0.95);

    // 1. Flow field & gas holdup
    const U_scale = isTubular
      ? 0.25 + 0.35 * Math.pow(Math.max(reactor.sparge_vvm, 0.05), 0.5)
      : 0.04 + 0.18 * Math.pow(Math.max(reactor.sparge_vvm, 0.02), 0.65);
    const A1 = U_scale * L_m * 0.14;
    const A2 = U_scale * L_m * 0.24;

    const uz = Array.from({ length: ny }, () => new Float64Array(nz));
    const uy = Array.from({ length: ny }, () => new Float64Array(nz));
    const epsG = Array.from({ length: ny }, () => new Float64Array(nz));

    for (let j = 0; j < ny; j++) {
      const yn = j / (ny - 1);
      const sy = Math.sin(Math.PI * yn);
      const cy = Math.cos(Math.PI * yn);
      for (let i = 0; i < nz; i++) {
        const zn = i / (nz - 1);
        if (isTubular) {
          // Plug-like laminar/turbulent parabolic axial flow along tube length y
          const rNorm = Math.abs(zn - 0.5) * 2.0; // 0 at center, 1 at wall
          uz[j][i] = 0.0;
          uy[j][i] = U_scale * (1.0 - 0.65 * rNorm * rNorm);
          // Gas bubbles concentrate slightly near upper wall / inlet degasser
          epsG[j][i] = 0.025 * Math.pow(reactor.sparge_vvm / 0.15, 0.6) * (1.0 - 0.65 * yn);
        } else {
          const sz1 = Math.sin(Math.PI * zn);
          const cz1 = Math.cos(Math.PI * zn);
          const sz2 = Math.sin(2.0 * Math.PI * zn);
          const cz2 = Math.cos(2.0 * Math.PI * zn);
          uz[j][i] = (Math.PI / H_m) * cy * (A1 * sz1 + A2 * sz2);
          uy[j][i] = -(Math.PI / L_m) * sy * (A1 * cz1 + 2.0 * A2 * cz2);
          const plumeWidth = 0.18 + 0.22 * yn;
          const dist2 = Math.pow((zn - 0.50) / plumeWidth, 2);
          epsG[j][i] = Math.min(0.25, 0.14 * Math.pow(reactor.sparge_vvm / 0.25, 0.7) * Math.exp(-dist2) * (0.55 + 0.45 * yn));
        }
      }
    }

    // 2. Beer-Lambert irradiance I(z, y) with diffuse rear glass scatter (~14%) so small
    //    transparent bench panels distribute active conversion smoothly across the bulk
    const I_grid = Array.from({ length: ny }, () => new Float64Array(nz));
    const kEff = phys.k_a_m2_per_g * 1000.0 * X_tot;
    for (let j = 0; j < ny; j++) {
      const yn = j / (ny - 1);
      const topBoost = isTubular ? 1.0 : 1.0 + 0.06 * Math.pow(yn, 3);
      const tauFwd = new Float64Array(nz);
      let acc = 0.0;
      for (let i = 0; i < nz; i++) {
        if (i > 0) acc += kEff * (1.0 + 1.15 * epsG[j][i]) * dz;
        tauFwd[i] = acc;
      }
      const tauTot = tauFwd[nz - 1];
      const rearDiffuse = isTubular ? 0.10 : 0.16;
      for (let i = 0; i < nz; i++) {
        const tauBack = Math.max(0.0, tauTot - tauFwd[i]);
        I_grid[j][i] = I0 * topBoost * (Math.exp(-tauFwd[i]) + rearDiffuse * Math.exp(-tauBack));
      }
    }

    // 3. Coupled Advection-Diffusion-Reaction for O2, CO2, Conversion, pH, Kinetics & Thermo
    const hO2 = henryConstant(770.0, 1700.0, tempC);
    const hCO2 = henryConstant(29.4, 2400.0, tempC);
    const cO2_star = ((reactor.y_o2_in * reactor.pressure_bar) / hO2) * 1000.0;
    const cCO2_star = ((reactor.y_co2_in * reactor.pressure_bar) / hCO2) * 1000.0;

    const cO2 = Array.from({ length: ny }, () => new Float64Array(nz).fill(cO2_star));
    const cCO2 = Array.from({ length: ny }, () => new Float64Array(nz).fill(cCO2_star));
    const rP = Array.from({ length: ny }, () => new Float64Array(nz));
    const kin_grid = Array.from({ length: ny }, () => new Float64Array(nz));
    const conv_grid = Array.from({ length: ny }, () => new Float64Array(nz));
    const pH_grid = Array.from({ length: ny }, () => new Float64Array(nz));
    const dG_grid = Array.from({ length: ny }, () => new Float64Array(nz));

    const D_turb = (0.8e-5 + 2.4e-5 * Math.sqrt(Math.max(reactor.sparge_vvm, 0.05))) * (L_m / 0.05);
    const klaBase_s = reactor.kla_o2_h / 3600.0;
    const iOpt = phys.i_opt_umol;
    const betaPI = Math.max(0.32, phys.beta_photoinhib || 0.32);
    const qpCap_mg = Math.max(0.0, strain.q_p_mg !== undefined ? strain.q_p_mg : 5.0) * vitality * fT * genStab;
    const muCap_h = Math.max(0.0, strain.mu_h !== undefined ? strain.mu_h : 0.02) * vitality * fT;
    const prodO2Stoich = 7.0;
    const prodCO2Stoich = prod.n_carbons || 5.0;
    const mwProd = prod.mw_g_mol || 68.117;
    const baseMdf = (scenario.thermodynamics && scenario.thermodynamics.mdf_kj_mol) || 14.71;
    const RT_kj = 8.314462618e-3 * (tempC + 273.15);
    // Vertical/axial gas-phase depletion factor scales inversely with sparge rate
    const gasDeplStrength = Math.min(0.55, 0.14 / Math.max(reactor.sparge_vvm, 0.08));

    // 40 Gauss-Seidel iterations with coupled axial gas depletion and photoinhibition
    for (let iter = 0; iter < 40; iter++) {
      for (let j = 1; j < ny - 1; j++) {
        const yn = j / (ny - 1);
        // Rising bubbles become progressively CO2-depleted and O2-enriched along height/length
        const cCO2_star_y = cCO2_star * (1.0 - gasDeplStrength * Math.pow(yn, 0.85));
        const cO2_star_y = cO2_star * (1.0 + 0.65 * gasDeplStrength * Math.pow(yn, 0.90));
        for (let i = 0; i < nz; i++) {
          const iL = Math.max(0, i - 1);
          const iR = Math.min(nz - 1, i + 1);
          const u = uz[j][i];
          const v = uy[j][i];

          const I_loc = I_grid[j][i];
          let fI = 0.0;
          if (I_loc >= 15.0) {
            const sat = I_loc / (I_loc + iOpt * 0.24);
            const ex = Math.max(0.0, I_loc / iOpt - 1.0);
            fI = sat / (1.0 + betaPI * ex * ex);
          }

          const o2Loc = Math.max(0.01, cO2[j][i]);
          const co2Loc = Math.max(0.005, cCO2[j][i]);
          const fCO2 = co2Loc / (co2Loc + 0.065);
          const fO2_inhib = 1.0 / (1.0 + 0.30 * Math.pow(Math.max(0.0, o2Loc / Math.max(cO2_star, 0.1) - 1.0), 1.35));
          const act = fI * fCO2 * fO2_inhib;

          const rProd_mM_s = ((qpCap_mg / mwProd) * X_s * act) / 3600.0;
          const rBioC_mM_s = (muCap_h * 41.88 * X_s * act) / 3600.0;
          const rO2_gen = prodO2Stoich * rProd_mM_s + 1.08 * rBioC_mM_s - (I_loc < 15.0 ? 0.00022 * X_s : 0.0);
          const rCO2_cons = prodCO2Stoich * rProd_mM_s + 1.0 * rBioC_mM_s;

          const klaLoc = isTubular
            ? klaBase_s * 0.10
            : klaBase_s * (0.30 + 4.8 * epsG[j][i]);

          const aE = D_turb / (dz * dz) + Math.max(0.0, -u) / dz;
          const aW = D_turb / (dz * dz) + Math.max(0.0, u) / dz;
          const aN = D_turb / (dy * dy) + Math.max(0.0, -v) / dy;
          const aS = D_turb / (dy * dy) + Math.max(0.0, v) / dy;

          const denomO2 = aE + aW + aN + aS + klaLoc;
          cO2[j][i] = Math.max(
            0.02,
            (aE * cO2[j][iR] + aW * cO2[j][iL] + aN * cO2[j + 1][i] + aS * cO2[j - 1][i] + klaLoc * cO2_star_y + rO2_gen) / denomO2
          );

          const klaC = 0.85 * klaLoc;
          const denomC = aE + aW + aN + aS + klaC;
          cCO2[j][i] = Math.max(
            0.005,
            (aE * cCO2[j][iR] + aW * cCO2[j][iL] + aN * cCO2[j + 1][i] + aS * cCO2[j - 1][i] + klaC * cCO2_star_y - rCO2_cons) / denomC
          );

          if (iter === 39) {
            rP[j][i] = qpCap_mg * X_s * act;
            kin_grid[j][i] = act * fT * 100.0;
          }
        }
      }

      // Boundary conditions
      for (let i = 0; i < nz; i++) {
        if (isTubular) {
          cO2[0][i] = cO2_star;
          cCO2[0][i] = cCO2_star;
          cO2[ny - 1][i] = cO2[ny - 2][i];
          cCO2[ny - 1][i] = cCO2[ny - 2][i];
        } else {
          const cCO2_top = cCO2_star * (1.0 - gasDeplStrength);
          const cO2_top = cO2_star * (1.0 + 0.65 * gasDeplStrength);
          cO2[ny - 1][i] = 0.45 * cO2[ny - 2][i] + 0.55 * cO2_top;
          cCO2[ny - 1][i] = 0.55 * cCO2[ny - 2][i] + 0.45 * cCO2_top;
          const spargeBoost = Math.exp(-Math.pow((i / (nz - 1) - 0.5) / 0.24, 2));
          cO2[0][i] = (1.0 - 0.6 * spargeBoost) * cO2[1][i] + 0.6 * spargeBoost * cO2_star;
          cCO2[0][i] = (1.0 - 0.75 * spargeBoost) * cCO2[1][i] + 0.75 * spargeBoost * cCO2_star;
        }
      }
    }

    // Derived local engineering metrics: Conversion (%), pH, and Thermodynamic Driving Force (-dG)
    const cYieldProd = Math.max(0.02, Math.min(0.90, strain.c_yield !== undefined ? strain.c_yield : 0.45));
    let sumConv = 0, sumRP = 0, maxO2 = 0, photicCount = 0;

    for (let j = 0; j < ny; j++) {
      const yn = j / (ny - 1);
      for (let i = 0; i < nz; i++) {
        if (j === 0) {
          rP[j][i] = rP[1][i];
          kin_grid[j][i] = kin_grid[1][i];
        }
        if (j === ny - 1) {
          rP[j][i] = rP[ny - 2][i];
          kin_grid[j][i] = kin_grid[ny - 2][i];
        }

        const co2Ratio = Math.max(0.06, cCO2[j][i] / Math.max(cCO2_star, 0.05));
        pH_grid[j][i] = Math.max(6.4, Math.min(9.6, reactor.ph_setpoint - 0.72 * Math.log10(co2Ratio)));

        // Local cumulative CO2 conversion (%): couples active photosynthetic fixation with axial carbon drawdown
        const drawdownFrac = Math.max(0.0, Math.min(0.95, 1.0 - co2Ratio));
        const activeFixPct = (kin_grid[j][i] / 100.0) * cYieldProd * 100.0;
        const axialAccum = isTubular ? 22.0 * yn * (I_grid[j][i] >= 15.0 ? 1.0 : 0.35) : 14.0 * yn * (I_grid[j][i] >= 15.0 ? 1.0 : 0.25);
        const localConv = Math.max(0.0, Math.min(98.0, 0.78 * activeFixPct + 0.48 * drawdownFrac * 100.0 + axialAccum));
        conv_grid[j][i] = localConv;

        // Local thermodynamic driving force (-Delta G_eff [kJ/mol])
        const o2Stress = Math.max(0.0, cO2[j][i] / Math.max(cO2_star, 0.1) - 1.0);
        const lightDrive = I_grid[j][i] >= 15.0 ? 0.55 + 0.45 * (kin_grid[j][i] / 100.0) : 0.22;
        const dG_eff = Math.max(
          0.8,
          baseMdf * lightDrive + 1.8 * RT_kj * Math.log(co2Ratio) - 1.45 * o2Stress
        );
        dG_grid[j][i] = dG_eff;

        sumConv += localConv;
        sumRP += rP[j][i];
        if (cO2[j][i] > maxO2) maxO2 = cO2[j][i];
        if (I_grid[j][i] >= 15.0) photicCount++;
      }
    }

    // 4. Build actual 3D physical reactor point-coordinate lattice (for 3D scatter & CSV export)
    const points3D = [];
    if (isTubular) {
      // 3D cylindrical tube points along axial length x [m] and circular cross-section (r_z, r_y) [cm]
      const nAx = 18;
      const nRad = 4;
      const nAng = 10;
      const R_cm = L_cm * 0.5;
      for (let ja = 0; ja < nAx; ja++) {
        const jIdx = Math.round((ja * (ny - 1)) / (nAx - 1));
        const x_m = y_axis[jIdx];
        for (let ir = 0; ir < nRad; ir++) {
          const rFrac = (ir + 0.35) / nRad;
          const r_cm = rFrac * R_cm;
          const nTheta = ir === 0 ? 4 : nAng;
          for (let it = 0; it < nTheta; it++) {
            const theta = (2.0 * Math.PI * it) / nTheta;
            const y_cm_local = r_cm * Math.sin(theta); // vertical in tube cross-section
            const z_cm_local = R_cm - r_cm * Math.cos(theta); // depth from sunlit front wall [0..D]
            const iIdx = Math.max(0, Math.min(nz - 1, Math.round((z_cm_local / L_cm) * (nz - 1))));
            points3D.push({
              x: +x_m.toFixed(2),
              y: +(y_cm_local + R_cm).toFixed(2),
              z: +z_cm_local.toFixed(2),
              conv: +conv_grid[jIdx][iIdx].toFixed(1),
              rP: +rP[jIdx][iIdx].toFixed(2),
              I: +I_grid[jIdx][iIdx].toFixed(1),
              cO2: +cO2[jIdx][iIdx].toFixed(3),
              pH: +pH_grid[jIdx][iIdx].toFixed(2),
              dG: +dG_grid[jIdx][iIdx].toFixed(2),
              kin: +kin_grid[jIdx][iIdx].toFixed(1),
            });
          }
        }
      }
    } else {
      // 3D Flat-Panel rectangular lattice: Width x [cm], Optical Depth z [cm], Height y [cm]
      const nx3 = 10;
      const nz3 = 10;
      const ny3 = 12;
      for (let ix = 0; ix < nx3; ix++) {
        const xn = ix / (nx3 - 1);
        const x_cm = +(xn * W_cm).toFixed(1);
        // Subtle side-wall edge attenuation / wall mixing damping (<6% near lateral edges)
        const wallMod = 0.94 + 0.06 * Math.sin(Math.PI * xn);
        for (let iy = 0; iy < ny3; iy++) {
          const jIdx = Math.round((iy * (ny - 1)) / (ny3 - 1));
          const y_cm = y_axis[jIdx];
          for (let iz = 0; iz < nz3; iz++) {
            const iIdx = Math.round((iz * (nz - 1)) / (nz3 - 1));
            const zc = z_cm[iIdx];
            points3D.push({
              x: x_cm,
              y: y_cm,
              z: zc,
              conv: +(conv_grid[jIdx][iIdx] * wallMod).toFixed(1),
              rP: +(rP[jIdx][iIdx] * wallMod).toFixed(2),
              I: +I_grid[jIdx][iIdx].toFixed(1),
              cO2: +cO2[jIdx][iIdx].toFixed(3),
              pH: +pH_grid[jIdx][iIdx].toFixed(2),
              dG: +dG_grid[jIdx][iIdx].toFixed(2),
              kin: +(kin_grid[jIdx][iIdx] * wallMod).toFixed(1),
            });
          }
        }
      }
    }

    const to2D = (arr, dec) => arr.map((row) => Array.from(row, (v) => +v.toFixed(dec)));
    const totalCells = nz * ny;
    return {
      dims,
      isTubular,
      z_cm,
      y_axis,
      L_cm,
      H_m,
      W_cm,
      H_cm,
      I0: +I0.toFixed(1),
      tempC: +tempC.toFixed(1),
      X_tot: +X_tot.toFixed(2),
      iOpt,
      meanConvPct: +(sumConv / totalCells).toFixed(1),
      meanRP: +(sumRP / totalCells).toFixed(2),
      maxO2: +maxO2.toFixed(2),
      photicPct: +((photicCount / totalCells) * 100.0).toFixed(1),
      conv: to2D(conv_grid, 1),
      rP: to2D(rP, 2),
      I: to2D(I_grid, 1),
      cO2: to2D(cO2, 3),
      pH: to2D(pH_grid, 2),
      dG: to2D(dG_grid, 2),
      kin: to2D(kin_grid, 1),
      uz: to2D(uz, 5),
      uy: to2D(uy, 5),
      points3D,
    };
  }

  /**
   * Backward-compatible wrapper around solveScaledReactorCoordinatesJS.
   */
  function solve2DReactorFieldJS(scenario, strain, reactor, simResult, hourOfDay, nzIn, nyIn) {
    return solveScaledReactorCoordinatesJS(scenario, strain, reactor, simResult, {
      hourOfDay,
      nz: nzIn,
      ny: nyIn,
    });
  }

  global.CyanoPBREngine = {
    simulateCampaignJS,
    computeLightDepthFieldJS,
    sweepCycleHorizonJS,
    buildCustomStrainJS,
    validateAndBuildStrainJS,
    computeEditedKineticsAndThermoJS,
    computeOperatingEnvelopeJS,
    findGlobalOptimumJS,
    computeThermalAndHenrySweepJS,
    detectGrowthPhasesJS,
    computeReactorDimensionsJS,
    solveScaledReactorCoordinatesJS,
    solve2DReactorFieldJS,
  };
})(window);
