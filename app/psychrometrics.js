/**
 * Psychrometric & Biophysical Calculations for TRPM8 Osmolarity / Cold Study (v2.6).
 * Includes:
 *  1. August-Roche-Magnus saturation vapor pressure & Stull (2011) wet-bulb temperature
 *     solving the winter indoor-heating RH inversion trap.
 *  2. Appendix A Barometric Psychrometrics (Nishi & Gagge, 1977), Dew-Point Condensation
 *     & 24x Liquid-Bridge Insulation Collapse (Havenith et al., 2008), Uphill/Downhill
 *     Exertional Perfusion Hysteresis (Gagge et al., 1986; Minetti et al., 2002), and the
 *     zero-free-parameter TRPM8 Neuro-Effective Temperature (T_eff,M8).
 */

const P0_KPA = 101.325;
const T0_K = 288.15;
const LAPSE_K_PER_M = 0.0065;
const HYPSO_EXP = 5.25588;
const MW_WATER = 0.018015;
const AW_SG0 = 0.9946;
const S_SC_INTACT = 0.998;
const S_T_MV_PER_C = 5.0;
const S_OSM_MV_PER_MOSM = -0.72;
const ALPHA_EQ_C_PER_MOSM = Math.abs(S_OSM_MV_PER_MOSM) / S_T_MV_PER_C; // 0.144 C/mOsm
const LR0_K_PER_KPA = 16.5;
const HC0_COEFF = 8.6;
const HR_RAD = 4.7;
const R_BL_DRY = 0.048;
const BETA_WET_BRIDGE = 6.5;

export function saturationVaporPressureKPa(tempC) {
  return 0.61094 * Math.exp((17.625 * tempC) / (tempC + 243.04));
}

export function dewPointFromTRH(tempC, rhPct) {
  const rh = Math.max(1, Math.min(100, rhPct));
  const gamma = Math.log(rh / 100) + (17.625 * tempC) / (tempC + 243.04);
  return (243.04 * gamma) / (17.625 - gamma);
}

export function wetBulbTempC(tempC, rhPct) {
  const rh = Math.max(1, Math.min(100, rhPct));
  return (
    tempC * Math.atan(0.151977 * Math.sqrt(rh + 8.313659)) +
    Math.atan(tempC + rh) -
    Math.atan(rh - 1.676331) +
    0.00391838 * Math.pow(rh, 1.5) * Math.atan(0.023101 * rh) -
    4.686035
  );
}

export function pressureKPaFromElevationM(elevM) {
  return P0_KPA * Math.pow(Math.max(0.2, 1 - (LAPSE_K_PER_M * elevM) / T0_K), HYPSO_EXP);
}

export function elevationMFromPressureKPa(pbKPa) {
  if (!Number.isFinite(pbKPa) || pbKPa <= 15) return 0;
  return Math.round(((1 - Math.pow(pbKPa / P0_KPA, 1 / HYPSO_EXP)) * T0_K) / LAPSE_K_PER_M);
}

export function steadmanApparentTempC(tempC, rhPct, windMs) {
  const rh = Math.max(1, Math.min(100, rhPct));
  const paHPa = (rh / 100) * saturationVaporPressureKPa(tempC) * 10.0;
  return tempC + 0.33 * paHPa - 0.7 * Math.max(0, windMs) - 4.0;
}

export function nwsWindChillC(tempC, windMs) {
  const vKmh = Math.max(0, windMs) * 3.6;
  if (tempC > 10.0 || vKmh < 4.8) return null;
  const v16 = Math.pow(vKmh, 0.16);
  return 13.12 + 0.6215 * tempC - 11.37 * v16 + 0.3965 * tempC * v16;
}

/**
 * Self-consistent coupled barometric-condensation skin boundary solver (Appendix A, Eqs. A1-A3).
 */
export function solveBoundaryLayerM8({
  taC,
  rhPct,
  windMs = 0.5,
  locMs = 0.0,
  pbKPa = P0_KPA,
  metW = 200.0,
  wCondExt = 0.0,
  sweatFilm = 0.06,
  sSc = S_SC_INTACT,
  qRadWm2 = 0.0,
}) {
  const rh = Math.max(1, Math.min(100, rhPct));
  const pb = Number.isFinite(pbKPa) && pbKPa > 30 ? pbKPa : P0_KPA;
  const uRel = Math.max(0.2, Math.hypot(Math.max(0, windMs), Math.max(0, locMs)));

  const hc = HC0_COEFF * Math.pow(uRel, 0.55) * Math.pow(pb / P0_KPA, 0.55);
  const lr = LR0_K_PER_KPA * (P0_KPA / pb);
  const he = lr * hc;

  const paKPa = (rh / 100) * saturationVaporPressureKPa(taC);
  const tdp = dewPointFromTRH(taC, rh);
  const dvRatio = Math.pow((taC + 273.15) / T0_K, 1.81) * (P0_KPA / pb);

  const tCore = 36.85 + 0.0008 * Math.max(0, metW - 150);
  const coldTone = 1 / (1 + Math.exp(-(taC - 15.0) / 4.0));
  const exertVasod = Math.pow(Math.max(0, (metW - 450) / 450), 1.45);
  const hBlood = 5.6 + 6.4 * coldTone + 34.0 * Math.min(1.35, exertVasod);

  function residual(ts) {
    const tFab = taC + 0.32 * (ts - taC);
    const condAuto = rh > 88 ? 1 / (1 + Math.exp((tFab - tdp) / 0.55)) : 0;
    const wCond = Math.min(1, Math.max(wCondExt, condAuto));
    const rClEff = R_BL_DRY / (1 + BETA_WET_BRIDGE * wCond);
    const hExtWet = (hc + HR_RAD) * (1 + 1.35 * wCond);
    const uSens = 1 / (1 / hExtWet + rClEff);

    const rEvapCl = (R_BL_DRY / (LR0_K_PER_KPA * 0.48)) * (pb / P0_KPA) * (1 - 0.35 * wCond);
    const heEff = 1 / (1 / he + rEvapCl);
    const wEvap = Math.min(1, Math.max(0.06, sweatFilm));
    const dpV = saturationVaporPressureKPa(ts) - paKPa;
    const qEvap = (dpV >= 0 ? wEvap : 0.45) * heEff * dpV;
    const qSens = uSens * (ts - taC) - qRadWm2;
    const qPerf = hBlood * (tCore - ts);
    return qPerf - qSens - qEvap;
  }

  // Bisection root-finding over [-15, 41] C (converges to <1e-5 C in 24 iterations)
  let lo = -15.0;
  let hi = 41.0;
  for (let i = 0; i < 28; i++) {
    const mid = 0.5 * (lo + hi);
    if (residual(mid) > 0) lo = mid;
    else hi = mid;
  }
  const tskin = 0.5 * (lo + hi);
  const tFab = taC + 0.32 * (tskin - taC);
  const condAuto = rh > 88 ? 1 / (1 + Math.exp((tFab - tdp) / 0.55)) : 0;
  const wCond = Math.min(1, Math.max(wCondExt, condAuto));

  const rEvapCl = (R_BL_DRY / (LR0_K_PER_KPA * 0.48)) * (pb / P0_KPA) * (1 - 0.35 * wCond);
  const heEff = 1 / (1 / he + rEvapCl);
  const wEvap = Math.min(1, Math.max(0.06, sweatFilm));
  const dpV = saturationVaporPressureKPa(tskin) - paKPa;
  const jEvapWm2 = (dpV >= 0 ? wEvap : 0.45) * heEff * dpV;

  const heRef = LR0_K_PER_KPA * HC0_COEFF * Math.pow(0.5, 0.55);
  const etaBl = (1.32 * he) / (he + 0.32 * heRef);

  const awAir = Math.max(0.01, Math.min(1.0, rh / 100));
  const deltaAwDry = Math.max(0, AW_SG0 - awAir);
  const osmTransSc = (((1 - sSc) * etaBl * deltaAwDry) / (MW_WATER * AW_SG0)) * 1000.0;

  const vpdAir = Math.max(0, saturationVaporPressureKPa(taC) - paKPa);
  let osmSweat = 0;
  if (sweatFilm > 0.12 && jEvapWm2 > 20) {
    osmSweat = Math.min(18.0, 0.065 * Math.max(0, jEvapWm2 - 20) * (vpdAir / (vpdAir + 0.5)));
  }

  const deltaOsmSg = (1 - wCond) * (osmTransSc + osmSweat);
  const deltaTWetLtmr = 3.2 * Math.pow(wCond, 1.2);
  const tskinEqM8 = tskin - ALPHA_EQ_C_PER_MOSM * deltaOsmSg - deltaTWetLtmr;

  return {
    tskinC: tskin,
    wCond,
    dvRatio,
    lewisKPerKPa: lr,
    jEvapWm2,
    deltaOsmSg,
    tskinEqM8C: tskinEqM8,
    tdpC: tdp,
    vpdKPa: vpdAir,
  };
}

// Precompute monotonic ASHRAE/UTCI 50%-RH calm sea-level reference curve once on module load
const REF_TA = [];
const REF_TS_EQ = [];
for (let t = -35.0; t <= 42.001; t += 0.25) {
  REF_TA.push(t);
  REF_TS_EQ.push(
    solveBoundaryLayerM8({
      taC: t,
      rhPct: 50.0,
      windMs: 0.5,
      locMs: 0.0,
      pbKPa: P0_KPA,
      metW: 200.0,
      wCondExt: 0.0,
      sweatFilm: 0.06,
      sSc: S_SC_INTACT,
    }).tskinEqM8C
  );
}

function interpTeffM8(tskinEqC) {
  if (tskinEqC <= REF_TS_EQ[0]) return REF_TA[0];
  const n = REF_TS_EQ.length;
  if (tskinEqC >= REF_TS_EQ[n - 1]) return REF_TA[n - 1];
  let lo = 0;
  let hi = n - 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (REF_TS_EQ[mid] <= tskinEqC) lo = mid;
    else hi = mid;
  }
  const frac = (tskinEqC - REF_TS_EQ[lo]) / (REF_TS_EQ[hi] - REF_TS_EQ[lo] || 1e-9);
  return REF_TA[lo] + frac * (REF_TA[hi] - REF_TA[lo]);
}

/**
 * Compute zero-free-parameter TRPM8 Neuro-Effective Temperature (T_eff,M8) and
 * 2D Osmotic-vs.-Conductive Cold Partition alongside Steadman AT and NWS Wind Chill.
 */
export function computeNeuroEffectiveTemp({
  localTempC,
  localRhPct,
  windKmh = 1.8,
  pressureHpa = 1013.25,
  activityMode = "resting", // "resting" | "walking" | "climb" | "descent" | "active"
  wetMode = "no",           // "no" | "sweat" | "rain"
  sSc = S_SC_INTACT,
  qRadWm2 = 0.0,
}) {
  const pbKPa = Number.isFinite(pressureHpa) && pressureHpa > 300 ? pressureHpa * 0.1 : P0_KPA;
  const windMs = Number.isFinite(windKmh) ? Math.max(0.15, windKmh / 3.6) : 0.5;

  let metW = 140;
  let locMs = 0.0;
  let baseSweat = 0.06;
  if (activityMode === "walking") {
    metW = 250;
    locMs = 1.3;
    baseSweat = 0.08;
  } else if (activityMode === "climb" || activityMode === "active") {
    metW = 815;
    locMs = 1.8;
    baseSweat = 0.35;
  } else if (activityMode === "ridge") {
    metW = 680;
    locMs = 2.8;
    baseSweat = 0.36;
  } else if (activityMode === "descent") {
    metW = 400;
    locMs = 3.4;
    baseSweat = 0.44;
  }

  let wCondExt = 0.0;
  let sweatFilm = baseSweat;
  if (wetMode === "sweat") {
    sweatFilm = Math.max(sweatFilm, 0.42);
    wCondExt = localRhPct >= 88 ? 0.55 : 0.15;
  } else if (wetMode === "rain") {
    sweatFilm = Math.max(sweatFilm, 0.45);
    wCondExt = 0.88;
  }

  const sol = solveBoundaryLayerM8({
    taC: localTempC,
    rhPct: localRhPct,
    windMs,
    locMs,
    pbKPa,
    metW,
    wCondExt,
    sweatFilm,
    sSc,
    qRadWm2,
  });

  const teffM8C = interpTeffM8(sol.tskinEqM8C);
  const steadmanAtC = steadmanApparentTempC(localTempC, localRhPct, windMs);
  const windChillC = nwsWindChillC(localTempC, windMs);

  const thermCoolMv = S_T_MV_PER_C * Math.max(0, 33.0 - sol.tskinC);
  const osmCoolMv = Math.abs(S_OSM_MV_PER_MOSM) * sol.deltaOsmSg;
  const denom = thermCoolMv + osmCoolMv;
  const phiOsmPct = denom > 1.0 ? (100 * osmCoolMv) / denom : 0;

  let qualiaLabel = "Neutral / Exertional Warmth";
  if (sol.tskinEqM8C < 23.0) {
    if (sol.wCond >= 0.45) {
      qualiaLabel = "Clammy Conductive Wet-Cold (24× Liquid Bridge)";
    } else if (phiOsmPct >= 35) {
      qualiaLabel = "Crisp Evaporative-Osmotic Cold";
    } else {
      qualiaLabel = "Convective Cold Bursting";
    }
  }

  return {
    teffM8C: round1(teffM8C),
    steadmanAtC: round1(steadmanAtC),
    teffMinusAtC: round1(teffM8C - steadmanAtC),
    windChillC: windChillC !== null ? round1(windChillC) : null,
    tskinC: round2(sol.tskinC),
    deltaOsmSg: round1(sol.deltaOsmSg),
    phiOsmPct: round1(phiOsmPct),
    wCond: round2(sol.wCond),
    dvRatio: round2(sol.dvRatio),
    pbKPa: round2(pbKPa),
    estElevM: elevationMFromPressureKPa(pbKPa),
    qualiaLabel,
  };
}

export function computeLocalPsychrometrics({
  outdoorTempC,
  outdoorRhPct,
  outdoorDewPointC = null,
  isIndoors = false,
  indoorTempC = 21.0,
  hasHumidifier = false,
  skinTempC = 33.0,
  windKmh = 1.8,
  pressureHpa = 1013.25,
  activityMode = "resting",
  wetMode = "no",
  qRadWm2 = 0.0,
}) {
  const tdOut =
    outdoorDewPointC !== null && Number.isFinite(outdoorDewPointC)
      ? outdoorDewPointC
      : dewPointFromTRH(outdoorTempC, outdoorRhPct);

  const eaOut = saturationVaporPressureKPa(tdOut);
  const esOut = saturationVaporPressureKPa(outdoorTempC);
  const vpdOut = Math.max(0, esOut - eaOut);

  let localTempC = outdoorTempC;
  let localEaKPa = eaOut;

  if (isIndoors) {
    localTempC = Number.isFinite(indoorTempC) ? indoorTempC : 21.0;
    const esIn = saturationVaporPressureKPa(localTempC);
    localEaKPa = Math.min(eaOut, esIn * 0.65);
    if (hasHumidifier) {
      localEaKPa = Math.max(localEaKPa, esIn * 0.42);
    }
  }

  const esLocal = saturationVaporPressureKPa(localTempC);
  const localRhPct = Math.max(1, Math.min(100, (localEaKPa / esLocal) * 100));
  const localVpdKPa = Math.max(0, esLocal - localEaKPa);

  const esSkin = saturationVaporPressureKPa(skinTempC);
  const surfaceVpdKPa = Math.max(0, esSkin - localEaKPa);

  const localWetBulbC = wetBulbTempC(localTempC, localRhPct);
  const evapCoolingPotentialC = Math.max(0, localTempC - localWetBulbC);

  const effWindKmh = isIndoors ? 0.9 : windKmh;
  const neuro = computeNeuroEffectiveTemp({
    localTempC,
    localRhPct,
    windKmh: effWindKmh,
    pressureHpa,
    activityMode,
    wetMode,
    qRadWm2,
  });

  return {
    outdoorTempC: round2(outdoorTempC),
    outdoorRhPct: round1(outdoorRhPct),
    outdoorDewPointC: round2(tdOut),
    outdoorVpdKPa: round3(vpdOut),
    localTempC: round2(localTempC),
    localRhPct: round1(localRhPct),
    localVaporPressureKPa: round3(localEaKPa),
    localVpdKPa: round3(localVpdKPa),
    surfaceVpdKPa: round3(surfaceVpdKPa),
    localWetBulbC: round2(localWetBulbC),
    evapCoolingPotentialC: round2(evapCoolingPotentialC),
    ...neuro,
  };
}

export function describeDryingStress(vpdKPa) {
  if (vpdKPa < 0.5) return { label: "Humid / Low Drying", level: "low" };
  if (vpdKPa < 1.2) return { label: "Moderate Drying", level: "moderate" };
  if (vpdKPa < 2.0) return { label: "Dry Air (High TEWL)", level: "high" };
  return { label: "Very Dry / Hyperosmotic Stress", level: "extreme" };
}

function round1(x) {
  return Math.round(x * 10) / 10;
}
function round2(x) {
  return Math.round(x * 100) / 100;
}
function round3(x) {
  return Math.round(x * 1000) / 1000;
}
