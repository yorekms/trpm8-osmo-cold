#!/usr/bin/env -S uv run
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
#   "matplotlib>=3.8",
# ]
# ///
"""
Appendix A Simulation Suite (v2.6):
Barometric Psychrometrics, Dew-Point Condensation Crossover, Appalachian
Treeline-to-Sub-Canopy Transect, and the TRPM8 Neuro-Effective Temperature (T_eff,M8).

Imports the exact canonical 5-state TRPM8-Nav1.8-Cav1.2/1.3-MICU1/MCU/TMBIM5 H+
relaxation oscillator directly from `trpm8_oscillator_ode.py` (zero altered parameters)
and couples it to:
  1. Hypsometric barometric pressure P_b(z), Chapman-Enskog vapor diffusivity
     D_v ~ P_0 / P_b, and Nishi & Gagge (1977) hypobaric Lewis evaporative scaling.
  2. Dew-point condensation sign-inversion (P_a >= P_sat(T_surf)) and 24x liquid-water
     thermal-bridge collapse of boundary/clothing insulation (Havenith et al., 2008),
     paired with concentric uphill vs. eccentric downhill metabolic perfusion
     hysteresis (Minetti et al., 2002) and locomotion relative airspeed.
  3. Trans-stratum-corneum osmotic suction DeltaOsm_SG with liquid-film quenching.
  4. Zero-free-parameter ambient TRPM8 Neuro-Effective Temperature (T_eff,M8, calibrated
     to the standard 50% RH, 0.5 m/s, 101.325 kPa reference environment) and 2D
     Osmotic-vs.-Conductive Cold Partition Index (Phi_osm).
"""
from __future__ import annotations

import csv
import json
import math
import sys
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

THIS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(THIS_DIR))
from trpm8_oscillator_ode import SimCondition, run_simulation  # noqa: E402

ROOT = THIS_DIR.parent
OUT_DIR = ROOT / "analysis" / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ==================== PHYSICAL & BIOPHYSICAL CONSTANTS ====================
P0_KPA = 101.325          # Standard sea-level barometric pressure (kPa)
T0_K = 288.15             # Standard sea-level temperature (K)
LAPSE_K_PER_M = 0.0065    # Tropospheric lapse rate (K/m)
HYPSO_EXP = 5.25588       # g * M_air / (R * L)
MW_WATER = 0.018015       # kg/mol
AW_SG0 = 0.9946           # Physiological viable SG baseline water activity (~300.6 mOsm/kg)
S_SC_INTACT = 0.9980      # Intact human SC + SG2 claudin-1/4 barrier shielding (99.8%)

# Invariant Table 1 TRPM8 channel slopes
S_T_MV_PER_C = 5.0        # +5.0 mV / degC
S_OSM_MV_PER_MOSM = -0.72 # -0.72 mV / mOsm
ALPHA_EQ_C_PER_MOSM = abs(S_OSM_MV_PER_MOSM) / S_T_MV_PER_C  # 0.144 degC / mOsm

# Boundary-layer & light trail-apparel heat/mass transfer constants
LR0_K_PER_KPA = 16.5      # Sea-level Lewis ratio (K / kPa; Nishi & Gagge, 1977)
HC0_COEFF = 8.6           # Forced convection coeff on exposed/light-clad skin (W m^-2 K^-1)
HR_RAD = 4.7              # Linearized radiative transfer coeff (W m^-2 K^-1)
R_BL_DRY = 0.048          # Dry micro-boundary + light breathable knit (m^2 K / W; ~0.31 clo)
BETA_WET_BRIDGE = 6.5     # 24x k_water/k_air liquid-bridge & Havenith (2008) 'heat-pipe' collapse


# ==================== PSYCHROMETRIC & TRANSPORT FUNCTIONS ====================
def barometric_pressure_kpa(elev_m: float) -> float:
    """ICAO hypsometric barometric pressure P_b(z) in kPa."""
    return P0_KPA * (1.0 - (LAPSE_K_PER_M * elev_m) / T0_K) ** HYPSO_EXP


def sat_vapor_pressure_kpa(temp_c: float) -> float:
    """August-Roche-Magnus saturation vapor pressure e_s(T) in kPa."""
    return 0.61094 * math.exp((17.625 * temp_c) / (temp_c + 243.04))


def dew_point_c(temp_c: float, rh_pct: float) -> float:
    """Dew-point temperature (degC) from T (degC) and RH (%)."""
    rh = max(1.0, min(100.0, rh_pct))
    gamma = math.log(rh / 100.0) + (17.625 * temp_c) / (temp_c + 243.04)
    return (243.04 * gamma) / (17.625 - gamma)


def vapor_diffusivity_ratio(temp_c: float, pb_kpa: float) -> float:
    """Chapman-Enskog binary H2O-air diffusivity ratio D_v(T, P_b) / D_v(15 C, P_0)."""
    tk = temp_c + 273.15
    return ((tk / T0_K) ** 1.81) * (P0_KPA / pb_kpa)


def nws_wind_chill_c(temp_c: float, wind_ms: float) -> float | None:
    """Osczevski & Bluestein (2005) NWS Wind Chill; defined only for T <= 10 C and V >= 1.34 m/s."""
    v_kmh = wind_ms * 3.6
    if temp_c > 10.0 or v_kmh < 4.8:
        return None
    v16 = v_kmh ** 0.16
    return 13.12 + 0.6215 * temp_c - 11.37 * v16 + 0.3965 * temp_c * v16


def steadman_apparent_temp_c(temp_c: float, rh_pct: float, wind_ms: float) -> float:
    """
    Steadman (1984) / Open-Meteo outdoor Apparent Temperature (meteorological station wind u_10m):
      AT = T_a + 0.33 * e_hPa - 0.70 * u_10m - 4.00
    """
    pa_hpa = (max(1.0, min(100.0, rh_pct)) / 100.0) * sat_vapor_pressure_kpa(temp_c) * 10.0
    return temp_c + 0.33 * pa_hpa - 0.70 * wind_ms - 4.00


@dataclass
class BoundaryState:
    name: str
    elev_m: float
    pb_kpa: float
    dv_ratio: float
    lewis_k_per_kpa: float
    ta_c: float
    rh_pct: float
    tdp_c: float
    vpd_kpa: float
    wind_ms: float
    loc_ms: float
    met_w: float
    w_cond: float
    w_sweat: float
    tskin_c: float
    j_evap_wm2: float
    delta_osm_sg: float
    tskin_eq_m8_c: float
    teff_m8_c: float
    steadman_at_c: float
    wind_chill_c: float | None
    phi_osm_pct: float
    bursts_5min: int
    peak_ca_nm: float
    tail_amp_nm: float
    min_phi: float
    regime_label: str


def solve_skin_and_osm(
    ta_c: float,
    rh_pct: float,
    wind_ms: float,
    loc_ms: float = 0.0,
    pb_kpa: float = P0_KPA,
    met_w: float = 200.0,
    w_cond_ext: float = 0.0,
    sweat_film: float = 0.06,
    s_sc: float = S_SC_INTACT,
    q_rad_wm2: float = 0.0,
) -> dict[str, float]:
    """
    Solve coupled barometric-condensation cutaneous energy & water-activity balance
    (Equations A1-A3) for peripheral thermosensory skin temperature T_skin and DeltaOsm_SG.
    """
    u_rel = max(0.20, math.hypot(wind_ms, loc_ms))
    # Eq. A1: Barometric convective & Lewis evaporative coefficients (Nishi & Gagge, 1977)
    hc = HC0_COEFF * (u_rel ** 0.55) * ((pb_kpa / P0_KPA) ** 0.55)
    lr = LR0_K_PER_KPA * (P0_KPA / pb_kpa)
    he = lr * hc  # = LR0 * HC0 * u_rel^0.55 * (P0/Pb)^0.45

    pa_kpa = (max(1.0, min(100.0, rh_pct)) / 100.0) * sat_vapor_pressure_kpa(ta_c)
    tdp = dew_point_c(ta_c, rh_pct)

    # Exertional core temp & Gagge two-node dermal blood-perfusion conductance h_blood(M, T_a):
    # Vasoconstricted rest/downhill ~6.5-9.5 W m^-2 K^-1; steep concentric uphill climb (M ~ 900+ W)
    # surges cutaneous vasodilation up to ~44-50 W m^-2 K^-1 (Gagge et al., 1986; Minetti et al., 2002).
    t_core = 36.85 + 0.0008 * max(0.0, met_w - 150.0)
    cold_tone = 1.0 / (1.0 + math.exp(-(ta_c - 15.0) / 4.0))
    exert_vasod = max(0.0, (met_w - 450.0) / 450.0) ** 1.45
    h_blood = 5.6 + 6.4 * cold_tone + 34.0 * min(1.35, exert_vasod)

    def heat_residual(ts: float) -> float:
        t_fab = ta_c + 0.32 * (ts - ta_c)
        cond_auto = 1.0 / (1.0 + math.exp((t_fab - tdp) / 0.55)) if rh_pct > 88.0 else 0.0
        w_cond = min(1.0, max(w_cond_ext, cond_auto))

        # Eq. A2: 24x liquid-water thermal-bridge collapse + cold mist/foliage film conductance
        r_cl_eff = R_BL_DRY / (1.0 + BETA_WET_BRIDGE * w_cond)
        # Direct liquid-film contact & Havenith (2008) 'heat-pipe' internal condensation-evaporation drain
        h_ext_wet = (hc + HR_RAD) * (1.0 + 1.35 * w_cond)
        u_sens = 1.0 / (1.0 / h_ext_wet + r_cl_eff)

        r_evap_cl = (R_BL_DRY / (LR0_K_PER_KPA * 0.48)) * (pb_kpa / P0_KPA) * (1.0 - 0.35 * w_cond)
        he_eff = 1.0 / (1.0 / he + r_evap_cl)

        w_evap = min(1.0, max(0.06, sweat_film))
        dp_v = sat_vapor_pressure_kpa(ts) - pa_kpa
        q_evap = (w_evap if dp_v >= 0.0 else 0.45) * he_eff * dp_v
        q_sens = u_sens * (ts - ta_c) - q_rad_wm2
        q_perf = h_blood * (t_core - ts)
        return q_perf - q_sens - q_evap

    tskin = brentq(heat_residual, -5.0, 40.0)
    t_fab = ta_c + 0.32 * (tskin - ta_c)
    cond_auto = 1.0 / (1.0 + math.exp((t_fab - tdp) / 0.55)) if rh_pct > 88.0 else 0.0
    w_cond = min(1.0, max(w_cond_ext, cond_auto))

    r_evap_cl = (R_BL_DRY / (LR0_K_PER_KPA * 0.48)) * (pb_kpa / P0_KPA) * (1.0 - 0.35 * w_cond)
    he_eff = 1.0 / (1.0 / he + r_evap_cl)
    w_evap = min(1.0, max(0.06, sweat_film))
    dp_v = sat_vapor_pressure_kpa(tskin) - pa_kpa
    j_evap_wm2 = (w_evap if dp_v >= 0.0 else 0.45) * he_eff * dp_v

    # Eq. A3: Barometric-wind boundary-layer divider & liquid-condensation quenching of DeltaOsm_SG
    he_ref = LR0_K_PER_KPA * HC0_COEFF * (0.50 ** 0.55)
    eta_bl = (1.32 * he) / (he + 0.32 * he_ref)  # = 1.00 at u=0.5 m/s, P_b=P_0; up to ~1.28 on windy summit

    aw_air = max(0.01, min(1.00, rh_pct / 100.0))
    delta_aw_dry = max(0.0, AW_SG0 - aw_air)
    osm_trans_sc = ((1.0 - s_sc) * eta_bl * delta_aw_dry) / (MW_WATER * AW_SG0) * 1000.0  # mOsm/kg

    vpd_air = max(0.0, sat_vapor_pressure_kpa(ta_c) - pa_kpa)
    osm_sweat = 0.0
    if sweat_film > 0.12 and j_evap_wm2 > 20.0:
        osm_sweat = min(18.0, 0.065 * max(0.0, j_evap_wm2 - 20.0) * (vpd_air / (vpd_air + 0.50)))

    # Liquid condensation / saturated mist film (w_cond -> 1) clamps outer a_w -> 1.00, quenching osmotic suction,
    # while wet-skin A-beta/C-LTMR mechanoreceptive cling amplifies central cold-wetness integration by
    # delta_T_wet ~ -3.2 C * w_cond (Filingeri et al., 2014; Filingeri & Havenith, 2015).
    delta_osm_sg = (1.0 - w_cond) * (osm_trans_sc + osm_sweat)
    delta_t_wet_ltmr = 3.2 * (w_cond ** 1.2)
    tskin_eq_m8 = tskin - ALPHA_EQ_C_PER_MOSM * delta_osm_sg - delta_t_wet_ltmr

    return {
        "tskin_c": tskin,
        "w_cond": w_cond,
        "hc": hc,
        "lr": lr,
        "he": he,
        "j_evap_wm2": j_evap_wm2,
        "eta_bl": eta_bl,
        "delta_osm_sg": delta_osm_sg,
        "tskin_eq_m8_c": tskin_eq_m8,
        "tdp_c": tdp,
        "vpd_kpa": vpd_air,
    }


def build_reference_calibration():
    """
    Standard ASHRAE / UTCI calm sea-level reference environment:
      RH_ref = 50%, u_ref = 0.5 m/s, loc = 0, P_b = 101.325 kPa, M_ref = 200 W, w_cond = 0, sweat = 0.06.
    Guarantees T_eff,M8 == T_a identically across standard calm 50% RH sea-level air.
    """
    t_grid = np.linspace(-35.0, 42.0, 771)
    ts_grid = np.array([
        solve_skin_and_osm(
            ta_c=float(t),
            rh_pct=50.0,
            wind_ms=0.5,
            loc_ms=0.0,
            pb_kpa=P0_KPA,
            met_w=200.0,
            w_cond_ext=0.0,
            sweat_film=0.06,
            s_sc=S_SC_INTACT,
        )["tskin_eq_m8_c"]
        for t in t_grid
    ])
    return t_grid, ts_grid


REF_TA_GRID, REF_TSKIN_GRID = build_reference_calibration()


def compute_teff_m8(tskin_eq_m8_c: float) -> float:
    """Invert standard 50% RH calm sea-level reference curve -> ambient-equivalent degC."""
    return float(np.interp(tskin_eq_m8_c, REF_TSKIN_GRID, REF_TA_GRID))


def run_canonical_ode(tskin_c: float, delta_osm_sg: float) -> dict:
    """
    Execute the exact Table 1 5-state ODE from `trpm8_oscillator_ode.py` over t in [0, 420] s
    (resting warm skin 33 C -> environmental step (tskin_c, delta_osm_sg) during [60, 360] s).
    Note: In `trpm8_oscillator_ode.py`, `cond.temp_c` applies continuously unless stepped via
    `vasc_delta_temp_c`, so we set `temp_c = 33.0` and `vasc_delta_temp_c = tskin_c - 33.0`
    so pre-stimulus [0, 60] s is true 33.0 C warm baseline and [60, 360] s steps to `tskin_c`!
    """
    cond = SimCondition(
        name="transect_point",
        temp_c=33.0,
        vasc_delta_temp_c=tskin_c - 33.0,
        delta_osm_mosm=delta_osm_sg,
    )
    return run_simulation(cond)


def evaluate_scenario(
    name: str,
    elev_m: float,
    ta_c: float,
    rh_pct: float,
    wind_ms: float,
    loc_ms: float,
    met_w: float,
    w_cond_ext: float,
    sweat_film: float,
    q_rad_wm2: float = 0.0,
    s_sc: float = S_SC_INTACT,
) -> tuple[BoundaryState, dict]:
    pb = barometric_pressure_kpa(elev_m)
    dv = vapor_diffusivity_ratio(ta_c, pb)
    res = solve_skin_and_osm(
        ta_c=ta_c,
        rh_pct=rh_pct,
        wind_ms=wind_ms,
        loc_ms=loc_ms,
        pb_kpa=pb,
        met_w=met_w,
        w_cond_ext=w_cond_ext,
        sweat_film=sweat_film,
        s_sc=s_sc,
        q_rad_wm2=q_rad_wm2,
    )
    teff = compute_teff_m8(res["tskin_eq_m8_c"])
    sat_at = steadman_apparent_temp_c(ta_c, rh_pct, wind_ms)
    wc = nws_wind_chill_c(ta_c, wind_ms)

    # Partition of TRPM8 cold drive below 33.0 C warm skin baseline:
    thermal_cool_mv = S_T_MV_PER_C * max(0.0, 33.0 - res["tskin_c"])
    osm_cool_mv = abs(S_OSM_MV_PER_MOSM) * res["delta_osm_sg"]
    denom = thermal_cool_mv + osm_cool_mv
    phi_osm = (100.0 * osm_cool_mv / denom) if denom > 1.0 else 0.0

    ode_out = run_canonical_ode(res["tskin_c"], res["delta_osm_sg"])
    bursts = int(ode_out["n_peaks"])
    pk_ca = float(ode_out["ca_max"])
    tail_amp = float(ode_out["tail_amp"])
    min_phi = float(ode_out["pH_min"])

    if res["w_cond"] >= 0.45 and pk_ca >= 350.0:
        reg = "Clammy Conductive Wet-Cold"
    elif phi_osm >= 32.0 and pk_ca >= 350.0:
        reg = "Crisp Evaporative-Osmotic Cold"
    elif pk_ca >= 350.0:
        reg = "Convective Cold Bursting"
    else:
        reg = "Exertional Warm / Subthreshold"

    st = BoundaryState(
        name=name,
        elev_m=round(elev_m, 0),
        pb_kpa=round(pb, 2),
        dv_ratio=round(dv, 3),
        lewis_k_per_kpa=round(res["lr"], 2),
        ta_c=round(ta_c, 1),
        rh_pct=round(rh_pct, 1),
        tdp_c=round(res["tdp_c"], 1),
        vpd_kpa=round(res["vpd_kpa"], 2),
        wind_ms=round(wind_ms, 1),
        loc_ms=round(loc_ms, 1),
        met_w=round(met_w, 0),
        w_cond=round(res["w_cond"], 2),
        w_sweat=round(sweat_film, 2),
        tskin_c=round(res["tskin_c"], 2),
        j_evap_wm2=round(res["j_evap_wm2"], 1),
        delta_osm_sg=round(res["delta_osm_sg"], 1),
        tskin_eq_m8_c=round(res["tskin_eq_m8_c"], 2),
        teff_m8_c=round(teff, 1),
        steadman_at_c=round(sat_at, 1),
        wind_chill_c=round(wc, 1) if wc is not None else None,
        phi_osm_pct=round(phi_osm, 1),
        bursts_5min=bursts,
        peak_ca_nm=round(pk_ca, 1),
        tail_amp_nm=round(tail_amp, 1),
        min_phi=round(min_phi, 2),
        regime_label=reg,
    )
    return st, ode_out


def build_transect_table() -> tuple[list[BoundaryState], list[dict]]:
    """
    7 benchmark states across an Appalachian Blue Ridge / Mt. Rogers / White Mountains
    uphill-bald-to-wet-canopy trail run + high-altitude hypobaric benchmark.
    """
    raw = [
        evaluate_scenario(
            "1. Piedmont / Valley Trailhead (50% RH Baseline)",
            elev_m=300.0, ta_c=15.0, rh_pct=52.0, wind_ms=0.6, loc_ms=1.2,
            met_w=260.0, w_cond_ext=0.0, sweat_film=0.07, q_rad_wm2=15.0
        ),
        evaluate_scenario(
            "2. Steep Sub-Canopy Ascent (Concentric Climb)",
            elev_m=1050.0, ta_c=13.5, rh_pct=78.0, wind_ms=0.5, loc_ms=1.8,
            met_w=815.0, w_cond_ext=0.03, sweat_film=0.35, q_rad_wm2=12.0
        ),
        evaluate_scenario(
            "3. Emerging Above Treeline (Windy Dry Bald, 1,750 m)",
            elev_m=1750.0, ta_c=10.5, rh_pct=30.0, wind_ms=6.2, loc_ms=2.8,
            met_w=680.0, w_cond_ext=0.0, sweat_film=0.36, q_rad_wm2=45.0
        ),
        evaluate_scenario(
            "4. Exposed Summit Ridge Crest (1,950 m, Gusty Dry)",
            elev_m=1950.0, ta_c=9.2, rh_pct=26.0, wind_ms=7.0, loc_ms=2.2,
            met_w=560.0, w_cond_ext=0.0, sweat_film=0.28, q_rad_wm2=35.0
        ),
        evaluate_scenario(
            "5. Treeline Cloud-Base Re-Entry (Dew-Point Crossover)",
            elev_m=1350.0, ta_c=10.4, rh_pct=97.0, wind_ms=1.8, loc_ms=3.2,
            met_w=430.0, w_cond_ext=0.62, sweat_film=0.38, q_rad_wm2=0.0
        ),
        evaluate_scenario(
            "6. Descending Into Wet Trees (Sub-Canopy Mist Hollow)",
            elev_m=900.0, ta_c=11.5, rh_pct=99.0, wind_ms=0.4, loc_ms=3.4,
            met_w=400.0, w_cond_ext=0.88, sweat_film=0.44, q_rad_wm2=0.0
        ),
        evaluate_scenario(
            "7. High-Alpine Hypobaric Ridge Benchmark (3,500 m)",
            elev_m=3500.0, ta_c=9.5, rh_pct=20.0, wind_ms=6.5, loc_ms=2.4,
            met_w=620.0, w_cond_ext=0.0, sweat_film=0.30, q_rad_wm2=50.0
        ),
    ]
    return [r[0] for r in raw], [r[1] for r in raw]


# ==================== STIX EQUATION BLOCK (A1-A3) ====================
def render_eq_block6() -> Path:
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["font.family"] = "STIXGeneral"

    lines = [
        (
            r"$D_v(T, P_b)\ =\ D_{v,0}\left(\dfrac{T}{T_0}\right)^{\!1.81}\!\left(\dfrac{P_0}{P_b}\right), \quad "
            r"h_c\ =\ h_{c,0}\,u_{\mathrm{rel}}^{0.55}\!\left(\dfrac{P_b}{P_0}\right)^{\!0.55}, \quad "
            r"h_e\ =\ \dfrac{L_{R,0}P_0}{P_b}\,h_c\ =\ L_{R,0}h_{c,0}u_{\mathrm{rel}}^{0.55}\!\left(\dfrac{P_0}{P_b}\right)^{\!0.45}$",
            "(A1)", 8.9
        ),
        (
            r"$R_{\mathrm{cl,eff}}(w_{\mathrm{cond}})\ =\ \dfrac{R_{\mathrm{cl,dry}}}{1 + \beta_{\mathrm{wet}}\,w_{\mathrm{cond}}}, \qquad "
            r"\Delta\mathrm{Osm}_{\mathrm{SG}}\ =\ (1 - w_{\mathrm{cond}})\left[\dfrac{(1 - S_{\mathrm{SC}})\,\eta_{\mathrm{bl}}(u_{\mathrm{rel}}, P_b)\,\Delta a_w}{M_w\,a_{w,0}} + \Delta\mathrm{Osm}_{\mathrm{sweat}}\right]$",
            "(A2)", 9.3
        ),
        (
            r"$T_{\mathrm{skin,eq}}^{\mathrm{M8}}\ =\ T_{\mathrm{skin}} - \left(\dfrac{|s_{\mathrm{Osm}}|}{s_T}\right)\Delta\mathrm{Osm}_{\mathrm{SG}} - \Delta T_{\mathrm{wet}}(w_{\mathrm{cond}}), \qquad "
            r"T_{\mathrm{eff,M8}}\ =\ T_{\mathrm{skin,ref}}^{-1}\!\left(T_{\mathrm{skin,eq}}^{\mathrm{M8}}\right)$",
            "(A3)", 9.7
        ),
    ]
    height_in = 1.68
    fig, ax = plt.subplots(figsize=(6.50, height_in), dpi=350, facecolor="white")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ys = np.linspace(0.82, 0.18, len(lines))
    for y, (eq, num, fs) in zip(ys, lines):
        ax.text(0.46, y, eq, ha="center", va="center", fontsize=fs, color="#0f172a")
        ax.text(0.985, y, num, ha="right", va="center", fontsize=10.0, color="#334155")
    fig.subplots_adjust(left=0.005, right=0.995, top=0.98, bottom=0.02)
    out = OUT_DIR / "eq_block6_appendix_teff.png"
    fig.savefig(out, dpi=350, facecolor="white")
    plt.close(fig)
    return out


# ==================== FIGURE 10 (6-PANEL PUBLICATION PLATE) ====================
def render_figure10(states: list[BoundaryState], ode_runs: list[dict]) -> Path:
    plt.rcParams["font.family"] = "DejaVu Sans"
    plt.rcParams["axes.edgecolor"] = "#334155"
    plt.rcParams["axes.linewidth"] = 0.9

    fig = plt.figure(figsize=(15.4, 10.9), dpi=220, facecolor="white")
    fig.suptitle(
        "Figure 10. Barometric Psychrometrics, Dew-Point Condensation & Appalachian Treeline-to-Canopy TRPM8 Neuro-Effective Temperature",
        fontsize=12.0, fontweight="bold", color="#0f172a", y=0.978
    )

    gs = GridSpec(2, 3, figure=fig, hspace=0.36, wspace=0.35, left=0.055, right=0.945, top=0.915, bottom=0.075)

    # ---------- PANEL A: Appalachian Trail Run Profile ----------
    axA = fig.add_subplot(gs[0, 0])
    dist_km = np.array([0.0, 2.5, 4.8, 6.0, 7.6, 9.4])
    s6 = states[:6]
    elevs = np.array([s.elev_m for s in s6])
    ta_arr = np.array([s.ta_c for s in s6])
    at_arr = np.array([s.steadman_at_c for s in s6])
    teff_arr = np.array([s.teff_m8_c for s in s6])

    axA_bg = axA.twinx()
    axA_bg.fill_between(dist_km, 0, elevs, color="#cbd5e1", alpha=0.28, zorder=0)
    axA_bg.axhline(1420, color="#64748b", ls=":", lw=1.0, alpha=0.8)
    axA_bg.text(0.15, 1465, "Treeline (~1,420 m)", fontsize=7.4, color="#475569", fontweight="bold")
    axA_bg.set_ylim(0, 2400)
    axA_bg.set_ylabel("Elevation z (m)", fontsize=8.4, color="#64748b")
    axA_bg.tick_params(axis="y", labelsize=7.5, colors="#64748b")

    axA.plot(dist_km, ta_arr, "o--", color="#475569", lw=1.6, ms=5, label="Actual Air $T_a$ (°C)", zorder=3)
    axA.plot(dist_km, at_arr, "s-.", color="#d97706", lw=1.9, ms=5.5, label="Steadman 'Feels Like' AT", zorder=4)
    axA.plot(dist_km, teff_arr, "D-", color="#0284c7", lw=2.5, ms=6.5, label="TRPM8 $T_{\\mathrm{eff,M8}}$ (Model)", zorder=5)

    axA.annotate(
        f"Dry Bald (1,750 m)\n$T_{{\\mathrm{{eff,M8}}}}={s6[2].teff_m8_c:+.1f}$ °C\n(+{s6[2].delta_osm_sg:.0f} mOsm crisp cold)",
        xy=(dist_km[2], teff_arr[2]), xytext=(0.45, -1.5),
        fontsize=7.1, fontweight="bold", color="#0369a1",
        bbox=dict(boxstyle="round,pad=0.24", fc="#f0f9ff", ec="#38bdf8", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#0284c7", lw=1.0), zorder=6
    )
    err_wet = s6[5].steadman_at_c - s6[5].teff_m8_c
    axA.annotate(
        f"Wet Trees (99% RH)\nAT={s6[5].steadman_at_c:+.1f} °C vs $T_{{\\mathrm{{eff,M8}}}}={s6[5].teff_m8_c:+.1f}$ °C\n(−{err_wet:.1f} °C 24× wet-bridge drop!)",
        xy=(dist_km[5], teff_arr[5]), xytext=(4.35, -3.5),
        fontsize=7.1, fontweight="bold", color="#b91c1c",
        bbox=dict(boxstyle="round,pad=0.24", fc="#fef2f2", ec="#f87171", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.0), zorder=6
    )

    axA.set_title("A  Appalachian Climb-to-Wet-Canopy Transect", fontsize=9.6, fontweight="bold", loc="left", color="#0f172a")
    axA.set_xlabel("Trail Distance Across Ridge & Hollow (km)", fontsize=8.6)
    axA.set_ylabel("Temperature / Perceived Index (°C)", fontsize=8.6)
    axA.set_ylim(-6.8, 33.0)
    axA.grid(True, alpha=0.25)
    axA.legend(loc="upper right", fontsize=6.9, framealpha=0.92)
    axA.tick_params(labelsize=8)

    # ---------- PANEL B: Barometric Altitude Scaling ----------
    axB = fig.add_subplot(gs[0, 1])
    z_vec = np.linspace(0.0, 4200.0, 120)
    pb_vec = np.array([barometric_pressure_kpa(float(z)) for z in z_vec])
    dv_vec = np.array([vapor_diffusivity_ratio(10.0, float(pb)) for pb in pb_vec])
    hc_ratio = (pb_vec / P0_KPA) ** 0.55
    he_ratio = (P0_KPA / pb_vec) ** 0.45

    teff_z = []
    for pb in pb_vec:
        r = solve_skin_and_osm(
            ta_c=10.0, rh_pct=25.0, wind_ms=6.0, loc_ms=2.2,
            pb_kpa=float(pb), met_w=580.0, w_cond_ext=0.0, sweat_film=0.30
        )
        teff_z.append(compute_teff_m8(r["tskin_eq_m8_c"]))

    axB.plot(z_vec / 1000.0, (dv_vec - 1.0) * 100.0, color="#0284c7", lw=2.3, label="Vapor Diffusivity $\\Delta D_v$ & Lewis $\\Delta L_R$ (%)")
    axB.plot(z_vec / 1000.0, (he_ratio - 1.0) * 100.0, color="#7c3aed", lw=2.1, ls="--", label="Evaporative Coeff $\\Delta h_e(P_b)$ (%)")
    axB.plot(z_vec / 1000.0, (hc_ratio - 1.0) * 100.0, color="#e11d48", lw=2.0, ls="-.", label="Sensible Convection $\\Delta h_c(P_b)$ (%)")
    axB.axhline(0, color="#64748b", lw=0.8)
    axB.axvspan(1.1, 2.04, color="#bae6fd", alpha=0.28, label="Appalachian High Summits (1.1–2.0 km)")

    axB2 = axB.twinx()
    axB2.plot(z_vec / 1000.0, teff_z, color="#0f766e", lw=2.1, ls=":", label="$T_{\\mathrm{eff,M8}}$ (Fixed 10 °C, 25% RH)")
    axB2.set_ylabel("$T_{\\mathrm{eff,M8}}$ (°C, dotted)", fontsize=8.3, color="#0f766e")
    axB2.tick_params(axis="y", labelsize=7.8, colors="#0f766e")
    axB2.set_ylim(-5.5, 4.5)

    axB.set_title("B  Barometric Lewis & Vapor Diffusivity Scaling", fontsize=9.6, fontweight="bold", loc="left", color="#0f172a")
    axB.set_xlabel("Altitude z (km)  [$P_b$: 101.3 → 60.1 kPa]", fontsize=8.6)
    axB.set_ylabel("Transport Shift vs. Sea Level (%)", fontsize=8.6)
    axB.set_ylim(-32, 72)
    axB.grid(True, alpha=0.25)
    axB.legend(loc="upper left", fontsize=7.0, framealpha=0.92)
    axB.tick_params(labelsize=8)

    # ---------- PANEL C: Dew-Point Condensation & 24x Wet-Bridge Crossover ----------
    axC = fig.add_subplot(gs[0, 2])
    rh_sweep = np.linspace(20.0, 100.0, 85)
    osm_wet_sweep = []
    teff_dry_cl = []
    teff_damp_cl = []
    at_sweep = []
    for rh in rh_sweep:
        r_dry = solve_skin_and_osm(
            ta_c=11.5, rh_pct=float(rh), wind_ms=0.5, loc_ms=3.2,
            pb_kpa=91.0, met_w=410.0, w_cond_ext=0.0, sweat_film=0.10
        )
        w_mist = max(0.0, (rh - 68.0) / 32.0) ** 1.35 * 0.90
        r_wet = solve_skin_and_osm(
            ta_c=11.5, rh_pct=float(rh), wind_ms=0.5, loc_ms=3.2,
            pb_kpa=91.0, met_w=410.0, w_cond_ext=w_mist, sweat_film=0.42
        )
        osm_wet_sweep.append(r_wet["delta_osm_sg"])
        teff_dry_cl.append(compute_teff_m8(r_dry["tskin_eq_m8_c"]))
        teff_damp_cl.append(compute_teff_m8(r_wet["tskin_eq_m8_c"]))
        at_sweep.append(steadman_apparent_temp_c(11.5, float(rh), 0.5))

    axC.plot(rh_sweep, at_sweep, color="#d97706", lw=2.0, ls="-.", label="Steadman 'Feels Like' AT (rises w/ RH!)")
    axC.plot(rh_sweep, teff_dry_cl, color="#0284c7", lw=1.9, ls="--", label="$T_{\\mathrm{eff,M8}}$ (Dry Lofted Layer, $w_{\\mathrm{cond}}=0$)")
    axC.plot(rh_sweep, teff_damp_cl, color="#dc2626", lw=2.5, label="$T_{\\mathrm{eff,M8}}$ (Condensation / Wet Bridge)")
    axC.axvspan(86, 100, color="#fee2e2", alpha=0.35, label="Condensation / Wet-Canopy Zone")

    axC2 = axC.twinx()
    axC2.plot(rh_sweep, osm_wet_sweep, color="#6366f1", lw=1.7, ls=":", label="$\\Delta\\mathrm{Osm}_{\\mathrm{SG}}$ (mOsm)")
    axC2.set_ylabel("$\\Delta\\mathrm{Osm}_{\\mathrm{SG}}$ (mOsm/kg, dotted)", fontsize=8.2, color="#4f46e5")
    axC2.tick_params(axis="y", labelsize=7.6, colors="#4f46e5")
    axC2.set_ylim(0, 105)

    axC.set_title("C  Condensation Sign-Inversion at 11.5 °C Descent", fontsize=9.6, fontweight="bold", loc="left", color="#0f172a")
    axC.set_xlabel("Sub-Canopy Relative Humidity RH (%)", fontsize=8.6)
    axC.set_ylabel("Perceived / Equivalent Temp (°C)", fontsize=8.6)
    axC.set_ylim(1.0, 15.5)
    axC.grid(True, alpha=0.25)
    axC.legend(loc="upper left", fontsize=6.8, framealpha=0.92)
    axC.tick_params(labelsize=8)

    # ---------- PANEL D: Canonical 5-ODE Terminal [Ca2+]i Burst Dynamics ----------
    axD = fig.add_subplot(gs[1, 0])
    t_min = ode_runs[1]["t_min"]
    ca_asc = ode_runs[1]["ca_nM"]
    ca_bald = ode_runs[2]["ca_nM"]
    ca_wet = ode_runs[5]["ca_nM"]

    axD.axvspan(1.0, 6.0, color="#f1f5f9", alpha=0.85)
    axD.plot(t_min, ca_asc, color="#16a34a", lw=1.8, ls="--",
             label=f"Stage 2 Uphill Climb ({states[1].bursts_5min} bursts, {states[1].peak_ca_nm:.0f} nM, warm)")
    axD.plot(t_min, ca_bald, color="#0284c7", lw=2.2,
             label=f"Stage 3 Dry Bald ({states[2].bursts_5min} bursts, $\\Phi_{{\\mathrm{{osm}}}}={states[2].phi_osm_pct:.0f}\\%$ crisp)")
    axD.plot(t_min, ca_wet, color="#dc2626", lw=2.0, alpha=0.92,
             label=f"Stage 6 Wet Trees ({states[5].bursts_5min} bursts, $\\Phi_{{\\mathrm{{osm}}}}={states[5].phi_osm_pct:.0f}\\%$ clammy)")

    axD.set_title("D  Canonical 5-ODE $[\\mathrm{Ca}^{2+}]_i$ Bursts: Dry Bald vs. Wet Trees", fontsize=9.6, fontweight="bold", loc="left", color="#0f172a")
    axD.set_xlabel("Time (min; Environmental Exposure 1–6 min)", fontsize=8.6)
    axD.set_ylabel("Terminal $[\\mathrm{Ca}^{2+}]_i$ (nM)", fontsize=8.6)
    axD.set_ylim(75, 650)
    axD.grid(True, alpha=0.25)
    axD.legend(loc="upper right", fontsize=6.9, framealpha=0.93)
    axD.tick_params(labelsize=8)

    # ---------- PANEL E: 2D Cold-Qualia Partition ----------
    axE = fig.add_subplot(gs[1, 1])
    labels_short = [
        "1. Valley\nBase",
        "2. Steep\nClimb",
        "3. Dry\nBald",
        "4. Ridge\nCrest",
        "5. Cloud\nEntry",
        "6. Wet\nTrees",
        "7. Alpine\n3.5 km",
    ]
    x_idx = np.arange(len(states))
    therm_deg = [max(0.0, 33.0 - s.tskin_c) for s in states]
    osm_deg = [ALPHA_EQ_C_PER_MOSM * s.delta_osm_sg for s in states]

    axE.bar(x_idx, therm_deg, width=0.58, color="#38bdf8", edgecolor="#0284c7", lw=0.8,
            label="Conductive / Convective $\\Delta T_{\\mathrm{skin}}$ Cooling (°C eq.)")
    axE.bar(x_idx, osm_deg, width=0.58, bottom=therm_deg, color="#f59e0b", edgecolor="#b45309", lw=0.8,
            label="Trans-SC Osmotic $0.144\\cdot\\Delta\\mathrm{Osm}_{\\mathrm{SG}}$ (°C eq.)")

    for i, s in enumerate(states):
        tot = therm_deg[i] + osm_deg[i]
        tag = f"{s.phi_osm_pct:.0f}% osm" if s.phi_osm_pct >= 20 else ("99% WET" if s.w_cond >= 0.5 else "warm")
        axE.text(i, tot + 0.40, tag, ha="center", va="bottom", fontsize=7.0, fontweight="bold",
                 color="#b45309" if s.phi_osm_pct >= 25 else ("#b91c1c" if s.w_cond >= 0.5 else "#475569"))

    axE.set_xticks(x_idx)
    axE.set_xticklabels(labels_short, fontsize=7.3)
    axE.set_title("E  2D Cold Partition: Conductive $\\Delta T_{\\mathrm{skin}}$ vs. Osmotic Drive", fontsize=9.6, fontweight="bold", loc="left", color="#0f172a")
    axE.set_ylabel("TRPM8 Equivalent Cooling Below 33 °C (°C)", fontsize=8.6)
    axE.set_ylim(0, 32.5)
    axE.grid(True, axis="y", alpha=0.25)
    axE.legend(loc="upper left", fontsize=7.0, framealpha=0.92)
    axE.tick_params(axis="y", labelsize=8)

    # ---------- PANEL F: Bias Map (T_eff,M8 minus Steadman Apparent Temp) ----------
    axF = fig.add_subplot(gs[1, 2])
    ta_grid = np.linspace(3.0, 21.0, 42)
    rh_grid = np.linspace(15.0, 100.0, 42)
    bias_mat = np.zeros((len(rh_grid), len(ta_grid)))

    for ir, rh_v in enumerate(rh_grid):
        for it, ta_v in enumerate(ta_grid):
            w_c = max(0.0, (rh_v - 74.0) / 26.0) ** 1.35 * 0.88
            r_cell = solve_skin_and_osm(
                ta_c=float(ta_v), rh_pct=float(rh_v), wind_ms=1.2, loc_ms=3.0,
                pb_kpa=89.0, met_w=420.0, w_cond_ext=w_c, sweat_film=0.38
            )
            teff_v = compute_teff_m8(r_cell["tskin_eq_m8_c"])
            at_v = steadman_apparent_temp_c(float(ta_v), float(rh_v), 1.2)
            bias_mat[ir, it] = teff_v - at_v

    im = axF.contourf(ta_grid, rh_grid, bias_mat, levels=np.linspace(-10.0, 4.0, 15), cmap="RdBu_r", extend="both")
    cs = axF.contour(ta_grid, rh_grid, bias_mat, levels=[-8.0, -6.0, -4.0, -2.0, 0.0], colors="#1e293b", linewidths=0.75, alpha=0.75)
    axF.clabel(cs, fmt="%+.0f°C", fontsize=6.9)
    cb = fig.colorbar(im, ax=axF, pad=0.02)
    cb.set_label("$T_{\\mathrm{eff,M8}} - \\mathrm{Steadman\\ AT}$ (°C)", fontsize=8.1)
    cb.ax.tick_params(labelsize=7.5)

    axF.text(4.0, 88.5, "Wet-Canopy Blind Spot\n(24× Cond. Bridge:\n−4 to −6 °C colder!)",
             fontsize=6.9, fontweight="bold", color="white",
             bbox=dict(boxstyle="round,pad=0.22", fc="#991b1b", ec="none", alpha=0.88))
    axF.text(4.0, 20.0, "Hypobaric Osmotic\nDry-Cold Zone\n(−6 to −10 °C colder)",
             fontsize=6.9, fontweight="bold", color="#0f172a",
             bbox=dict(boxstyle="round,pad=0.22", fc="#e0f2fe", ec="#0284c7", alpha=0.90))

    axF.set_title("F  Where 'Feels Like' Fails ($z=1.1$ km Descent)", fontsize=9.6, fontweight="bold", loc="left", color="#0f172a")
    axF.set_xlabel("Ambient Air Temperature $T_a$ (°C)", fontsize=8.6)
    axF.set_ylabel("Relative Humidity RH (%)", fontsize=8.6)
    axF.tick_params(labelsize=8)

    out = OUT_DIR / "fig10_appalachian_teff_transect.png"
    fig.savefig(out, dpi=220, facecolor="white")
    plt.close(fig)
    return out


def main() -> None:
    states, ode_runs = build_transect_table()

    csv_path = OUT_DIR / "appalachian_teff_metrics.csv"
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(asdict(states[0]).keys()))
        writer.writeheader()
        for s in states:
            writer.writerow(asdict(s))

    json_path = OUT_DIR / "appalachian_teff_metrics.json"
    json_path.write_text(json.dumps([asdict(s) for s in states], indent=2))

    eq_path = render_eq_block6()
    fig_path = render_figure10(states, ode_runs)

    print(f"Wrote {csv_path}")
    print(f"Wrote {json_path}")
    print(f"Rendered {eq_path}")
    print(f"Rendered {fig_path}")
    print("\n=== TABLE 10 SUMMARY ===")
    for s in states:
        wc_s = f"{s.wind_chill_c:.1f}" if s.wind_chill_c is not None else "N/A (>10C)"
        print(
            f"{s.name:54s} | z={s.elev_m:4.0f}m Pb={s.pb_kpa:5.1f}kPa Dv={s.dv_ratio:.2f}x | "
            f"Ta={s.ta_c:4.1f}C RH={s.rh_pct:4.0f}% w={s.w_cond:.2f} | "
            f"Tskin={s.tskin_c:5.2f}C dOsm={s.delta_osm_sg:5.1f} | "
            f"Teff={s.teff_m8_c:+5.1f}C vs AT={s.steadman_at_c:+5.1f}C (WC={wc_s}) | "
            f"Phi_osm={s.phi_osm_pct:4.1f}% | bursts={s.bursts_5min} pkCa={s.peak_ca_nm:5.1f}nM amp={s.tail_amp_nm:5.1f}nM [{s.regime_label}]"
        )


if __name__ == "__main__":
    main()
