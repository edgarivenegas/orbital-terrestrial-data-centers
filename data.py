"""
data.py -- inputs. Reads data/Parameter_Traceability_Workbook.xlsx, derives every
model coefficient, builds runs (make_run) and reads/writes results/results.xlsx
(save_table, load_table).
"""
from __future__ import annotations

import math
import os
from copy import deepcopy
import re
import statistics
from pathlib import Path
from typing import Any

import openpyxl

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"
WB_PATH = Path(os.environ.get("TRACEABILITY_WORKBOOK", DATA_DIR / "Parameter_Traceability_Workbook.xlsx"))
RESULTS_DIR = ROOT / "results"
RESULTS_FILE = RESULTS_DIR / "results.xlsx"
HOURS_PER_YEAR = 8760.0
S_PER_H = 3600.0
LB_PER_T = 2204.62262          # pounds per metric tonne
L_PER_GAL = 3.785411784        # litres per U.S. gallon
KGAL_L = 1000 * L_PER_GAL      # litres per thousand gallons
KG_PER_T = 1000.0
G_PER_KG = 1000.0
T_PER_MT = 1e6                 # tonnes per megatonne
KW_PER_MW = 1000.0
MW_PER_GW = 1000.0
KWH_PER_MWH = 1000.0
L_PER_M3 = 1000.0
L_PER_ML = 1e6
M3_PER_ML = 1000.0
M_PER_KM = 1000.0
USD_PER_MUSD = 1e6
USD_PER_BUSD = 1e9
MUSD_PER_BUSD = 1000.0
HEADER_ROWS = {"ODCM_Module_MassModel": 3}

wb = openpyxl.load_workbook(WB_PATH, data_only=True)


def _blank(x: Any) -> bool:
    return x is None or (isinstance(x, str) and not x.strip())


def _num(x: Any, field: str) -> float:
    if _blank(x):
        raise ValueError(f"Missing required numeric value: {field}")
    try:
        return float(x)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{field} must be numeric; got {x!r}") from exc


def _opt_num(x: Any) -> float | None:
    return None if _blank(x) else float(x)


def _bool(x: Any, field: str) -> bool:
    if isinstance(x, bool):
        return x
    if isinstance(x, (int, float)):
        return x != 0
    if isinstance(x, str) and x.strip().lower() in {"true", "yes", "1", "false", "no", "0"}:
        return x.strip().lower() in {"true", "yes", "1"}
    raise ValueError(f"{field} must be TRUE/FALSE; got {x!r}")


def _records(sheet: str) -> list[dict[str, Any]]:
    """Rows of a sheet as dicts keyed by its header row; stops at the first blank row."""
    ws = wb[sheet]
    hr = HEADER_ROWS.get(sheet, 2)
    headers = [None if _blank(c.value) else str(c.value).strip() for c in ws[hr]]
    out = []
    for row in ws.iter_rows(min_row=hr + 1, values_only=True):
        if not any(not _blank(v) for v in row):
            break
        out.append({h: row[i] for i, h in enumerate(headers) if h and i < len(row)})
    return out


def _ids(sheet: str, col: str, prefix: str) -> list[dict]:
    return [r for r in _records(sheet) if str(r.get(col) or "").strip().startswith(prefix)]


def _instance_match(tag: str, instance: str) -> bool:
    tag = str(tag).strip()
    return tag in ({"I1", "I1+I2"} if instance == "I1" else {"I2", "I2 only", "I1+I2"})


def _median(values) -> float:
    return float(statistics.median(values))


SCALARS: dict[str, float] = {}
SCALAR_META: dict[str, dict] = {}
for _r in _records("Scalars"):
    _k = str(_r.get("Python Variable") or "").strip()
    if not _k:
        continue
    if _k in SCALARS:
        raise ValueError(f"Duplicate scalar: {_k}")
    SCALARS[_k] = _num(_r["Value"], f"Scalars.{_k}")
    SCALAR_META[_k] = {"description": _r.get("Description"), "unit": _r.get("Unit"),
                       "source": _r.get("Source"), "status": _r.get("Evidence status")}


def crf(r: float, n: float) -> float:
    """Capital recovery factor: annual payment per unit of capital."""
    return 1.0 / n if r == 0 else r / (1.0 - (1.0 + r) ** -n)


def _module_model():
    params, sizes = {}, []
    for r in _records("ODCM_Module_MassModel"):
        key, value = r.get("Python Variable"), r.get("Value")
        if _blank(key) or _blank(value):
            continue
        params[str(key).strip()] = _num(value, f"ODCM_Module_MassModel.{key}")
        if str(key).startswith("mu_mod_tons["):
            sizes.append(float(value))
    return params, sorted(set(sizes))


MODULE_PARAMS, MODULE_SIZES_T = _module_model()
MASS_PER_MW_TONS = MODULE_PARAMS["mass_per_mw_tons"]          # base specific mass, t/MW
DEFAULT_MODULE_MASS_T = MODULE_SIZES_T[len(MODULE_SIZES_T) // 2]


def noncompute_cost_estimates() -> list[dict]:
    """Non-compute spacecraft cost estimates with $/kg (sheet ODCM_NoncomputeCost): all module mass except compute hardware."""
    return [{"id": r["Estimate_ID"], "satellite": r["Satellite"], "usd_per_kg": float(r["Unit cost ($M)"]) * USD_PER_MUSD / float(r["Mass (kg)"]),
             "used": str(r["Used for base"]).strip().lower() == "yes"} for r in _ids("ODCM_NoncomputeCost", "Estimate_ID", "B")]


def ewaste_usd_per_t() -> dict:
    """E-waste treatment cost [$/t]: gross (base), net of recovery (low), California payment (high)."""
    s = SCALARS
    mass_t = s["ewaste_recycled_mt"] * T_PER_MT
    gross = s["ewaste_treatment_cost_busd"] * USD_PER_BUSD / mass_t
    return {"low": gross - s["ewaste_recovered_value_busd"] * USD_PER_BUSD / mass_t, "base": gross,
            "high": s["ewaste_ca_payment_usd_per_lb"] * LB_PER_T}


def set_embodied(s: dict, itload_t_per_mw: float) -> None:
    """Embodied carbon per MW: IT hardware at every refresh, the building once."""
    s["gamma_embodied_it"] = itload_t_per_mw * (1 - s["embodied_cooling_share"])
    s["gamma_embodied_structure"] = (s["embodied_cooling_share"] * itload_t_per_mw
                                     + s["construction_share_of_hardware"] * s["gamma_embodied_it"] * s["refresh_cycles"])


def _derive(s: dict) -> None:
    """Every derived scalar, written back into SCALARS under its model name."""
    r = s["discount_r"]
    life = s["REFRESH_YEARS"]
    s["T_horizon"] = s["refresh_cycles"] * life
    # Epoch AI 1 GW breakdown -> $M per MW
    s["C_IT_ODCM"] = s["epoch_servers_musd_per_gw_yr"] / crf(r, life) / MW_PER_GW            # $M/MW
    s["C_IT_TDCM"] = (s["epoch_servers_musd_per_gw_yr"] + s["epoch_network_musd_per_gw_yr"]) / crf(r, life) / MW_PER_GW
    s["IC_PER_MW"] = s["epoch_facility_musd_per_gw_yr"] / crf(r, s["epoch_facility_life_yr"]) / MW_PER_GW
    s["MC_PER_MW"] = (s["epoch_opex_musd_per_gw_yr"] - s["epoch_energy_musd_per_gw_yr"]) / MW_PER_GW  # $M/MW-yr
    s["epoch_capex_check_busd"] = (s["C_IT_TDCM"] + s["IC_PER_MW"]) * MW_PER_GW / MUSD_PER_BUSD   # $B per GW
    # prices and escalation
    bill_growth = (1 + s["water_bill_growth_pct"] / 100) ** (1 / s["water_bill_years"]) - 1
    s["c_w_usd_per_m3"] = (s["water_rate_usd_per_kgal"] / (KGAL_L / L_PER_M3)
                           * (1 + bill_growth) ** (s["price_base_year"] - s["water_rate_year"]))
    s["c_w"] = s["c_w_usd_per_m3"] * M3_PER_ML / USD_PER_MUSD                         # $M/ML
    s["water_price_escalation"] = ((1 + s["water_bill_growth_pct"] / 100) / (1 + s["cpi_growth_pct"] / 100)) ** (1 / s["water_bill_years"]) - 1
    s["water_escalation_years"] = s["T_horizon"]
    n_e = s["electricity_escalation_years"]
    rate = lambda pct: (1 + pct / 100) ** (1 / n_e) - 1
    s["electricity_price_escalation_low"] = rate(s["electricity_increase_low_pct"])
    s["electricity_price_escalation"] = rate((s["electricity_increase_low_pct"] + s["electricity_increase_high_pct"]) / 2)
    s["electricity_price_escalation_high"] = rate(s["electricity_increase_regional_max_pct"])
    s["carbon_price_growth"] = (s["c_gamma_2050"] / s["c_gamma"]) ** (1 / s["carbon_price_span_years"]) - 1
    # embodied carbon
    set_embodied(s, s["embodied_itload_low"])
    # hardware, power and cadence
    s["compute_mass_t_per_mw"] = s["rack_mass_lb"] / LB_PER_T / (s["rack_power_kw"] / KW_PER_MW)   # t/MW
    s["battery_specific_energy_kwh_per_kg"] = s["battery_cell_kwh_per_kg"] * s["battery_pack_factor"]
    s["array_mass_fraction"] = s["array_specific_mass_t_per_mw"] / MASS_PER_MW_TONS
    s["starship_approved_launches_per_yr"] = (s["starship_pad_lc39a_per_yr"] + s["starship_pad_slc37_per_yr"]
                                              + s["starship_pad_starbase_per_yr"])
    used = [b["usd_per_kg"] for b in noncompute_cost_estimates() if b["used"]]
    s["noncompute_usd_per_kg"], s["noncompute_low"], s["noncompute_high"] = _median(used), min(used), max(used)
    e = ewaste_usd_per_t()
    s["eol_it_usd_per_t"], s["eol_low"], s["eol_high"] = e["base"], e["low"], e["high"]


_derive(SCALARS)


def refresh_count(T: float, refresh_years: float) -> int:
    """Physical build/launch events over the horizon (undiscounted)."""
    return math.ceil(T / refresh_years)


def build_years(T: float, refresh_years: float) -> list[float]:
    """Years of the build/purchase events: 0, T_R, ..., (N-1) T_R."""
    return [k * refresh_years for k in range(refresh_count(T, refresh_years))]


def retire_years(T: float, refresh_years: float) -> list[float]:
    """Years of the retirement/disposal events: T_R, 2 T_R, ..., N T_R (the last at the horizon)."""
    return [(k + 1) * refresh_years for k in range(refresh_count(T, refresh_years))]


def refresh_multiplier(T: float, refresh_years: float, r: float) -> float:
    """Present value of one unit spent at every build event (base: years 0, 5, 10)."""
    return sum((1 + r) ** -y for y in build_years(T, refresh_years))


def eol_multiplier(T: float, refresh_years: float, r: float) -> float:
    """Present value of one unit spent at every retirement event (base: years 5, 10, 15)."""
    return sum((1 + r) ** -y for y in retire_years(T, refresh_years))


# Builds at 0, T_R, ...; retirements at T_R, ..., T.
assert build_years(SCALARS["T_horizon"], SCALARS["REFRESH_YEARS"])[-1] + SCALARS["REFRESH_YEARS"] == SCALARS["T_horizon"]
assert retire_years(SCALARS["T_horizon"], SCALARS["REFRESH_YEARS"])[-1] == SCALARS["T_horizon"]


def annuity_factor(scalars: dict | None = None) -> float:
    p = SCALARS if scalars is None else scalars
    r, T = p["discount_r"], p["T_horizon"]
    return T if r == 0 else (1 - (1 + r) ** (-T)) / r


def escalated_annuity(scalars: dict, growth: float, growth_years: float) -> float:
    """sum_t (1+g)^min(t, n) / (1+r)^t: a price growing for n years, then flat."""
    r, T = scalars["discount_r"], int(round(scalars["T_horizon"]))
    return sum((1 + growth) ** min(t, float(growth_years)) / (1 + r) ** t for t in range(1, T + 1))


def carbon_price_factors(scalars: dict) -> tuple[float, float]:
    """PV factors of the growing carbon price: (annual emissions, emissions at each build)."""
    g, r = scalars["carbon_price_growth"], scalars["discount_r"]
    T, N = int(round(scalars["T_horizon"])), scalars["REFRESH_YEARS"]
    n_ev = refresh_count(scalars["T_horizon"], N)
    return (sum(((1 + g) / (1 + r)) ** t for t in range(1, T + 1)),
            sum(((1 + g) / (1 + r)) ** (k * N) for k in range(n_ev)))


def eclipse_fraction(alt_km: float | None = None) -> float:
    """Longest eclipse as a fraction of a circular orbit (beta = 0)."""
    re_ = SCALARS["r_earth_km"]
    h = SCALARS["eclipse_ref_alt_km"] if alt_km is None else alt_km
    return math.asin(re_ / (re_ + h)) / math.pi


def orbital_period_hours(alt_km: float | None = None) -> float:
    """Period of a circular orbit [h]."""
    r = SCALARS["r_earth_km"] + (SCALARS["eclipse_ref_alt_km"] if alt_km is None else alt_km)
    return 2 * math.pi * math.sqrt(r ** 3 / SCALARS["mu_earth_km3_s2"]) / S_PER_H


def eclipse_hours(scalars: dict | None = None) -> float:
    """Longest eclipse t_ecl = eta x orbital period at the reference altitude [h]."""
    s = SCALARS if scalars is None else scalars
    if float(s["eclipse_storage"]) == 0.0:
        return 0.0
    r = s["r_earth_km"] + s["eclipse_ref_alt_km"]
    return eclipse_fraction(s["eclipse_ref_alt_km"]) * 2 * math.pi * math.sqrt(r ** 3 / s["mu_earth_km3_s2"]) / S_PER_H


def eclipse_storage_t_per_mw(scalars: dict | None = None) -> float:
    """Batteries for the longest eclipse plus array oversizing to recharge them [t/MW]."""
    s = SCALARS if scalars is None else scalars
    if float(s["eclipse_storage"]) == 0.0:
        return 0.0
    f = eclipse_fraction(s["eclipse_ref_alt_km"])
    battery_t = eclipse_hours(s) / (s["battery_specific_energy_kwh_per_kg"] * s["battery_dod"])   # kWh/kg -> t per MW
    return battery_t + s["array_mass_fraction"] * MASS_PER_MW_TONS * f / (1.0 - f)


def mass_balance_t_per_mw(scalars: dict | None = None) -> dict:
    """Module mass per MW of IT by component; the parts sum to effective_mass_per_mw."""
    s = SCALARS if scalars is None else scalars
    f = eclipse_fraction(s["eclipse_ref_alt_km"])
    storage = float(s["eclipse_storage"]) != 0.0
    parts = {
        "compute": s["compute_mass_t_per_mw"],
        "solar_arrays": s["array_specific_mass_t_per_mw"] * (1.0 / (1.0 - f) if storage else 1.0),
        "batteries": eclipse_hours(s) / (s["battery_specific_energy_kwh_per_kg"] * s["battery_dod"]) if storage else 0.0,
        "structure_thermal_propulsion_avionics": MASS_PER_MW_TONS - s["array_specific_mass_t_per_mw"] - s["compute_mass_t_per_mw"],
    }
    total = MASS_PER_MW_TONS + eclipse_storage_t_per_mw(s)
    if abs(sum(parts.values()) - total) > 1e-9:
        raise AssertionError("module mass balance does not close")
    return parts


def effective_mass_per_mw(scalars: dict | None = None) -> float:
    """Specific mass including eclipse storage [t/MW]."""
    return MASS_PER_MW_TONS + eclipse_storage_t_per_mw(scalars)


def scaled_mass_per_mw(sigma: float, scale: float, scalars: dict | None = None) -> float:
    """Specific mass [t/MW] with the non-compute mass scaled by `scale`."""
    mu = (SCALARS if scalars is None else scalars)["compute_mass_t_per_mw"]
    return mu + scale * (sigma - mu)


def circular_speed(alt_km: float, scalars: dict | None = None) -> float:
    s = SCALARS if scalars is None else scalars
    return math.sqrt(s["mu_earth_km3_s2"] / (s["r_earth_km"] + alt_km))


def module_mw(module_mass_t: float) -> float:
    return module_mass_t / effective_mass_per_mw()


def modules_per_launch(payload_kg: float, module_mass_t: float) -> int:
    return int(payload_kg // (module_mass_t * KG_PER_T))


def _vehicles() -> dict:
    rows = _ids("ODCM_LaunchVehicles", "Vehicle_ID", "V")
    star = next(r for r in rows if r["Vehicle_ID"] == "V03")
    gal_per_kg = float(star["deluge_gal_per_launch"]) / float(star["payload_kg"])
    out = {}
    for r in rows:
        vid = str(r["Vehicle_ID"]).strip()
        payload = _num(r["payload_kg"], f"{vid}.payload_kg")
        price = _opt_num(r.get("price_musd"))
        if r.get("stage1_production_tco2e") is not None:   # Ohs et al. (Starship)
            low = float(r["fuel_mass_kg"]) * float(r["co2_per_kg_fuel"]) / KG_PER_T          # tCO2
            base = low + (float(r["stage1_production_tco2e"]) + float(r["stage2_production_tco2e"])) / float(r["reuse_flights"])
            high = base + float(r["reentry_kgco2e_per_kg"]) * payload / KG_PER_T
        else:
            low, base, high = (_opt_num(r.get(f"CO2e_per_launch_t_{t}")) for t in ("low", "base", "high"))
        gal = float(r["deluge_gal_per_launch"]) if r.get("deluge_gal_per_launch") is not None else gal_per_kg * payload
        out[vid] = {
            "id": vid, "name": str(r["Vehicle Name"]).strip(), "payload_kg": payload, "payload_t": payload / KG_PER_T,
            "vc_v": price, "cost_per_kg": None if price is None else price * USD_PER_MUSD / payload,
            "excluded": _bool(r["Excluded"], f"{vid}.Excluded"), "propellant_type": str(r.get("Propellant_Type") or ""),
            "fuel_mass_kg": _opt_num(r.get("fuel_mass_kg")),
            "co2e_per_launch_t_low": low, "co2e_per_launch_t_base": base, "co2e_per_launch_t_high": high,
            "ghg_data_available": base is not None,
            "water_ml_per_launch_base": gal * L_PER_GAL / L_PER_ML, "water_data_available": True,
        }
    return out


launch_vehicles = _vehicles()
STARSHIP = launch_vehicles["V03"]
STARSHIP_PRICE_MUSD = STARSHIP["vc_v"]
STARSHIP_PAYLOAD_T = STARSHIP["payload_t"]
STARSHIP_USD_PER_KG = STARSHIP["cost_per_kg"]


def modules_per_starship(module_mass_t: float) -> int:
    return int(STARSHIP_PAYLOAD_T // module_mass_t)


def _dv_cost_rate(s: dict) -> float:
    """pi_dv [$M per km/s] for the reference module: propellant m_ref dv / v_e at the Starship $/kg."""
    v_e = s["g0_m_s2"] * s["transfer_isp_s"] / M_PER_KM                       # km/s
    return MASS_PER_MW_TONS * KG_PER_T * STARSHIP_USD_PER_KG / v_e / USD_PER_MUSD


SCALARS["pi_dv"] = _dv_cost_rate(SCALARS)
# Third-party fully reused Starship (Jones et al. 2026): $10M per flight. The source's $67/kg divides it by a
# 150 t fully reusable payload; on the 100 t design payload used throughout this model it is $100/kg.
SCALARS["launch_usd_per_kg_target"] = SCALARS["launch_price_reuse_musd"] * USD_PER_MUSD / (STARSHIP_PAYLOAD_T * KG_PER_T)
if str(SCALAR_META["launch_price_reuse_musd"]["unit"]).strip() != "$M" or not 0 < SCALARS["launch_usd_per_kg_target"] < STARSHIP_USD_PER_KG:
    raise ValueError("Scalars.launch_price_reuse_musd must be a price per flight in $M below the contract price "
                     f"(got {SCALARS['launch_price_reuse_musd']} {SCALAR_META['launch_price_reuse_musd']['unit']})")


def slot_admissible(slot: dict, scalars: dict | None = None) -> bool:
    """With eclipse storage, slots below the eclipse reference altitude are inadmissible: lower orbits have longer
    eclipses than the batteries cover. Without storage, only sun-synchronous (dawn-dusk) slots are admissible,
    because any other orbit passes through Earth's shadow."""
    s = SCALARS if scalars is None else scalars
    if float(s["eclipse_storage"]) == 0.0:
        return float(slot["incl"]) >= float(s["dawn_dusk_min_incl_deg"]) - 1e-9
    return float(slot["alt"]) >= float(s["eclipse_ref_alt_km"]) - 1e-9

def noncompute_cost_musd(module_mass_t: float, scalars: dict | None = None) -> float:
    """Non-compute spacecraft of one module: $/kg x (module mass - compute mass)."""
    s = SCALARS if scalars is None else scalars
    mw = module_mass_t / effective_mass_per_mw(s)
    return s["noncompute_usd_per_kg"] * max(0.0, module_mass_t - s["compute_mass_t_per_mw"] * mw) * KG_PER_T / USD_PER_MUSD


MAIN_TIER = 1


def cadence_tiers() -> list[tuple[float, str]]:
    s = SCALARS
    return [(s["starship_approved_launches_per_yr"], "Authorized U.S. Starship cadence (2026)"),
            (s["starship_launches_2030_forecast"], "Analyst forecast (2030, main)"),
            (s["starship_target_launches_2030"], "SpaceX target (2030)")]


def deployable_gw(launches_per_yr: float, sigma: float, module_mass_t: float = DEFAULT_MODULE_MASS_T) -> float:
    """Orbital IT capacity [GW] a launch rate can deploy and keep refreshed."""
    return launches_per_yr * SCALARS["REFRESH_YEARS"] * modules_per_starship(module_mass_t) * module_mass_t / sigma / MW_PER_GW


def hub_prices_usd_per_mwh() -> dict:
    """Volume-weighted price of each hub [$/MWh]; 'All hubs' is their mean."""
    pv, vol = {}, {}
    for r in _records("TDCM_HubTrades"):
        h, p, v = r.get("Price hub"), r.get("Wtd avg price $/MWh"), r.get("Daily volume MWh")
        if h and p is not None and v:
            pv[h] = pv.get(h, 0.0) + float(p) * float(v)
            vol[h] = vol.get(h, 0.0) + float(v)
    hubs = {h: pv[h] / vol[h] for h in pv}
    hubs["All hubs"] = sum(hubs.values()) / len(hubs)
    return hubs


def land_price_by_state() -> dict:
    """Median land sale price [$M/acre] per state; 'other' is the median across states."""
    by_state = {}
    for r in _records("TDCM_LandDeals"):
        if r.get("State"):
            by_state.setdefault(r["State"], []).append(float(r["Price ($M/acre)"]))
    out = {k: _median(v) for k, v in by_state.items()}
    out["other"] = _median(out.values())
    return out


def land_acres_per_mw() -> float:
    """Median site area per MW of the disclosed campuses (TDCM_LandCampuses)."""
    return _median(float(r["acres"]) / float(r["capacity_mw"]) for r in _records("TDCM_LandCampuses") if r.get("Campus"))


HUB_PRICES = hub_prices_usd_per_mwh()
LAND_PRICES = land_price_by_state()
LAND_ACRES_PER_MW = land_acres_per_mw()
QUEUE_GW = {str(r["Region"]).strip(): float(r["Active queue capacity (GW)"]) for r in _records("TDCM_QueueRegions") if r.get("Region")}
_RENEWABLE_COLS = ("egrid_hydro_pct", "egrid_biomass_pct", "egrid_wind_pct", "egrid_solar_pct", "egrid_geothermal_pct")


def facility_wue() -> dict:
    """WUE [L/kWh] of each disclosed facility (sheet TDCM_FacilityWater)."""
    return {r["Facility"]: float(r["Water consumption (ML)"]) * L_PER_ML / (float(r["Electricity (MWh)"]) * KWH_PER_MWH)
            for r in _records("TDCM_FacilityWater") if r.get("Facility")}


FACILITY_WUE = facility_wue()


def _sites() -> list[dict]:
    rows = _ids("TDCM_Sites", "TDCMSite_ID", "D")
    matched = [FACILITY_WUE[r["meta_facility"]] for r in rows if r.get("meta_facility")]
    mean_wue = sum(matched) / len(matched)
    out = []
    for r in rows:
        did = str(r["TDCMSite_ID"]).strip()
        num = lambda k: _num(r[k], f"{did}.{k}")
        out.append({
            "id": did, "name": str(r["Region"]).strip(), "state": str(r["state"]).strip(),
            "price_hub": str(r["price_hub"]).strip(), "egrid_subregion": str(r["egrid_subregion"]).strip(),
            "queue_region": str(r["queue_region"]).strip(),
            "pi_e": HUB_PRICES[str(r["price_hub"]).strip()] / KWH_PER_MWH,                         # $/kWh
            "gamma": num("egrid_total_lb_per_mwh") / LB_PER_T,                                # t/MWh
            "gamma_marginal": num("egrid_nonbaseload_lb_per_mwh") / LB_PER_T,
            "rho": sum(num(c) for c in _RENEWABLE_COLS) / 100.0,
            "alpha": SCALARS["wue_us_average"] * (FACILITY_WUE[r["meta_facility"]] / mean_wue if r.get("meta_facility") else 1.0),
            "land_price_musd_per_acre": LAND_PRICES.get(str(r["state"]).strip(), LAND_PRICES["other"]),
            "WS": num("WS"), "WS_2050": num("WS_2050_bau"), "CDD": num("CDD"),
        })
        out[-1]["LL"] = out[-1]["land_price_musd_per_acre"] * LAND_ACRES_PER_MW           # $M/MW
    return out


tdcm_sites_base = _sites()


def _parse_range(value: str) -> tuple[float, float]:
    nums = sorted(map(float, re.findall(r"\d+(?:\.\d+)?", str(value))))
    if len(nums) != 2:
        raise ValueError(f"Invalid range: {value!r}")
    return nums[0], nums[1]


def _manufacturers(instance):
    return [{"id": r["Mfr_ID"].strip(), "name": r["Manufacturer"], "S_m": _num(r["S_m"], f"{r['Mfr_ID']}.S_m")}
            for r in _ids("ODCM_Manufacturers", "Mfr_ID", "M") if _instance_match(r["Instance"], instance)]


def _factories(instance):
    return [{"id": r["Factory_ID"].strip(), "name": r["Name"], "CF_f": _num(r["CF_f"], f"{r['Factory_ID']}.CF_f")}
            for r in _ids("ODCM_Factories", "Factory_ID", "F") if _instance_match(r["Instance"], instance)]


def _launch_sites(instance):
    out = []
    for r in _ids("ODCM_LaunchSites", "Site_ID", "L"):
        if not _instance_match(r["Instance"], instance):
            continue
        lo, hi = _parse_range(r["inclination_range"])
        out.append({"id": r["Site_ID"].strip(), "name": str(r["Name"]).strip(), "state": str(r["state"]).strip(),
                    "lat": _num(r["latitude"], "latitude"),
                    "FC_l": _num(r["FC_l"], "FC_l"), "incl_lo": lo, "incl_hi": hi})
    return out


def _ports(instance):
    return [{"id": r["Port_ID"].strip(), "name": r["Name"], "alt": _num(r["alt_km"], "alt_km"), "incl": _num(r["incl_deg"], "incl_deg")}
            for r in _ids("ODCM_Ports", "Port_ID", "A") if _instance_match(r["Instance"], instance)]


def _odc(instance):
    return [{"id": r["Location_ID"].strip(), "alt": _num(r["Alt [km]"], "Alt"), "incl": _num(r["Incl [deg]"], "Incl")}
            for r in _ids("ODCM_Locations", "Location_ID", "O") if _instance_match(r["Instance"], instance)]


site_vehicle_links = [{"site_id": str(r["SiteVehicle_ID"]).strip(), "vehicle_id": str(r["Vehicle_ID"]).strip(),
                       "enabled": _bool(r["Enabled"], "Enabled"), "availability": str(r["Availability"]).strip()}
                      for r in _ids("ODCM_SiteVehicles", "SiteVehicle_ID", "L")]

def _hypothetical(link: dict) -> bool:
    return link["availability"].lower().startswith("hypothetical")

def build_launch_options(instance: str, module_mass_t: float, include_hypothetical: bool = False) -> list[dict]:
    """Site-vehicle options of an instance. Hypothetical links (a pad not authorized today) enter only on request."""
    sites = {s["id"]: s for s in _launch_sites(None if include_hypothetical else instance)}
    own = {s["id"] for s in _launch_sites(instance)}
    out = []
    for link in site_vehicle_links:
        hyp = _hypothetical(link)
        if not link["enabled"] or link["site_id"] not in sites or (hyp and not include_hypothetical):
            continue
        if not hyp and link["site_id"] not in own:
            continue
        v = launch_vehicles[link["vehicle_id"]]
        kappa = modules_per_launch(v["payload_kg"], module_mass_t)
        out.append({
            "site_id": link["site_id"], "vehicle_id": v["id"], "availability": link["availability"],
            "modules_per_launch": kappa, "optimization_eligible": kappa >= 1 and v["vc_v"] is not None and not v["excluded"],
            "payload_kg": v["payload_kg"], "vc_v": v["vc_v"],
            "co2e_per_launch_t_base": v["co2e_per_launch_t_base"], "ghg_data_available": v["ghg_data_available"],
            "water_ml_per_launch_base": v["water_ml_per_launch_base"], "water_data_available": v["water_data_available"],
        })
    return out


CASE_STUDY = {re.sub(r"[^a-z0-9]+", "", str(r["Case Study"]).lower()):
              {"name": str(r["Case Study"]), "target_mw": float(r["Target MW"]), "enabled": _bool(r["Enabled"], "Enabled")}
              for r in _records("Case_study") if r.get("Case Study")}


def _resolve(value):
    """A workbook cell holds a number or the name of a Scalars variable."""
    if isinstance(value, str) and value.strip() in SCALARS:
        return SCALARS[value.strip()]
    return value


def _scenarios() -> dict:
    ws = wb["Scenarios"]
    headers = [c.value for c in ws[2]]
    cols = {i: str(h).strip() for i, h in enumerate(headers) if i >= 2 and not _blank(h)}
    out = {name: {} for name in cols.values()}
    for row in ws.iter_rows(min_row=3, values_only=True):
        if _blank(row[0]) or str(row[0]).startswith(("S1:", "Scenario")):
            continue
        for i, name in cols.items():
            if i < len(row) and not _blank(row[i]):
                out[name][str(row[0]).strip()] = _resolve(row[i])
    return out


SCENARIOS = _scenarios()
UNSOURCED_INPUTS = {str(r["Key"]).strip(): {"input": r["Input"], "low": r.get("Low"), "high": r.get("High"),
                                            "sampled": str(r.get("Monte Carlo")).strip().lower() == "yes",
                                            "zero_bound": str(r.get("Zero bound")).strip().lower() == "yes",
                                            "status": r.get("Evidence status")}
                    for r in _records("Unsourced_Inputs") if r.get("Key")}
LCA_PARAMS = {str(r["Key"]).strip(): {"value": float(r["Value"]), "low": _opt_num(r.get("Low")), "high": _opt_num(r.get("High")),
                                      "unit": r.get("Unit"), "source": r.get("Source")}
              for r in _records("LCA_Parameters") if r.get("Key") and r.get("Value") is not None}


# BC indices per kg propellant -> per kg fuel: Starship (LOX + CH4) / CH4 (Ohs et al. 2025).
METHANE_PROPELLANT_PER_FUEL = ((LCA_PARAMS["starship_lox_mass_t"]["value"] * KG_PER_T + STARSHIP["fuel_mass_kg"])
                               / STARSHIP["fuel_mass_kg"])
LCA_PARAMS["bc_ei_methane_esa"]["propellant_basis"] = LCA_PARAMS["bc_ei_methane_esa"]["value"]
LCA_PARAMS["bc_ei_methane_esa"]["value"] *= METHANE_PROPELLANT_PER_FUEL
LCA_PARAMS["bc_ei_methane_esa"]["unit"] = "kg BC/kg fuel"
_bc_high_prop = LCA_PARAMS["bc_methane_to_kerosene_ratio"]["value"] * LCA_PARAMS["bc_ei_kerosene"]["value"]
LCA_PARAMS["bc_ei_methane"]["high_propellant_basis"] = _bc_high_prop
LCA_PARAMS["bc_ei_methane"]["high"] = _bc_high_prop * METHANE_PROPELLANT_PER_FUEL
# Kerosene: per kg propellant -> per kg fuel with the Merlin 1D mixture ratio (1 + O/F).
KEROSENE_PROPELLANT_PER_FUEL = 1.0 + LCA_PARAMS["merlin_mixture_ratio"]["value"]
_k = LCA_PARAMS["bc_ei_kerosene"]
_k["propellant_basis"] = {s: _k[s] for s in ("value", "low", "high")}
for _s in ("value", "low", "high"):
    _k[_s] *= KEROSENE_PROPELLANT_PER_FUEL
_k["unit"] = "kg BC/kg fuel"
for _key in ("bc_ei_kerosene", "bc_ei_methane", "bc_ei_methane_esa", "bc_ei_methane_flare_median"):
    assert LCA_PARAMS[_key]["unit"] == "kg BC/kg fuel", f"{_key} is not on a per-kg-fuel basis"


def space_power_cases() -> dict:
    """Space solar power intensity [gCO2e/kWh]: base (RD2), low (RD1), high (RD2 with launch)."""
    p = {k: v["value"] for k, v in LCA_PARAMS.items()}
    return {"base": p["sbsp_rd2_g_per_kwh"] * (1 - p["sbsp_rd2_launch_share"]),
            "low": p["sbsp_rd1_g_per_kwh"] * (1 - p["sbsp_rd1_launch_share"]),
            "high": p["sbsp_rd2_g_per_kwh"]}


LCA_PARAMS["space_power_g_per_kwh"] = {"value": space_power_cases()["base"], "low": space_power_cases()["low"],
                                       "high": space_power_cases()["high"], "unit": "gCO2e/kWh", "source": "NASA OTPS 2024"}


def launch_site_water_stress(state: str) -> float:
    """Aqueduct water-stress score of a launch state."""
    key = f"ws_{state.lower()}"
    if key in LCA_PARAMS:
        return LCA_PARAMS[key]["value"]
    scores = [s["WS"] for s in tdcm_sites_base if s["state"] == state]
    if not scores:
        raise KeyError(f"no Aqueduct water-stress score for launch state {state}")
    return scores[0]


CONTEXT = {str(r["Macro"]).strip(): {"value": float(r["Value"]), "decimals": int(r["Decimals"]), "unit": r["Unit"],
                                     "statement": r["Statement"], "source": r["Source key"]}
           for r in _records("Manuscript_Context") if r.get("Macro")}


def orbital_manufacturing_t_per_mw(scalars: dict | None = None, lca: dict | None = None, mass_scale: float = 1.0) -> dict:
    """Manufacturing GHG of one module build [tCO2e per MW] by component."""
    s = SCALARS if scalars is None else scalars
    p = {k: v["value"] for k, v in LCA_PARAMS.items()} if lca is None else lca
    return {
        "it": s["gamma_embodied_it"],
        "battery": eclipse_hours(s) * KW_PER_MW / s["battery_dod"] * p["ef_battery"] / KG_PER_T,   # kWh/MW x kgCO2e/kWh -> t
        "power": p["space_power_g_per_kwh"] * HOURS_PER_YEAR * s["REFRESH_YEARS"] * KW_PER_MW / (G_PER_KG * KG_PER_T)
                 * (1.0 / (1.0 - eclipse_fraction(s["eclipse_ref_alt_km"])) if float(s["eclipse_storage"]) else 1.0),
        "structure": (MASS_PER_MW_TONS - s["array_specific_mass_t_per_mw"] - s["compute_mass_t_per_mw"]) * mass_scale * p["ef_aluminium"],
    }


def get_instance(name: str = "base", *, module_mass_t: float | None = None) -> dict:
    """Workbook inputs for instance I1 (base) or I2 (scaled)."""
    instance = "I2" if str(name).strip().lower() in {"scaled", "i2"} else "I1"
    module_mass_t = DEFAULT_MODULE_MASS_T if module_mass_t is None else float(module_mass_t)
    if module_mass_t not in MODULE_SIZES_T:
        raise ValueError(f"Module mass {module_mass_t:g} t is not a workbook case: {MODULE_SIZES_T}")
    options = build_launch_options(instance, module_mass_t)
    return {
        "instance_id": instance, "scalars": dict(SCALARS), "k_bom": SCALARS["k_bom"],
        "manufacturers": _manufacturers(instance), "factories": _factories(instance), "launch_sites": _launch_sites(instance),
        "launch_options": options, "eligible_launch_options": [o for o in options if o["optimization_eligible"]],
        "port_orbits": _ports(instance), "odc": _odc(instance), "tdcm_sites": [dict(s) for s in tdcm_sites_base],
        "module_mass_t": module_mass_t, "module_mw": module_mw(module_mass_t), "mass_per_mw_tons": effective_mass_per_mw(),
        "non_compute_mass_scale": 1.0,
        "reference_module_mass_t": MASS_PER_MW_TONS,
    }


BASE_SCENARIO = next(iter(SCENARIOS))
_S1 = SCENARIOS[BASE_SCENARIO]
ENABLED_CASES = {k: v for k, v in CASE_STUDY.items() if v["enabled"]}
BASE_CASE_TARGET_MW = min(v["target_mw"] for v in ENABLED_CASES.values())


def scenario_diff(name: str) -> dict:
    """Values of a scenario that differ from S1."""
    if name == BASE_SCENARIO:
        return {}
    return {k: v for k, v in SCENARIOS[name].items() if k not in _S1 or v != _S1[k]}


def required_instance(name: str) -> str:
    return "I2" if "I2" in str(SCENARIOS[name].get("instance_required", "I1")).upper() else "I1"


def scenario_target_mw(name: str) -> float:
    sc = SCENARIOS[name]
    if "target_headroom_multiple" in sc:
        inst, s = make_run(instance_id=required_instance(name), module_mass_t=DEFAULT_MODULE_MASS_T, target_mw=1.0,
                           scenario_name=name)
        return float(sc["target_headroom_multiple"]) * terrestrial_headroom_mw(inst, s)
    return float(sc["target_mw"])


def _launch_options(inst):
    """Each launch-option dict once (the two option lists share objects)."""
    return {id(o): o for o in inst["launch_options"] + inst["eligible_launch_options"]}.values()


def scale_launch_price(inst: dict, scalars: dict, factor: float) -> None:
    """Scale the Starship price per flight and the delta-v cost rate; other vehicles keep their prices."""
    for o in _launch_options(inst):
        if o["vehicle_id"] == STARSHIP["id"] and o["vc_v"] is not None:
            o["vc_v"] *= factor
    scalars["pi_dv"] *= factor


SCARCITY_KEYS = ("terrestrial_cap_share", "terrestrial_cap_mw", "water_stress_threshold", "water_stress_2050",
                 "queue_completion_rate", "restricted_sites")


def _site_ids(value) -> list[str]:
    """Site IDs from a workbook cell such as 'D01, D05; D14' (blank or 'none' = no sites)."""
    ids = [x for x in re.split(r"[,;\s]+", str(value or "").strip()) if x and x.lower() != "none"]
    unknown = set(ids) - {s["id"] for s in tdcm_sites_base}
    if unknown:
        raise ValueError(f"restricted_sites names unknown TDCM sites: {sorted(unknown)}")
    return ids


def screening_water_stress(site: dict, scalars: dict) -> float:
    """Water-stress score used for exclusion (worse of baseline and 2050 when water_stress_2050 = 1)."""
    if float(scalars.get("water_stress_2050", 0.0)):
        return max(float(site["WS"]), float(site["WS_2050"]))
    return float(site["WS"])


def site_admissible(site: dict, scalars: dict) -> bool:
    """True unless the site is water-stressed or in a region with a local restriction."""
    return screening_water_stress(site, scalars) < float(scalars["water_stress_threshold"]) and not site.get("restricted", False)


def terrestrial_headroom_mw(inst: dict, scalars: dict | None = None) -> float:
    """Terrestrial headroom K_T [MW]: admissible queue capacity, capped by any aggregate limit."""
    s = inst["scalars"] if scalars is None else scalars
    h = sum(float(d["CAPmax_d"]) for d in inst["tdcm_sites"] if site_admissible(d, s))
    cap = inst.get("terrestrial_cap_mw")
    return h if cap is None else min(h, float(cap))


def min_orbital_share(inst: dict, scalars: dict | None = None) -> float:
    """nu_min: 0 within the headroom, 1 - K_T / target above it."""
    return max(0.0, 1.0 - terrestrial_headroom_mw(inst, scalars) / float(inst["target_mw"]))


def is_scarcity_scenario(name: str) -> bool:
    return any(k in scenario_diff(name) for k in SCARCITY_KEYS)


def apply_changes(inst: dict, scalars: dict, diff: dict) -> tuple[dict, dict]:
    """Apply a dict of scenario keys to one run."""
    inst, s = deepcopy(inst), dict(scalars)
    for key in ("c_gamma", "carbon_price_in_cost", "electricity_price_escalation",
                "water_stress_threshold", "water_stress_2050", "queue_completion_rate"):
        if key in diff:
            s[key] = float(diff[key])
    if "restricted_sites" in diff:                # regions with active local data center restrictions
        ids = set(_site_ids(diff["restricted_sites"]))
        for site in inst["tdcm_sites"]:
            if site["id"] in ids:
                site["restricted"] = True
    if "terrestrial_cap_mw" in diff:              # aggregate limit on terrestrial capacity
        inst["terrestrial_cap_mw"] = float(diff["terrestrial_cap_mw"])
    if "launch_usd_per_kg" in diff:
        scale_launch_price(inst, s, float(diff["launch_usd_per_kg"]) / STARSHIP_USD_PER_KG)
    if float(diff.get("polar_starship_pad", 0.0)):   # hypothetical polar-capable Starship pad (S6)
        s["polar_starship_pad"] = 1.0
        hyp_sites = {l["site_id"] for l in site_vehicle_links if _hypothetical(l) and l["enabled"]}
        known = {x["id"] for x in inst["launch_sites"]}
        inst["launch_sites"] += [x for x in _launch_sites(None) if x["id"] in hyp_sites and x["id"] not in known]
        opts = build_launch_options(inst["instance_id"], inst["module_mass_t"], include_hypothetical=True)
        inst["launch_options"], inst["eligible_launch_options"] = opts, [o for o in opts if o["optimization_eligible"]]
    if "eclipse_storage" in diff:                 # dawn-dusk orbit: no eclipse batteries or array oversizing
        s["eclipse_storage"] = float(diff["eclipse_storage"])
        inst["mass_per_mw_tons"] = effective_mass_per_mw(s)
    if "mass_per_mw_scale" in diff:               # lighter non-compute mass; compute mass per MW unchanged
        inst["mass_per_mw_tons"] = scaled_mass_per_mw(inst["mass_per_mw_tons"], float(diff["mass_per_mw_scale"]), s)
        inst["non_compute_mass_scale"] = float(diff["mass_per_mw_scale"])
    inst["module_mw"] = inst["module_mass_t"] / inst["mass_per_mw_tons"]
    if "transfer_cost_scale" in diff:
        s["pi_dv"] *= float(diff["transfer_cost_scale"])
    if "it_hardware_cost_scale" in diff:          # same accelerators in both architectures
        s["C_IT_TDCM"] *= float(diff["it_hardware_cost_scale"])
        s["C_IT_ODCM"] *= float(diff["it_hardware_cost_scale"])
    if "pue_overhead_scale" in diff:
        s["kappa1"] *= float(diff["pue_overhead_scale"])
        s["kappa2"] *= float(diff["pue_overhead_scale"])
    if "water_intensity_scale" in diff:
        for site in inst["tdcm_sites"]:
            site["alpha"] *= float(diff["water_intensity_scale"])
    inst["scalars"] = s
    return inst, s


def _supply_scale(inst: dict, target_mw: float) -> float:
    """Replication factor of the Earth-side supply nodes so they never bind."""
    per_event = SCALARS["T_horizon"] / refresh_count(SCALARS["T_horizon"], SCALARS["REFRESH_YEARS"])
    supply_mw = per_event * min(sum(m["S_m"] for m in inst["manufacturers"]) / inst["k_bom"],
                                sum(f["CF_f"] for f in inst["factories"]))
    return float(max(1, math.ceil(SCALARS["supply_scale_headroom"] * target_mw / supply_mw)))


def _scale_to_target(inst: dict, scalars: dict, target_mw: float) -> tuple[dict, dict]:
    inst, s = deepcopy(inst), dict(scalars)
    inst["target_mw"] = float(target_mw)
    sc = _supply_scale(inst, target_mw)
    for m in inst["manufacturers"]:
        m["S_m"] *= sc
    for f in inst["factories"]:
        f["CF_f"] *= sc
    # Terrestrial capacity: regional active queue x completion rate, split among the model sites in the region.
    per_region = {}
    for site in inst["tdcm_sites"]:
        per_region.setdefault(site["queue_region"], []).append(site)
    for region, sites in per_region.items():
        for site in sites:
            site["CAPmax_d"] = QUEUE_GW[region] * MW_PER_GW * s["queue_completion_rate"] / len(sites)
    inst["supply_scale"] = sc
    inst["scalars"] = s
    return inst, s


def make_run(*, instance_id: str = "I1", module_mass_t: float, target_mw: float,
             scenario_name: str | None = None, changes: dict | None = None) -> tuple[dict, dict]:
    """Instance and scalars for one solve: scenario changes applied, then scaled to the target."""
    inst = get_instance("scaled" if instance_id == "I2" else "base", module_mass_t=module_mass_t)
    diff = dict(scenario_diff(scenario_name) if scenario_name else {}, **(changes or {}))
    if "terrestrial_cap_share" in diff:
        ref_mw = scenario_target_mw(scenario_name) if scenario_name and "terrestrial_cap_share" in scenario_diff(scenario_name) \
            else float(target_mw)
        diff.setdefault("terrestrial_cap_mw", float(diff.pop("terrestrial_cap_share")) * ref_mw)
    inst, s = apply_changes(inst, inst["scalars"], diff)
    return _scale_to_target(inst, s, target_mw)


# S1-S7 cost and technology scenarios; S8-S13 terrestrial scarcity
CORE_SCENARIOS = [n for n in SCENARIOS if not is_scarcity_scenario(n)]
SCARCITY_SCENARIOS = [n for n in SCENARIOS if is_scarcity_scenario(n)]
TECH_SCENARIO = CORE_SCENARIOS[-1]   # S7


def _cell(v):
    if isinstance(v, (list, tuple, set)):
        return ", ".join(map(str, v))
    if isinstance(v, dict):
        return "; ".join(f"{k}: {x}" for k, x in v.items())
    if isinstance(v, float) and not math.isfinite(v):
        return None
    if hasattr(v, "item"):                    # numpy scalar
        return v.item()
    return v


def save_table(name: str, rows: list[dict], *, description: str | None = None) -> None:
    """Write (or replace) one sheet of results/results.xlsx."""
    RESULTS_DIR.mkdir(exist_ok=True)
    book = openpyxl.load_workbook(RESULTS_FILE) if RESULTS_FILE.exists() else openpyxl.Workbook()
    if "Sheet" in book.sheetnames and len(book.sheetnames) == 1 and book["Sheet"].max_row == 1:
        del book["Sheet"]
    if name in book.sheetnames:
        del book[name]
    ws = book.create_sheet(name[:31])
    keys = list(dict.fromkeys(k for r in rows for k in r))
    start = 1
    if description:
        ws.cell(1, 1, description)
        start = 3
    for j, k in enumerate(keys, 1):
        ws.cell(start, j, k).font = openpyxl.styles.Font(bold=True)
    for i, r in enumerate(rows, start + 1):
        for j, k in enumerate(keys, 1):
            ws.cell(i, j, _cell(r.get(k)))
    ws.freeze_panes = ws.cell(start + 1, 1)
    order = ["Summary", "Cost_by_scale", "Scenarios", "Bounds", "Thresholds", "Parity_map", "Terrestrial_sensitivity", "Uncertainty", "MC_samples",
             "Frontiers", "Portfolios", "Size_sweep", "Cadence", "LCA", "LCA_cases", "LCA_thresholds", "LCA_sensitivity",
             "LCA_bc_vehicles", "LCA_bc_optimization", "Headroom", "Scarcity_sweep", "Inputs", "Run_info"]
    book._sheets.sort(key=lambda s: order.index(s.title) if s.title in order else len(order))
    book.save(RESULTS_FILE)


def load_table(name: str) -> list[dict]:
    """Rows of one results sheet as dicts (numbers stay numbers)."""
    if not RESULTS_FILE.exists():
        return []
    book = openpyxl.load_workbook(RESULTS_FILE, read_only=True, data_only=True)
    if name not in book.sheetnames:
        return []
    rows = list(book[name].iter_rows(values_only=True))
    start = 2 if rows and len(rows) > 1 and rows[1] == tuple(None for _ in rows[1]) else 0
    hdr = rows[start]
    return [{h: v for h, v in zip(hdr, r) if h is not None} for r in rows[start + 1:] if any(v is not None for v in r)]


if __name__ == "__main__":
    s = SCALARS
    print(f"Scalars: {len(s)}; module masses {MODULE_SIZES_T} t; effective specific mass {effective_mass_per_mw():.1f} t/MW")
    print(f"Compute ${s['C_IT_TDCM']:.2f}M/MW (TDCM) / ${s['C_IT_ODCM']:.2f}M/MW (ODCM); facility ${s['IC_PER_MW']:.2f}M/MW; "
          f"capex check ${s['epoch_capex_check_busd']:.1f}B/GW vs published ${s['epoch_capex_busd_per_gw']:.0f}B")
    print(f"Non-compute spacecraft ${s['noncompute_usd_per_kg']:,.0f}/kg ({s['noncompute_low']:,.0f}-{s['noncompute_high']:,.0f}); "
          f"e-waste ${s['eol_it_usd_per_t']:,.0f}/t ({s['eol_low']:,.0f} to {s['eol_high']:,.0f})")
    print(f"Starship ${STARSHIP_PRICE_MUSD:.0f}M, {STARSHIP_USD_PER_KG:,.0f}/kg, CO2e {STARSHIP['co2e_per_launch_t_base']:,.1f} t, "
          f"deluge {STARSHIP['water_ml_per_launch_base']:.3f} ML; pi_dv {s['pi_dv']:.2f} $M/(km/s)")
    for site in tdcm_sites_base:
        print(f"  {site['id']} {site['name']:<20} ${1000 * site['pi_e']:6.1f}/MWh  rho {site['rho']:.3f}  WS {site['WS']:.2f}  "
              f"LL {site['LL']:.2f} $M/MW")
