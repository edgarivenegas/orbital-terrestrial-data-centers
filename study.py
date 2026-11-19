"""
study.py -- runs every phase and writes results/results.xlsx and the figures.

    python study.py            all phases
    python study.py --report   rebuild Summary, Inputs, Cadence and figures from results.xlsx

Phases: 1 cost by scale; 2 scenarios S1-S13; 3 size sweep; 4 portfolios (multiobjective.py);
5 uncertainty (sensitivity.py); 6 LCA (lca.py); 7 terrestrial scarcity (scarcity.py); 8 report.
The Summary sheet lists every number quoted in the manuscript.
"""
from __future__ import annotations
import math
import os
import sys
import time
import numpy as np
import data
import figures
import multiobjective as moo
from data import SCALARS as S, load_table, save_table
from figures import ODCM_PARTS, TDCM_PARTS
from odcm import build_and_solve_odcm
from tdcm import build_and_solve_tdcm

GAP_ODCM, GAP_TDCM = 1e-6, 1e-7
SWEEP_SEED = 42
SWEEP_SIZES = int(data.SCALARS["sweep_sizes"])
SWEEP_MIN_MW, SWEEP_MAX_MW = data.SCALARS["sweep_min_mw"], data.SCALARS["sweep_max_mw"]
SIGMA = data.effective_mass_per_mw()
S7 = data.TECH_SCENARIO


def timed(name, func):
    """Run one study phase and return (result, wall-clock seconds)."""
    t0 = time.perf_counter()
    result = func()
    dt = time.perf_counter() - t0
    print(f"{name} done in {dt:.2f} s")
    return result, dt

def solve_pair(inst, sc):
    o = build_and_solve_odcm(inst, sc, verbose=False, mip_rel_gap=GAP_ODCM)
    t = build_and_solve_tdcm(inst, sc, verbose=False, mip_rel_gap=GAP_TDCM)
    if not (o["success"] and t["success"]):
        raise RuntimeError(f"solve failed at {inst['target_mw']} MW: {o['message']} / {t['message']}")
    m = inst["module_mass_t"]
    row = {"target_mw": inst["target_mw"], "module_mass_t": m, "module_mw": inst["module_mw"],
           "modules_per_launch": data.modules_per_starship(m), "payload_filled": data.modules_per_starship(m) * m / data.STARSHIP_PAYLOAD_T,
           "modules": o["demand_modules"], "launches_per_build": o["launches_per_build"], "launches_horizon": o["launches_horizon"],
           "launches_per_year": o["launches_per_year"], "odcm_cost_musd": o["objective"]}
    row.update({col: sum(o[k] for k in keys) for _, col, keys, _ in ODCM_PARTS})
    row.update({"odcm_ghg_t": o["objectives"]["ghg_tco2e_lifecycle"], "odcm_water_ml": o["objectives"]["water_ml_lifecycle"],
                "odcm_launch_sites": o["active_launch_sites"], "odcm_slots": o["active_odc"], "odcm_slot_alt_km": o["slot_altitudes_km"],
                "odcm_vehicles": sorted({data.launch_vehicles[k.split("|")[1]]["name"] for k in o["site_vehicle_launch_count"]}),
                "tdcm_cost_musd": t["objective"]})
    row.update({col: sum(t[k] for k in keys) for _, col, keys, _ in TDCM_PARTS})
    row.update({
        "tdcm_carbon_at_scc_musd": t["Z_carbon"],
        "tdcm_ghg_t": t["objectives"]["ghg_tco2e_lifecycle"],
        "tdcm_water_ml": t["objectives"]["water_ml_lifecycle"],
        "tdcm_sites": t["active_sites"],
        "ratio": o["objective"] / t["objective"],

        "odcm_variables": o["n_variables"],
        "odcm_integer_vars": o["n_integer"],
        "odcm_binary_vars": o["n_binary"],
        "odcm_constraints": o["n_constraints"],
        "odcm_nonzeros": o["matrix_nonzeros"],
        "odcm_gap": o["mip_gap"],
        "odcm_nodes": o["mip_node_count"],
        "odcm_setup_s": o["setup_s"],
        "odcm_solve_s": o["solve_s"],
        "odcm_total_s": o["total_s"],

        "tdcm_variables": t["n_variables"],
        "tdcm_integer_vars": t["n_integer"],
        "tdcm_binary_vars": t["n_binary"],
        "tdcm_constraints": t["n_constraints"],
        "tdcm_nonzeros": t["matrix_nonzeros"],
        "tdcm_gap": t["mip_gap"],
        "tdcm_nodes": t["mip_node_count"],
        "tdcm_setup_s": t["setup_s"],
        "tdcm_solve_s": t["solve_s"],
        "tdcm_total_s": t["total_s"],
    })
    return row


def run_scales():
    rows = []
    for m in data.MODULE_SIZES_T:
        for case in sorted(data.ENABLED_CASES.values(), key=lambda c: c["target_mw"]):
            inst, sc = data.make_run(module_mass_t=m, target_mw=case["target_mw"], scenario_name=data.BASE_SCENARIO)
            rows.append(solve_pair(inst, sc))
            r = rows[-1]
            print(
                f"  {case['target_mw']:>7,.0f} MW, {m:g} t: "
                f"ratio {r['ratio']:.3f} | "
                f"Orbital {r['odcm_solve_s']:.3f}s | Terrestrial {r['tdcm_solve_s']:.4f}s")
        print("\n")
    rows.sort(key=lambda r: (r["target_mw"], r["module_mass_t"]))
    save_table("Cost_by_scale", rows, description="Cost-optimal designs of both models at every capacity and module mass "
               "($M present value; GHG in tCO2e; water in ML)")
    return rows


def run_scenarios():
    """Every scenario at the default module mass; above the headroom the TDCM column is the cheapest feasible portfolio."""
    import scarcity
    rows = []
    for name in data.SCENARIOS:
        inst, sc = data.make_run(instance_id=data.required_instance(name), module_mass_t=data.DEFAULT_MODULE_MASS_T,
                              target_mw=data.scenario_target_mw(name), scenario_name=name)
        headroom = data.terrestrial_headroom_mw(inst, sc)
        extra = {"regions_admissible": sum(data.site_admissible(d, sc) for d in inst["tdcm_sites"]), "headroom_mw": headroom,
                 "min_orbital_share": data.min_orbital_share(inst, sc)}
        if headroom >= inst["target_mw"] - 1e-6:
            r = solve_pair(inst, sc)
            row = {"scenario": name, **{k: r[k] for k in ("target_mw", "odcm_cost_musd", "tdcm_cost_musd", "ratio",
                                                           "odcm_launch_vehicle_musd", "tdcm_sites")},
                   "tdcm_basis": "terrestrial only"}
        else:
            o = build_and_solve_odcm(inst, sc, verbose=False, mip_rel_gap=GAP_ODCM)
            if not o["success"]:
                raise RuntimeError(f"ODCM solve failed for {name}: {o['message']}")
            p = scarcity.portfolio(name, inst["target_mw"])
            row = {"scenario": name, "target_mw": inst["target_mw"], "odcm_cost_musd": o["objective"],
                   "tdcm_cost_musd": p["portfolio_cost_musd"], "ratio": o["objective"] / p["portfolio_cost_musd"],
                   "odcm_launch_vehicle_musd": o["Z_vehicle"], "tdcm_sites": p["terrestrial_sites"],
                   "tdcm_basis": f"best feasible portfolio: {p['terrestrial_mw']:,.0f} MW terrestrial + {p['orbital_mw']:,.0f} MW orbital"}
        rows.append({**row, **extra})
        print(f"  {name:<30} ratio {row['ratio']:.3f}  ({row['tdcm_basis']})")
    save_table("Scenarios", rows, description="Scenarios S1-S13 at the default module mass (cost-optimal designs). "
               "S8-S13 change only terrestrial availability; where the target exceeds the terrestrial headroom, "
               "tdcm_cost_musd is the best feasible portfolio (headroom on the ground, shortfall in orbit)")
    return rows


def run_size_sweep():
    """Cost-optimal ODCM for random capacities (log-uniform) at each module mass."""
    rng = np.random.default_rng(SWEEP_SEED)
    sizes = np.round(np.exp(rng.uniform(np.log(SWEEP_MIN_MW), np.log(SWEEP_MAX_MW), SWEEP_SIZES)), 1)
    rows = []
    for m in data.MODULE_SIZES_T:
        for tg in sizes:
            inst, sc = data.make_run(module_mass_t=m, target_mw=float(tg), scenario_name=data.BASE_SCENARIO)
            o = build_and_solve_odcm(inst, sc, objective="cost", verbose=False)
            row = {"target_mw": float(tg), "module_mass_t": m, "odcm_cost_musd": o["objective"],
                   "launches_per_build": o["launches_per_build"], "launches_per_year": o["launches_per_year"]}
            row.update({f"within_{cap:.0f}_per_yr": o["launches_per_year"] <= cap for cap, _ in data.cadence_tiers()})
            rows.append(row)
    save_table("Size_sweep", rows, description="Launches per year needed by random-capacity orbital designs")
    return rows


def cadence_rows():
    s7 = data.SCENARIOS[S7]["mass_per_mw_scale"]
    m = data.DEFAULT_MODULE_MASS_T
    full = max(data.MODULE_SIZES_T, key=lambda x: data.modules_per_starship(x) * x)
    return [{"tier": lab, "launches_per_yr": cap,
             f"gw_inclined_LEO_{SIGMA:.0f}_t_per_MW_{m:g}_t": data.deployable_gw(cap, SIGMA, m),
             f"gw_inclined_LEO_{SIGMA:.0f}_t_per_MW_{full:g}_t": data.deployable_gw(cap, SIGMA, full),
             f"gw_dawn_dusk_{data.MASS_PER_MW_TONS:.0f}_t_per_MW_{m:g}_t": data.deployable_gw(cap, data.MASS_PER_MW_TONS, m),
             f"gw_lighter_modules_{data.scaled_mass_per_mw(SIGMA, s7):.0f}_t_per_MW_{m:g}_t": data.deployable_gw(cap, data.scaled_mass_per_mw(SIGMA, s7), m)}
            for cap, lab in data.cadence_tiers()]

M: dict[str, tuple[str, str, str]] = {}
WORDS = {"0": "Zero", "1": "One", "2": "Two", "3": "Three", "4": "Four", "5": "Five", "6": "Six", "7": "Seven", "8": "Eight", "9": "Nine"}
def fmt(x, d=0):
    return f"{x:,.{d}f}"


def auto(x):
    """Sensible precision for a cost per MW or similar quantity."""
    a = abs(x)
    return fmt(x, 0) if a >= 10 else fmt(x, 1) if a >= 1 else fmt(x, 2) if a >= 0.01 else "$<$0.01"

def put(name, value, d=0, unit="", meaning=""):
    if not name.isalpha():
        raise ValueError(f"macro names must be letters only: {name}")
    text = value if isinstance(value, str) else (auto(value) if d is None else fmt(value, d))
    if not isinstance(value, str) and text.startswith("-"):
        text = "\\ensuremath{-}" + text[1:]
    M[name] = (text, unit, meaning)

def word(s: str) -> str:
    return "".join(WORDS.get(c, c) for c in s)

def inputs_rows():
    """Principal inputs (name, value, sources, class E/D/A/U/S) for Appendix Table 12."""
    st = data.STARSHIP
    tiers = data.cadence_tiers()
    sp = data.LCA_PARAMS["space_power_g_per_kwh"]
    return [
        ("Discount rate; horizon; hardware life", f"{100 * S['discount_r']:.0f}%; {S['T_horizon']:.0f} yr; {S['REFRESH_YEARS']:.0f} yr", "OMB2003; EpochAI2026", "A"),
        ("Compute hardware (ODCM servers; TDCM servers and network)", f"${S['C_IT_ODCM']:.2f}M; ${S['C_IT_TDCM']:.2f}M per MW", "EpochAI2026", "D"),
        ("Common IT hardware cost multiplier",
         f"{1 - S['compute_cost_mc_spread']:.1f}-{1 + S['compute_cost_mc_spread']:.1f}, one draw for both models", "", "U"),
        ("Facility capital; maintenance", f"${S['IC_PER_MW']:.2f}M per MW; ${S['MC_PER_MW']:.2f}M per MW-yr", "EpochAI2026", "D"),
        ("Starship price (contract value); design payload", f"${data.STARSHIP_PRICE_MUSD:.1f}M; {data.STARSHIP_PAYLOAD_T:.0f} t", "Voyager2026; SpaceX2026S1", "E"),
        ("Authorized Starship cadence", f"{tiers[0][0]:,.0f} per yr", "FAA2026LC39A; DAF2025SLC37; FAA2025Starbase", "E"),
        ("Starship cadence: 2030 analyst forecast (main); SpaceX 2030 target", f"{tiers[1][0]:,.0f}; {tiers[2][0]:,.0f} per yr",
         "GS2026Starship; SpaceX2026Cadence", "S"),
        ("Non-compute spacecraft (median of estimates; range)", f"${S['noncompute_usd_per_kg']:,.0f}/kg; ${S['noncompute_low']:,.0f}-{S['noncompute_high']:,.0f}/kg",
         "ArsTechnica2019Starlink; NASA2023OTPSDebris; NewSpaceEconomy2026; StarlinkCost; MotleyFool2024; IDA2023", "U"),
        ("E-waste treatment, terrestrial IT (range)", f"${S['eol_it_usd_per_t']:,.0f}/t; from a net recovery of ${-S['eol_low']:,.0f}/t to ${S['eol_high']:,.0f}/t", "GEM2024; CalRecycle2025", "E"),
        ("Compute hardware mass", f"{S['compute_mass_t_per_mw']:.1f} t/MW", "HPE2026GB200", "D"),
        ("Base specific mass; array share", f"{data.MASS_PER_MW_TONS:.0f} t/MW; {S['array_mass_fraction']:.2f}", "Gaalema2026; Luo2026", "A"),
        ("Eclipse altitude; battery", f"{S['eclipse_ref_alt_km']:.0f} km; {S['battery_specific_energy_kwh_per_kg']:.2f} kWh/kg at {100 * S['battery_dod']:.0f}% DoD",
         "NASA2026SOA; Bugga2021; JPL2017Energy", "A"),
        ("Transfer Isp", f"{S['transfer_isp_s']:.0f} s", "Wertz2011", "E"),
        ("Deorbit target perigee", f"{S['deorbit_perigee_km']:.0f} km", "", "A"),
        ("Starship launch emissions; deluge water", f"{st['co2e_per_launch_t_base']:,.0f} tCO2e; {st['water_ml_per_launch_base']:.2f} ML", "Ohs2025; FAA2023Deluge", "D"),
        ("Space power intensity (excl. launch)", f"{sp['value']:.1f} gCO2e/kWh", "NASA2024SBSP", "E"),
        ("Electricity price", f"{S['price_base_year']:.0f} hub averages", "EIA2026ICE", "D"),
        ("Grid emissions and renewable share; water stress", "eGRID2023 subregions; Aqueduct 4.0 state scores", "EPA2025eGRID; WRI2023", "E"),
        ("On-site WUE (U.S. average)", f"{S['wue_us_average']:.2f} L/kWh", "LBNL2024DC", "E"),
        ("Site capacity", f"queue x {100 * S['queue_completion_rate']:.0f}% (S11, S13: "
         f"{100 * data.SCENARIOS[data.SCARCITY_SCENARIOS[-1]]['queue_completion_rate']:.1f}%)", "LBNL2024Queue; LBNL2025Queue", "D"),
        ("Water-stress exclusion threshold (S9, S10, S13)",
         f"{S['water_stress_threshold']:.0f} ({data.SCENARIOS[data.SCARCITY_SCENARIOS[-1]]['water_stress_threshold']:.0f})", "WRI2023", "A"),
        ("Land", f"{data.LAND_ACRES_PER_MW:.2f} acre/MW; ${data.LAND_PRICES['other']:.2f}-{max(data.LAND_PRICES.values()):.2f}M/acre",
         "NAHB2026Land; CampusAWS2025; CampusMeta2024; CampusMeta2026; CampusQL2024; CampusVantage2025", "D"),
        ("Water price", f"${S['c_w_usd_per_m3']:.2f}/m3", "EPA2024WaterSense; Bluefield2026", "D"),
        ("Embodied carbon, IT; building", f"{S['gamma_embodied_it']:,.0f}; {S['gamma_embodied_structure']:,.0f} tCO2e/MW", "ADW2025; Acun2023", "D"),
        ("Social cost of carbon (S4; 2020 dollars)", f"${S['c_gamma']:.0f}/tCO2", "EPA2023SCGHG", "S"),
        ("Third-party launch costs (S2; S7, MC low)", f"${S['launch_usd_per_kg_projection']:.0f}/kg; ${S['launch_price_reuse_musd']:.0f}M per flight (${S['launch_usd_per_kg_target']:.0f}/kg)",
         "Suncatcher2025; Jones2026SHL; ArsTechnica2026Reuse", "S"),
        ("Expendable Starship, third-party (MC high)", f"${S['launch_price_expendable_musd']:.0f}M", "ArsTechnica2024Starship", "U"),
        ("Launch-site activation fees; supplier and integrator capacities", "one fee per site used; structural, above every studied requirement", "", "A"),
        ("Port orbits and orbital slots", "routing nodes, no cost or capacity", "", "A"),
    ]


def report():
    """Every number and table the manuscript quotes, from results/results.xlsx."""
    M.clear()
    sc_rows, scen, bounds = load_table("Cost_by_scale"), load_table("Scenarios"), load_table("Bounds")
    thr, unc, front = load_table("Thresholds"), load_table("Uncertainty"), load_table("Frontiers")
    lca_rows, lca_cases, lca_thr, sweep = load_table("LCA"), load_table("LCA_cases"), load_table("LCA_thresholds"), load_table("Size_sweep")
    targets = sorted({r["target_mw"] for r in sc_rows})
    masses = data.MODULE_SIZES_T
    mdef, base_mw, max_mw = data.DEFAULT_MODULE_MASS_T, targets[0], targets[-1]
    get = lambda tg, m: next(r for r in sc_rows if r["target_mw"] == tg and r["module_mass_t"] == m)
    ref = get(base_mw, mdef)
    o, t = ref["odcm_cost_musd"], ref["tdcm_cost_musd"]
    ratios = [r["ratio"] for r in sc_rows]

    put("NumScales", len(targets), 0, "", "Capacities compared")
    put("NumMasses", len(masses), 0, "", "Module masses compared")
    put("NumCases", len(sc_rows), 0, "", "Capacity x module-mass cases")
    put("ScaleList", ", ".join(f"{fmt(x)}~MW" for x in targets), unit="MW", meaning="Capacities")
    put("MassList", ", ".join(fmt(x) for x in masses), unit="t", meaning="Module masses")
    put("MassMin", masses[0], 0, "t"), put("MassMax", masses[-1], 0, "t"), put("MassDefault", mdef, 0, "t")
    put("BaseMW", base_mw, 0, "MW", "Base capacity"), put("MaxMW", max_mw, 0, "MW", "Largest capacity")
    put("MaxGW", max_mw / data.MW_PER_GW, 0, "GW")
    put("NumSites", len(data.tdcm_sites_base), 0, "", "Candidate U.S. regions")
    put("Horizon", S["T_horizon"], 0, "yr"), put("Refresh", S["REFRESH_YEARS"], 0, "yr"), put("Builds", S["refresh_cycles"], 0)
    put("DiscountPct", 100 * S["discount_r"], 0, "%")
    r_, n_ = S["discount_r"], S["REFRESH_YEARS"]
    yrs = lambda v: ", ".join(fmt(x, 0) for x in v[:-1]) + (", and " if len(v) > 2 else " and ") + fmt(v[-1], 0)
    put("BuildYears", yrs(data.build_years(S["T_horizon"], n_)), meaning="Years of IT purchases and module builds")
    put("RetireYears", yrs(data.retire_years(S["T_horizon"], n_)), meaning="Years of IT retirement and module deorbit")
    put("RefreshMult", data.refresh_multiplier(S["T_horizon"], n_, r_), 3, "", "PV of one unit spent at every build")
    put("Annuity", data.annuity_factor(S), 3, "", "Annuity factor")

    put("RatioMin", min(ratios), 2, "x", "Lowest ODCM/TDCM cost ratio across all cases")
    put("RatioMax", max(ratios), 2, "x", "Highest ODCM/TDCM cost ratio across all cases")
    put("RatioBase", ref["ratio"], 2, "x", "Cost ratio at the base capacity")
    put("OCostBase", o, 0, "$M", "ODCM cost at the base capacity"), put("TCostBase", t, 0, "$M", "TDCM cost at the base capacity")
    put("GapBaseB", (o - t) / data.MUSD_PER_BUSD, 1, "$B", "Extra cost of orbital capacity at the base capacity")
    put("NoLaunchRatio", (o - ref["odcm_launch_vehicle_musd"]) / t, 2, "x", "Cost ratio with the launch bill set to zero")
    put("OComputeShare", 100 * ref["odcm_compute_musd"] / o, 1, "%", "Compute hardware share of ODCM cost")
    put("TComputeShare", 100 * ref["tdcm_compute_musd"] / t, 0, "%", "Compute hardware share of TDCM cost")
    put("LaunchNoncomputeShare", 100 * (ref["odcm_launch_vehicle_musd"] + ref["odcm_noncompute_musd"]) / o, 0, "%", "Launch and non-compute spacecraft share of ODCM cost")
    names = {s["id"]: s["name"] for s in data.tdcm_sites_base}
    sites_all = {s for r in sc_rows for s in str(r["tdcm_sites"]).split(", ")}
    put("TDCMSite", " and ".join(sorted(names[s] for s in sites_all)), meaning="Region(s) chosen by the cost-optimal TDCM")
    excl = [s["name"] for s in data.tdcm_sites_base if s["WS"] >= S["water_stress_threshold"]]
    put("ExcludedSites", " and ".join(excl), meaning="Regions excluded for water stress")
    put("ExcludedVerb", "is" if len(excl) == 1 else "are")
    put("WSThreshold", S["water_stress_threshold"], 0, "score")
    for lab, col, _, _ in ODCM_PARTS + TDCM_PARTS:
        key = "O" if col.startswith("odcm") else "T"
        put(key + "".join(w.capitalize() for w in lab.replace("-", " ").split()) + "PerMW", ref[col] / base_mw, None, "$M/MW",
            f"{'ODCM' if key == 'O' else 'TDCM'} {lab.lower()} per MW at the base capacity")
    put("OPerMW", o / base_mw, 0, "$M/MW", "ODCM cost per MW"), put("TPerMW", t / base_mw, 0, "$M/MW", "TDCM cost per MW")
    put("CarbonCostBase", ref["tdcm_carbon_at_scc_musd"], 0, "$M", "Terrestrial carbon at the social cost of carbon")
    lmax = {m: get(max_mw, m)["launches_per_build"] for m in masses}
    put("LaunchesMaxFull", lmax[masses[-1]], 0, "launches", "Launches per build at the largest capacity, full payloads")
    put("LaunchesMaxDefault", lmax[mdef], 0, "launches", "Launches per build at the largest capacity, default modules")
    put("ExtraLaunchPct", 100 * (lmax[mdef] / lmax[masses[-1]] - 1), 0, "%", "Extra launches with the default module mass")
    put("FullPerLaunchSmall", data.modules_per_starship(masses[0]), 0), put("FullPerLaunchLarge", data.modules_per_starship(masses[-1]), 0)
    put("DefaultPerLaunch", data.modules_per_starship(mdef), 0)
    put("DefaultPayload", data.modules_per_starship(mdef) * mdef, 0, "t")
    put("Payload", data.STARSHIP_PAYLOAD_T, 0, "t"), put("LaunchPriceM", data.STARSHIP_PRICE_MUSD, 0, "$M")
    put("IntLo", min(r["odcm_integer_vars"] for r in sc_rows), 0), put("IntHi", max(r["odcm_integer_vars"] for r in sc_rows), 0)
    put("BinO", max(r["odcm_binary_vars"] for r in sc_rows), 0)
    put("ConsLo", min(r["odcm_constraints"] for r in sc_rows), 0), put("ConsHi", max(r["odcm_constraints"] for r in sc_rows), 0)

    run = load_table("Run_info")[0]
    fallback = machine()
    cpu = run.get("cpu") or fallback["cpu"]
    cores = run.get("cores") or fallback["cores"]
    memory_gb = run.get("memory_gb")
    if memory_gb is None or (isinstance(memory_gb, float) and not np.isfinite(memory_gb)):
        memory_gb = fallback["memory_gb"]
    os_name = run.get("os") or fallback["os"]
    python_ver = run.get("python") or fallback["python"]
    scipy_ver = run.get("scipy") or fallback["scipy"]
    highs_ver = run.get("highs") or fallback["highs"]

    put("MachineCPU", f"{cores}-core {cpu}".replace("(R)", "").replace("@", "at"),)

    if memory_gb is None:
        put("MachineMem", "not reported", unit="GB")
    else:
        put("MachineMem", memory_gb, 1, "GB")
    put("MachineOS", os_name)
    put("SoftPython", python_ver)
    put("SoftSciPy", scipy_ver)
    put("SoftHiGHS", highs_ver)
    put("StudyRuntime", run["total_study_s"], 1, "s", "Wall-clock time of the full study")
    put("MsHi", 1000 * max(r["odcm_solve_s"] for r in sc_rows), 0, "ms", "Maximum ODCM solve time across scale cases")
    put("MsTMax", 1000 * max(r["tdcm_solve_s"] for r in sc_rows), 1, "ms", "Maximum TDCM solve time across scale cases (HiGHS presolve, no branching)")
    put("TNodesMax", max(r["tdcm_nodes"] for r in sc_rows), 0, "", "Largest TDCM branch-and-bound node count across scale cases")
    put("SlotAlts", ", ".join(sorted({str(r["odcm_slot_alt_km"]) for r in sc_rows})), meaning="Altitudes (km) of the slots the cost-optimal ODCM occupies")

    put("SigmaEff", SIGMA, 0, "t/MW", "Effective specific mass with eclipse storage")
    put("SigmaExact", SIGMA, 2, "t/MW", "Effective specific mass with eclipse storage, as used in the code")
    put("EclipseHours", data.eclipse_hours(), 3, "h", "Longest eclipse at the reference altitude (eta x orbital period)")
    put("PeriodMin", 60 * data.orbital_period_hours(), 1, "min", "Orbital period at the reference altitude")
    put("LaunchReuseM", S["launch_price_reuse_musd"], 0, "$M", "Third-party cost per flight of a fully reused Starship")
    put("ArrayTPerMW", S["array_specific_mass_t_per_mw"], 0, "t/MW")
    mb = data.mass_balance_t_per_mw()
    put("MassArrays", mb["solar_arrays"], 1, "t/MW", "Solar arrays per MW, including area that recharges the batteries")
    put("MassBatteries", mb["batteries"], 1, "t/MW", "Eclipse batteries per MW")
    put("EolMult", data.eol_multiplier(S["T_horizon"], S["REFRESH_YEARS"], S["discount_r"]), 3, "", "PV of one unit spent at every retirement")
    put("StructTPerMW", data.MASS_PER_MW_TONS - S["array_specific_mass_t_per_mw"] - S["compute_mass_t_per_mw"], 1, "t/MW",
        "Structure, radiators, avionics and propulsion per MW (base specific mass less arrays and compute)")
    put("SigmaBase", data.MASS_PER_MW_TONS, 0, "t/MW", "Base specific mass")
    put("EclipseFrac", data.eclipse_fraction(), 2), put("EclipseAlt", S["eclipse_ref_alt_km"], 0, "km")
    put("BatteryKWhKg", S["battery_specific_energy_kwh_per_kg"], 2, "kWh/kg"), put("DoDPct", 100 * S["battery_dod"], 0, "%")
    put("ArrayShare", S["array_mass_fraction"], 2), put("ArrayWkg", 1e6 / (S["array_specific_mass_t_per_mw"] * data.KG_PER_T), 0, "W/kg")
    put("ComputeMass", S["compute_mass_t_per_mw"], 1, "t/MW"), put("NoncomputePrice", S["noncompute_usd_per_kg"], 0, "$/kg")
    put("NoncomputeLow", S["noncompute_low"], 0, "$/kg"), put("NoncomputeHigh", S["noncompute_high"], 0, "$/kg")
    put("NoncomputeEstimates", sum(e["used"] for e in data.noncompute_cost_estimates()), 0)
    put("OneWebPerKg", next(e["usd_per_kg"] for e in data.noncompute_cost_estimates() if not e["used"]), 0, "$/kg")
    put("NoncomputePerMWBuild", S["noncompute_usd_per_kg"] * (SIGMA - S["compute_mass_t_per_mw"]) * data.KG_PER_T / data.USD_PER_MUSD, 1, "$M/MW")
    put("EwasteRate", S["eol_it_usd_per_t"], 0, "$/t"), put("EwasteLowAbs", abs(S["eol_low"]), 0, "$/t", "Magnitude of the negative e-waste low bound (net of recovered value)"), put("EwasteHigh", S["eol_high"], 0, "$/t")
    put("ITCostODCM", S["C_IT_ODCM"], 2, "$M/MW"), put("ITCostTDCM", S["C_IT_TDCM"], 2, "$M/MW")
    put("FacilityCost", S["IC_PER_MW"], 2, "$M/MW"), put("EpochCapexCheck", S["epoch_capex_check_busd"], 1, "$B/GW")
    put("EpochCapex", S["epoch_capex_busd_per_gw"], 0, "$B/GW")
    put("Isp", S["transfer_isp_s"], 0, "s"), put("DeorbitPerigee", S["deorbit_perigee_km"], 0, "km")
    put("DvRate", S["pi_dv"], 1, "$M per km/s")
    put("LaunchCOtwo", data.STARSHIP["co2e_per_launch_t_base"], 0, "tCO2e"), put("DelugeML", data.STARSHIP["water_ml_per_launch_base"], 2, "ML")
    put("GreenLaunchGap", 100 * abs(1 - data.STARSHIP["co2e_per_launch_t_base"] / data.CONTEXT["CtxGreenLaunch"]["value"]), 0, "%")
    put("Approved", data.cadence_tiers()[0][0], 0, "launches/yr")
    put("ExpendableM", S["launch_price_expendable_musd"], 0, "$M")
    put("CadenceMain", data.cadence_tiers()[1][0], 0, "launches/yr", "Starship launches per year, 2030 analyst forecast (main)")
    put("CadenceCompany", data.cadence_tiers()[2][0], 0, "launches/yr", "Starship launches per year, SpaceX 2030 target")
    put("ProjKg", S["launch_usd_per_kg_projection"], 0, "$/kg"), put("TargetKg", S["launch_usd_per_kg_target"], 0, "$/kg")
    put("WUE", S["wue_us_average"], 2, "L/kWh"), put("QueuePct", 100 * S["queue_completion_rate"], 0, "%")
    put("QueueGW", sum(v for k, v in data.QUEUE_GW.items() if any(s["queue_region"] == k for s in data.tdcm_sites_base)), 0, "GW",
        "Active queue in the modeled regions")
    va = [float(r["Price ($M/acre)"]) for r in data._records("TDCM_LandDeals") if r["State"] == "Virginia"]
    put("LandVALo", min(va), 1, "$M/acre"), put("LandVAHi", max(va), 1, "$M/acre")
    put("LandAcres", data.LAND_ACRES_PER_MW, 2, "acre/MW"), put("NumCampuses", len(data._records("TDCM_LandCampuses")), 0)
    pue = [1 + S["kappa1"] * s["CDD"] + S["kappa2"] for s in data.tdcm_sites_base]
    put("PUELo", min(pue), 2), put("PUEHi", max(pue), 2)
    put("ITLoadLow", S["embodied_itload_low"], 0, "tCO2e/MW"), put("ITLoadHigh", S["embodied_itload_high"], 0, "tCO2e/MW")
    put("SCC", S["c_gamma"], 0, "$/tCO2e")
    put("WaterRate", S["c_w_usd_per_m3"], 2, "$/m3")
    lp = data.LCA_PARAMS
    put("StratFraction", 100 * lp["strat_fraction"]["value"], 0, "%"), put("StratMultiple", lp["strat_bc_multiplier"]["value"], 0, "x")
    put("BCflareMean", data.G_PER_KG * lp["bc_ei_methane"]["value"], 2, "g/kg"), put("BCflareMedian", data.G_PER_KG * lp["bc_ei_methane_flare_median"]["value"], 2, "g/kg")
    put("BCesaIndex", data.G_PER_KG * lp["bc_ei_methane_esa"]["value"], 2, "g/kg fuel"), put("BCcommon", data.G_PER_KG * lp["bc_ei_methane"]["high"], 1, "g/kg fuel")
    put("BCesaProp", data.G_PER_KG * lp["bc_ei_methane_esa"]["propellant_basis"], 0, "g/kg propellant")
    put("BCcommonProp", data.G_PER_KG * lp["bc_ei_methane"]["high_propellant_basis"], 0, "g/kg propellant")
    put("PropPerFuel", data.METHANE_PROPELLANT_PER_FUEL, 3, "kg propellant/kg CH4", "Starship propellant per kg of methane (Ohs et al. 2025)")
    put("SBSPLo", lp["sbsp_rd1_g_per_kwh"]["value"], 1, "gCO2e/kWh"), put("SBSPHi", lp["sbsp_rd2_g_per_kwh"]["value"], 1, "gCO2e/kWh")
    put("SBSPLaunchLo", 100 * lp["sbsp_rd1_launch_share"]["value"], 0, "%"), put("SBSPLaunchHi", 100 * lp["sbsp_rd2_launch_share"]["value"], 0, "%")
    put("SpacePower", lp["space_power_g_per_kwh"]["value"], 1, "gCO2e/kWh")
    bl, bh = lp["ef_battery"]["low"], lp["ef_battery"]["high"]
    put("BatteryEFLo", bl, 0, "kgCO2e/kWh"), put("BatteryEFHi", bh, 0, "kgCO2e/kWh")
    put("MCN", sensitivity_n(unc), 0), put("SimplexO", moo_steps("ODCM"), 0), put("SimplexT", moo_steps("TDCM"), 0)
    put("LexTolExp", -round(math.log10(moo.LEX_TOL)), 0), put("AugExp", -round(math.log10(moo.DEFAULT_RHO)), 0)
    put("FloorExp", -round(math.log10(moo.WEIGHT_FLOOR)), 0), put("ParetoTolExp", -round(math.log10(moo.PARETO_TOL)), 0), put("HVRef", 1 + moo.REF_PAD, 1)
    put("ShareStep", moo.SHARES[1], 1)
    put("SweepSizes", SWEEP_SIZES, 0), put("SweepLoMW", SWEEP_MIN_MW, 0, "MW"), put("SweepHiGW", SWEEP_MAX_MW / data.MW_PER_GW, 0, "GW")
    for k, v in data.CONTEXT.items():
        put(k, v["value"], v["decimals"], v["unit"], v["statement"])

    for r in scen:
        put("Ratio" + word(r["scenario"].split()[0]), r["ratio"], 2, "x", f"Cost ratio, {r['scenario']}")
    b = {r["case"]: r for r in bounds}
    put("UnsourcedRatio", b["Remove all unsourced"]["ratio"], 2, "x", "Cost ratio with every unsourced orbital cost removed")
    put("BestCaseRatio", b["Orbital best case"]["ratio"], 2, "x", "Orbital best-case cost ratio")
    tv = {r["threshold"]: r for r in thr}
    pp = tv["Launch price, unsourced removed"]["value"]
    put("ParityPrice", pp * data.USD_PER_MUSD / (data.STARSHIP_PAYLOAD_T * data.KG_PER_T) if pp else float("nan"), 0, "$/kg",
        "Launch price for parity once unsourced costs are removed")
    sm = tv["Specific mass, unsourced removed"]["value"]
    if sm is not None:
        put("ParityMass", data.scaled_mass_per_mw(SIGMA, sm), 0, "t/MW", "Specific mass for parity once unsourced costs are removed")
    put("MassBestRatio", tv["Specific mass, unsourced removed"]["best_ratio_in_range"], 2, "x",
        "Cost ratio with unsourced costs removed and non-compute mass cut to the lower end of the search range")
    import sensitivity
    lo_scale = next(r for n, _, r, _ in sensitivity.BREAKEVEN if n == "Specific mass, unsourced removed")[0]
    put("MassScaleMinPct", 100 * lo_scale, 0, "%", "Lowest non-compute mass searched, % of base")
    put("SiteFeeSharePct", 100 * ref["odcm_site_fees_musd"] / o, 1, "%", "Launch-site fee share of ODCM cost")
    put("SiteFeeZeroRatio", b["Remove site_fees"]["ratio"], 2, "x", "Cost ratio with launch-site fees set to zero")
    pm = min(load_table("Parity_map"), key=lambda r: r["ratio"])
    put("ParityMapMin", pm["ratio"], 2, "x", "Lowest cost ratio on the parity map")
    put("ParityMapNoncompute", pm["noncompute_usd_per_kg"], 0, "$/kg", "Non-compute spacecraft cost at the parity-map minimum")
    put("ParityMapLaunch", pm["launch_usd_per_kg"], 0, "$/kg", "Launch price at the parity-map minimum")
    # Closed-form parity rule: at fixed design the cost ratio is affine in the two per-kg prices.
    pmap = load_table("Parity_map")
    A = np.array([[1.0, r["launch_usd_per_kg"], r["noncompute_usd_per_kg"]] for r in pmap])
    yv = np.array([r["ratio"] for r in pmap])
    coef, *_ = np.linalg.lstsq(A, yv, rcond=None)
    fit_err = float(np.abs(A @ coef - yv).max())
    assert fit_err < 1e-6, f"parity map is not affine (max error {fit_err})"
    r0, kL, kN = (float(v) for v in coef)
    put("ParityFloor", r0, 2, "x", "Cost ratio with free launch and free non-compute spacecraft (affine parity rule)")
    put("ParityPerHundredLaunch", 100 * kL, 3, "x", "Cost-ratio increase per $100/kg of launch price")
    put("ParityPerHundredNC", 100 * kN, 3, "x", "Cost-ratio increase per $100/kg of non-compute spacecraft cost")
    put("ParityLaunchWeight", kL / kN, 2, "x", "Weight of $1/kg of launch relative to $1/kg of non-compute spacecraft")
    put("ParityLaunchAtNCLow", (1 - r0 - kN * pm["noncompute_usd_per_kg"]) / kL, 0, "$/kg",
        "Launch price for parity at the parity-map minimum non-compute cost")
    put("ParityNCAtLaunchLow", (1 - r0 - kL * pm["launch_usd_per_kg"]) / kN, 0, "$/kg",
        "Non-compute cost for parity at the parity-map minimum launch price")
    put("StarshipPerKg", data.STARSHIP_USD_PER_KG, 0, "$/kg", "Disclosed Starship price per kg of full payload")
    put("NonComputeOverT", ref["odcm_noncompute_musd"] / t, 2, "x", "Non-compute spacecraft cost relative to the whole TDCM cost")
    lo_nc, mo_nc, hi_nc = S["noncompute_low"], S["noncompute_usd_per_kg"], S["noncompute_high"]
    put("NoncomputeAbovePct", 100 * (hi_nc - mo_nc) / (hi_nc - lo_nc), 0, "%", "Triangular probability mass of the non-compute cost above its mode")
    put("NoncomputeRangeFactor", hi_nc / lo_nc, 1, "x", "High-to-low ratio of the non-compute spacecraft cost range")

    u = {r["metric"]: r for r in unc}
    for key, nm in (("cost_ratio", "MCCost"), ("ghg_ratio", "MCGHG"), ("water_ratio", "MCWater")):
        dp = 3 if key == "water_ratio" else 2
        put(nm + "Pfive", u[key]["p5"], dp, "x", f"Monte Carlo 5th percentile of the {key.replace('_', ' ')}")
        put(nm + "Pninetyfive", u[key]["p95"], dp, "x", f"Monte Carlo 95th percentile of the {key.replace('_', ' ')}")
        put(nm + "Below", 100 * u[key]["share_below_1"], 0, "%", f"Share of samples with {key.replace('_', ' ')} below 1")
    below = u["cost_ratio"]["share_below_1"]
    put("MCParityText", "no sampled realization reached cost parity with terrestrial deployment" if below == 0 else
        f"{fmt(100 * below, 0)}\\% of sampled realizations reached cost parity with terrestrial deployment",
        meaning="Monte Carlo samples with an orbital/terrestrial cost ratio of 1 or less")
    sp = {r["metric"].split("_vs_")[1]: r["mean"] for r in unc if r["metric"].startswith("spearman_cost_ratio")}
    top = max(sp, key=lambda k: abs(sp[k]))
    put("SpearmanTop", sp[top], 2, "", "Largest Spearman correlation with the cost ratio")
    name = data.UNSOURCED_INPUTS[top]["input"].split(" (")[0]
    proper = {w for v in data.launch_vehicles.values() for w in v["name"].split()}
    put("SpearmanTopName", name if name.split()[0] in proper else name[0].lower() + name[1:])
    put("MCCostPfifty", u["cost_ratio"]["p50"], 2, "x", "Monte Carlo median cost ratio")
    for key, nm in (("noncompute_cost", "SpearmanNoncompute"), ("launch_price", "SpearmanLaunch"), ("compute_cost", "SpearmanCompute")):
        put(nm, sp[key], 2, "", f"Spearman correlation of the cost ratio with {data.UNSOURCED_INPUTS[key]['input'].split(' (')[0]}")

    f = {r["case"]: r for r in front}
    put("HVall", 100 * f["Baseline"]["hv_share_added_by_orbital"], 0, "%", "Hypervolume added by orbital capacity, mixed portfolios")
    pure = [r["hv_share_added_by_orbital"] for r in front if r["comparison"] == "pure architectures"]
    put("HVscenLo", 100 * min(pure), 0, "%"), put("HVscenHi", 100 * max(pure), 0, "%")
    put("HVpureBase", 100 * next(r["hv_share_added_by_orbital"] for r in front if r["comparison"] == "pure architectures"
                                 and r["case"] == data.BASE_SCENARIO), 0, "%", "Hypervolume added by orbital designs, pure architectures, S1")
    put("HVmcMedian", 100 * u["hv_share_added_by_orbital"]["p50"], 0, "%", "Monte Carlo median hypervolume share (pure architectures)")
    put("TerrCapPct", 100 * moo.TERRESTRIAL_CAP_SHARE, 0, "%", "Terrestrial capacity limit in the scarce-land case")
    put("SevenID", moo.S7.split()[0])

    cad = cadence_rows()
    save_table("Cadence", cad, description="Orbital IT capacity (GW) that each launch-cadence tier can deploy and keep refreshed")
    keys = [k for k in cad[0] if k.startswith("gw_")]
    put("GWApprovedDefault", cad[0][keys[0]], 1, "GW", "Capacity sustained by authorized cadence, default modules")
    put("GWApprovedFull", cad[0][keys[1]], 1, "GW", "Capacity sustained by authorized cadence, full payloads")
    mt, ct = cad[data.MAIN_TIER], cad[-1]
    put("GWMainDefault", mt[keys[0]], 1, "GW", "Capacity sustained by the 2030 forecast cadence, 35 t modules")
    put("GWMainFull", mt[keys[1]], 1, "GW", "Capacity sustained by the 2030 forecast cadence, full payloads")
    put("GWMainLight", mt[keys[3]], 0, "GW", "Same, with 30 t/MW modules")
    put("GWCompanyDefault", ct[keys[0]], 0, "GW", "Capacity sustained by SpaceX's 2030 target, 35 t modules")
    put("GWCompanyFull", ct[keys[1]], 0, "GW", "Capacity sustained by SpaceX's 2030 target, full payloads")
    put("SigmaLight", data.scaled_mass_per_mw(SIGMA, data.SCENARIOS[S7]["mass_per_mw_scale"]), 0, "t/MW")
    full = masses[-1]

    def fit(m, cap):
        v = [r["target_mw"] for r in sweep if r["module_mass_t"] == m and r[f"within_{cap:.0f}_per_yr"]]
        return max(v) if v else 0.0
    tiers = data.cadence_tiers()
    put("SweepN", len(sweep), 0), put("SweepMin", min(r["target_mw"] for r in sweep), 0, "MW")
    put("SweepMax", max(r["target_mw"] for r in sweep), 0, "MW")
    for (cap, _), nm in zip(tiers[:2], ("Approved", "Main")):
        put(f"Sweep{nm}Full", fit(full, cap), 0, "MW"), put(f"Sweep{nm}Default", fit(mdef, cap), 0, "MW")

    lr = {r["design"]: r for r in lca_rows}
    od = next(v for k, v in lr.items() if k.startswith("ODCM"))
    tds = [v for k, v in lr.items() if k.startswith("TDCM")]
    tco = next(v for k, v in lr.items() if k.startswith("TDCM") and "cost" in k)
    g = lambda r, k: r[k]
    put("GWPO", g(od, "gwp_kg_per_MWh"), 0, "kgCO2e/MWh", "Orbital conventional GHG (GWP100) per MWh")
    put("GWPTLo", min(g(r, "gwp_kg_per_MWh") for r in tds), 0, "kgCO2e/MWh"), put("GWPTHi", max(g(r, "gwp_kg_per_MWh") for r in tds), 0, "kgCO2e/MWh")
    put("GWPmargLo", min(g(r, "gwp_marginal_kg_per_MWh") for r in tds), 0), put("GWPmargHi", max(g(r, "gwp_marginal_kg_per_MWh") for r in tds), 0)
    put("GridGWPlo", min(g(r, "gwp_operation_kg_per_MWh") for r in tds), 0), put("GridGWPhi", max(g(r, "gwp_operation_kg_per_MWh") for r in tds), 0)
    put("MfgT", g(tco, "gwp_manufacturing_kg_per_MWh"), 0), put("MfgO", g(od, "gwp_manufacturing_kg_per_MWh"), 0)
    put("LaunchGWPO", g(od, "gwp_launch_kg_per_MWh"), 0)
    og = next((v for k, v in lr.items() if k.startswith("ODCM") and "GHG-optimal" in k and "cost" not in k), od)
    put("GWPOghg", g(og, "gwp_kg_per_MWh"), 0, "kgCO2e/MWh", "Orbital conventional-GHG-optimal GHG per MWh")
    put("LaunchGWPOghg", g(og, "gwp_launch_kg_per_MWh"), 0)
    put("CostOghgB", og["cost_musd"] / data.MUSD_PER_BUSD, 1, "$B", "Cost of the GHG-optimal orbital design")
    put("VehiclesOcost", od["vehicles"], meaning="Launch vehicles of the cost-optimal orbital design")
    put("VehiclesOghg", og["vehicles"], meaning="Launch vehicles of the GHG-optimal orbital design")
    put("WaterO", g(od, "water_L_per_MWh"), 0, "L/MWh", "Orbital water per MWh")
    put("WaterTLo", min(g(r, "water_L_per_MWh") for r in tds), 0, "L/MWh"), put("WaterTHi", max(g(r, "water_L_per_MWh") for r in tds), 0, "L/MWh")
    put("WaterShare", 100 * g(od, "water_L_per_MWh") / g(tco, "water_L_per_MWh"), 1, "%", "Orbital water as a share of the cost-optimal terrestrial design")
    put("GHGreduction", 100 * (1 - g(od, "gwp_kg_per_MWh") / g(tco, "gwp_kg_per_MWh")), 0, "%",
        "Conventional GHG reduction, cost-optimal orbital vs cost-optimal terrestrial (excluding stratospheric soot)")
    put("GHGreductionBest", 100 * (1 - min(g(v, "gwp_kg_per_MWh") for k, v in lr.items() if k.startswith("ODCM"))
                                   / min(g(r, "gwp_kg_per_MWh") for r in tds)), 0, "%",
        "Conventional GHG reduction, lowest-GHG orbital vs lowest-GHG terrestrial design")
    put("WaterShareBest", 100 * min(g(v, "water_L_per_MWh") for k, v in lr.items() if k.startswith("ODCM"))
        / min(g(r, "water_L_per_MWh") for r in tds), 1, "%", "Orbital water share, lowest-water designs of each architecture")
    put("AlOx", g(od, "al2o3_reentry_kg") / data.KG_PER_T, 0, "t", "Reentry Al2O3 over the horizon (upper bound)")
    lt = {r["threshold"]: r for r in lca_thr}
    pick = lambda s: next(v["value"] for k, v in lt.items() if k.startswith(s))
    put("GridBreakeven", pick("Grid intensity"), 0, "kgCO2e/MWh", "Grid intensity at which terrestrial matches orbital")
    put("BCthreshold", next(v["value"] for k, v in lt.items() if "BC index" in k and "cost-optimal" in k), 2, "g/kg",
        "Break-even methane BC index, cost-optimal design, central screening assumptions")
    put("AlOxMultiple", pick("Reentry Al2O3"), 0, "x")
    put("BCthresholdConvOpt", pick("Break-even methane BC index of the orbital conventional-GHG-optimal"), 2, "g/kg fuel",
        "Break-even methane BC index of the orbital conventional-GHG-optimal design")
    put("BCthresholdStratHigh", pick("Break-even methane BC index vs terrestrial cost-optimal, stratospheric"), 2, "g/kg fuel")
    put("BCthresholdCFLow", pick("Break-even methane BC index vs terrestrial cost-optimal, lowest"), 1, "g/kg fuel")
    put("BCthresholdCFHigh", pick("Break-even methane BC index vs terrestrial cost-optimal, highest"), 2, "g/kg fuel")
    lp = data.LCA_PARAMS
    put("BCGWP", lp["gwp100_bc"]["value"], 0, "kgCO2e/kg"), put("BCGWPLo", lp["gwp100_bc"]["low"], 0), put("BCGWPHi", lp["gwp100_bc"]["high"], 0)
    put("StratMultLo", lp["strat_bc_multiplier"]["low"], 0)
    put("BCScreeningCF", lp["gwp100_bc"]["value"] * lp["strat_bc_multiplier"]["value"], 0, "kgCO2e/kg BC", "Screening characterization factor")
    put("StratFracHighPct", 100 * lp["strat_fraction"]["high"], 0, "%")
    put("KeroseneEIProp", data.G_PER_KG * lp["bc_ei_kerosene"]["propellant_basis"]["value"], 0, "g/kg propellant")
    put("KeroseneEIPropLo", data.G_PER_KG * lp["bc_ei_kerosene"]["propellant_basis"]["low"], 0)
    put("KeroseneEIPropHi", data.G_PER_KG * lp["bc_ei_kerosene"]["propellant_basis"]["high"], 0)
    put("KeroseneEIFuel", data.G_PER_KG * lp["bc_ei_kerosene"]["value"], 0, "g/kg fuel")
    put("MerlinOF", lp["merlin_mixture_ratio"]["value"], 2)
    bco = load_table("LCA_bc_optimization")
    put("BCawareVehicles", " and ".join(sorted({r["vehicles"] for r in bco})), meaning="Vehicles of the BC-aware orbital optimum across the grid")
    put("BCawareN", len({r["vehicles"] for r in bco}), 0)
    put("BCawareGridMax", max(r["bc_g_per_kg_fuel"] for r in bco if r["bc_g_per_kg_fuel"] < 1), 2, "g/kg fuel")
    base_pc = next(c["power_case"] for c in lca_cases if "(base)" in c["power_case"])
    bc = {c["bc_case"]: c["odcm_gwp_incl_bc_kg_per_MWh"] for c in lca_cases if c["power_case"] == base_pc}
    for nm, val in zip(("BCzero", "BCflare", "BCesa", "BCfive"), bc.values()):
        put(nm, val, 0, "kgCO2e/MWh")
    fu = od["fu_MWh"]

    pairs = [((od["cost_musd"] - r["cost_musd"]) * data.USD_PER_MUSD,                       # $
              (g(r, "gwp_kg_per_MWh") - g(od, "gwp_kg_per_MWh")) * fu / data.KG_PER_T,         # tCO2e
              (g(r, "water_L_per_MWh") - g(od, "water_L_per_MWh")) * fu / data.L_PER_M3) for r in tds]   # m3
    dg, dw = [p_[1] for p_ in pairs], [p_[2] for p_ in pairs]
    per_t, per_m = [p_[0] / p_[1] for p_ in pairs], [p_[0] / p_[2] for p_ in pairs]
    put("AvoidCOtwoLo", min(dg) / data.T_PER_MT, 1, "MtCO2e"), put("AvoidCOtwoHi", max(dg) / data.T_PER_MT, 1, "MtCO2e")
    put("AvoidWaterLo", min(dw) / 1e6, 0, "million m3"), put("AvoidWaterHi", max(dw) / 1e6, 0, "million m3")
    put("CostPerTLo", min(per_t), 0, "$/tCO2e", "Cost per tonne of CO2e avoided, low")
    put("CostPerTHi", max(per_t), 0, "$/tCO2e", "Cost per tonne of CO2e avoided, high")
    put("CostPerMLo", min(per_m), 0, "$/m3", "Cost per m3 of water avoided, low")
    put("CostPerMHi", max(per_m), 0, "$/m3", "Cost per m3 of water avoided, high")
    put("SCCmultiple", min(per_t) / S["c_gamma"], 0, "x"), put("WaterMultiple", min(per_m) / S["c_w_usd_per_m3"], 0, "x")

    vehicles_all = sorted({v for r in sc_rows for v in str(r["odcm_vehicles"]).split(", ")})
    put("VehiclesScale", " and ".join(vehicles_all), meaning="Launch vehicles of the cost-optimal orbital designs at all scales")
    base_port = [r for r in load_table("Portfolios") if r["case"] == "Baseline"]
    shares = sorted({r["orbital_share"] for r in base_port})
    pareto_shares = [x for x in shares if any(r["pareto_cost_ghg_water"] for r in base_port if r["orbital_share"] == x)]
    put("NumShares", len(shares), 0), put("NumParetoShares", len(pareto_shares), 0)
    put("ShareStepPct", 100 * (shares[1] - shares[0]), 0, "%")

    scarcity_macros()

    save_table("Summary", [{"result": k, "value": v[0].replace("~", " ").replace("\\$", "$").replace("\\ensuremath{-}", "-"),
        "unit": v[1], "meaning": v[2]} for k, v in M.items() if v[2] and not k.startswith("Ctx")],
        description="Key study findings for manuscript writing",)
    figures.generate_all()
    print(f"Report: Summary, Inputs, Cadence, and figures written.")

def scarcity_macros():
    """Section 4.3 and Table 7 values."""
    head = load_table("Headroom")
    if not head:
        return
    h = {r["scenario"]: r for r in head}
    base = h[data.BASE_SCENARIO]
    put("HeadroomBaseGW", base["headroom_mw"] / data.MW_PER_GW, 0, "GW", "Terrestrial headroom, base case")
    put("MarginalFirst", base["marginal_first_region_musd_per_mw"], 1, "$M/MW", "PV cost per MW of the first region filled (Oregon)")
    put("MarginalLast", base["marginal_at_headroom_musd_per_mw"], 1, "$M/MW", "PV cost per MW of the last region filled, base case")
    for name in data.SCARCITY_SCENARIOS:
        r, sid = h[name], word(name.split()[0])
        put("Regions" + sid, r["regions_admissible"], 0, "regions", f"Admissible regions, {name}")
        put("Headroom" + sid + "GW", r["headroom_mw"] / data.MW_PER_GW, 1, "GW", f"Terrestrial headroom, {name}")
        put("Target" + sid + "GW", r["target_mw"] / data.MW_PER_GW, 1, "GW", f"Target, {name}")
        put("PortCost" + sid + "B", r["portfolio_cost_musd"] / data.MUSD_PER_BUSD, 0, "$B", f"Cheapest feasible portfolio cost, {name}")
        put("PortGHG" + sid + "Mt", r["portfolio_ghg_t"] / data.T_PER_MT, 1, "MtCO2e", f"Portfolio conventional GHG, {name}")
        put("PortWater" + sid + "GL", r["portfolio_water_ml"] / 1e3, 1, "GL", f"Portfolio water, {name}")
        put("Launches" + sid, r["orbital_launches_per_year"], 0, "launches/yr", f"Starship launches per year for the shortfall, {name}")
    sh = [r for r in head if r["orbital_mw"] > 0]
    scen = {r["scenario"]: r for r in load_table("Scenarios")}
    capped = [n for n in data.SCARCITY_SCENARIOS if "target_headroom_multiple" in data.SCENARIOS[n]]
    other = [n for n in data.SCARCITY_SCENARIOS if n not in capped]
    put("AllOrbitalRatioLo", min(scen[n]["ratio"] for n in capped), 2, "x", "All-orbital cost / cheapest feasible portfolio, S9-S13, low")
    put("AllOrbitalRatioHi", max(scen[n]["ratio"] for n in capped), 2, "x", "All-orbital cost / cheapest feasible portfolio, S9-S13, high")
    put("AllOrbitalRatioCap", scen[other[0]]["ratio"], 2, "x", "All-orbital cost / cheapest feasible portfolio, S8")
    ps, vs = [r["premium_musd_per_mw"] for r in sh], [r["premium_musd_per_mw_yr"] for r in sh]
    put("PremiumLo", min(ps), 0, "$M/MW", "Lowest scarcity premium p_s across S8-S13"), put("PremiumHi", max(ps), 0, "$M/MW")
    put("VstarLo", min(vs), 1, "$M/MW-yr", "Lowest break-even value v* across S8-S13"), put("VstarHi", max(vs), 1, "$M/MW-yr")
    rent = [S[k] * 12 * data.KW_PER_MW / data.USD_PER_MUSD for k in ("colo_rent_usd_per_kw_month_low", "colo_rent_usd_per_kw_month_high")]
    put("ColoRentLo", S["colo_rent_usd_per_kw_month_low"], 0, "$/kW-month", "Northern Virginia wholesale rent, CBRE H1 2026, low")
    put("ColoRentHi", S["colo_rent_usd_per_kw_month_high"], 0, "$/kW-month", "Northern Virginia wholesale rent, CBRE H1 2026, high")
    put("VstarRentLo", min(vs) / rent[1], 0, "x", "v* relative to rent, low"), put("VstarRentHi", max(vs) / rent[0], 0, "x", "v* relative to rent, high")
    tiers = data.cadence_tiers()
    for (cap, lab), nm in zip(tiers, ("Auth", "Main", "Company")):
        put("Covered" + nm, ", ".join(r["scenario"].split()[0] for r in sh if r["orbital_launches_per_year"] <= cap) or "none",
            meaning=f"Constrained shortfalls covered by {lab}")


def sensitivity_n(unc):
    return next(r["n"] for r in unc if r["metric"] == "cost_ratio")


def moo_steps(arch):
    return moo.STEPS[arch]

def machine() -> dict:
    """Portable hardware/software metadata for Linux, macOS, and Windows."""
    import platform
    import subprocess
    import matplotlib
    import openpyxl
    import scipy
    from scipy.optimize._highspy._core import _Highs

    cpu = platform.processor() or platform.machine() or "unknown CPU"
    mem_gb = None

    if platform.system() == "Linux":
        try:
            cpu = next(
                line.split(":", 1)[1].strip()
                for line in open("/proc/cpuinfo")
                if line.startswith("model name")
            )
        except (OSError, StopIteration):
            pass

        try:
            mem_kb = int(
                next(
                    line.split()[1]
                    for line in open("/proc/meminfo")
                    if line.startswith("MemTotal")
                )
            )
            mem_gb = mem_kb / 1024 ** 2
        except (OSError, StopIteration, ValueError):
            pass

    elif platform.system() == "Darwin":
        for key in ("machdep.cpu.brand_string", "hw.model"):
            try:
                value = subprocess.check_output(
                    ["sysctl", "-n", key],
                    text=True,
                    stderr=subprocess.DEVNULL,
                ).strip()
                if value:
                    cpu = value
                    break
            except (OSError, subprocess.CalledProcessError):
                pass

        try:
            mem_bytes = int(
                subprocess.check_output(
                    ["sysctl", "-n", "hw.memsize"],
                    text=True,
                    stderr=subprocess.DEVNULL,
                ).strip()
            )
            mem_gb = mem_bytes / 1024 ** 3
        except (OSError, ValueError, subprocess.CalledProcessError):
            pass

    elif platform.system() == "Windows":
        try:
            value = subprocess.check_output(
                ["wmic", "cpu", "get", "name", "/value"],
                text=True,
                stderr=subprocess.DEVNULL,
            )
            for line in value.splitlines():
                if line.startswith("Name="):
                    cpu = line.split("=", 1)[1].strip() or cpu
                    break
        except (OSError, subprocess.CalledProcessError):
            pass

        try:
            value = subprocess.check_output(
                ["wmic", "computersystem", "get", "TotalPhysicalMemory", "/value"],
                text=True,
                stderr=subprocess.DEVNULL,
            )
            for line in value.splitlines():
                if line.startswith("TotalPhysicalMemory="):
                    mem_gb = int(line.split("=", 1)[1]) / 1024 ** 3
                    break
        except (OSError, ValueError, subprocess.CalledProcessError):
            pass

    if mem_gb is None:
        try:
            import psutil
            mem_gb = psutil.virtual_memory().total / 1024 ** 3
        except (ImportError, AttributeError):
            pass

    return {
        "cpu": cpu,
        "cores": os.cpu_count() or 1,
        "memory_gb": None if mem_gb is None else round(mem_gb, 1),
        "os": platform.platform(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "highs": _Highs().version(),
        "openpyxl": openpyxl.__version__,
        "matplotlib": matplotlib.__version__,
    }

def main():
    study_start = time.perf_counter()
    import sensitivity
    import lca
    import scarcity

    print("0. VALIDATION: synthetic multi-objective cases; scenario and Monte Carlo input isolation")
    moo.self_test()
    sensitivity.isolation_check()

    print("1. COST BY SCALE AND MODULE MASS")
    _, t_scales = timed("cost-by-scale", run_scales)

    print("2. SCENARIOS")
    _, t_scenarios = timed("scenarios", run_scenarios)

    print("3. SIZE SWEEP")
    _, t_sweep = timed("size sweep", run_size_sweep)

    print("4. MIXED PORTFOLIOS AND FRONTIERS")
    _, t_moo = timed("multiobjective", moo.main)

    print("5. BOUNDS, BREAK-EVEN, PARITY MAP, MONTE CARLO")
    _, t_sensitivity = timed("sensitivity", sensitivity.main)

    print("6. LIFE-CYCLE ASSESSMENT")
    _, t_lca = timed("LCA", lca.main)

    print("7. TERRESTRIAL SCARCITY")
    _, t_scarcity = timed("scarcity", scarcity.main)

    total_s = time.perf_counter() - study_start
    save_table(
        "Run_info",
        [{
            **machine(),
            "total_study_s": total_s,
            "cost_scale_s": t_scales,
            "scenario_s": t_scenarios,
            "size_sweep_s": t_sweep,
            "multiobjective_s": t_moo,
            "sensitivity_s": t_sensitivity,
            "lca_s": t_lca,
            "scarcity_s": t_scarcity,
            "odcm_mip_gap": GAP_ODCM,
            "tdcm_mip_gap": GAP_TDCM,
        }],
        description="Hardware, software, solver tolerances, total runtime, and phase runtimes",
    )

    print("8. REPORT")
    report()
    print(f"Study finished in {total_s:.2f} s; results in {data.RESULTS_FILE}")


if __name__ == "__main__":
    report() if "--report" in sys.argv else main()