"""
lca.py -- life-cycle assessment of the optimized designs (ISO 14040/14044,
attributional, process-based). Every step from inventory to the reported
results is computed here.

1. Goal and scope
   Goal: compare the environmental profile of AI compute delivered by the
   cost- and conventional-GHG-optimal orbital (ODCM) and terrestrial (TDCM) designs.
   Functional unit: 1 MWh of IT energy (target MW x 8,760 h x horizon).
   Boundary (stages):
     Manufacturing  cradle-to-gate. ODCM: compute hardware, eclipse batteries,
                    space solar power system, aluminium structure and
                    radiators, at every build. TDCM: IT hardware at every
                    refresh, building and cooling plant once.
     Launch         ODCM: CO2e per launch, pad-deluge water, stratospheric
                    black carbon (BC) by fuel family (screening, reported
                    separately: kerosene from a literature index, methane as
                    scenarios M0-M3 because it is unmeasured).
     Operation      TDCM: grid electricity (eGRID average; non-baseload as a
                    marginal view), on-site cooling water, generation water.
                    ODCM: solar powered (no operational emissions).
     End of life    ODCM: deorbit burn (in cost) and reentry Al2O3
                    inventory. Treatment emissions of retired hardware are
                    outside the boundary in both models.
2. Inventory: odcm_inventory / tdcm_inventory.
3. Impact assessment: two climate metrics, kept separate:
     ghg_conventional       GWP100 of the conventional inventory (kgCO2e);
     climate_bc_screening   ghg_conventional plus stratospheric BC converted
                            with a screening characterization factor
                            (gwp100_bc x strat_bc_multiplier), which is a
                            heuristic, not a rocket-specific GWP100.
   Water consumption (L), stress-weighted water (Aqueduct score mapped to
   withdrawal-to-supply bands), reentry Al2O3 (inventory only; not in CO2e).
   Other non-CO2 launch and reentry effects (H2O, NOx, ozone chemistry,
   alumina chemistry) are outside the model.
   Check: the conventional inventory of every design reproduces its GHG and
   water objectives exactly (inventory_checks).
4. Interpretation: contribution by component, one-at-a-time sensitivity over
   each published range, the black-carbon x space-power case matrix, and
   break-even thresholds.

Tables saved to results/results.xlsx: LCA, LCA_cases, LCA_sensitivity,
LCA_thresholds, LCA_bc_vehicles (screening BC per launch by vehicle and case),
LCA_bc_optimization (BC-aware re-optimization of the orbital design).
"""
from __future__ import annotations

import numpy as np

import data
import sensitivity as S
from odcm import build_and_solve_odcm
from tdcm import build_and_solve_tdcm

P0 = {k: v["value"] for k, v in data.LCA_PARAMS.items()}
T = float(data.SCALARS["T_horizon"])
N_EVENTS = data.refresh_count(T, data.SCALARS["REFRESH_YEARS"])
SC = data.SCALARS
SITE_STATE = {s["id"]: s["state"] for s in data.get_instance("scaled")["launch_sites"]}

# Aqueduct baseline water stress: scores 0-5 bound the withdrawal-to-supply
# ratio classes <10%, 10-20%, 20-40%, 40-80%, >80% (WRI Aqueduct 4.0),
# interpolated within classes and used as a 0-1 weight on consumed water.
_BWS_SCORE = (0.0, 1.0, 2.0, 3.0, 4.0, 5.0)
_BWS_RATIO = (0.0, 0.10, 0.20, 0.40, 0.80, 1.00)


def stress_weight(ws_score: float) -> float:
    return float(np.interp(float(ws_score), _BWS_SCORE, _BWS_RATIO))


def _fuel_kind(vid: str) -> str:
    """Fuel family for black carbon: kerosene (RP-1/LOX), methane (CH4/LOX), or
    other (solid or hydrogen stages, not characterized)."""
    p = data.launch_vehicles[vid]["propellant_type"].upper()
    if "SOLID" in p or "LH2" in p:
        return "other"
    return "kerosene" if "RP-1" in p else "methane" if "CH4" in p else "other"


BC_EI_KEY = {"kerosene": "bc_ei_kerosene", "methane": "bc_ei_methane"}   # per kg fuel; never mixed across families
for _vid, _v in data.launch_vehicles.items():     # fuel family follows the propellant: RP-1 -> kerosene, CH4 -> methane
    _kind, _prop = _fuel_kind(_vid), _v["propellant_type"].upper()
    assert _kind != "kerosene" or ("RP-1" in _prop and "CH4" not in _prop), _vid
    assert _kind != "methane" or ("CH4" in _prop and "RP-1" not in _prop), _vid
# The kerosene index in use must be the published per-propellant value converted to a per-fuel basis.
assert abs(P0["bc_ei_kerosene"] - data.LCA_PARAMS["bc_ei_kerosene"]["propellant_basis"]["value"]
           * data.KEROSENE_PROPELLANT_PER_FUEL) < 1e-15


def bc_screening_cf(p: dict = P0) -> float:
    """Screening characterization factor [kgCO2e per kg stratospheric BC]: surface-BC
    GWP100 times the stratospheric/surface forcing-per-mass ratio. A heuristic
    equivalence, not a formally derived rocket-specific GWP100."""
    return p["gwp100_bc"] * p["strat_bc_multiplier"]


BC_CASES = {    # methane-engine black-carbon scenarios [kg BC/kg fuel]; none is a rocket-plume measurement
    "M0 low-soot plume model": data.LCA_PARAMS["bc_ei_methane"]["low"],
    "M1 natural-gas flare analog (central)": P0["bc_ei_methane"],
    "M2 ESA-funded methane estimate": P0["bc_ei_methane_esa"],
    "M3 quarter-of-kerosene bound": data.LCA_PARAMS["bc_ei_methane"]["high"],
}
BC_EI_GRID_G_PER_KG = (0.0, 0.02, 0.04, 0.06, 0.07, 0.14, 0.2,   # methane indices for the BC-aware re-optimization,
                       round(data.G_PER_KG * P0["bc_ei_methane_esa"], 2),  # plus scenarios M2 and M3
                       round(data.G_PER_KG * data.LCA_PARAMS["bc_ei_methane"]["high"], 2))
POWER_CASES = {"RD1 heliostat swarm, excl. launch": "low", "RD2 planar array, excl. launch (base)": "value",
               "RD2 incl. launch (bound)": "high"}


# 2. Inventory and 3. impact assessment for one solved design
def odcm_inventory(o: dict, p: dict = P0) -> dict:
    bc_by_family = {"kerosene": 0.0, "methane": 0.0}
    methane_strat_fuel_kg = 0.0
    for key, n in o["site_vehicle_launch_count"].items():
        vid = key.split("|")[1]
        kind, fuel = _fuel_kind(vid), data.launch_vehicles[vid]["fuel_mass_kg"] or 0.0
        if kind not in BC_EI_KEY:
            continue
        strat_fuel = round(n) * N_EVENTS * fuel * p["strat_fraction"]
        bc_by_family[kind] += strat_fuel * p[BC_EI_KEY[kind]]
        if kind == "methane":
            methane_strat_fuel_kg += strat_fuel
    bc_kg = sum(bc_by_family.values())
    mw = float(o.get("capacity_deployed_mw") or 0.0)
    bom = data.orbital_manufacturing_t_per_mw(lca=p)
    mass_kg = o["objectives"]["resource_launched_mass_t"] * data.KG_PER_T
    deluge = o["objectives"]["water_ml_lifecycle"]
    return {
        **{f"mfg_{k}_t": N_EVENTS * mw * v for k, v in bom.items()},
        "gwp_manufacturing_t": N_EVENTS * mw * sum(bom.values()),
        "gwp_launch_t": o["ghg_tco2e_use_phase"],
        "gwp_operation_t": 0.0, "gwp_operation_marginal_t": 0.0,
        "gwp_strat_bc_t": bc_kg * bc_screening_cf(p) / data.KG_PER_T,
        "bc_strat_kerosene_kg": bc_by_family["kerosene"], "bc_strat_methane_kg": bc_by_family["methane"],
        "water_onsite_ML": deluge, "water_generation_ML": 0.0,
        "water_stress_ML": sum(round(n) * N_EVENTS * data.launch_vehicles[k.split("|")[1]]["water_ml_per_launch_base"]
                               * stress_weight(data.launch_site_water_stress(SITE_STATE[k.split("|")[0]]))
                               for k, n in o["site_vehicle_launch_count"].items()),
        "bc_strat_kg": bc_kg, "methane_strat_fuel_kg": methane_strat_fuel_kg, "al2o3_reentry_kg": mass_kg * p["al_mass_fraction"] * p["al2o3_per_kg_al"],
        "launched_mass_t": mass_kg / data.KG_PER_T,
    }


def tdcm_inventory(t: dict, sites: list, p: dict = P0) -> dict:
    site = {s["id"]: s for s in sites}
    gen = lambda k, d: d["E_MWh"] * data.KWH_PER_MWH * T * ((1 - site[k]["rho"]) * p["wcf_thermo"] + site[k]["rho"] * p["wcf_renewable"]) / data.L_PER_ML
    cap = float(t["capacity_built_mw"])
    it, building = SC["gamma_embodied_it"] * N_EVENTS * cap, SC["gamma_embodied_structure"] * cap
    return {
        "mfg_it_t": it, "mfg_building_t": building, "gwp_manufacturing_t": it + building,
        "gwp_launch_t": 0.0,
        "gwp_operation_t": t["objectives"]["ghg_tco2e_use_phase"],
        "gwp_operation_marginal_t": sum(d["Gamma_t"] * T * site[k]["gamma_marginal"] / site[k]["gamma"]
                                        for k, d in t["site_detail"].items() if site[k]["gamma"] > 0),
        "gwp_strat_bc_t": 0.0,
        "water_onsite_ML": t["objectives"]["water_ml_direct"],
        "water_generation_ML": sum(gen(k, d) for k, d in t["site_detail"].items()),
        "water_stress_ML": sum((d["W_ML"] * T + gen(k, d)) * stress_weight(site[k]["WS"]) for k, d in t["site_detail"].items()),
        "bc_strat_kg": 0.0, "bc_strat_kerosene_kg": 0.0, "bc_strat_methane_kg": 0.0,
        "methane_strat_fuel_kg": 0.0, "al2o3_reentry_kg": 0.0, "launched_mass_t": 0.0,
    }


def per_functional_unit(inv: dict, fu_mwh: float) -> dict:
    gwp = inv["gwp_manufacturing_t"] + inv["gwp_launch_t"] + inv["gwp_operation_t"]
    kg, L = data.KG_PER_T, data.L_PER_ML
    out = {"gwp_kg_per_MWh": kg * gwp / fu_mwh,
           # legacy key name: conventional GHG plus BC at the screening factor (not a rocket-specific GWP100)
           "gwp_incl_bc_kg_per_MWh": kg * (gwp + inv["gwp_strat_bc_t"]) / fu_mwh,
           "gwp_marginal_kg_per_MWh": kg * (gwp - inv["gwp_operation_t"] + inv["gwp_operation_marginal_t"]) / fu_mwh,
           "water_L_per_MWh": L * (inv["water_onsite_ML"] + inv["water_generation_ML"]) / fu_mwh,
           "water_stress_L_per_MWh": L * inv["water_stress_ML"] / fu_mwh}
    out["ghg_conventional_kg_per_MWh"] = out["gwp_kg_per_MWh"]
    out["bc_screening_kg_per_MWh"] = kg * inv["gwp_strat_bc_t"] / fu_mwh
    out["climate_bc_screening_kg_per_MWh"] = out["gwp_incl_bc_kg_per_MWh"]
    assert np.isclose(out["climate_bc_screening_kg_per_MWh"], out["ghg_conventional_kg_per_MWh"] + out["bc_screening_kg_per_MWh"],
                      rtol=1e-12, atol=1e-9), "BC-inclusive climate must equal conventional GHG plus BC"
    for k, v in inv.items():
        if k.endswith("_t") and (k.startswith(("gwp_", "mfg_"))):
            out[k[:-2] + "_kg_per_MWh"] = kg * v / fu_mwh
        elif k.endswith("_ML"):
            out[k[:-3] + "_L_per_MWh"] = L * v / fu_mwh
    return out

# Designs and results
def solve_designs(target_mw=None, mass_t=None):
    """Cost- and conventional-GHG-optimal designs, with cost used to break GHG ties."""
    inst, sc = S.make_run({}, target_mw=target_mw, mass_t=mass_t)
    designs = {}

    for arch, fn in (("ODCM", build_and_solve_odcm), ("TDCM", build_and_solve_tdcm)):
        cost = fn(inst, sc, objective="cost", **S._kw())
        ghg0 = fn(inst, sc, objective="ghg", **S._kw())

        if not (cost["success"] and ghg0["success"]):
            raise RuntimeError(f"LCA: {arch} solve failed")

        ghg_star = ghg0["objectives"]["ghg_tco2e_lifecycle"]

        ghg = fn(inst, sc, objective="cost",
            epsilon_constraints={"ghg_tco2e": ghg_star * (1 + 1e-7) + 1e-6},
            **S._kw(),
        )

        if not ghg["success"]:
            raise RuntimeError(f"LCA: {arch} GHG tie-break solve failed")

        g = [cost["objectives"]["ghg_tco2e_lifecycle"], ghg["objectives"]["ghg_tco2e_lifecycle"]]

        if abs(g[0] - g[1]) <= 1e-6 * max(1.0, g[0]):
            designs[f"{arch} cost- and GHG-optimal"] = cost
        else:
            ghg_name = "conventional-GHG-optimal" if arch == "ODCM" else "GHG-optimal"
            designs[f"{arch} cost-optimal"] = cost
            designs[f"{arch} {ghg_name}"] = ghg

    return inst, designs


def lca(inst: dict, designs: dict, p: dict = P0) -> list[dict]:
    fu = float(inst["target_mw"]) * data.HOURS_PER_YEAR * T
    rows = []
    for name, r in designs.items():
        inv = odcm_inventory(r, p) if name.startswith("ODCM") else tdcm_inventory(r, inst["tdcm_sites"], p)
        vehicles = sorted({data.launch_vehicles[k.split("|")[1]]["name"] for k, n in (r.get("site_vehicle_launch_count") or {}).items()
                           if n > 0.5})
        rows.append({"design": name, "vehicles": ", ".join(vehicles), "fu_MWh": fu, "cost_musd": r["objectives"]["financial_cost_musd"], **inv,
                     **per_functional_unit(inv, fu)})
    return rows


def sensitivity(inst, designs):
    """One-at-a-time low/high over every LCA parameter with a published range."""
    out = []
    for k, v in data.LCA_PARAMS.items():
        if v["low"] is None or v["high"] is None:
            continue
        for side in ("low", "high"):
            for r in lca(inst, designs, dict(P0, **{k: v[side]})):
                out.append({"parameter": k, "side": side, "value": v[side], "design": r["design"],
                            "gwp_kg_per_MWh": r["gwp_kg_per_MWh"], "gwp_incl_bc_kg_per_MWh": r["gwp_incl_bc_kg_per_MWh"],
                            "water_L_per_MWh": r["water_L_per_MWh"]})
    return out


def case_matrix(inst, designs):
    """Orbital BC-inclusive screening climate impact for the NASA space-power cases x
    the published methane-engine black-carbon indices."""
    out = []
    for pn, pk in POWER_CASES.items():
        for bn, ei in BC_CASES.items():
            p = dict(P0, space_power_g_per_kwh=data.LCA_PARAMS["space_power_g_per_kwh"][pk], bc_ei_methane=ei)
            o = next(r for r in lca(inst, designs, p) if r["design"].startswith("ODCM"))
            out.append({"power_case": pn, "bc_case": bn, "bc_g_per_kg": data.G_PER_KG * ei,
                        "space_power_g_per_kwh": p["space_power_g_per_kwh"], "odcm_gwp_kg_per_MWh": o["gwp_kg_per_MWh"],
                        "odcm_gwp_incl_bc_kg_per_MWh": o["gwp_incl_bc_kg_per_MWh"]})
    return out


def breakeven_ei(o: dict, tr: dict, *, strat_fraction=None, gwp100_bc=None, strat_bc_multiplier=None) -> float | None:
    """Methane-engine BC index [kg BC/kg fuel] at which the orbital design's
    BC-inclusive screening climate impact equals the terrestrial design's
    conventional GHG. Kerosene BC (if any) stays at its literature index."""
    p = dict(P0, **{k: v for k, v in (("strat_fraction", strat_fraction), ("gwp100_bc", gwp100_bc),
                                       ("strat_bc_multiplier", strat_bc_multiplier)) if v is not None})
    scale = p["strat_fraction"] / P0["strat_fraction"]
    cf = bc_screening_cf(p) / data.KG_PER_T                                  # tCO2e per kg BC
    kerosene_t = o["bc_strat_kerosene_kg"] * scale * cf
    methane_per_ei = o["methane_strat_fuel_kg"] * scale * cf                  # tCO2e per (kg BC/kg fuel)
    gap = tr["gwp_manufacturing_t"] + tr["gwp_operation_t"] - (o["gwp_manufacturing_t"] + o["gwp_launch_t"] + kerosene_t)
    return gap / methane_per_ei if methane_per_ei > 0 else None


def thresholds(designs, rows):
    b = {r["design"]: r for r in rows}
    o = next(v for k, v in b.items() if k.startswith("ODCM"))
    t_cost = next(v for k, v in b.items() if k.startswith("TDCM") and "cost" in k)
    t_ghg = next(v for k, v in b.items() if k.startswith("TDCM") and "GHG" in k)
    e_mwh = next(v for k, v in designs.items() if k.startswith("TDCM") and "cost" in k)["E_total_MWh"] * T
    out = [{"threshold": "Grid intensity at which the cost-optimal terrestrial design matches orbital conventional GHG",
            "value": data.KG_PER_T * (o["gwp_manufacturing_t"] + o["gwp_launch_t"] - t_cost["gwp_manufacturing_t"]) / e_mwh,
            "unit": "kgCO2e per MWh of facility electricity"}]
    for name, tr in (("cost-optimal", t_cost), ("GHG-optimal", t_ghg)):
        ei = breakeven_ei(o, tr)
        out.append({"threshold": f"Methane-engine BC index at which orbital BC-inclusive screening climate impact equals the terrestrial {name} design",
                    "value": data.G_PER_KG * ei if ei and ei > 0 else None, "unit": "g BC per kg fuel"})
    o_conv = next((v for k, v in b.items() if k.startswith("ODCM") and "conventional-GHG" in k), None)
    if o_conv is not None:
        ei = breakeven_ei(o_conv, t_cost)
        out.append({"threshold": "Break-even methane BC index of the orbital conventional-GHG-optimal design vs terrestrial cost-optimal",
                    "value": data.G_PER_KG * ei if ei and ei > 0 else None, "unit": "g BC per kg fuel"})
    # Sensitivity of the break-even (terrestrial cost-optimal) to the screening assumptions.
    lp = data.LCA_PARAMS
    for label, f, gwp, mult in (("stratospheric fraction at its high value", lp["strat_fraction"]["high"], None, None),
                                ("lowest screening factor (GWP100 and multiplier at their low values)", None,
                                 lp["gwp100_bc"]["low"], lp["strat_bc_multiplier"]["low"]),
                                ("highest screening factor (GWP100 and multiplier at their high values)", None,
                                 lp["gwp100_bc"]["high"], lp["strat_bc_multiplier"]["high"])):
        ei = breakeven_ei(o, t_cost, strat_fraction=f, gwp100_bc=gwp, strat_bc_multiplier=mult)
        out.append({"threshold": f"Break-even methane BC index vs terrestrial cost-optimal, {label}",
                    "value": data.G_PER_KG * ei if ei and ei > 0 else None, "unit": "g BC per kg fuel"})
    out.append({"threshold": "Reentry Al2O3 over the horizon relative to all 2022 satellite re-entries",
                "value": o["al2o3_reentry_kg"] / data.KG_PER_T / P0["ctx_reentry_al2o3_2022"], "unit": "multiple"})
    out.append({"threshold": "Stratospheric BC per year relative to current global rocket BC",
                "value": o["bc_strat_kg"] / data.KG_PER_T / T / P0["ctx_rocket_bc"], "unit": "multiple"})
    return out


def bc_t_per_launch(vid: str, ei_methane: float, p: dict = P0) -> float:
    """Screening CO2e of stratospheric BC from one launch [t], by fuel family."""
    kind, fuel = _fuel_kind(vid), data.launch_vehicles[vid]["fuel_mass_kg"] or 0.0
    if kind not in BC_EI_KEY:
        return 0.0
    ei = ei_methane if kind == "methane" else p["bc_ei_kerosene"]
    return fuel * ei * p["strat_fraction"] * bc_screening_cf(p) / data.KG_PER_T


def bc_vehicle_matrix(inst):
    """Screening BC per launch for every vehicle that can carry a module: kerosene
    at its literature index range, methane at scenarios M0-M3."""
    lp, out = data.LCA_PARAMS, []
    carriers = {o["vehicle_id"] for m in data.MODULE_SIZES_T for o in data.get_instance(module_mass_t=m)["eligible_launch_options"]}
    for vid in sorted(carriers, key=lambda v: (_fuel_kind(v), data.launch_vehicles[v]["name"])):
        v, kind = data.launch_vehicles[vid], _fuel_kind(vid)
        fuel = v["fuel_mass_kg"] or 0.0
        if kind == "kerosene":
            cases = {f"Kerosene literature index ({side})": lp["bc_ei_kerosene"][side] for side in ("low", "value", "high")}
        elif kind == "methane":
            cases = BC_CASES
        else:
            cases = {"Not characterized (solid or hydrogen stages)": 0.0}
        for case, ei in cases.items():
            p = dict(P0, bc_ei_kerosene=ei) if kind == "kerosene" else P0
            out.append({"vehicle": v["name"], "fuel_family": kind, "case": case, "bc_g_per_kg_fuel": data.G_PER_KG * ei,
                        "fuel_t_per_launch": fuel / data.KG_PER_T,
                        "conventional_tco2e_per_launch": v["co2e_per_launch_t_base"],
                        "bc_strat_kg_per_launch": fuel * ei * P0["strat_fraction"],
                        "bc_screening_tco2e_per_launch": bc_t_per_launch(vid, ei, p) if kind != "other" else 0.0})
    return out


def _with_bc_in_objective(inst, ei_methane):
    """Instance whose launch GHG coefficient adds the screening BC of each launch."""
    import copy
    inst2 = copy.deepcopy(inst)
    for o in data._launch_options(inst2):
        if o.get("co2e_per_launch_t_base") is not None:
            o["co2e_per_launch_t_base"] += bc_t_per_launch(o["vehicle_id"], ei_methane)
    return inst2


def bc_optimization(inst, designs):
    """Sensitivity: re-optimize the orbital design for BC-inclusive screening
    climate impact at each methane index of the grid, letting vehicle and site
    choice respond. The main model keeps conventional GHG as its objective."""
    sc = inst["scalars"]
    conv = next(v for k, v in designs.items() if k.startswith("ODCM") and "GHG" in k)
    t_cost = next(v for k, v in designs.items() if k.startswith("TDCM") and "cost" in k)
    fu = float(inst["target_mw"]) * data.HOURS_PER_YEAR * T
    t_rows = {r["design"]: r for r in lca(inst, {k: v for k, v in designs.items() if k.startswith("TDCM")})}
    t_conv = next(r for k, r in t_rows.items() if "cost" in k)["gwp_kg_per_MWh"]
    out = []
    for g in BC_EI_GRID_G_PER_KG:
        ei = g / data.G_PER_KG
        r = build_and_solve_odcm(_with_bc_in_objective(inst, ei), sc, objective="ghg", **S._kw())
        if not r["success"]:
            raise RuntimeError(f"BC-aware ODCM solve failed at {g} g/kg")
        # The solve's launch GHG includes the screening BC added to the objective; remove it so the
        # inventory counts conventional launch GHG once and BC once.
        bc_obj_t = N_EVENTS * sum(round(n) * bc_t_per_launch(k.split("|")[1], ei) for k, n in r["site_vehicle_launch_count"].items())
        r = dict(r, ghg_tco2e_use_phase=r["ghg_tco2e_use_phase"] - bc_obj_t)
        row = next(x for x in lca(inst, {"ODCM BC-aware": r}, dict(P0, bc_ei_methane=ei)))
        assert np.isclose(row["bc_screening_kg_per_MWh"] * fu / data.KG_PER_T, bc_obj_t, rtol=1e-9, atol=1e-6), \
            "BC in the objective must equal BC in the inventory"
        fixed = next(x for x in lca(inst, {"ODCM conventional": conv}, dict(P0, bc_ei_methane=ei)))
        vehicles = row["vehicles"]
        sites = ", ".join(sorted({k.split("|")[0] for k, n in r["site_vehicle_launch_count"].items() if n > 0.5}))
        out.append({"bc_g_per_kg_fuel": g, "vehicles": vehicles, "launch_sites": sites, "cost_musd": r["objectives"]["financial_cost_musd"],
                    "ghg_conventional_kg_per_MWh": row["ghg_conventional_kg_per_MWh"],
                    "climate_bc_screening_kg_per_MWh": row["climate_bc_screening_kg_per_MWh"],
                    "conventional_optimum_climate_bc_screening_kg_per_MWh": fixed["climate_bc_screening_kg_per_MWh"],
                    "tdcm_cost_optimal_ghg_kg_per_MWh": t_conv,
                    "orbital_lower_than_terrestrial": row["climate_bc_screening_kg_per_MWh"] < t_conv})
        # Re-optimizing cannot do worse than keeping the conventional-GHG optimum.
        assert row["climate_bc_screening_kg_per_MWh"] <= fixed["climate_bc_screening_kg_per_MWh"] * (1 + 1e-4) + 1e-9
        if g == 0.0:   # with no methane BC (and no kerosene launches) the BC-aware optimum is the conventional one
            assert np.isclose(row["ghg_conventional_kg_per_MWh"],
                              next(x for x in lca(inst, {"ODCM conventional": conv}))["ghg_conventional_kg_per_MWh"], rtol=1e-4), \
                "BC-aware optimum at zero methane BC must reproduce the conventional-GHG optimum"
    return out


def inventory_checks(designs, rows):
    """The conventional LCA must reproduce each design's optimization objectives exactly: the GHG objective equals
    manufacturing + launch + operation, and the water objective equals on-site + generation + launch-pad water."""
    for r in rows:
        obj = designs[r["design"]]["objectives"]
        ghg = r["gwp_manufacturing_t"] + r["gwp_launch_t"] + r["gwp_operation_t"]
        water = r["water_onsite_ML"] + r["water_generation_ML"]
        assert np.isclose(ghg, obj["ghg_tco2e_lifecycle"], rtol=1e-9, atol=1e-6), (r["design"], ghg, obj["ghg_tco2e_lifecycle"])
        assert np.isclose(water, obj["water_ml_lifecycle"], rtol=1e-9, atol=1e-9), (r["design"], water, obj["water_ml_lifecycle"])
    return True


def bc_checks(inst, designs, rows):
    """Consistency of the BC treatment for the fixed designs."""
    for name, r in designs.items():
        if not name.startswith("ODCM"):
            continue
        zero = next(x for x in lca(inst, {name: r}, dict(P0, bc_ei_methane=0.0, bc_ei_kerosene=0.0)))
        assert np.isclose(zero["climate_bc_screening_kg_per_MWh"], zero["ghg_conventional_kg_per_MWh"], rtol=0, atol=1e-12), \
            "zero BC indices must reproduce conventional GHG exactly"
        vals = [next(x for x in lca(inst, {name: r}, dict(P0, bc_ei_methane=g / data.G_PER_KG)))["climate_bc_screening_kg_per_MWh"]
                for g in BC_EI_GRID_G_PER_KG]
        assert all(b >= a for a, b in zip(vals, vals[1:])), "BC-inclusive climate must not decrease with the BC index"
    return True


def main():
    inst, designs = solve_designs()
    rows = lca(inst, designs)
    data.save_table("LCA", rows, description="Life-cycle inventory (t, ML, kg) and impacts per MWh of IT energy")
    data.save_table("LCA_cases", case_matrix(inst, designs))
    data.save_table("LCA_sensitivity", sensitivity(inst, designs))
    data.save_table("LCA_thresholds", thresholds(designs, rows))
    inventory_checks(designs, rows)
    bc_checks(inst, designs, rows)
    data.save_table("LCA_bc_vehicles", bc_vehicle_matrix(inst),
                    description="Screening stratospheric BC per launch by vehicle and BC case (methane cases are scenarios, not measurements)")
    data.save_table("LCA_bc_optimization", bc_optimization(inst, designs),
                    description="Orbital design re-optimized for BC-inclusive screening climate impact at each methane BC index (sensitivity)")
    for r in rows:
        print(f"  {r['design']:<34} conventional GHG {r['ghg_conventional_kg_per_MWh']:7.1f}  BC-inclusive screening {r['climate_bc_screening_kg_per_MWh']:9.1f} kgCO2e/MWh"
              f"  water {r['water_L_per_MWh']:7.1f} L/MWh")


if __name__ == "__main__":
    main()
