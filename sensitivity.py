"""
sensitivity.py -- Monte Carlo, bound tests, break-even searches, the parity map, and the terrestrial-baseline test.
Uncertain inputs and their ranges come from the workbook sheet Unsourced_Inputs.
Sheets: Uncertainty, MC_samples, Bounds, Thresholds, Parity_map, Terrestrial_sensitivity.
"""
from __future__ import annotations

import time
from copy import deepcopy

import numpy as np
from scipy.stats import spearmanr

import data
import multiobjective as moo
from odcm import build_and_solve_odcm
from tdcm import build_and_solve_tdcm

N_SAMPLES = int(data.SCALARS["mc_samples"])
SEED = 20260924
GAP = 1e-4
TIME_LIMIT_S = 60
STEPS = moo.STEPS              # simplex resolution of each Monte Carlo frontier, as in the pure-architecture frontiers
S = data.SCALARS
REG = data.UNSOURCED_INPUTS
BASE_PRICE = data.STARSHIP_PRICE_MUSD
TARGET_KG, PROJ_KG = S["launch_usd_per_kg_target"], S["launch_usd_per_kg_projection"]


def ranges() -> dict:
    """(low, base, high) of every sampled input, in its own units."""
    spread = S["compute_cost_mc_spread"]
    return {
        "launch_price": (TARGET_KG * data.STARSHIP_PAYLOAD_T * data.KG_PER_T / data.USD_PER_MUSD, BASE_PRICE, S["launch_price_expendable_musd"]),
        "compute_cost": (1 - spread, 1.0, 1 + spread),
        "launch_ghg": (-1.0, 0.0, 1.0),
        "embodied_it": (S["embodied_itload_low"], S["embodied_itload_low"], S["embodied_itload_high"]),
        "electricity_escalation": (S["electricity_price_escalation_low"], S["electricity_price_escalation"],
                                   S["electricity_price_escalation_high"]),
        "noncompute_cost": (S["noncompute_low"], S["noncompute_usd_per_kg"], S["noncompute_high"]),
        "ewaste_cost": (S["eol_low"], S["eol_it_usd_per_t"], S["eol_high"]),
    }


UNITS = {"launch_price": "$M per flight", "compute_cost": "x Epoch AI rate", "launch_ghg": "conventional launch-GHG tier (-1 low, 0 base, +1 high)",
         "embodied_it": "tCO2e/MW", "electricity_escalation": "1/yr", "noncompute_cost": "$/kg", "ewaste_cost": "$/t"}


def _launch_ghg(inst, s, u):
    for o in data._launch_options(inst):
        v = data.launch_vehicles[o["vehicle_id"]]
        if v["ghg_data_available"]:
            lo, base, hi = v["co2e_per_launch_t_low"], v["co2e_per_launch_t_base"], v["co2e_per_launch_t_high"]
            o["co2e_per_launch_t_base"] = base + u * ((hi - base) if u > 0 else (base - lo))


def _set_site_fees(inst, x):
    for site in inst["launch_sites"]:
        site["FC_l"] *= x


APPLY = {   # key -> f(inst, scalars, value in the key's own units)
    "launch_price": lambda i, s, v: data.scale_launch_price(i, s, v / BASE_PRICE),
    "compute_cost": lambda i, s, v: s.update(C_IT_TDCM=s["C_IT_TDCM"] * v, C_IT_ODCM=s["C_IT_ODCM"] * v),
    "launch_ghg": _launch_ghg,
    "embodied_it": lambda i, s, v: data.set_embodied(s, v),
    "electricity_escalation": lambda i, s, v: s.update(electricity_price_escalation=v),
    "noncompute_cost": lambda i, s, v: s.update(noncompute_usd_per_kg=v),
    "ewaste_cost": lambda i, s, v: s.update(eol_it_usd_per_t=v),
    "transfer_cost": lambda i, s, v: s.update(pi_dv=s["pi_dv"] * v),
    "site_fees": lambda i, s, v: _set_site_fees(i, v),
}
SAMPLED = [k for k, v in REG.items() if v["sampled"]]
ZERO = [k for k, v in REG.items() if v["zero_bound"]]
_missing = [k for k in SAMPLED + ZERO if k not in APPLY]
if _missing:
    raise ValueError(f"Unsourced_Inputs rows without an implementation: {_missing}")
ZERO_VALUE = {"noncompute_cost": 0.0, "transfer_cost": 0.0, "site_fees": 0.0}
ALL_ZERO = {k: ZERO_VALUE[k] for k in ZERO}


def make_run(values=None, *, changes=None, target_mw=None, mass_t=None):
    """Base-case run with Scenarios-sheet keys (changes) and register values applied."""
    inst, sc = data.make_run(module_mass_t=float(mass_t or data.DEFAULT_MODULE_MASS_T),
                          target_mw=float(target_mw or data.BASE_CASE_TARGET_MW), changes=changes)
    sc = dict(sc)
    for k, v in (values or {}).items():
        APPLY[k](inst, sc, float(v))
    inst["scalars"] = sc
    return inst, sc


def _flat(obj, path=""):
    """Leaf values of a run keyed by path; list entries keyed by their id."""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            out.update(_flat(v, f"{path}.{k}" if path else str(k)))
        return out
    if isinstance(obj, list):
        out = {}
        for i, v in enumerate(obj):
            tag = next((v[k] for k in ("id", "option_id", "vehicle_id") if isinstance(v, dict) and k in v), i)
            out.update(_flat(v, f"{path}[{tag}]" if not isinstance(v, dict) or "option_id" not in v
                             else f"{path}[{v['option_id']}]"))
        return out
    return {path: obj}


def _changed(a, b):
    fa, fb = _flat(a), _flat(b)
    return sorted({k for k in fa.keys() | fb.keys()
                   if fa.get(k) != fb.get(k) and not (isinstance(fa.get(k), float) and isinstance(fb.get(k), float)
                                                      and np.isnan(fa[k]) and np.isnan(fb[k]))})


def _field(path):
    """Generic name of a changed path: list ids collapsed and leaf kept."""
    import re
    return re.sub(r"\[[^\]]*\]", "[*]", path)


_STARSHIP = {"launch_options[*].vc_v", "eligible_launch_options[*].vc_v", "scalars.pi_dv"}
SCENARIO_ALLOWED = {
    "launch_usd_per_kg": _STARSHIP,
    "carbon_price_in_cost": {"scalars.carbon_price_in_cost"},
    "electricity_price_escalation": {"scalars.electricity_price_escalation"},
    "eclipse_storage": {"scalars.eclipse_storage", "mass_per_mw_tons", "module_mw"},
    "polar_starship_pad": {"scalars.polar_starship_pad",
                           *(f"{lst}[*].{f}" for lst in ("launch_options", "eligible_launch_options")
                             for f in ['site_id', 'vehicle_id', 'availability', 'modules_per_launch', 'optimization_eligible', 'payload_kg', 'vc_v', 'co2e_per_launch_t_base', 'ghg_data_available', 'water_ml_per_launch_base', 'water_data_available']),
                           *(f"launch_sites[*].{f}" for f in ['id', 'name', 'state', 'lat', 'FC_l', 'incl_lo', 'incl_hi'])},
    "mass_per_mw_scale": {"mass_per_mw_tons", "module_mw", "non_compute_mass_scale"},
    "transfer_cost_scale": {"scalars.pi_dv"},
    "it_hardware_cost_scale": {"scalars.C_IT_TDCM", "scalars.C_IT_ODCM"},
    "pue_overhead_scale": {"scalars.kappa1", "scalars.kappa2"},
    "water_intensity_scale": {"tdcm_sites[*].alpha"},
    "terrestrial_cap_share": {"terrestrial_cap_mw"},
    "terrestrial_cap_mw": {"terrestrial_cap_mw"},
    "water_stress_threshold": {"scalars.water_stress_threshold"},
    "water_stress_2050": {"scalars.water_stress_2050"},
    "queue_completion_rate": {"scalars.queue_completion_rate", "tdcm_sites[*].CAPmax_d"},
    "restricted_sites": {"tdcm_sites[*].restricted"},
}
MC_ALLOWED = {
    "launch_price": _STARSHIP,
    "compute_cost": {"scalars.C_IT_TDCM", "scalars.C_IT_ODCM"},
    "launch_ghg": {"launch_options[*].co2e_per_launch_t_base", "eligible_launch_options[*].co2e_per_launch_t_base"},
    "embodied_it": {"scalars.gamma_embodied_it", "scalars.gamma_embodied_structure"},
    "electricity_escalation": {"scalars.electricity_price_escalation"},
    "noncompute_cost": {"scalars.noncompute_usd_per_kg"},
    "ewaste_cost": {"scalars.eol_it_usd_per_t"},
    "transfer_cost": {"scalars.pi_dv"},
    "site_fees": {"launch_sites[*].FC_l"},
}


def isolation_check(verbose=True):
    """Check each scenario and Monte Carlo input changes only its intended inputs."""
    report = {}
    tgt, m = data.BASE_CASE_TARGET_MW, data.DEFAULT_MODULE_MASS_T
    for name in data.SCENARIOS:
        diff = data.scenario_diff(name)
        inst_id, target = data.required_instance(name), data.scenario_target_mw(name)
        base, _ = data.make_run(instance_id=inst_id, module_mass_t=m, target_mw=target, scenario_name=data.BASE_SCENARIO)
        run, _ = data.make_run(instance_id=inst_id, module_mass_t=m, target_mw=target, scenario_name=name)
        changed = {_field(p) for p in _changed(base, run)}
        allowed = set().union(*(SCENARIO_ALLOWED.get(k, set()) for k in diff if k not in ("target_mw", "instance_required", "target_headroom_multiple")))
        assert changed <= allowed, (name, changed - allowed)
        assert all(SCENARIO_ALLOWED[k] & changed for k in diff if k in SCENARIO_ALLOWED), name
        if "instance_required" in diff:   # S3
            i1, _ = data.make_run(module_mass_t=m, target_mw=target, scenario_name=data.BASE_SCENARIO)
            s3 = {_field(p).split(".")[0].split("[")[0] for p in _changed(i1, run)}
            assert s3 <= {"instance_id", "manufacturers", "factories", "launch_sites", "launch_options",
                          "eligible_launch_options", "port_orbits", "odc"}, s3
            changed = {f"instance tables: {sorted(s3)}", f"target_mw = {target:g}"}
        report[name] = sorted(changed)
    base, _ = make_run()
    lo_hi = ranges()
    for key in APPLY:
        vals = [0.0] if key not in lo_hi else [x for x in (lo_hi[key][0], lo_hi[key][2]) if x != lo_hi[key][1]]
        for v in vals:
            run, _ = make_run({key: v})
            changed = {_field(p) for p in _changed(base, run)}
            assert changed and changed <= MC_ALLOWED[key], (key, v, changed - MC_ALLOWED[key])
            report[f"MC {key} = {v:g}"] = sorted(changed)
    if verbose:
        for k, v in report.items():
            print(f"  {k:<38} {', '.join(v) or '(none)'}")
    return report


def _kw(**extra):
    return dict(mip_rel_gap=GAP, time_limit=TIME_LIMIT_S, verbose=False, **extra)


def cost_ratio(values=None, **kw) -> dict:
    inst, sc = make_run(values, **kw)
    o = build_and_solve_odcm(inst, sc, objective="cost", **_kw())
    t = build_and_solve_tdcm(inst, sc, objective="cost", **_kw())
    if not (o["success"] and t["success"]):
        return {"odcm_musd": None, "tdcm_musd": None, "ratio": None}
    key = "cost_with_carbon_price_musd" if float(sc["carbon_price_in_cost"]) else "financial_cost_musd"
    oc, tc = o["objectives"][key], t["objectives"][key]
    return {"odcm_musd": oc, "tdcm_musd": tc, "ratio": oc / tc}

def _sample(args):
    i, x = args
    try:
        return _solve_sample(i, x)
    except RuntimeError:
        return dict(sample=i, **x, odcm_min_cost=np.nan, tdcm_min_cost=np.nan, cost_ratio=np.nan, ghg_ratio=np.nan,
                    water_ratio=np.nan, odcm_points_on_union=0, hv_share_added_by_orbital=np.nan)


def _solve_sample(i, x):
    inst, sc = make_run(x)
    fo, io, _ = moo.frontier(lambda obj, **kw: build_and_solve_odcm(inst, sc, objective=obj, **_kw(**kw)), steps=STEPS["ODCM"], tag="ODCM")
    ft, it, _ = moo.frontier(lambda obj, **kw: build_and_solve_tdcm(inst, sc, objective=obj, **_kw(**kw)), steps=STEPS["TDCM"], tag="TDCM")
    union = moo.pareto(fo + ft)
    return dict(sample=i, **x, odcm_min_cost=io["cost"], tdcm_min_cost=it["cost"],
                cost_ratio=io["cost"] / it["cost"], ghg_ratio=io["ghg"] / it["ghg"], water_ratio=io["water"] / it["water"],
                odcm_points_on_union=sum(1 for p in union if p["tag"] == "ODCM"),
                hv_share_added_by_orbital=moo.hv_contribution(fo + ft, ft)[2])


def monte_carlo(n=N_SAMPLES, seed=SEED, verbose=True):
    """All samples are drawn first (reproducible), then solved on every core."""
    import os
    from concurrent.futures import ProcessPoolExecutor
    rng, rg = np.random.default_rng(seed), ranges()
    draws = [(i, {k: float(rng.triangular(*rg[k])) if rg[k][0] < rg[k][2] else rg[k][1] for k in SAMPLED}) for i in range(n)]
    rows, t0 = [], time.perf_counter()
    with ProcessPoolExecutor(max_workers=os.cpu_count() or 1) as ex:
        for row in ex.map(_sample, draws, chunksize=5):
            rows.append(row)
            if verbose and len(rows) % 50 == 0:
                print(f"  {len(rows)}/{n} samples ({time.perf_counter() - t0:.0f} s)")
    return rows


def summarize(rows):
    out = []
    for m in ("cost_ratio", "ghg_ratio", "water_ratio", "hv_share_added_by_orbital"):
        v = np.array([r[m] for r in rows if np.isfinite(r[m])])
        out.append({"metric": m, "n": len(v), "p5": np.percentile(v, 5), "p50": np.percentile(v, 50),
                    "p95": np.percentile(v, 95), "mean": v.mean(),
                    "share_below_1" if m.endswith("ratio") else "share_above_0":
                    float((v < 1).mean()) if m.endswith("ratio") else float((v > 0).mean())})
    out.append({"metric": "share_with_orbital_design_on_frontier", "n": len(rows),
                "mean": float(np.mean([r["odcm_points_on_union"] > 0 for r in rows]))})
    for target in ("cost_ratio", "hv_share_added_by_orbital"):
        ok = [r for r in rows if np.isfinite(r[target])]
        y = [r[target] for r in ok]
        for k in SAMPLED:
            out.append({"metric": f"spearman_{target}_vs_{k}", "n": len(ok),
                        "mean": float(spearmanr([r[k] for r in ok], y).statistic)})
    return out


def _price_at(usd_per_kg):
    return {"launch_price": usd_per_kg * data.STARSHIP_PAYLOAD_T * data.KG_PER_T / data.USD_PER_MUSD}


S7 = data.scenario_diff(data.TECH_SCENARIO)
S5 = data.scenario_diff("S5 Grid-Stress-High")
S6 = data.scenario_diff("S6 Dawn-Dusk-SSO")


def bound_cases():
    """(case, description, register values, make_run keywords)."""
    best_mass = {"mass_per_mw_scale": S7["mass_per_mw_scale"]}
    stress = {**S5, "carbon_price_in_cost": 1.0, "c_gamma": S["c_gamma_high"]}
    return [
        ("Baseline", "Disclosed Starship price", {}, {}),
        *[(f"Remove {k}", f"{REG[k]['input']} set to zero", {k: ZERO_VALUE[k]}, {}) for k in ZERO],
        ("Remove all unsourced", "All unsourced orbital costs removed", ALL_ZERO, {}),
        ("Launch projection", f"Launch at the ${PROJ_KG:,.0f}/kg projection", _price_at(PROJ_KG), {}),
        ("Launch target", f"Launch at the ${TARGET_KG:,.0f}/kg fully reused cost estimate", _price_at(TARGET_KG), {}),
        ("Target and unsourced removed", f"${TARGET_KG:,.0f}/kg and all unsourced costs removed",
         dict(ALL_ZERO, **_price_at(TARGET_KG)), {}),
        ("Dawn-dusk orbit", "No eclipse storage; sun-synchronous slot from a hypothetical polar Starship pad", {},
         {"changes": {k: S6[k] for k in ("eclipse_storage", "polar_starship_pad")}}),
        ("Orbital best case", f"${TARGET_KG:,.0f}/kg, unsourced removed, lighter modules",
         dict(ALL_ZERO, **_price_at(TARGET_KG)), {"changes": best_mass}),
        ("Best case vs terrestrial stress", "Orbital best case against high electricity escalation and carbon price",
         dict(ALL_ZERO, **_price_at(TARGET_KG)), {"changes": {**best_mass, **stress}}),
    ]


BREAKEVEN = [   # name, value -> (register values, keywords), search range, unit
    ("Launch price", lambda v: ({"launch_price": v}, {}), (0.0, BASE_PRICE), "$M per flight"),
    ("Launch price, unsourced removed", lambda v: (dict(ALL_ZERO, launch_price=v), {}), (0.0, BASE_PRICE), "$M per flight"),
    ("Specific mass, unsourced removed", lambda v: (ALL_ZERO, {"changes": {"mass_per_mw_scale": v}}), (0.01, 1.0),
     "x base non-compute specific mass"),
]


def breakeven(fn, lo, hi, iters=16):
    def r(v):
        vals, kw = fn(v)
        x = cost_ratio(vals, **kw)["ratio"]
        return np.inf if x is None else x
    r_lo, r_hi = r(lo), r(hi)
    best = min(r_lo, r_hi)
    if best > 1:
        return None, f"no parity in range (best ratio {best:.3f})", best
    if max(r_lo, r_hi) <= 1:
        return hi, "parity across the whole range", best
    a, b = lo, hi
    for _ in range(iters):
        m = 0.5 * (a + b)
        if (r(m) <= 1) == (r_lo <= 1):
            a = m
        else:
            b = m
    return 0.5 * (a + b), "parity threshold", best

def map_axes():
    """Parity-map axes: launch $/kg and non-compute spacecraft $/kg."""
    l_pts = [TARGET_KG, PROJ_KG, data.STARSHIP_USD_PER_KG]
    launch = sorted(set(l_pts + [float(np.sqrt(a * b)) for a, b in zip(l_pts, l_pts[1:])]))
    nc = (S["noncompute_low"], S["noncompute_usd_per_kg"], S["noncompute_high"])
    return launch, [nc[0] / 2, *nc, 2 * nc[2]]

ELECTRICITY_STRESS = 2.0   # multiple of the highest hub price in the strongest electricity case

def terrestrial_baseline():
    """Base-case TDCM re-solved with electricity and land at the highest workbook values and with its cost-optimal
    region excluded. The ODCM design does not change, so only the denominator of the cost ratio moves."""
    inst0, sc = make_run()
    o = build_and_solve_odcm(inst0, sc, objective="cost", **_kw())
    if not o["success"]:
        raise RuntimeError(f"terrestrial baseline: ODCM failed ({o['message']})")
    hub = max(v for k, v in data.HUB_PRICES.items() if k != "All hubs")              # $/MWh
    hub_name = next(k for k, v in data.HUB_PRICES.items() if v == hub)
    land = max(v for k, v in data.LAND_PRICES.items() if k != "other")              # $M/acre
    pi_hub, ll = hub / data.KWH_PER_MWH, land * data.LAND_ACRES_PER_MW              # $/kWh, $M/MW
    k = ELECTRICITY_STRESS
    cases = [("Base", {}),
             (f"All regions at the highest hub price ({hub_name})", {"pi_e": pi_hub}),
             (f"All regions at {k:g} x the highest hub price", {"pi_e": k * pi_hub}),
             ("All regions at the highest state land price", {"LL": ll}),
             ("Highest hub price and highest land price", {"pi_e": pi_hub, "LL": ll}),
             (f"{k:g} x the highest hub price and highest land price", {"pi_e": k * pi_hub, "LL": ll}),
             ("Cost-optimal region excluded", None)]
    rows, best = [], None
    for name, change in cases:
        inst = deepcopy(inst0)
        for site in inst["tdcm_sites"]:
            if change is None:                     # same exclusion as a local restriction (data.site_admissible)
                site["restricted"] = site.get("restricted", False) or site["id"] in best
            else:
                site.update(change)
        t = build_and_solve_tdcm(inst, sc, objective="cost", **_kw())
        if not t["success"]:
            raise RuntimeError(f"terrestrial baseline: TDCM failed ({name})")
        best = best or t["active_sites"]
        tc = t["objectives"]["financial_cost_musd"]
        rows.append({"case": name, "target_mw": inst0["target_mw"], "hub_usd_per_mwh": hub, "land_musd_per_acre": land,
                     "odcm_musd": o["objectives"]["financial_cost_musd"], "tdcm_musd": tc,
                     "ratio": o["objectives"]["financial_cost_musd"] / tc, "tdcm_sites": t["active_sites"]})
        print(f"  {name:<52} ratio {rows[-1]['ratio']:.3f}  ({', '.join(t['active_sites'])})")
    assert rows[-1]["tdcm_musd"] >= rows[0]["tdcm_musd"] - 1e-6 and not set(rows[-1]["tdcm_sites"]) & set(best)
    assert all(r["tdcm_musd"] >= rows[0]["tdcm_musd"] - 1e-6 for r in rows)    # every stress raises the terrestrial cost
    return rows

def parity_map():
    launch, noncompute = map_axes()
    return [{"launch_usd_per_kg": lk, "noncompute_usd_per_kg": nk,
             "ratio": cost_ratio({**_price_at(lk), "noncompute_cost": nk})["ratio"]} for lk in launch for nk in noncompute]

def main(run_mc=True, run_bounds=True):
    if run_bounds:
        rows = []
        for name, desc, vals, kw in bound_cases():
            r = cost_ratio(vals, **kw)
            rows.append({"group": "bound", "case": name, "description": desc, "target_mw": data.BASE_CASE_TARGET_MW, **r})
            print(f"  {name:<40} " + ("infeasible" if r["ratio"] is None else f"ratio {r['ratio']:.3f}"))
        data.save_table("Bounds", rows)
        be = []
        for name, fn, (lo, hi), unit in BREAKEVEN:
            v, status, best = breakeven(fn, lo, hi)
            be.append({"threshold": name, "value": v, "unit": unit, "status": status, "best_ratio_in_range": best})
            print(f"  {name:<40} {status}" + ("" if v is None else f": {v:.4g} {unit}"))
        data.save_table("Thresholds", be)
        data.save_table("Parity_map", parity_map(),
                        description="ODCM/TDCM cost ratio at the base case over launch price and non-compute spacecraft cost")
        data.save_table("Terrestrial_sensitivity", terrestrial_baseline(),
                        description="Cost ratio at the base case with the TDCM's electricity and land prices at the highest "
                                    "workbook values and with its cost-optimal region excluded ($M PV)")
    if run_mc:
        rows = monte_carlo()
        rg = ranges()
        data.save_table("MC_samples", rows, description="Monte Carlo samples: drawn inputs (own units) and results")
        data.save_table("Uncertainty", summarize(rows) + [
            {"metric": f"input_{k}", "low": rg[k][0], "mode": rg[k][1], "high": rg[k][2], "unit": UNITS[k]} for k in SAMPLED],
            description="Monte Carlo summary (input_ rows give each input's triangular low, mode and high)")

if __name__ == "__main__":
    main()
