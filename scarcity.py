"""
scarcity.py -- constrained terrestrial expansion (Section 4.3, Tables 5 and 7, Figure 7).

  K_T     terrestrial headroom [MW]: capacity the admissible regions can host
  nu_min  1 - K_T / Target, the minimum orbital share above the headroom
  p_s     scarcity premium [$M/MW, PV]: orbital cost per MW of shortfall minus c'_T,
          the cost per MW of the most expensive region the ground design uses
  v*      p_s / Lambda, break-even value of a MW-year of computing [$M/MW-yr]
Sheets: Headroom, Scarcity_sweep.
"""
from __future__ import annotations

import numpy as np

import data
from data import SCALARS as S
from odcm import build_and_solve_odcm
from tdcm import build_and_solve_tdcm

GAP_ODCM, GAP_TDCM = 1e-6, 1e-7
MASS = float(data.DEFAULT_MODULE_MASS_T)
SCENARIOS = [data.BASE_SCENARIO] + data.SCARCITY_SCENARIOS
BASE_REF_TARGET = max(c["target_mw"] for c in data.ENABLED_CASES.values())     # S1 shown at 5 GW
SWEEP_FACTORS = [float(x) for x in np.linspace(0.5, 2.0, int(S["scarcity_sweep_steps"]))]
LAMBDA = data.annuity_factor(S)
NAMES = {d["id"]: d["name"] for d in data.tdcm_sites_base}


def _run(name, target_mw):
    return data.make_run(instance_id=data.required_instance(name), module_mass_t=MASS, target_mw=float(target_mw),
                         scenario_name=name)


def _solve(fn, inst, sc, gap, what):
    r = fn(inst, sc, objective="cost", verbose=False, mip_rel_gap=gap)
    if not r["success"]:
        raise RuntimeError(f"{what}: {r['message']}")
    return r


def headroom_of(name):
    inst, sc = _run(name, 1.0)
    return data.terrestrial_headroom_mw(inst, sc)


def portfolio(name: str, target_mw: float) -> dict:
    """Cheapest feasible portfolio for one target: cost, conventional GHG, water, p_s, v*."""
    H = headroom_of(name)
    t_mw = min(float(target_mw), H)
    d_mw = float(target_mw) - t_mw
    t = _solve(build_and_solve_tdcm, *_run(name, t_mw), GAP_TDCM, f"TDCM {name}")
    parts = [t["objectives"]]
    row = {"scenario": name, "target_mw": float(target_mw), "headroom_mw": H, "min_orbital_share": d_mw / float(target_mw),
           "terrestrial_mw": t_mw, "orbital_mw": d_mw, "terrestrial_sites": t["active_sites"],
           "terrestrial_marginal_musd_per_mw": t["marginal_cost_musd_per_mw"], "orbital_launches_per_year": 0.0}
    if d_mw > 1e-6:
        o = _solve(build_and_solve_odcm, *_run(name, d_mw), GAP_ODCM, f"ODCM {name}")
        parts.append(o["objectives"])
        c_o = o["objectives"]["financial_cost_musd"] / d_mw
        p = c_o - t["marginal_cost_musd_per_mw"]
        row.update({"orbital_musd_per_mw": c_o, "premium_musd_per_mw": p, "premium_musd_per_mw_yr": p / LAMBDA,
                    "premium_usd_per_kw_month": p / LAMBDA * data.USD_PER_MUSD / data.KW_PER_MW / 12,
                    "orbital_launches_per_year": o["launches_per_year"]})
    for k, key in (("cost_musd", "financial_cost_musd"), ("ghg_t", "ghg_tco2e_lifecycle"), ("water_ml", "water_ml_lifecycle")):
        row[f"portfolio_{k}"] = sum(x[key] for x in parts)
        row[f"portfolio_{k}_per_mw"] = row[f"portfolio_{k}"] / float(target_mw)
    return row


def headroom_table():
    """Table 7 rows, with regions in merit order (cheapest PV cost per MW first)."""
    rows = []
    for name in SCENARIOS:
        row = portfolio(name, BASE_REF_TARGET if name == data.BASE_SCENARIO else data.scenario_target_mw(name))
        inst, sc = _run(name, row["headroom_mw"])
        src = data.BASE_SCENARIO if inst.get("terrestrial_cap_mw") is not None else name
        full = _solve(build_and_solve_tdcm, *_run(src, headroom_of(src)), GAP_TDCM, f"TDCM {src} at headroom")
        order = sorted(full["site_detail"].items(), key=lambda kv: kv[1]["unit_cost_musd_per_mw"])
        row.update({"regions_admissible": sum(data.site_admissible(d, sc) for d in inst["tdcm_sites"]), "excluded_sites": [d["id"] for d in inst["tdcm_sites"] if not data.site_admissible(d, sc)],
                    "merit_order": [f"{sid} {NAMES[sid]}" for sid, _ in order],
                    "marginal_first_region_musd_per_mw": order[0][1]["unit_cost_musd_per_mw"],
                    "marginal_at_headroom_musd_per_mw": order[-1][1]["unit_cost_musd_per_mw"]})
        rows.append(row)
    return rows


def sweep():
    """Figure 7: targets from 0.5 to 2 times each scenario's headroom."""
    rows = []
    for name in SCENARIOS:
        H = headroom_of(name)
        for f in SWEEP_FACTORS:
            rows.append(dict(portfolio(name, f * H), headroom_factor=f))
    return rows


def checks(head):
    """Consistency checks on the headroom, portfolios and nu_min."""
    b = head[0]
    assert b["orbital_mw"] == 0
    t = _solve(build_and_solve_tdcm, *_run(data.BASE_SCENARIO, b["target_mw"]), GAP_TDCM, "TDCM S1")
    assert np.isclose(t["objectives"]["financial_cost_musd"], b["portfolio_cost_musd"], rtol=1e-12)
    for h in head:
        assert np.isclose(h["terrestrial_mw"] + h["orbital_mw"], h["target_mw"]) and h["terrestrial_mw"] <= h["headroom_mw"] + 1e-6
        if "target_headroom_multiple" in data.SCENARIOS.get(h["scenario"], {}):
            assert np.isclose(h["min_orbital_share"], 1 - 1 / S["scarcity_target_headroom_multiple"])
        if h["orbital_mw"] > 0:
            assert h["premium_musd_per_mw"] > 0


def main():
    head = headroom_table()
    checks(head)
    for h in head:
        print(f"  {h['scenario']:<26} regions {h['regions_admissible']:>2}  headroom {h['headroom_mw'] / 1e3:6.1f} GW  "
              f"target {h['target_mw'] / 1e3:6.1f} GW  portfolio ${h['portfolio_cost_musd'] / 1e3:,.0f}B")
    data.save_table("Headroom", head, description="Table 7: terrestrial headroom and the cheapest feasible portfolio "
                    "(S1, S8 at 5 GW; S9-S13 at 1.25 x headroom; $M PV, tCO2e, ML)")
    data.save_table("Scarcity_sweep", sweep(), description="Figure 7: cheapest feasible portfolio for targets from 0.5 to 2 x headroom")


if __name__ == "__main__":
    main()
