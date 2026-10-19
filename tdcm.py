"""
tdcm.py -- Terrestrial Data Center Model (TDCM), a MILP over candidate sites d.

Variables per site: Cap_d >= 0 IT capacity [MW], E_d >= 0 annual electricity
[MWh/yr], W_d >= 0 annual cooling water [ML/yr], G_d >= 0 annual grid GHG
[tCO2e/yr], s_d binary activation.

Objectives at every solution (one is minimized):
  C_T  present-value cost [$M]: compute hardware at each refresh, facility
       capital, land, maintenance, electricity and water at escalated prices,
       and e-waste treatment of retired hardware. The carbon price enters the
       objective only when carbon_price_in_cost = 1; the carbon-priced cost is
       always reported.
  G_T  conventional life-cycle GHG [tCO2e], undiscounted: grid electricity over
       the horizon plus embodied carbon (IT at every refresh, the building once).
       The BC-inclusive screening metric is ODCM-specific and is evaluated in lca.py.
  W_T  life-cycle water [ML]: on-site cooling plus electricity-generation water.

Constraints: B1 Cap_d <= CAPmax_d s_d; B2 E_d = PUE_d 8760 Cap_d;
B3 W_d = alpha_d E_d; B4 G_d = gamma_d E_d; B5 sum Cap_d = target; sites at or
above the Aqueduct high-stress threshold cannot be activated.
"""
from __future__ import annotations

import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

from data import (HOURS_PER_YEAR, KWH_PER_MWH, L_PER_ML, LCA_PARAMS, USD_PER_MUSD, annuity_factor, carbon_price_factors, escalated_annuity,
                  eol_multiplier, refresh_count, refresh_multiplier)

ML_PER_MWH_PER_L_PER_KWH = KWH_PER_MWH / L_PER_ML         # 1 L/kWh = 1e-3 ML/MWh
MUSD_PER_MWH_PER_USD_PER_KWH = KWH_PER_MWH / USD_PER_MUSD  # 1 $/kWh = $1e-3 M/MWh
EPS_KEYS = {"cost_musd", "ghg_tco2e", "water_ml"}


def build_and_solve_tdcm(inst, scalars=None, *, objective="cost", epsilon_constraints=None,
                         scalarization=None, verbose=True, mip_rel_gap=0.005, time_limit=None):
    total_start = time.perf_counter()
    S = scalars or inst["scalars"]
    D = inst["tdcm_sites"]
    n = len(D)
    target_mw = float(inst["target_mw"])
    T = float(S["T_horizon"])
    eps = dict(epsilon_constraints or {})
    if set(eps) - EPS_KEYS:
        raise ValueError(f"unknown epsilon constraint(s): {sorted(set(eps) - EPS_KEYS)}")

    # Site coefficients. PUE = 1 + kappa1 CDD + kappa2.
    pue = np.array([1.0 + S["kappa1"] * d["CDD"] + S["kappa2"] for d in D])
    mwh_per_mw = pue * HOURS_PER_YEAR
    water_ml_per_mwh = np.array([d["alpha"] for d in D]) * ML_PER_MWH_PER_L_PER_KWH
    rho = np.array([d["rho"] for d in D])
    gen_water_ml_per_mwh = ((1 - rho) * LCA_PARAMS["wcf_thermo"]["value"]
                            + rho * LCA_PARAMS["wcf_renewable"]["value"]) * ML_PER_MWH_PER_L_PER_KWH
    gamma = np.array([d["gamma"] for d in D])   # eGRID total output rate, kgCO2e/kWh = tCO2e/MWh

    # Variable blocks: Cap, E, W, G, s.
    CAP, E, W, G, SV = (slice(k * n, (k + 1) * n) for k in range(5))
    nvar = 5 * n

    annuity = annuity_factor(S)
    a_elec = escalated_annuity(S, S["electricity_price_escalation"], S["electricity_escalation_years"])
    a_water = escalated_annuity(S, S["water_price_escalation"], S["water_escalation_years"])
    refresh_mult = refresh_multiplier(T, S["REFRESH_YEARS"], S["discount_r"])
    n_events = refresh_count(T, S["REFRESH_YEARS"])
    it_mass_t_per_mw = float(S["compute_mass_t_per_mw"]) * n_events
    # Retired IT hardware is treated as e-waste at each retirement (years 5, 10, 15).
    ewaste_per_mw = S["eol_it_usd_per_t"] * it_mass_t_per_mw / n_events / USD_PER_MUSD * eol_multiplier(T, S["REFRESH_YEARS"], S["discount_r"])
    embodied_per_mw = float(S["gamma_embodied_it"]) * n_events + float(S["gamma_embodied_structure"])
    land = np.array([d["LL"] for d in D])
    pi_e = np.array([d["pi_e"] for d in D])

    c_cost = np.zeros(nvar)
    c_cost[CAP] = (S["C_IT_TDCM"] * refresh_mult + land + S["IC_PER_MW"]
                   + annuity * S["MC_PER_MW"] + ewaste_per_mw)
    c_cost[E] = a_elec * pi_e * MUSD_PER_MWH_PER_USD_PER_KWH
    c_cost[W] = a_water * S["c_w"]
    c_ghg = np.zeros(nvar)
    c_ghg[G] = T
    c_ghg[CAP] = embodied_per_mw
    c_water = np.zeros(nvar)
    c_water[W] = T
    c_water[E] = T * gen_water_ml_per_mwh

    # Carbon price on annual emissions and on manufacturing when it occurs:
    # IT at each refresh (discounted like the purchase), the structure at build.
    price = S["c_gamma"] / USD_PER_MUSD                                     # $M per tCO2e
    annual_pv, event_pv = carbon_price_factors(S)
    carbon_per_mw = price * (float(S["gamma_embodied_it"]) * event_pv + float(S["gamma_embodied_structure"]))
    c_carbon = np.zeros(nvar)
    c_carbon[G] = annual_pv * price
    c_carbon[CAP] = carbon_per_mw
    c_cost_carbon = c_cost + c_carbon
    cost_vec = c_cost_carbon if float(S["carbon_price_in_cost"]) else c_cost

    rows = []
    vectors = {"cost": cost_vec, "ghg": c_ghg, "water": c_water}
    if objective == "tchebycheff":
        from multiobjective import tchebycheff_extend
        ext, c, z, tcheb_rows = tchebycheff_extend(vectors, scalarization)
        rows += [(coef, -np.inf, hi) for coef, hi in tcheb_rows]
        pad = lambda v: np.append(v, 0.0)
        c_cost, c_cost_carbon = pad(c_cost), pad(c_cost_carbon)
        vectors = {"cost": ext["cost"], "ghg": ext["ghg"], "water": ext["water"]}
        c_ghg, c_water = vectors["ghg"], vectors["water"]
        nvar += 1
    else:
        c, z = vectors[objective], None

    lb, ub, integrality = np.zeros(nvar), np.full(nvar, np.inf), np.zeros(nvar)
    if z is not None:
        lb[z] = -np.inf
    ub[SV], integrality[SV] = 1.0, 1.0
    ws = np.array([d["WS"] for d in D])
    ub[SV][ws >= S["water_stress_threshold"]] = 0.0

    def r(idx_val, lo=-np.inf, hi=np.inf):
        rows.append((idx_val, lo, hi))

    for i, d in enumerate(D):
        r({CAP.start + i: 1.0, SV.start + i: -float(d["CAPmax_d"])}, hi=0.0)            # B1
        r({E.start + i: 1.0, CAP.start + i: -mwh_per_mw[i]}, 0.0, 0.0)                  # B2
        r({W.start + i: 1.0, E.start + i: -water_ml_per_mwh[i]}, 0.0, 0.0)              # B3
        r({G.start + i: 1.0, E.start + i: -gamma[i]}, 0.0, 0.0)                         # B4
    r({CAP.start + i: 1.0 for i in range(n)}, target_mw, target_mw)                      # B5
    for key, k in (("cost_musd", "cost"), ("ghg_tco2e", "ghg"), ("water_ml", "water")):
        if key in eps:
            v = vectors[k]
            r({int(j): float(v[j]) for j in np.flatnonzero(v)}, hi=float(eps[key]))

    A = lil_matrix((len(rows), nvar))
    for ri, (coef, _, _) in enumerate(rows):
        for j, v in coef.items():
            A[ri, j] = v
    A_csr = A.tocsr()

    solve_start = time.perf_counter()
    res = milp(
        c=c,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A_csr, [x[1] for x in rows], [x[2] for x in rows]),
        options={"disp": False, "mip_rel_gap": mip_rel_gap,
                 **({"time_limit": float(time_limit)} if time_limit else {})},
    )
    solve_s = time.perf_counter() - solve_start
    setup_s = solve_start - total_start

    ok = res.x is not None and res.status in (0, 1)   # status 1: time limit with an incumbent
    if verbose:
        print(f"  [TDCM] status={res.status} ({res.message}) obj={res.fun if ok else None}")
    
    out = {
        "success": ok,
        "status": res.status,
        "message": res.message,
        "objective": float(res.fun) if ok else None,
        "target_mw": target_mw,

        "n_variables": nvar,
        "n_integer": int(integrality.sum()),
        "n_binary": int(integrality.sum()),
        "n_constraints": len(rows),
        "matrix_nonzeros": A_csr.nnz,

        "requested_mip_gap": mip_rel_gap,
        "mip_gap": float(getattr(res, "mip_gap", 0.0) or 0.0) if ok else None,
        "mip_node_count": int(getattr(res, "mip_node_count", 0) or 0),

        "setup_s": setup_s,
        "solve_s": solve_s,

        "n_candidate_sites": n,
    }

    if not ok:
        out["total_s"] = time.perf_counter() - total_start
        return out

    assert np.all(np.abs(res.x[SV] - np.round(res.x[SV])) < 1e-6)
    x = res.x.copy()
    x[SV] = np.round(x[SV])
    cap, e, w, g, s = x[CAP], x[E], x[W], x[G], x[SV]
    total = float(cap.sum())
    out["objectives"] = {
        "financial_cost_musd": float(c_cost @ x),
        "cost_with_carbon_price_musd": float(c_cost_carbon @ x),
        "ghg_tco2e_lifecycle": float(c_ghg @ x),
        "ghg_tco2e_use_phase": T * float(g.sum()),
        "water_ml_lifecycle": float(c_water @ x),
        "water_ml_direct": T * float(w.sum()),
    }
    out.update({
        "Z_hardware": S["C_IT_TDCM"] * refresh_mult * total,
        "Z_land": float(land @ cap),
        "Z_energy": float(c_cost[E] @ e),
        "Z_water": float(a_water * S["c_w"] * w.sum()),
        "Z_infra_capex": S["IC_PER_MW"] * total,
        "Z_infra_maintenance": annuity * S["MC_PER_MW"] * total,
        "Z_ewaste": ewaste_per_mw * total,
        "Z_carbon": float(c_carbon[:5 * n] @ x[:5 * n]),
        "capacity_built_mw": total,
        "E_total_MWh": float(e.sum()),
        "active_sites": [D[i]["id"] for i in range(n) if s[i] > 0.5 and cap[i] > 1e-6],
        "site_detail": {D[i]["id"]: {"Cap_MW": float(cap[i]), "PUE": float(pue[i]), "E_MWh": float(e[i]),
                                     "W_ML": float(w[i]), "Gamma_t": float(g[i])}
                        for i in range(n) if s[i] > 0.5},
    })
   
    assert np.isclose(total, target_mw)
    capmax = np.array([float(d["CAPmax_d"]) for d in D])
    assert np.all(cap <= capmax * s + 1e-6)                                # capacity only at active sites
    assert np.all(cap[ws >= S["water_stress_threshold"]] <= 1e-9)          # water-stressed regions excluded
    assert np.allclose(e, mwh_per_mw * cap, rtol=1e-7, atol=1e-6)          # E = PUE x 8760 x Cap
    assert np.allclose(w, water_ml_per_mwh * e, rtol=1e-7, atol=1e-6)      # W = alpha x E
    assert np.allclose(g, gamma * e, rtol=1e-7, atol=1e-6)                 # G = gamma x E
    parts = sum(out[k] for k in ("Z_hardware", "Z_land", "Z_energy", "Z_water",
                                 "Z_infra_capex", "Z_infra_maintenance", "Z_ewaste"))
    assert np.isclose(parts, out["objectives"]["financial_cost_musd"], rtol=1e-9, atol=1e-6)
    out["total_s"] = time.perf_counter() - total_start
    return out