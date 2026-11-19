"""
odcm.py -- Orbital Data Center Model (ODCM), a five-layer MILP.

Network:
    manufacturers M -> factories F -> launch sites L -> port orbits A -> orbital slots O

Variables:
    x_mf, w_f, u_fl, v_pa, n_pa, g_ao integer flows;
    y_l, z_a, q_o activation binaries.

Objectives:
    C_O  present-value life-cycle cost [$M]
    G_O  life-cycle GHG [tCO2e]
    W_O  life-cycle water [ML]

Launches use eligible site-vehicle options P from data.py. Transfer costs
include launch-insertion, port-to-slot, and controlled-deorbit delta-v.
Slots that data.slot_admissible rejects (below the eclipse reference altitude with
storage; not sun-synchronous without it) are fixed to zero flow.
"""
from __future__ import annotations

import math
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

from data import (KG_PER_T, M_PER_KM, SCALARS, USD_PER_MUSD, carbon_price_factors, circular_speed, orbital_manufacturing_t_per_mw,
                  eol_multiplier, refresh_count, refresh_multiplier, slot_admissible)

MU = SCALARS["mu_earth_km3_s2"]
RE = SCALARS["r_earth_km"]
EPS_KEYS = {"cost_musd", "ghg_tco2e", "water_ml"}


def _plane_change_dv(delta_i_deg, alt_km):
    """Single-impulse plane change [km/s] at the circular speed of alt_km."""
    return 2.0 * circular_speed(alt_km) * math.sin(math.radians(abs(delta_i_deg)) / 2.0)


def _hohmann_dv(alt1_km, alt2_km):
    """Two-impulse Hohmann transfer [km/s] between circular orbits."""
    r1, r2 = RE + float(alt1_km), RE + float(alt2_km)
    if abs(r2 - r1) < 1e-9:
        return 0.0
    a = 0.5 * (r1 + r2)
    return (abs(math.sqrt(MU * (2 / r1 - 1 / a)) - math.sqrt(MU / r1))
            + abs(math.sqrt(MU / r2) - math.sqrt(MU * (2 / r2 - 1 / a))))


def _deorbit_dv(alt_km, perigee_km):
    """Burn [km/s] lowering perigee from a circular orbit to perigee_km."""
    r, rp = RE + float(alt_km), RE + float(perigee_km)
    return math.sqrt(MU / r) - math.sqrt(MU * (2 / r - 2 / (r + rp)))


def _dv_cost(dv_kms, s):
    """Cost [$M per reference module] of delta-v dv by the rocket equation:
    propellant m (exp(dv / v_e) - 1), priced at pi_dv per km/s for small dv."""
    if dv_kms <= 0.0:
        return 0.0
    v_e = float(s["g0_m_s2"]) * float(s["transfer_isp_s"]) / M_PER_KM          # km/s
    return float(s["pi_dv"]) * v_e * math.expm1(dv_kms / v_e)


def _launch_insertion_dv(site, port, s):
    """Penalty [km/s] of launching from latitude phi into inclination i,
    relative to a due-east launch."""
    phi, incl = abs(float(site["lat"])), float(port["incl"])
    if incl >= phi:
        return max(0.0, float(s["v_earth_rot_eq"]) * (math.cos(math.radians(phi)) - math.cos(math.radians(incl))))
    return _plane_change_dv(max(0.0, phi - incl - float(s["launch_azimuth_allowance_deg"])), float(port["alt"]))


def build_and_solve_odcm(inst, scalars=None, *, objective="cost", epsilon_constraints=None,
                         scalarization=None, verbose=True, mip_rel_gap=0.005, time_limit=None):
    total_start = time.perf_counter()
    S = scalars or inst["scalars"]
    M, F, L, A, O = (inst[k] for k in ("manufacturers", "factories", "launch_sites", "port_orbits", "odc"))
    P = inst["eligible_launch_options"]
    nM, nF, nL, nA, nO, nP = map(len, (M, F, L, A, O, P))
    site_index = {x["id"]: i for i, x in enumerate(L)}
    p_site = [site_index[p["site_id"]] for p in P]
    eps = dict(epsilon_constraints or {})
    if set(eps) - EPS_KEYS:
        raise ValueError(f"unknown epsilon constraint(s): {sorted(set(eps) - EPS_KEYS)}")

    T = float(S["T_horizon"])
    refresh_mult = refresh_multiplier(T, S["REFRESH_YEARS"], S["discount_r"])   # builds at years 0, T_R, 2 T_R (base: 0, 5, 10)
    eol_mult = eol_multiplier(T, S["REFRESH_YEARS"], S["discount_r"])           # deorbits at years T_R, 2 T_R, 3 T_R (base: 5, 10, 15)
    events = refresh_count(T, S["REFRESH_YEARS"])
    module_mass_t, module_mw = float(inst["module_mass_t"]), float(inst["module_mw"])

    # Delta-v costs, scaled from the reference module to this module's mass.
    xfer = (module_mass_t / float(inst["reference_module_mass_t"])) ** float(S["transfer_cost_mass_elasticity"])
    reach = np.array([[s_["incl_lo"] <= a["incl"] <= s_["incl_hi"] for a in A] for s_ in L])
    c_insert = xfer * np.array([[_dv_cost(_launch_insertion_dv(s_, a, S), S) for a in A] for s_ in L])
    c_transfer = xfer * np.array([[_dv_cost(_plane_change_dv(a["incl"] - o["incl"], a["alt"]), S)
                                   + _dv_cost(_hohmann_dv(a["alt"], o["alt"]), S) for o in O] for a in A])
    c_deorbit = xfer * np.array([_dv_cost(_deorbit_dv(o["alt"], S["deorbit_perigee_km"]), S) for o in O])

    # Per module at every build: compute hardware and the non-compute spacecraft (by mass).
    compute_mass_t = float(S["compute_mass_t_per_mw"]) * module_mw
    noncompute = float(S["noncompute_usd_per_kg"]) * max(0.0, module_mass_t - compute_mass_t) * KG_PER_T / USD_PER_MUSD   # $M
    compute = float(S["C_IT_ODCM"]) * module_mw
    bom = orbital_manufacturing_t_per_mw(S, mass_scale=inst["non_compute_mass_scale"])
    emb_event = sum(bom.values()) * module_mw

    # Variable blocks.
    sizes = {"x": nM * nF, "w": nF, "u": nF * nL, "v": nP * nA, "n": nP * nA, "g": nA * nO,
             "y": nL, "z": nA, "q": nO}
    start, nvar = {}, 0
    for k, sz in sizes.items():
        start[k], nvar = nvar, nvar + sz
    X = lambda m, f: start["x"] + m * nF + f
    Wf = lambda f: start["w"] + f
    U = lambda f, l: start["u"] + f * nL + l
    V = lambda p, a: start["v"] + p * nA + a
    N = lambda p, a: start["n"] + p * nA + a
    Gi = lambda a, o: start["g"] + a * nO + o
    Y = lambda l: start["y"] + l
    Z = lambda a: start["z"] + a
    Q = lambda o: start["q"] + o

    c_cost, c_ghg, c_water, c_carbon = (np.zeros(nvar) for _ in range(4))
    price = float(S["c_gamma"]) / USD_PER_MUSD                                # $M per tCO2e
    _, event_pv = carbon_price_factors(S)
    for f in range(nF):
        c_cost[Wf(f)] = (noncompute + compute) * refresh_mult
        c_ghg[Wf(f)] = emb_event * events
        c_carbon[Wf(f)] = price * emb_event * event_pv
    for l, site in enumerate(L):
        c_cost[Y(l)] = site["FC_l"]
    for p, opt in enumerate(P):
        for a in range(nA):
            c_cost[V(p, a)] = c_insert[p_site[p], a] * refresh_mult
            c_cost[N(p, a)] = opt["vc_v"] * refresh_mult
            c_ghg[N(p, a)] = opt["co2e_per_launch_t_base"] * events
            c_water[N(p, a)] = opt["water_ml_per_launch_base"] * events
            c_carbon[N(p, a)] = price * opt["co2e_per_launch_t_base"] * event_pv
    for a in range(nA):
        for o in range(nO):
            c_cost[Gi(a, o)] = c_transfer[a, o] * refresh_mult + c_deorbit[o] * eol_mult
    c_cost_carbon = c_cost + c_carbon
    cost_vec = c_cost_carbon if float(S["carbon_price_in_cost"]) else c_cost

    rows = []
    vectors = {"cost": cost_vec, "ghg": c_ghg, "water": c_water}
    if objective == "tchebycheff":
        from multiobjective import tchebycheff_extend
        ext, c, zt, tcheb_rows = tchebycheff_extend(vectors, scalarization)
        rows += [(coef, -np.inf, hi) for coef, hi in tcheb_rows]
        c_cost, c_cost_carbon = np.append(c_cost, 0.0), np.append(c_cost_carbon, 0.0)
        vectors = ext
        c_ghg, c_water = ext["ghg"], ext["water"]
        nvar += 1
    else:
        c, zt = vectors[objective], None

    lb, ub, integrality = np.zeros(nvar), np.full(nvar, np.inf), np.zeros(nvar)
    integrality[:start["q"] + nO] = 1.0
    ub[start["y"]:start["q"] + nO] = 1.0
    if zt is not None:
        lb[zt] = -np.inf
    # Inadmissible slots (data.slot_admissible): below the eclipse reference altitude with storage, not sun-synchronous without it.
    slot_ok = np.array([slot_admissible(o, S) for o in O])
    for o in np.flatnonzero(~slot_ok):
        ub[Q(o)] = 0.0
        for a in range(nA):
            ub[Gi(a, o)] = 0.0

    def r(coef, lo=-np.inf, hi=np.inf):
        rows.append((coef, lo, hi))

    demand = math.ceil(inst["target_mw"] / module_mw)
    big = demand                    # no flow exceeds the module demand
    # Capacities are annual rates; flows describe one build, repeated `events` times.
    # Launch cadence is not constrained: the required rate is reported instead.
    for m, mm in enumerate(M):                                                      # A1 supply
        r({X(m, f): events * module_mw for f in range(nF)}, hi=mm["S_m"] * T)
    for f in range(nF):
        r({**{X(m, f): 1.0 for m in range(nM)}, Wf(f): -inst["k_bom"]}, 0.0, 0.0)   # A2 bill of materials
        r({Wf(f): events * module_mw}, hi=F[f]["CF_f"] * T)                         # A3 factory capacity
        r({**{U(f, l): 1.0 for l in range(nL)}, Wf(f): -1.0}, 0.0, 0.0)             # A4 factory outflow
    by_site = {l: [p for p in range(nP) if p_site[p] == l] for l in range(nL)}
    for l in range(nL):
        r({**{U(f, l): 1.0 for f in range(nF)}, Y(l): -big}, hi=0.0)                # A5 site activation
        r({**{U(f, l): 1.0 for f in range(nF)},
           **{V(p, a): -1.0 for p in by_site[l] for a in range(nA)}}, 0.0, 0.0)    # A6 site balance
    for p, opt in enumerate(P):                                                     # A7 batching, activation, reach
        l = p_site[p]
        for a in range(nA):
            r({V(p, a): 1.0, N(p, a): -opt["modules_per_launch"]}, hi=0.0)
            r({V(p, a): 1.0, Y(l): -big}, hi=0.0)
            r({V(p, a): 1.0, Z(a): -big}, hi=0.0)
            r({N(p, a): 1.0, Y(l): -big}, hi=0.0)
            if not reach[l, a]:
                ub[V(p, a)] = ub[N(p, a)] = 0.0
    for a in range(nA):                                                             # A8 port-orbit balance
        r({**{V(p, a): 1.0 for p in range(nP)}, **{Gi(a, o): -1.0 for o in range(nO)}}, 0.0, 0.0)
        r({**{V(p, a): -1.0 for p in range(nP)}, Z(a): 1.0}, hi=0.0)
        for o in range(nO):
            r({Gi(a, o): 1.0, Z(a): -big}, hi=0.0)
            r({Gi(a, o): 1.0, Q(o): -big}, hi=0.0)
    for o in range(nO):
        r({**{Gi(a, o): 1.0 for a in range(nA)}, Q(o): -1.0}, lo=0.0)
    r({U(f, l): 1.0 for f in range(nF) for l in range(nL)}, demand, demand)          # A9 demand
    for key, k in (("cost_musd", "cost"), ("ghg_tco2e", "ghg"), ("water_ml", "water")):
        if key in eps:
            vec = vectors[k]
            r({int(j): float(vec[j]) for j in np.flatnonzero(vec)}, hi=float(eps[key]))

    Am = lil_matrix((len(rows), nvar))
    for ri, (coef, _, _) in enumerate(rows):
        for j, val in coef.items():
            Am[ri, j] = val
    A_csr = Am.tocsr()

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
        print(f"  [ODCM] status={res.status} ({res.message}) obj={res.fun if ok else None}")
    
    out = {
        "success": ok,
        "status": res.status,
        "message": res.message,
        "objective": float(res.fun) if ok else None,
        "demand_modules": demand,

        "n_variables": nvar,
        "n_integer": int(integrality.sum()),
        "n_binary": nL + nA + nO,
        "n_constraints": len(rows),
        "matrix_nonzeros": A_csr.nnz,

        "requested_mip_gap": mip_rel_gap,
        "mip_gap": float(getattr(res, "mip_gap", 0.0) or 0.0) if ok else None,
        "mip_node_count": int(getattr(res, "mip_node_count", 0) or 0),

        "setup_s": setup_s,
        "solve_s": solve_s,

        "n_launch_sites": nL,
        "n_launch_options": nP,
        "n_port_orbits": nA,
        "n_orbital_sites": nO,
    }

    if not ok:
        out["total_s"] = time.perf_counter() - total_start
        return out

    # Integer variables are integral to solver tolerance; report the rounded solution.
    assert np.all(np.abs(res.x[integrality == 1] - np.round(res.x[integrality == 1])) < 1e-5)
    x = res.x.copy()
    x[integrality == 1] = np.round(x[integrality == 1])
    out["objective"] = float(c @ x)
    w = x[start["w"]:start["w"] + nF]
    u = x[start["u"]:start["u"] + nF * nL].reshape(nF, nL)
    z_a = x[start["z"]:start["z"] + nA]
    v = x[start["v"]:start["v"] + nP * nA].reshape(nP, nA)
    n = x[start["n"]:start["n"] + nP * nA].reshape(nP, nA)
    g = x[start["g"]:start["g"] + nA * nO].reshape(nA, nO)
    y = x[start["y"]:start["y"] + nL]
    q = x[start["q"]:start["q"] + nO]
    built = float(w.sum())
    launch_ghg = events * sum(opt["co2e_per_launch_t_base"] * n[p].sum() for p, opt in enumerate(P))
    out["objectives"] = {
        "financial_cost_musd": float(c_cost @ x),
        "cost_with_carbon_price_musd": float(c_cost_carbon @ x),
        "resource_launched_mass_t": float(v.sum()) * module_mass_t * events,
        "ghg_tco2e_lifecycle": float(c_ghg @ x),
        "water_ml_lifecycle": float(c_water @ x),
    }
    out.update({
        "Z_compute": refresh_mult * compute * built,
        "Z_noncompute": refresh_mult * noncompute * built,
        "Z_site": float(sum(L[l]["FC_l"] * y[l] for l in range(nL))),
        "Z_vehicle": refresh_mult * float(sum(P[p]["vc_v"] * n[p].sum() for p in range(nP))),
        "Z_launch_transfer": refresh_mult * float(sum(c_insert[p_site[p], a] * v[p, a]
                                                      for p in range(nP) for a in range(nA))),
        "Z_port_transfer": refresh_mult * float((c_transfer * g).sum()),
        "Z_deorbit": eol_mult * float((g.sum(axis=0) * c_deorbit).sum()),
        "ghg_tco2e_use_phase": float(launch_ghg),
        "active_launch_sites": [L[l]["id"] for l in range(nL) if y[l] > 0.5],
        "active_odc": [O[o]["id"] for o in range(nO) if q[o] > 0.5],
        "slot_altitudes_km": sorted({float(O[o]["alt"]) for o in range(nO) if g[:, o].sum() > 0.5}),
        "capacity_deployed_mw": float(v.sum()) * module_mw,
        "launches_per_build": float(n.sum()),
        "launches_horizon": float(n.sum()) * events,
        "launches_per_year": float(n.sum()) * events / T,
        "site_vehicle_launch_count": {f"{opt['site_id']}|{opt['vehicle_id']}": float(n[p].sum())
                                      for p, opt in enumerate(P) if n[p].sum() > 1e-9},
    })
    out["Z_launch"] = out["Z_site"] + out["Z_vehicle"] + out["Z_launch_transfer"]
    lifted_t = float(v.sum()) * module_mass_t
    capacity_t = float(sum(n[p].sum() * P[p]["payload_kg"] / KG_PER_T for p in range(nP)))
    out["payload_utilization"] = lifted_t / capacity_t if capacity_t else None
    # Physical consistency of the solution: flow conservation from build to slot.
    assert built == u.sum() == v.sum() == g.sum() == demand                # built = shipped = launched = transferred = deployed
    assert np.allclose(w, u.sum(axis=1))                                   # each integrator ships what it builds
    for l in range(nL):                                                     # each site launches what it receives
        assert u[:, l].sum() == sum(v[p].sum() for p in by_site[l])
    assert np.allclose(v.sum(axis=0), g.sum(axis=1))                       # port orbits pass on every module
    for p, opt in enumerate(P):
        l = p_site[p]
        assert np.all(v[p] <= opt["modules_per_launch"] * n[p])              # within payload, per flight
        assert np.all(v[p][~reach[l]] == 0) and np.all(n[p][~reach[l]] == 0)  # no flow on unreachable routes
        assert (v[p].sum() + n[p].sum() == 0) or y[l] == 1                   # active flow needs an active site
        assert np.all((v[p] == 0) | (z_a == 1))                              # and an active port orbit
    assert np.all((g == 0) | (z_a[:, None] == 1)) and np.all((g == 0) | (q[None, :] == 1))
    assert np.all(g[:, ~slot_ok] == 0)                                     # batteries cover every occupied slot
    assert out["capacity_deployed_mw"] >= float(inst["target_mw"]) - 1e-6
    assert capacity_t >= lifted_t - 1e-6                                   # every flight within its payload
    assert np.isclose(out["objectives"]["resource_launched_mass_t"], lifted_t * events)
    parts = sum(out[k] for k in ("Z_compute", "Z_noncompute", "Z_launch", "Z_port_transfer", "Z_deorbit"))
    assert np.isclose(parts, out["objectives"]["financial_cost_musd"], rtol=1e-9, atol=1e-6)
    out["total_s"] = time.perf_counter() - total_start
    return out