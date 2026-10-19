"""
multiobjective.py -- the multi-objective engine and the mixed portfolios.

Engine (used by both models, the scenarios and the Monte Carlo):
  payoff_table()   lexicographic payoff table -> ideal and nadir points
  frontier()       augmented weighted Tchebycheff sweep over a simplex grid
  pareto()         non-dominated filter
  hypervolume()    exact hypervolume (2 or 3 objectives)
  hv_contribution() share of the hypervolume an architecture adds

Mixed portfolios: for orbital share s of the capacity target, the joint problem
    min {C_O + C_T, G_O + G_T, W_O + W_T}, x_O at s x Target, x_T at (1 - s) x Target
where G_O and G_T are conventional life-cycle GHG objectives; BC-inclusive
screening is evaluated separately in lca.py.
separates, because the models share only the target, so its Pareto set is the
non-dominated filter of the Minkowski sum of the two frontiers. main() saves
the Portfolios and Frontiers sheets of results/results.xlsx.
"""
from __future__ import annotations

import itertools
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import data

OBJECTIVES = ("cost", "ghg", "water")
EPS_KEY = {"cost": "cost_musd", "ghg": "ghg_tco2e", "water": "water_ml"}
LEX_TOL = 1e-7          # lexicographic tie-break tolerance
WEIGHT_FLOOR = 1e-3     # zero weights are raised to this floor
REF_PAD = 0.1           # hypervolume reference point = 1 + REF_PAD in normalized space

# Objective values
def values(r, carbon_price_active=False):
    o = r["objectives"]
    cost = o.get("cost_with_carbon_price_musd") if carbon_price_active else o["financial_cost_musd"]
    return {
        "cost": float(cost if cost is not None else o["financial_cost_musd"]),
        "ghg": float(o.get("ghg_tco2e_lifecycle") or 0.0),
        "water": float(o.get("water_ml_lifecycle") or 0.0),
    }

def _obj_mode(k):
    return "cost" if k == "cost" else k

# Payoff table and frontier
def _run(solve, jobs, solve_many=None):
    """Solve a list of independent (objective, kwargs) jobs, in parallel when
    a solve_many callable is supplied (see _parallel), otherwise in order."""
    if solve_many is not None and len(jobs) > 1:
        return solve_many(jobs)
    return [solve(o, **kw) for o, kw in jobs]


def payoff_table(solve, objectives=OBJECTIVES, carbon_price_active=False, solve_many=None):
    """
    Lexicographic payoff table. For each objective k:
      stage 1: min f_k
      stage 2: min the (equally weighted, normalized) other objectives
               subject to f_k <= f_k* (1 + tol)
    Returns (rows, ideal, nadir); nadir = worst value of each objective
    across the lexicographic optima (the standard payoff-table estimate).
    """
    first = dict(zip(objectives, _run(solve, [(_obj_mode(k), {}) for k in objectives], solve_many)))
    for k, r in first.items():
        if not r["success"]:
            raise RuntimeError(f"payoff table: min {k} failed ({r.get('message')})")
    ideal = {k: values(first[k], carbon_price_active)[k] for k in objectives}
    prov_nadir = {k: max(values(first[j], carbon_price_active)[k] for j in objectives) for k in objectives}

    jobs = [("tchebycheff",
             {"scalarization": {"weights": {j: 1.0 for j in objectives if j != k},
                                "ideal": ideal, "nadir": prov_nadir},
              "epsilon_constraints": {EPS_KEY[k]: ideal[k] * (1 + LEX_TOL) + 1e-6}})
            for k in objectives]
    rows = [r if r["success"] else first[k]
            for k, r in zip(objectives, _run(solve, jobs, solve_many))]
    nadir = {k: max(values(r, carbon_price_active)[k] for r in rows) for k in objectives}
    return rows, ideal, nadir


def simplex_weights(k, steps):
    """All weight vectors on the k-simplex with the given number of steps."""
    out = []
    for combo in itertools.product(range(steps + 1), repeat=k):
        if sum(combo) == steps:
            out.append(tuple(c / steps for c in combo))
    return out


def frontier(solve, steps=4, objectives=OBJECTIVES, carbon_price_active=False, tag=None, solve_many=None):
    """
    Pareto frontier via augmented weighted Tchebycheff over a simplex grid.
    Zero weights are replaced by a small floor so every solve stays properly
    Pareto-optimal. Returns a list of point dicts (objective values + tag).
    """
    rows, ideal, nadir = payoff_table(solve, objectives, carbon_price_active, solve_many)
    pts = [dict(values(r, carbon_price_active), source="payoff", tag=tag, _r=r) for r in rows]
    spread = [k for k in objectives if nadir[k] - ideal[k] > 1e-9 * max(1.0, abs(ideal[k]))]
    if len(spread) <= 1:
        return pareto(pts, objectives), ideal, nadir      # no trade-off: payoff rows suffice
    grid = [w for w in simplex_weights(len(objectives), steps) if max(w) < 1.0]   # corners = payoff rows
    jobs = [("tchebycheff", {"scalarization": {"weights": {k: max(wk, WEIGHT_FLOOR) for k, wk in zip(objectives, w)},
                                               "ideal": ideal, "nadir": nadir}}) for w in grid]
    for w, r in zip(grid, _run(solve, jobs, solve_many)):
        if r["success"]:
            pts.append(dict(values(r, carbon_price_active), source=f"w={w}", tag=tag, _r=r))
    return pareto(pts, objectives), ideal, nadir


# Dominance, hypervolume
PARETO_TOL = 1e-6      # relative: points closer than this in every objective are one point
                       # (covers the lexicographic tolerance and the 1e-6 solver gap of the frontiers)


def dominates(a, b, objectives=OBJECTIVES, tol=PARETO_TOL):
    better = False
    for k in objectives:
        if a[k] > b[k] + tol * max(1.0, abs(b[k])):
            return False
        if a[k] < b[k] - tol * max(1.0, abs(b[k])):
            better = True
    return better


def pareto(points, objectives=OBJECTIVES):
    pts = sorted(points, key=lambda p: tuple(p[k] for k in objectives))
    out = []
    for p in pts:
        if any(dominates(q, p, objectives) for q in out):
            continue
        if any(all(abs(q[k] - p[k]) <= PARETO_TOL * max(1.0, abs(p[k])) for k in objectives) for q in out):
            continue          # duplicate
        out = [q for q in out if not dominates(p, q, objectives)]
        out.append(p)
    return out


def _hv2(points, ref):
    pts = sorted(points)
    hv, best_y = 0.0, ref[1]
    for x, y in pts:
        if x >= ref[0] or y >= best_y:
            continue
        hv += (ref[0] - x) * (best_y - y)
        best_y = y
    return hv


def hypervolume(points, ref, objectives=OBJECTIVES):
    """Exact hypervolume (minimization) for 2 or 3 objectives."""
    P = [tuple(p[k] for k in objectives) for p in points
         if all(p[k] < ref[i] for i, k in enumerate(objectives))]
    if not P:
        return 0.0
    if len(objectives) == 2:
        return _hv2(P, ref)
    P.sort()
    hv = 0.0
    for i, p in enumerate(P):
        x_next = P[i + 1][0] if i + 1 < len(P) else ref[0]
        if x_next > p[0]:
            hv += (x_next - p[0]) * _hv2([(q[1], q[2]) for q in P[: i + 1]], (ref[1], ref[2]))
    return hv


def normalize(points, ideal, nadir, objectives=OBJECTIVES):
    out = []
    for p in points:
        q = dict(p)
        for k in objectives:
            rng = nadir[k] - ideal[k]
            q[k] = (p[k] - ideal[k]) / rng if rng > 0 else 0.0
        out.append(q)
    return out


def hv_contribution(all_points, subset_points, objectives=OBJECTIVES, ref_pad=REF_PAD):
    """
    Normalized hypervolume of the full frontier, of the subset-only frontier,
    and the share of the full hypervolume that exists ONLY because of points
    outside the subset.
    """
    full = pareto(all_points, objectives)
    sub = pareto(subset_points, objectives) if subset_points else []
    ideal = {k: min(p[k] for p in full) for k in objectives}
    nadir = {k: max(p[k] for p in all_points) for k in objectives}
    ref = tuple(1.0 + ref_pad for _ in objectives)
    hv_full = hypervolume(normalize(full, ideal, nadir, objectives), ref, objectives)
    hv_sub = hypervolume(normalize(sub, ideal, nadir, objectives), ref, objectives) if sub else 0.0
    share = (hv_full - hv_sub) / hv_full if hv_full > 0 else 0.0
    return hv_full, hv_sub, max(0.0, share)


# --------------------------------------------------------------------------
# Augmented weighted Tchebycheff scalarization (used inside both MILPs)
# --------------------------------------------------------------------------
# Why not the epsilon-constraint method alone?
#     An epsilon cap is a hard preference ("never above X tCO2e"). Sweeping it
#     on a uniform grid finds Pareto points, but the grid silently decides
#     which trade-offs you see, and without augmentation a capped MILP can
#     return weakly-dominated points.
#
# Why not a weighted sum?
#     For a MILP the Pareto frontier is non-convex; a weighted sum can only
#     reach points on its convex hull ("supported" points) and misses the rest.
#
# Augmented weighted Tchebycheff (Steuer & Choo 1983; Ehrgott 2005):
#     min  z + rho * sum_k fhat_k(x)
#     s.t. w_k * fhat_k(x) <= z                 for every objective k
#          fhat_k(x) = (f_k(x) - ideal_k) / (nadir_k - ideal_k)
#     * Every Pareto-optimal point (supported or not) is reachable for some
#       weight vector w, and the small augmentation rho guarantees each
#       solution is properly Pareto-optimal (never weakly dominated).
#     * Weights act on NORMALIZED objectives, so w = (0.5, 0.5) means "equal
#       relative distance from the best achievable value of each objective" --
#       an interpretable, soft preference instead of an absolute cap.
#     * Adds one continuous variable and one row per objective, so it keeps
#       the models' size and solve times essentially unchanged.

DEFAULT_RHO = 1e-4


def tchebycheff_extend(vectors: dict[str, np.ndarray], spec: dict):
    """
    Append the auxiliary variable z to every objective vector and build the
    scalarized objective and its constraint rows.

    Parameters
    ----------
    vectors : {"cost": c_cost, "ghg": c_ghg, ...} -- linear objective vectors
              of equal length nvar (the objective used for "cost" should
              already be the carbon-inclusive one if a carbon price is active).
    spec    : {"weights": {name: w}, "ideal": {name: f*}, "nadir": {name: fN},
               "rho": optional float}

    Returns
    -------
    (extended_vectors, c, z_index, rows) where rows is a list of
    (coeffs_dict, hi) meaning  sum coeffs * x <= hi.
    """
    weights = spec["weights"]
    ideal, nadir = spec["ideal"], spec["nadir"]
    rho = float(spec.get("rho", DEFAULT_RHO))

    names = [k for k, w in weights.items() if w is not None]
    nvar = len(next(iter(vectors.values())))
    ext = {k: np.append(v, 0.0) for k, v in vectors.items()}
    z = nvar

    c = np.zeros(nvar + 1)
    c[z] = 1.0
    rows = []
    for k in names:
        rng = float(nadir[k]) - float(ideal[k])
        if rng <= 1e-9 * max(1.0, abs(float(ideal[k]))):
            # Degenerate objective (no spread, or only floating-point noise):
            # normalize by its magnitude so coefficients stay well scaled.
            rng = max(abs(float(ideal[k])), 1.0)
        vk = ext[k]
        c += rho * vk / rng
        w = float(weights[k])
        coeffs = {int(j): w * float(vk[j]) / rng for j in np.flatnonzero(vk)}
        coeffs[z] = -1.0
        rows.append((coeffs, w * float(ideal[k]) / rng))
    return ext, c, z, rows

# Mixed orbital-terrestrial portfolios
_STEP = data.SCALARS["portfolio_share_step"]
SHARES = [round(_STEP * i, 6) for i in range(int(round(1 / _STEP)) + 1)]   # orbital share of capacity
GAP = 1e-6
TIME_LIMIT_S = float(os.environ.get("HYBRID_TIME_LIMIT_S", 60))
WORKERS = int(os.environ.get("HYBRID_WORKERS", 1))
STEPS = {"ODCM": 3, "TDCM": 4}                       # simplex resolution: 10 and 15 weight vectors
S7 = list(data.SCENARIOS)[-1]
TERRESTRIAL_CAP_SHARE = data.SCALARS["terrestrial_cap_share"]   # scarce-capacity case
CASES = {
    "Baseline": dict(scenario=data.BASE_SCENARIO, terrestrial_cap_share=None),
    f"Technology breakthroughs ({S7.split()[0]})": dict(scenario=S7, terrestrial_cap_share=None),
    f"Terrestrial capacity limited to {TERRESTRIAL_CAP_SHARE:.0%} of the target":
        dict(scenario=data.BASE_SCENARIO, terrestrial_cap_share=TERRESTRIAL_CAP_SHARE),
}

def self_test():
    """Synthetic checks with hand-derived answers; run at the start of every study."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import lil_matrix
    P3 = lambda c, g, w: {"cost": c, "ghg": g, "water": w}
    # Pareto filter: dominated and near-duplicate points removed.
    opts = {"A": (1, 10, 10), "B": (2, 6, 8), "C": (4, 4, 4), "D": (5, 5, 5), "E": (10, 1, 9),
            "F": (3, 9, 3), "G": (6, 8, 9), "C2": (4 * (1 + 1e-9), 4, 4)}
    pts = [dict(P3(*v), name=k) for k, v in opts.items()]
    assert sorted(p["name"] for p in pareto(pts)) in (["A", "B", "C", "E", "F"], ["A", "B", "C2", "E", "F"])
    # Hypervolume: 2-D union of two boxes (area 3) and 3-D inclusion-exclusion (0.625).
    hv2 = hypervolume([{"cost": 0, "ghg": 1}, {"cost": 1, "ghg": 0}], (2, 2), ("cost", "ghg"))
    hv3 = hypervolume([P3(0, 0, 0.5), P3(0.5, 0.5, 0)], (1, 1, 1))
    assert abs(hv2 - 3.0) < 1e-12 and abs(hv3 - 0.625) < 1e-12
    # Frontier engine on a choose-one MILP whose Pareto set is known: {A, B, C, E, F}.
    names = [k for k in opts if k != "C2"]
    vec = {k: np.array([float(opts[n][i]) for n in names]) for i, k in enumerate(OBJECTIVES)}

    def solve(objective, scalarization=None, epsilon_constraints=None):
        vectors, rows = {k: v.copy() for k, v in vec.items()}, []
        if objective == "tchebycheff":
            ext, c, zi, trows = tchebycheff_extend(vectors, scalarization)
            vectors, rows = ext, [(coef, -np.inf, hi) for coef, hi in trows]
        else:
            c, zi = vectors[objective], None
        nv = len(c)
        rows.append(({j: 1.0 for j in range(len(names))}, 1.0, 1.0))
        for key, k in (("cost_musd", "cost"), ("ghg_tco2e", "ghg"), ("water_ml", "water")):
            if key in (epsilon_constraints or {}):
                rows.append(({j: float(vectors[k][j]) for j in range(nv) if vectors[k][j]}, -np.inf, epsilon_constraints[key]))
        A = lil_matrix((len(rows), nv))
        for i, (coef, _, _) in enumerate(rows):
            for j, v in coef.items():
                A[i, j] = v
        lb, ub = np.zeros(nv), np.ones(nv)
        integ = np.ones(nv)
        if zi is not None:
            lb[zi], ub[zi], integ[zi] = -np.inf, np.inf, 0
        r = milp(c, integrality=integ, bounds=Bounds(lb, ub),
                 constraints=LinearConstraint(A.tocsr(), [x[1] for x in rows], [x[2] for x in rows]))
        x = np.round(r.x[:len(names)])
        return {"success": r.success, "message": r.message,
                "objectives": {"financial_cost_musd": float(vec["cost"] @ x), "ghg_tco2e_lifecycle": float(vec["ghg"] @ x),
                               "water_ml_lifecycle": float(vec["water"] @ x)}}
    front, ideal, nadir = frontier(solve, steps=6)
    found = sorted({next(n for n in names if opts[n] == (p["cost"], p["ghg"], p["water"])) for p in front})
    assert found == ["A", "B", "C", "E", "F"], found
    assert ideal == {"cost": 1.0, "ghg": 1.0, "water": 3.0}
    # Mixed portfolios: the Pareto set of all sums equals the Pareto set of sums of the two frontiers.
    other = [P3(1, 2, 3), P3(2, 1, 3), P3(3, 3, 1), P3(4, 4, 4)]
    add = lambda X, Y: [P3(a["cost"] + b["cost"], a["ghg"] + b["ghg"], a["water"] + b["water"]) for a in X for b in Y]
    key = lambda X: sorted((p["cost"], p["ghg"], p["water"]) for p in X)
    assert key(pareto(add(pts, other))) == key(pareto(add(pareto(pts), pareto(other))))
    return True


def _fn(arch):
    from odcm import build_and_solve_odcm
    from tdcm import build_and_solve_tdcm
    return build_and_solve_odcm if arch == "ODCM" else build_and_solve_tdcm


def _solve_task(task):
    arch, inst, scalars, objective, kw = task
    return _fn(arch)(inst, scalars, objective=objective, mip_rel_gap=GAP, time_limit=TIME_LIMIT_S, verbose=False, **kw)


def _parallel(arch, inst, scalars):
    if WORKERS <= 1:
        return None

    def run(jobs):
        with ProcessPoolExecutor(max_workers=min(WORKERS, len(jobs))) as ex:
            return list(ex.map(_solve_task, [(arch, inst, scalars, o, kw) for o, kw in jobs]))
    return run


def arch_frontier(arch, instance, mass, target_mw, scenario):
    inst, sc = data.make_run(instance_id=instance, module_mass_t=mass, target_mw=target_mw, scenario_name=scenario)
    solve = lambda objective, **kw: _solve_task((arch, inst, sc, objective, kw))
    pts, _, _ = frontier(solve, steps=STEPS[arch], carbon_price_active=float(sc["carbon_price_in_cost"]) != 0.0,
                             tag=arch, solve_many=_parallel(arch, inst, sc))
    for p in pts:
        r = p.pop("_r")
        p["detail"] = ", ".join(r.get("active_sites") or r.get("active_launch_sites") or [])
        p["mip_gap"] = r.get("mip_gap") or 0.0
    return pts


def combined_frontier(case, scenario, terrestrial_cap_share, verbose=True):
    target, mass = float(data.BASE_CASE_TARGET_MW), float(data.DEFAULT_MODULE_MASS_T)
    instance = data.required_instance(scenario)
    zero = [{"cost": 0.0, "ghg": 0.0, "water": 0.0, "detail": ""}]
    combos = []
    for s in SHARES:
        o_mw, t_mw = s * target, (1 - s) * target
        if terrestrial_cap_share is not None and t_mw > terrestrial_cap_share * target + 1e-9:
            continue
        o_pts = arch_frontier("ODCM", instance, mass, o_mw, scenario) if o_mw > 0 else zero
        t_pts = arch_frontier("TDCM", instance, mass, t_mw, scenario) if t_mw > 0 else zero
        combos += [{"case": case, "orbital_share": s, "orbital_mw": o_mw, "terrestrial_mw": t_mw,
                    "cost": po["cost"] + pt["cost"], "ghg": po["ghg"] + pt["ghg"], "water": po["water"] + pt["water"],
                    "terrestrial_sites": pt["detail"]} for po in o_pts for pt in t_pts]
        if verbose:
            print(f"  [{case}] share {s:.1f}: {len(o_pts)} orbital x {len(t_pts)} terrestrial Pareto points")
    f3 = {id(c) for c in pareto(combos)}
    f2 = {id(c) for c in pareto(combos, ("cost", "ghg"))}
    for c in combos:
        c["pareto_cost_ghg_water"], c["pareto_cost_ghg"] = id(c) in f3, id(c) in f2
    terr = [c for c in combos if c["orbital_share"] == 0.0]
    hv3 = hv_contribution(combos, terr)[2] if terr else None
    hv2 = hv_contribution(combos, terr, ("cost", "ghg"))[2] if terr else None
    metrics = {"comparison": "mixed portfolios", "case": case, "target_mw": target, "pareto_points": len(f3),
               "orbital_shares_on_frontier": sorted({c["orbital_share"] for c in combos if c["pareto_cost_ghg_water"]}),
               "hv_share_added_by_orbital": hv3, "hv_share_added_by_orbital_cost_ghg": hv2}
    return combos, metrics


def scenario_frontiers(verbose=True):
    """Pure-architecture frontiers of every scenario and the hypervolume
    share that orbital designs add to their union."""
    out = []
    for name in data.SCENARIOS:
        instance, target, mass = data.required_instance(name), data.scenario_target_mw(name), float(data.DEFAULT_MODULE_MASS_T)
        o = arch_frontier("ODCM", instance, mass, target, name)
        t = arch_frontier("TDCM", instance, mass, target, name)
        union = pareto(o + t)
        row = {"comparison": "pure architectures", "case": name, "target_mw": target, "pareto_points": len(union),
               "odcm_points_on_frontier": sum(1 for p in union if p["tag"] == "ODCM"),
               "hv_share_added_by_orbital": hv_contribution(o + t, t)[2],
               "max_mip_gap": max(p["mip_gap"] for p in o + t)}
        out.append(row)
        if verbose:
            print(f"  {name:<30} ODCM points on union frontier {row['odcm_points_on_frontier']}; "
                  f"hypervolume added by orbital {row['hv_share_added_by_orbital']:.1%}")
    return out


def main():
    combos, metrics = [], []
    for name, cfg in CASES.items():
        c, m = combined_frontier(name, cfg["scenario"], cfg["terrestrial_cap_share"], verbose=False)
        combos += c
        metrics.append(m)
        hv = m["hv_share_added_by_orbital"]
        print(f"{name}: {m['pareto_points']} Pareto portfolios" + ("" if hv is None else f"; hypervolume added by orbital {hv:.1%}"))
    metrics += scenario_frontiers()
    data.save_table("Portfolios", combos, description="Every evaluated orbital-terrestrial mix ($M, tCO2e, ML); "
                    "pareto_* flags mark the combined Pareto set")
    data.save_table("Frontiers", metrics, description="Hypervolume share of the cost-conventional-GHG-water frontier that exists only "
                    "because orbital designs are allowed")

if __name__ == "__main__":
    main()
