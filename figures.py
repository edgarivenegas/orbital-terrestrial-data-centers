"""
figures.py -- every figure, drawn from results/results.xlsx (no solving).

    python figures.py      redraw manuscript (PDF) and poster (PNG) figures
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np

import data
from data import cadence_tiers, load_table

ROOT = Path(__file__).resolve().parent
MANUSCRIPT_DIR = ROOT / "figures" / "manuscript"
POSTER_DIR = ROOT / "figures" / "poster"

UM_BLUE, ODCM_COLOR, ODCM_LIGHT = "#00274C", "#2F6690", "#86A9C2"
TDCM_COLOR, TDCM_DARK = "#FFCB05", "#B38F00"
NEUTRAL = "#6B7280"
MASS_COLORS = dict(zip(data.MODULE_SIZES_T, ("#6FA3C8", ODCM_COLOR, "#0B2E4F", "#86A9C2", "#1F4E79")))
MASS_MARKS = dict(zip(data.MODULE_SIZES_T, ("o", "s", "^", "D", "v")))
HOLLOW = {data.MODULE_SIZES_T[0]}
TIER_STYLES = ["-", "--", ":", "-.", (0, (1, 3))]

# Cost components: (label, Cost_by_scale column, model result keys, color)
ODCM_PARTS = [("Launch vehicle", "odcm_launch_vehicle_musd", ("Z_vehicle",), ODCM_LIGHT),
              ("Non-compute spacecraft", "odcm_noncompute_musd", ("Z_noncompute",), "#6FA3C8"),
              ("Compute hardware", "odcm_compute_musd", ("Z_compute",), "#1F4E79"),
              ("Launch-site fees", "odcm_site_fees_musd", ("Z_site",), "#2E6A94"),
              ("Insertion and transfer", "odcm_transfer_musd", ("Z_launch_transfer", "Z_port_transfer"), "#0B2E4F"),
              ("Deorbit", "odcm_deorbit_musd", ("Z_deorbit",), "#8C6D31")]
TDCM_PARTS = [("Compute hardware", "tdcm_compute_musd", ("Z_hardware",), "#1F4E79"),
              ("Facility capital", "tdcm_facility_musd", ("Z_infra_capex",), "#C9B26B"),
              ("Facility maintenance", "tdcm_maintenance_musd", ("Z_infra_maintenance",), "#E3D4A0"),
              ("Electricity", "tdcm_electricity_musd", ("Z_energy",), TDCM_DARK),
              ("Land", "tdcm_land_musd", ("Z_land",), "#7A6A3A"),
              ("Water", "tdcm_water_cost_musd", ("Z_water",), TDCM_COLOR),
              ("E-waste treatment", "tdcm_ewaste_musd", ("Z_ewaste",), "#555555")]


def setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "font.size": 10.5, "axes.titlesize": 12, "axes.labelsize": 10.5,
                         "legend.fontsize": 9, "xtick.labelsize": 9, "ytick.labelsize": 9, "figure.dpi": 150,
                         "mathtext.fontset": "dejavuserif", "pdf.fonttype": 42, "ps.fonttype": 42})
    return plt


def save(fig, name, poster=False):
    import matplotlib.pyplot as plt
    out = POSTER_DIR if poster else MANUSCRIPT_DIR
    out.mkdir(parents=True, exist_ok=True)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*tight_layout.*")
        fig.savefig(out / f"{name}.{'png' if poster else 'pdf'}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _scales():
    return load_table("Cost_by_scale")


def _base_row():
    rows = _scales()
    base = min(r["target_mw"] for r in rows)
    return next(r for r in rows if r["target_mw"] == base and r["module_mass_t"] == data.DEFAULT_MODULE_MASS_T)


def tiers():
    return [(c, t, s) for (c, t), s in zip(cadence_tiers(), TIER_STYLES)]


def ratio_by_scale():
    plt, rows = setup(), _scales()
    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    for m in data.MODULE_SIZES_T:
        pts = sorted((r["target_mw"], r["ratio"]) for r in rows if r["module_mass_t"] == m)
        hollow = m in HOLLOW
        ax.plot(*zip(*pts), marker=MASS_MARKS[m], lw=1.4 if hollow else 1.8, ls=":" if hollow else "-", color=MASS_COLORS[m],
                markersize=10 if hollow else 6, markerfacecolor="none" if hollow else MASS_COLORS[m], markeredgewidth=1.5,
                label=f"{m:g} t modules", zorder=2 if hollow else 3)
    ax.axhline(1.0, ls="--", lw=1.2, color=UM_BLUE, label="Cost parity")
    ax.set_xscale("log")
    ax.set_ylim(0, None)
    ax.set_xlabel("IT capacity (MW, log scale)")
    ax.set_ylabel("ODCM / TDCM life-cycle cost ratio")
    ax.grid(True, axis="y", ls="--", alpha=0.25)
    ax.legend(frameon=False, title="20 t and 50 t modules both fill the payload", title_fontsize=8)
    save(fig, "fig_ratio_by_scale_module_mass")


def cost_components():
    plt, r = setup(), _base_row()
    mw = r["target_mw"]
    od = [(lab, r[col] / mw, c) for lab, col, _, c in ODCM_PARTS]
    td = [(lab, r[col] / mw, c) for lab, col, _, c in TDCM_PARTS]
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), gridspec_kw={"width_ratios": [1.5, 1]})
    ax = axes[0]
    big = 0.1 * sum(v for _, v, _ in od)
    for i, comps in enumerate((od, td)):
        left = 0.0
        for lab, v, col in comps:
            ax.barh(i, v, left=left, color=col, edgecolor="white")
            if v > big:
                import textwrap
                ax.text(left + v / 2, i, f"{textwrap.fill(lab, 10)}\n${v:,.0f}M", ha="center", va="center", fontsize=7.5,
                        color="white" if col in ("#1F4E79", "#0B2E4F", TDCM_DARK, "#2E6A94", "#555555") else "black")
            left += v
        ax.text(left * 1.01, i, f"${left:,.0f}M/MW", va="center", fontsize=9, fontweight="bold")
    ax.set_yticks([0, 1], ["Orbital (ODCM)", "Terrestrial (TDCM)"])
    ax.invert_yaxis()
    ax.set_xlabel("Present-value cost over the horizon ($M per MW of IT capacity)")
    ax.set_xlim(0, sum(v for _, v, _ in od) * 1.3)
    ax.set_title(f"(a) Cost composition at {mw:,.0f} MW", fontsize=10, loc="left")
    ax2 = axes[1]
    allc = [(f"O: {a}", v, c) for a, v, c in od] + [(f"T: {a}", v, c) for a, v, c in td]
    vals = [max(v, 1e-3) for _, v, _ in allc]
    ax2.barh(range(len(vals)), vals, color=[c for _, _, c in allc])
    for i, v in enumerate(vals):
        ax2.text(v * 1.15, i, "<0.01" if v < 0.01 else (f"{v:,.2f}" if v < 1 else f"{v:,.1f}" if v < 10 else f"{v:,.0f}"), va="center", fontsize=7.5)
    ax2.set_xscale("log")
    ax2.set_xlim(right=max(vals) * 8)
    ax2.set_yticks(range(len(vals)), [a for a, _, _ in allc], fontsize=8)
    ax2.invert_yaxis()
    ax2.set_xlabel("$M per MW (log scale)")
    ax2.set_title("(b) Every component, log scale", fontsize=10, loc="left")
    fig.tight_layout()
    save(fig, "fig_cost_components")


def hybrid_frontier():
    from matplotlib import colors
    plt, rows = setup(), load_table("Portfolios")
    cases = list(dict.fromkeys(r["case"] for r in rows))
    fig, axes = plt.subplots(2, len(cases), figsize=(5.4 * len(cases), 9.6), squeeze=False, constrained_layout=True)
    fig.get_layout_engine().set(h_pad=0.12, hspace=0.08, w_pad=0.08)
    norm, cmap = colors.Normalize(vmin=0, vmax=1), plt.get_cmap("viridis")
    for j, case in enumerate(cases):
        cc = [r for r in rows if r["case"] == case]
        ff = [r for r in cc if r["pareto_cost_ghg_water"]]
        for i, (yk, ylab, sc) in enumerate((("cost", "Life-cycle cost ($B)", 1e3), ("water", "Life-cycle water (ML, log)", 1.0))):
            ax = axes[i, j]
            ax.scatter([c["ghg"] / 1e3 for c in cc], [c[yk] / sc for c in cc], c=[c["orbital_share"] for c in cc],
                       cmap=cmap, norm=norm, s=8, alpha=0.35)
            ax.scatter([f["ghg"] / 1e3 for f in ff], [f[yk] / sc for f in ff], c=[f["orbital_share"] for f in ff],
                       cmap=cmap, norm=norm, s=36, edgecolors="k", zorder=3, label="Pareto-optimal")
            ax.set_xscale("log")
            if yk == "water":
                ax.set_yscale("log")
            ax.set_xlabel("Conventional life-cycle GHG (ktCO$_2$e, log)")
            ax.set_ylabel(ylab)
            ax.grid(True, which="both", ls="--", alpha=0.2)
            title = case.replace("Terrestrial capacity limited to", "Terrestrial cap,").replace(" of the target", " of target")
            ax.set_title(f"({'abcdef'[i * len(cases) + j]}) {title}", fontsize=10, loc="left")
            if i == 0:
                ax.legend(fontsize=7, frameon=False)
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes, shrink=0.6, pad=0.02, label="Orbital share of capacity")
    save(fig, "fig_hybrid_frontier")


def uncertainty():
    plt = setup()
    rows, summ = load_table("MC_samples"), load_table("Uncertainty")
    labels = {"cost_ratio": "Best cost", "ghg_ratio": "Best conv.\nGHG", "water_ratio": "Best water"}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.8), gridspec_kw={"width_ratios": [1, 1.2]}, constrained_layout=True)
    a1.boxplot([[r[k] for r in rows if r[k] is not None] for k in labels], tick_labels=list(labels.values()),
               whis=(5, 95), showfliers=False)
    a1.axhline(1.0, color="k", ls="--", lw=1)
    a1.set_yscale("log")
    a1.set_ylabel("ODCM best / TDCM best (log)")
    a1.set_title("(a) Best achievable value of each objective", fontsize=10, loc="left")
    names = {k: v["input"].split(" (")[0] for k, v in data.UNSOURCED_INPUTS.items()}
    sp = sorted(((s["metric"].split("_vs_")[1], s["mean"]) for s in summ if s["metric"].startswith("spearman_cost_ratio")),
                key=lambda t: abs(t[1]))
    a2.barh([names[k] for k, _ in sp], [v for _, v in sp], color=["#C0504D" if v > 0 else "#2E6A94" for _, v in sp],
             hatch=[None if v > 0 else "//" for _, v in sp], edgecolor="white")
    for y, (_, v) in enumerate(sp):
        a2.text(v + (0.02 if v >= 0 else -0.02), y, f"{v:+.2f}".replace("-", "\u2212"), va="center", ha="left" if v >= 0 else "right", fontsize=8)
    a2.set_xlim(min(-0.35, min(v for _, v in sp) - 0.15), max(v for _, v in sp) + 0.2)
    a2.axvline(0, color="k", lw=0.8)
    a2.set_xlabel("Spearman correlation with the ODCM/TDCM cost ratio")
    a2.set_title("(b) Drivers of the cost ratio", fontsize=10, loc="left")
    save(fig, "fig_uncertainty")


def parity_map():
    from matplotlib.colors import TwoSlopeNorm
    from matplotlib.patches import Rectangle
    plt, rows = setup(), load_table("Parity_map")
    lx = sorted({r["launch_usd_per_kg"] for r in rows})
    nc = sorted({r["noncompute_usd_per_kg"] for r in rows})
    Z = np.array([[next(r["ratio"] for r in rows if r["launch_usd_per_kg"] == x and r["noncompute_usd_per_kg"] == y) for x in lx] for y in nc])
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    im = ax.pcolormesh(np.arange(len(lx)), np.arange(len(nc)), Z, shading="nearest", cmap="RdBu_r",
                       norm=TwoSlopeNorm(vmin=min(0.5, Z.min()), vcenter=1.0, vmax=max(1.5, Z.max())))
    for i in range(len(nc)):
        for j in range(len(lx)):
            ax.text(j, i, f"{Z[i, j]:.2f}", ha="center", va="center", fontsize=8, fontweight="bold" if Z[i, j] <= 1 else "normal",
                    color="white" if Z[i, j] > 6 else "black")
            if Z[i, j] <= 1:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="k", lw=1.8))
    ax.set_xticks(range(len(lx)), [f"\\${v:,.0f}" for v in lx])
    ax.set_yticks(range(len(nc)), [f"\\${v:,.0f}" for v in nc])
    ax.set_xlabel(f"Launch price ($/kg to LEO; ${data.STARSHIP_USD_PER_KG:,.0f} = Starship contract value)".replace("$", "\\$"))
    ax.set_ylabel(f"Non-compute spacecraft cost ($/kg; ${data.SCALARS['noncompute_usd_per_kg']:,.0f} = base estimate)".replace("$", "\\$"))
    fig.colorbar(im, ax=ax, label="ODCM / TDCM cost ratio (white = parity)")
    POSTER_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(POSTER_DIR / "fig_parity_map.png", dpi=300, bbox_inches="tight")  
    save(fig, "fig_parity_map")


def size_sweep():
    plt, rows = setup(), load_table("Size_sweep")
    fig, ax = plt.subplots(figsize=(8.2, 5.0))
    for m in data.MODULE_SIZES_T:
        pts = sorted((r["target_mw"], r["launches_per_year"]) for r in rows if r["module_mass_t"] == m)
        hollow = m in HOLLOW
        ax.scatter(*zip(*pts), marker=MASS_MARKS[m], s=70 if hollow else 26, facecolors="none" if hollow else MASS_COLORS[m],
                   edgecolors=MASS_COLORS[m], linewidths=1.3, label=f"{m:g} t modules", zorder=2 if hollow else 3)
    xmin = min(r["target_mw"] for r in rows)
    for cap, txt, ls in tiers():
        ax.axhline(cap, color=TDCM_DARK, lw=1.1, ls=ls)
        ax.text(xmin, cap * 1.08, f"{txt}: {cap:,.0f}/yr", fontsize=7.5, color=TDCM_DARK)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Orbital IT capacity (MW), randomly sampled")
    ax.set_ylabel("Starship launches per year\n(deployment and refresh, optimized)")
    ax.legend(fontsize=8, loc="lower right")
    save(fig, "fig_size_sweep")


def deployable_capacity():
    plt, rows = setup(), load_table("Cadence")
    cols = [k for k in rows[0] if k.startswith("gw_")]
    colors = [ODCM_COLOR, "#0B2E4F", "#6FA3C8", NEUTRAL]
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    x, w = np.arange(len(rows)), 0.8 / len(cols)
    for i, (col, c) in enumerate(zip(cols, colors)):
        vals = [r[col] for r in rows]
        bars = ax.bar(x + (i - (len(cols) - 1) / 2) * w, vals, w, color=c, hatch=("", "//", "..", "xx")[i % 4], edgecolor="white", label=col[3:].replace("_t_per_MW_", " t/MW, ").replace("_", " ").replace("inclined LEO", "Inclined LEO,")
                      .replace("dawn dusk", "Dawn\u2013dusk orbit,").replace("lighter modules", "Lighter modules,") + " modules")
        if i == 0:
            for b, v in zip(bars, vals):
                ax.text(b.get_x() + b.get_width() / 2, v * 1.12, f"{v:,.1f}", ha="center", fontsize=7)
    ax.set_yscale("log")
    import textwrap
    ax.set_xticks(x, [f"{r['launches_per_yr']:,.0f}/yr\n" + textwrap.fill(r["tier"], 14) for r in rows], fontsize=7.5)
    ax.set_ylabel("Orbital IT capacity deployed and kept refreshed (GW)")
    ax.legend(fontsize=7.5, loc="upper left")
    save(fig, "fig_deployable_capacity")


def _lca_rows():
    name = lambda d: ("Orbital\n" if d.startswith("ODCM") else "Terrestrial\n") + d.split(" ", 1)[1]
    return [(name(r["design"]), r) for r in load_table("LCA")]


def lca_components():
    plt = setup()
    ghg, wat, names = [], [], []
    for n, r in _lca_rows():
        names.append(n)
        if n.startswith("Orbital"):
            ghg.append({"Compute hardware": r["mfg_it_kg_per_MWh"], "Batteries": r["mfg_battery_kg_per_MWh"],
                        "Space power system": r["mfg_power_kg_per_MWh"], "Structure and radiators": r["mfg_structure_kg_per_MWh"],
                        "Launch": r["gwp_launch_kg_per_MWh"]})
            wat.append({"Launch-pad deluge": r["water_onsite_L_per_MWh"]})
        else:
            ghg.append({"Compute hardware": r["mfg_it_kg_per_MWh"], "Building and cooling plant": r["mfg_building_kg_per_MWh"],
                        "Grid electricity": r["gwp_operation_kg_per_MWh"]})
            wat.append({"On-site cooling": r["water_onsite_L_per_MWh"], "Electricity generation": r["water_generation_L_per_MWh"]})
    col = {"Compute hardware": "#1F4E79", "Batteries": "#6FA3C8", "Space power system": "#A9C7DE", "Structure and radiators": "#D5E3EE",
           "Launch": "#C0504D", "Building and cooling plant": "#C9B26B", "Grid electricity": TDCM_DARK,
           "Launch-pad deluge": ODCM_COLOR, "On-site cooling": TDCM_COLOR, "Electricity generation": "#5B7FA3"}
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
    for ax, comps, unit, ttl in ((axes[0], ghg, "Conventional GHG, GWP100 (kgCO$_2$e per MWh IT)", "(a) Conventional GHG"),
                                 (axes[1], wat, "Water consumption (L per MWh IT)", "(b) Water consumption")):
        ax.set_title(ttl, fontsize=10, loc="left")
        seen = set()
        for i, c in enumerate(comps):
            left = 0.0
            for k, v in c.items():
                ax.barh(i, v, left=left, color=col[k], edgecolor="white", label=None if k in seen else k)
                seen.add(k)
                left += v
            ax.text(left * 1.01, i, f"{left:,.0f}", va="center", fontsize=9)
        ax.set_yticks(range(len(names)), names)
        ax.invert_yaxis()
        ax.set_xlabel(unit)
        ax.set_xlim(0, max(sum(c.values()) for c in comps) * 1.18)
        ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, frameon=False)
    fig.tight_layout()
    save(fig, "fig_lca_components")


def climate_tipping():
    plt = setup()
    rows = load_table("LCA")
    cases = load_table("LCA_cases")
    o = next(r for r in rows if r["design"].startswith("ODCM"))
    p = data.LCA_PARAMS
    base_ei = 1000 * p["bc_ei_methane"]["value"]
    bc_per_gpkg = o["gwp_strat_bc_kg_per_MWh"] / base_ei
    ei = np.logspace(-2, 1.6, 200)
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    for (pc, ls) in zip(dict.fromkeys(c["power_case"] for c in cases), (":", "-", "--")):
        g0 = next(c["odcm_gwp_kg_per_MWh"] for c in cases if c["power_case"] == pc)
        ax.plot(ei, g0 + bc_per_gpkg * ei, color=ODCM_COLOR, ls=ls, lw=2, label=f"Orbital cost-optimal (Starship), {pc}")
    oc = next((r for r in rows if r["design"].startswith("ODCM") and "conventional-GHG" in r["design"]), None)
    if oc is not None:
        ax.plot(ei, oc["gwp_kg_per_MWh"] + oc["gwp_strat_bc_kg_per_MWh"] / base_ei * ei, color="#6FA3C8", lw=2,
                label=f"Orbital conventional-GHG-optimal ({oc['vehicles']}), base power case")
    for r in rows:
        if r["design"].startswith("TDCM"):
            ax.axhline(r["gwp_kg_per_MWh"], color=TDCM_DARK, lw=1.4, ls="-" if "cost" in r["design"] else "-.",
                       label=f"{r['design'].replace('TDCM', 'Terrestrial')}: {r['gwp_kg_per_MWh']:,.0f} kgCO$_2$e/MWh")
    lo_f, hi_f = 1000 * p["bc_ei_methane_flare_median"]["value"], base_ei
    ax.axvspan(lo_f, hi_f, color=NEUTRAL, alpha=0.25, label=f"M1 natural-gas flare analog, {lo_f:g}\u2013{hi_f:g} g/kg fuel")
    esa, quarter = p["bc_ei_methane_esa"], p["bc_ei_methane"]
    for name, prop, x, ls in (("M2 ESA-funded study", esa["propellant_basis"], esa["value"], "--"),
                              ("M3 quarter-of-kerosene bound", quarter["high_propellant_basis"], quarter["high"], "-.")):
        ax.axvline(1000 * x, color=NEUTRAL, ls=ls, lw=1.1,
                   label=f"{name}: {1000 * prop:g} g/kg propellant = {1000 * x:.{2 if 1000 * x < 10 else 1}f} g/kg fuel")
    thr = next(r["value"] for r in load_table("LCA_thresholds") if "equals the terrestrial cost-optimal" in r["threshold"])
    ax.axvline(thr, color="black", lw=1.0, ls=(0, (1, 1)), label=f"Break-even, cost-optimal design: {thr:.2f} g/kg fuel")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Methane-engine black-carbon emission index (g BC per kg fuel)")
    ax.set_ylabel("BC-inclusive screening climate impact\n(kgCO$_2$e per MWh IT)")
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, frameon=False)
    save(fig, "fig_climate_tipping")


def scarcity():
    """Figure 7: cost, GHG and water per MW of the cheapest feasible portfolio vs target / K_T."""
    plt, rows = setup(), load_table("Scarcity_sweep")
    if not rows:
        return
    names = list(dict.fromkeys(r["scenario"] for r in rows))
    blues = ["#86A9C2", "#6FA3C8", ODCM_COLOR, "#1F4E79", "#0B2E4F"]
    colors = {n: (TDCM_DARK if i == 0 else "#C0504D" if i == 1 else blues[(i - 2) % len(blues)]) for i, n in enumerate(names)}
    marks = dict(zip(names, ("o", "s", "^", "D", "v", "P", "X")))
    panels = (("portfolio_cost_musd_per_mw", "Cost ($M per MW of target, PV)", 1.0),
              ("portfolio_ghg_t_per_mw", "Conventional GHG (tCO$_2$e per MW of target)", 1.0),
              ("portfolio_water_ml_per_mw", "Water (ML per MW of target)", 1.0))
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.6))
    for ax, (key, lab, sc), ttl in zip(axes, panels, ("(a) Cost", "(b) Conventional GHG", "(c) Water")):
        ax.set_title(ttl, fontsize=13, loc="left")
        ax.tick_params(labelsize=11)
        for n in names:
            pts = sorted((r["headroom_factor"], r[key] * sc) for r in rows if r["scenario"] == n)
            ax.plot(*zip(*pts), marker=marks[n], ms=4.5, lw=1.5, color=colors[n], label=n)
        ax.axvline(1.0, color="k", ls="--", lw=1.0)
        ax.set_xlabel("Target / terrestrial headroom $\\bar K_T$", fontsize=12)
        ax.set_ylabel(lab, fontsize=12)
        from matplotlib.ticker import FuncFormatter
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}" if abs(v) >= 1000 else f"{v:g}"))
        ax.grid(True, ls="--", alpha=0.25)
        tw = ax.twinx()
        x = np.linspace(0.5, 2.0, 200)
        tw.plot(x, np.maximum(0, 1 - 1 / x), color=NEUTRAL, lw=1.2, ls=":")
        tw.set_ylim(0, 1)
        tw.set_ylabel("Orbital share $\\nu_{\\min}$ (dotted)", color=NEUTRAL, fontsize=12)
        tw.tick_params(labelsize=11)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.13, 1, 1))
    fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=11, frameon=False)
    save(fig, "fig_terrestrial_scarcity")


def poster_ratio_heatmap():
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    plt, rows = setup(), _scales()
    tg = sorted({r["target_mw"] for r in rows})
    M = np.array([[next(r["ratio"] for r in rows if r["target_mw"] == t and r["module_mass_t"] == m) for t in tg]
                  for m in data.MODULE_SIZES_T])
    fig, ax = plt.subplots(figsize=(9.2, 4.4))
    norm = Normalize(vmin=M.min(), vmax=M.max())
    im = ax.imshow(M, aspect="auto", cmap=LinearSegmentedColormap.from_list("r", ["#FFF4C2", TDCM_COLOR, TDCM_DARK]), norm=norm)
    ax.set_xticks(range(len(tg)), [f"{t / 1000:g} GW" if t >= 1000 else f"{t:g} MW" for t in tg], fontsize=11)
    ax.set_yticks(range(len(data.MODULE_SIZES_T)), [f"{m:g} t modules" for m in data.MODULE_SIZES_T], fontsize=11)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=11.5, fontweight="bold",
                    color="white" if norm(M[i, j]) > 0.6 else "#111111")
    ax.set_title("ODCM / TDCM life-cycle cost ratio", fontsize=15, fontweight="bold", color=UM_BLUE)
    fig.colorbar(im, ax=ax, pad=0.025, fraction=0.045, label="Cost ratio")
    save(fig, "poster_cost_ratio_heatmap", poster=True)


def poster_cost_drivers():
    plt, r = setup(), _base_row()
    fig, ax = plt.subplots(figsize=(10.2, 3.6))
    for y, parts in ((0.62, ODCM_PARTS), (0.0, TDCM_PARTS)):
        left = 0.0
        total = sum(r[col] for _, col, _, _ in parts)
        for lab, col, _, c in parts:
            v = r[col]
            ax.barh(y, v, left=left, height=0.5, color=c, edgecolor="white")
            if v / total >= 0.1:
                ax.text(left + v / 2, y, f"{lab}\n${v:,.0f}M", ha="center", va="center", fontsize=9, fontweight="bold",
                        color="white" if c in ("#1F4E79", "#0B2E4F", TDCM_DARK, "#555555") else "#111111")
            left += max(v, 0.0)
        ax.text(total * 1.012, y, f"${total / 1000:.2f}B", ha="left", va="center", fontsize=10.5, fontweight="bold", color=UM_BLUE)
    ax.set_yticks([0.62, 0], ["ODCM", "TDCM"], fontsize=12, fontweight="bold")
    ax.set_xlabel("Present-value cost ($M)", fontsize=11, fontweight="bold")
    ax.set_title(f"Different architectures, different cost drivers ({r['target_mw']:,.0f} MW)", fontsize=14,
                 fontweight="bold", color=UM_BLUE)
    ax.spines[["top", "right", "left"]].set_visible(False)
    save(fig, "poster_cost_drivers", poster=True)


def poster_tradeoff():
    from matplotlib import colors
    plt, rows = setup(), [r for r in load_table("Portfolios") if r["case"] == "Baseline"]
    norm = colors.Normalize(vmin=0, vmax=1)
    cmap = colors.LinearSegmentedColormap.from_list("share", [TDCM_COLOR, ODCM_COLOR, UM_BLUE])
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), gridspec_kw={"wspace": 0.32})
    for ax, (yk, ylab, sc, flag) in zip(axes, (("cost", "Life-cycle cost ($B)", 1e3, "pareto_cost_ghg"),
                                               ("water", "Life-cycle water (ML, log)", 1.0, "pareto_cost_ghg_water"))):
        ax.scatter([c["ghg"] / 1e3 for c in rows], [c[yk] / sc for c in rows], c=[c["orbital_share"] for c in rows],
                   cmap=cmap, norm=norm, s=10, alpha=0.25)
        ff = [c for c in rows if c[flag]]
        ax.scatter([f["ghg"] / 1e3 for f in ff], [f[yk] / sc for f in ff], c=[f["orbital_share"] for f in ff], cmap=cmap,
                   norm=norm, s=70, edgecolors="black", linewidths=0.9, zorder=3)
        ax.set_xscale("log")
        if yk == "water":
            ax.set_yscale("log")
        ax.set_xlabel("Conventional life-cycle GHG (ktCO$_2$e, log)", fontweight="bold", color=UM_BLUE)
        ax.set_ylabel(ylab, fontweight="bold", color=UM_BLUE)
        ax.grid(True, ls="--", alpha=0.3)
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes, shrink=0.9, pad=0.02, label="Orbital share of capacity")
    save(fig, "poster_multiobjective_tradeoff", poster=True)


MANUSCRIPT = [ratio_by_scale, cost_components, hybrid_frontier, uncertainty, parity_map, size_sweep,
              deployable_capacity, lca_components, climate_tipping, scarcity]
POSTER = [poster_ratio_heatmap, poster_cost_drivers, poster_tradeoff]


def generate_all():
    for f in MANUSCRIPT + POSTER:
        f()


if __name__ == "__main__":
    generate_all()
    print(f"Figures written to {MANUSCRIPT_DIR} and {POSTER_DIR}")
