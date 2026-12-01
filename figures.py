"""
figures.py -- every figure, drawn from results/results.xlsx (no solving).

    python figures.py              redraw manuscript (PDF) and poster (PNG) figures
    python figures.py --preview    also write colour and greyscale PNG previews to figures/preview/

Visual language (shared by every manuscript figure)
    Size        Figures are drawn at the width they print in the manuscript (FULL_W for \\textwidth,
                PART_W for 0.6\\textwidth), so the font sizes set in setup() are the printed sizes.
    Orbital     blue family (ODCM_COLOR); filled markers; solid lines.
    Terrestrial dark gold (TDCM_DARK, chosen over maize for its grey-scale contrast); dash-dot lines.
    Mixed       orbital share on a sequential viridis scale (dark = terrestrial, light = orbital).
    Reference   base case = star; best or lowest case = diamond; solved MILP results = hollow circles.
    Thresholds  cost parity = black dashed line; other break-evens = black dotted line.
    Estimates   anything not solved directly (interpolated or extrapolated) is dashed, veiled or hatched
                and is labelled as such.
Colour is never the only channel: every series also differs by marker, line style or hatch.
"""
from __future__ import annotations

import sys
import textwrap
import warnings
from pathlib import Path

import numpy as np

import data
from data import cadence_tiers, load_table

ROOT = Path(__file__).resolve().parent
MANUSCRIPT_DIR = ROOT / "figures" / "manuscript"
POSTER_DIR = ROOT / "figures" / "poster"
PREVIEW_DIR = ROOT / "figures" / "preview"
PREVIEW = False                     # set by --preview

FULL_W, PART_W = 6.5, 3.9           # printed widths (in) of \textwidth and 0.6\textwidth

UM_BLUE, ODCM_COLOR, ODCM_LIGHT = "#00274C", "#2F6690", "#86A9C2"
TDCM_COLOR, TDCM_DARK = "#FFCB05", "#9C7A00"
NEUTRAL = "#6B7280"
MASS_COLORS = dict(zip(data.MODULE_SIZES_T, ("#6FA3C8", ODCM_COLOR, "#0B2E4F", "#86A9C2", "#1F4E79")))
MASS_MARKS = dict(zip(data.MODULE_SIZES_T, ("o", "s", "^", "D", "v")))
HOLLOW = {data.MODULE_SIZES_T[0]}
TIER_STYLES = ["-", "--", ":", "-.", (0, (1, 3))]
PARITY = dict(color="black", ls="--", lw=1.1)      # cost parity
THRESHOLD = dict(color="black", ls=":", lw=0.9)    # other break-evens
BASE_MARK = dict(marker="*", s=70, c="white", edgecolors="black", linewidths=0.8, zorder=6)
BEST_MARK = dict(marker="D", s=26, c="white", edgecolors="black", linewidths=0.8, zorder=6)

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
DARK_FILLS = ("#1F4E79", "#0B2E4F", TDCM_DARK, "#2E6A94", "#555555", "#7A6A3A")


def setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
                         "legend.fontsize": 6.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "figure.dpi": 150,
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                         "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "lines.linewidth": 1.2,
                         "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                         "hatch.linewidth": 0.5,
                         # Times-like text and maths to match the manuscript (newtx); DejaVu Serif if none is installed.
                         "font.serif": ["Times New Roman", "Times", "Nimbus Roman", "TeX Gyre Termes", "DejaVu Serif"],
                         "mathtext.fontset": "stix",
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    return plt


def panel(ax, text):
    """Panel title, left-aligned: '(a) What the panel shows'."""
    ax.set_title(text, loc="left", fontsize=8)


def save(fig, name, poster=False):
    import matplotlib.pyplot as plt
    out = POSTER_DIR if poster else MANUSCRIPT_DIR
    out.mkdir(parents=True, exist_ok=True)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*tight_layout.*")
        fig.savefig(out / f"{name}.{'png' if poster else 'pdf'}", dpi=300, bbox_inches="tight")
        if PREVIEW and not poster:          # colour and greyscale previews for visual checks
            from PIL import Image
            PREVIEW_DIR.mkdir(parents=True, exist_ok=True)
            png = PREVIEW_DIR / f"{name}.png"
            fig.savefig(png, dpi=200, bbox_inches="tight")
            Image.open(png).convert("L").save(PREVIEW_DIR / f"{name}_gray.png")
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
    """Supplementary (not cited in the manuscript; Table 3 gives the same numbers)."""
    plt, rows = setup(), _scales()
    fig, ax = plt.subplots(figsize=(PART_W, 2.6), constrained_layout=True)
    for m in data.MODULE_SIZES_T:
        pts = sorted((r["target_mw"], r["ratio"]) for r in rows if r["module_mass_t"] == m)
        hollow = m in HOLLOW
        ax.plot(*zip(*pts), marker=MASS_MARKS[m], lw=1.0 if hollow else 1.3, ls=":" if hollow else "-", color=MASS_COLORS[m],
                markersize=7 if hollow else 4, markerfacecolor="none" if hollow else MASS_COLORS[m], markeredgewidth=1.0,
                label=f"{m:g} t modules", zorder=2 if hollow else 3)
    ax.axhline(1.0, **PARITY, label="Cost parity")
    ax.set_xscale("log")
    ax.set_ylim(0, None)
    ax.set_xlabel("IT capacity (MW, log scale)")
    ax.set_ylabel("ODCM / TDCM life-cycle cost ratio")
    ax.grid(True, axis="y", ls="--", alpha=0.25)
    ax.legend(title="20 t and 50 t modules both fill the payload", title_fontsize=6, loc="center right")
    save(fig, "fig_ratio_by_scale_module_mass")


def cost_components():
    plt, r = setup(), _base_row()
    mw = r["target_mw"]
    od = [(lab, r[col] / mw, c) for lab, col, _, c in ODCM_PARTS]
    td = [(lab, r[col] / mw, c) for lab, col, _, c in TDCM_PARTS]
    fig, axes = plt.subplots(1, 2, figsize=(FULL_W, 2.6), gridspec_kw={"width_ratios": [1.45, 1]}, constrained_layout=True)
    ax = axes[0]
    big = 0.1 * sum(v for _, v, _ in od)
    for i, comps in enumerate((od, td)):
        left = 0.0
        for lab, v, col in comps:
            ax.barh(i, v, left=left, height=0.62, color=col, edgecolor="white", linewidth=0.5)
            if v > big:
                ax.text(left + v / 2, i, f"{textwrap.fill(lab, 9)}\n${v:,.0f}M", ha="center", va="center", fontsize=5.5,
                        color="white" if col in DARK_FILLS else "black")
            left += v
        ax.text(left + 4, i, f"${left:,.0f}M/MW", va="center", fontsize=7, fontweight="bold")
    ax.set_yticks([0, 1], ["Orbital\n(ODCM)", "Terrestrial\n(TDCM)"])
    ax.invert_yaxis()
    ax.set_xlabel("Present-value cost ($M per MW of IT capacity)")
    ax.set_xlim(0, sum(v for _, v, _ in od) * 1.25)
    panel(ax, f"(a) Cost composition at {mw:,.0f} MW")
    ax2 = axes[1]
    allc = [(f"O: {a}", v, c) for a, v, c in od] + [(f"T: {a}", v, c) for a, v, c in td]
    vals = [max(v, 1e-3) for _, v, _ in allc]
    ax2.barh(range(len(vals)), vals, height=0.7, color=[c for _, _, c in allc])
    for i, v in enumerate(vals):
        ax2.text(v * 1.25, i, "<0.01" if v < 0.01 else (f"{v:,.2f}" if v < 1 else f"{v:,.1f}" if v < 10 else f"{v:,.0f}"),
                 va="center", fontsize=5.8)
    ax2.set_xscale("log")
    ax2.set_xlim(right=max(vals) * 8)
    ax2.set_yticks(range(len(vals)), [a for a, _, _ in allc], fontsize=6)
    ax2.invert_yaxis()
    ax2.set_xlabel("$M per MW (log scale)")
    panel(ax2, "(b) Every component, log scale")
    save(fig, "fig_cost_components")


def hybrid_frontier():
    from matplotlib import colors
    from matplotlib.ticker import FuncFormatter
    plt, rows = setup(), load_table("Portfolios")
    cases = list(dict.fromkeys(r["case"] for r in rows))
    fig, axes = plt.subplots(2, len(cases), figsize=(FULL_W, 4.3), squeeze=False, constrained_layout=True)
    norm, cmap = colors.Normalize(vmin=0, vmax=1), plt.get_cmap("viridis")
    for j, case in enumerate(cases):
        cc = [r for r in rows if r["case"] == case]
        ff = [r for r in cc if r["pareto_cost_ghg_water"]]
        for i, (yk, ylab, sc) in enumerate((("cost", "Life-cycle cost ($B)", 1e3), ("water", "Life-cycle water (ML, log)", 1.0))):
            ax = axes[i, j]
            # Evaluated mixes are faint; the Pareto set is outlined so dominance reads without colour.
            ax.scatter([c["ghg"] / 1e3 for c in cc], [c[yk] / sc for c in cc], c=[c["orbital_share"] for c in cc],
                       cmap=cmap, norm=norm, s=3, alpha=0.35, linewidths=0)
            ax.scatter([f["ghg"] / 1e3 for f in ff], [f[yk] / sc for f in ff], c=[f["orbital_share"] for f in ff],
                       cmap=cmap, norm=norm, s=13, edgecolors="k", linewidths=0.5, zorder=3, label="Pareto-optimal")
            ax.set_xscale("log")
            if yk == "water":
                ax.set_yscale("log")
            ax.set_xlabel("Conventional GHG (ktCO$_2$e, log)")
            if j == 0:
                ax.set_ylabel(ylab)
            ax.grid(True, which="major", ls="--", alpha=0.2)
            title = (case.replace("Terrestrial capacity limited to", "Terrestrial cap").replace(" of the target", "")
                     .replace("Technology breakthroughs", "Technology"))
            panel(ax, f"({'abcdef'[i * len(cases) + j]}) {title}")
            for axis in ((ax.xaxis, ax.yaxis) if yk == "water" else (ax.xaxis,)):   # plain numbers, not 2x10^3
                axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
                axis.set_minor_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}" if str(int(v))[0] in "25" else ""))
            if i == 0 and j == 0:
                ax.legend(loc="upper right", handletextpad=0.2)
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes, shrink=0.6, pad=0.01, label="Orbital share of capacity")
    save(fig, "fig_hybrid_frontier")


def uncertainty():
    plt = setup()
    rows, summ = load_table("MC_samples"), load_table("Uncertainty")
    labels = {"cost_ratio": "Best cost", "ghg_ratio": "Best conv.\nGHG", "water_ratio": "Best water"}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(FULL_W, 2.5), gridspec_kw={"width_ratios": [1, 1.5]}, constrained_layout=True)
    a1.boxplot([[r[k] for r in rows if r[k] is not None] for k in labels], tick_labels=list(labels.values()),
               whis=(5, 95), showfliers=False, widths=0.5, medianprops=dict(color="black", lw=1.0))
    a1.axhline(1.0, **PARITY)
    a1.text(3.45, 1.12, "parity", fontsize=6, ha="right")
    a1.set_yscale("log")
    a1.set_ylabel("ODCM best / TDCM best (log)")
    panel(a1, "(a) Best achievable value of each objective")
    names = {k: v["input"].split(" (")[0] for k, v in data.UNSOURCED_INPUTS.items()}
    sp = sorted(((s["metric"].split("_vs_")[1], s["mean"]) for s in summ if s["metric"].startswith("spearman_cost_ratio")),
                key=lambda t: abs(t[1]))
    a2.barh([textwrap.fill(names[k], 34) for k, _ in sp], [v for _, v in sp], color=["#C0504D" if v > 0 else "#2E6A94" for _, v in sp],
            hatch=[None if v > 0 else "//////" for _, v in sp], edgecolor="white", height=0.65)
    for y, (_, v) in enumerate(sp):
        a2.text(v + (0.02 if v >= 0 else -0.02), y, f"{v:+.2f}".replace("-", "\u2212"), va="center", ha="left" if v >= 0 else "right", fontsize=6)
    a2.set_xlim(min(-0.35, min(v for _, v in sp) - 0.25), max(v for _, v in sp) + 0.2)
    a2.axvline(0, color="k", lw=0.6)
    a2.tick_params(axis="y", labelsize=6)
    a2.set_xlabel("Spearman correlation with the ODCM/TDCM cost ratio")
    panel(a2, "(b) Drivers of the cost ratio")
    save(fig, "fig_uncertainty")


def _parity_fit():
    """Parity_map rows and the plane R = r0 + kL c_L + kN c_nc through them. The plane is not assumed: it is
    fitted to the solved cells and the fit must be exact (one ODCM design, one TDCM design across the map)."""
    rows = load_table("Parity_map")
    L = np.array([r["launch_usd_per_kg"] for r in rows], dtype=float)
    N = np.array([r["noncompute_usd_per_kg"] for r in rows], dtype=float)
    R = np.array([r["ratio"] for r in rows], dtype=float)
    A = np.column_stack([np.ones_like(L), L, N])
    coef, *_ = np.linalg.lstsq(A, R, rcond=None)
    resid = float(np.abs(A @ coef - R).max())
    if resid > 1e-6:
        raise AssertionError(f"Parity_map is not affine (max residual {resid:.2e}); contours would misstate the solved results")
    return rows, L, N, R, coef


def parity_map():
    """Figure 5. (a) Iso-ratio map on true-scale log axes. Inside the solved grid the contours are exact (the solved
    ratios lie on a plane), outside it they are an extrapolation of that plane and are drawn dashed on a veiled
    background; cost parity (R = 1) lies entirely in that extrapolated region. (b) The ratio at four reference points
    split into the price-independent floor, the launch term and the non-compute spacecraft term."""
    from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    plt = setup()
    rows, L, N, R, (r0, kL, kN) = _parity_fit()
    assert R.min() > 1.0, "a solved cell reaches parity; draw parity from the solved cells instead"
    ratio = lambda x, y: r0 + kL * x + kN * y
    S = data.SCALARS
    at = lambda x, y: min(rows, key=lambda r: abs(np.log(r["launch_usd_per_kg"] / x)) + abs(np.log(r["noncompute_usd_per_kg"] / y)))
    base = at(data.STARSHIP_USD_PER_KG, S["noncompute_usd_per_kg"])
    s2 = at(S["launch_usd_per_kg_projection"], S["noncompute_usd_per_kg"])
    reuse = at(S["launch_usd_per_kg_target"], S["noncompute_usd_per_kg"])
    best = min(rows, key=lambda r: r["ratio"])
    b0 = _base_row()   # the floor is what neither price touches: compute hardware and launch-site fees
    assert abs(r0 - (b0["odcm_compute_musd"] + b0["odcm_site_fees_musd"]) / b0["tdcm_cost_musd"]) < 1e-9, "floor label is wrong"

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(FULL_W, 3.0), gridspec_kw={"width_ratios": [1.2, 1]}, constrained_layout=True)
    # (a) Log axes give the geometric-mean launch prices their true positions (the old heatmap spaced them evenly).
    xlo, xhi, ylo, yhi = L.min() * 0.3, L.max() * 1.45, N.min() * 0.3, N.max() * 1.45
    X, Y = np.meshgrid(np.geomspace(xlo, xhi, 500), np.geomspace(ylo, yhi, 500))
    Z = ratio(X, Y)
    inside = (X >= L.min()) & (X <= L.max()) & (Y >= N.min()) & (Y <= N.max())
    # Sequential, not diverging: no solved cell reaches parity, so parity is marked by a line and hatching, not by
    # a colour midpoint. Lightness falls monotonically with R, so the bands also read in grey scale.
    levels = [Z.min(), 1, 1.5, 2, 3, 4, 6, 8, 10, Z.max()]
    cmap = LinearSegmentedColormap.from_list("ratio", ["#FBF7EC", "#D9E4EC", "#86A9C2", "#2F6690", "#0B2E4F"])
    ax.contourf(X, Y, Z, levels=levels, cmap=cmap, norm=BoundaryNorm(levels, cmap.N))
    ax.contourf(X, Y, np.where(inside, np.nan, 1.0), levels=[0, 2], colors="white", alpha=0.5)       # extrapolated veil
    lines = [1.5, 2, 3, 4, 6, 8, 10]
    cs = ax.contour(X, Y, np.where(inside, Z, np.nan), levels=lines, colors="black", linewidths=0.6)
    ax.clabel(cs, fmt=lambda v: f"{v:g}", fontsize=6, inline_spacing=1)
    ax.contour(X, Y, np.where(inside, np.nan, Z), levels=lines, colors="black", linewidths=0.5, linestyles=[(0, (2, 2))])
    ax.contourf(X, Y, Z, levels=[Z.min(), 1], colors="none", hatches=["/////"])
    ax.contour(X, Y, Z, levels=[1], colors=PARITY["color"], linestyles=PARITY["ls"], linewidths=PARITY["lw"])
    ax.text(xlo * 1.15, ylo * 1.25, "Parity, $R\\leq1$\n(extrapolated)", fontsize=6.5, va="bottom",
            bbox=dict(fc="white", ec="none", pad=1.2))
    ax.add_patch(Rectangle((L.min(), N.min()), L.max() - L.min(), N.max() - N.min(), fill=False, ec="black", lw=0.8))
    ax.scatter(L, N, s=10, facecolors="white", edgecolors="black", linewidths=0.6, zorder=5)
    for r, mk, txt, dx in ((base, BASE_MARK, "S1 base", -1), (s2, dict(BEST_MARK, marker="s", s=22), "S2", 1),
                           (reuse, dict(BEST_MARK, marker="^", s=28), "reuse", -1), (best, BEST_MARK, "lowest solved", 1)):
        x, y = r["launch_usd_per_kg"], r["noncompute_usd_per_kg"]
        ax.scatter([x], [y], **mk)
        ax.annotate(f"{txt}\n{r['ratio']:.2f}", (x, y), xytext=(6 * dx, 5), textcoords="offset points", fontsize=6,
                    ha="left" if dx > 0 else "right", va="bottom", bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.85))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(ylo, yhi)
    xt, yt = sorted(set(L)), sorted(set(N))
    ax.set_xticks(xt, [f"{v:,.0f}" for v in xt])
    ax.set_yticks(yt, [f"{v:,.0f}" for v in yt])
    ax.minorticks_off()
    ax.set_xlabel("Launch price ($ per kg to LEO, log)")
    ax.set_ylabel("Non-compute spacecraft cost ($ per kg, log)")
    panel(ax, "(a) ODCM/TDCM cost ratio $R$")

    # (b) Decomposition: R = floor + launch term + spacecraft term, at four solved cells.
    cases = [("S1 base", base), ("S2 projection", s2), ("Reuse estimate", reuse), ("Lowest solved", best)]
    parts = [("Floor (compute hardware, site fees)", lambda r: r0, "#BFBFBF", None),
             ("Launch", lambda r: kL * r["launch_usd_per_kg"], ODCM_COLOR, "////"),
             ("Non-compute spacecraft", lambda r: kN * r["noncompute_usd_per_kg"], "#A9C7DE", "....")]
    for i, (lab, r) in enumerate(cases):
        left = 0.0
        for _, f, col, h in parts:
            v = f(r)
            bx.barh(i, v, left=left, height=0.6, color=col, hatch=h, edgecolor="white", linewidth=0.4)
            left += v
        assert abs(left - r["ratio"]) < 1e-9
        bx.text(left + 0.06, i, f"{r['ratio']:.2f}", va="center", fontsize=6.5)
    bx.axvline(1.0, **PARITY)
    bx.text(1.04, -0.5, "parity", fontsize=6, va="center")
    bx.set_yticks(range(len(cases)), [f"{c}\n\\${r['launch_usd_per_kg']:,.0f} + \\${r['noncompute_usd_per_kg']:,.0f}/kg"
                                      for c, r in cases], fontsize=6.3)
    bx.set_xlim(0, base["ratio"] * 1.15)
    bx.set_ylim(len(cases) - 0.5, -0.8)
    bx.set_xlabel("Cost ratio $R$")
    bx.text(0.98, 0.03, f"Per \\$100/kg: launch +{100 * kL:.3f}\nnon-compute spacecraft +{100 * kN:.3f}",
            transform=bx.transAxes, ha="right", va="bottom", fontsize=6)
    panel(bx, "(b) What makes up $R$")
    handles = [Line2D([], [], marker="o", ls="none", mfc="white", mec="black", ms=4, label="Solved cell"),
               Line2D([], [], color="black", lw=0.6, label="Iso-ratio, solved grid"),
               Line2D([], [], color="black", lw=0.5, ls=(0, (2, 2)), label="Iso-ratio, extrapolated"),
               Line2D([], [], **{k: v for k, v in PARITY.items() if k != "lw"}, lw=1.1, label="Parity, $R=1$")]
    handles += [Patch(fc=c, hatch=h, ec="white", label=n) for n, _, c, h in parts]
    fig.legend(handles=handles, loc="outside lower center", ncol=4, fontsize=6, handlelength=2.2, columnspacing=1.2)
    POSTER_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(POSTER_DIR / "fig_parity_map.png", dpi=300, bbox_inches="tight")   # README figure
    save(fig, "fig_parity_map")


def size_sweep():
    plt, rows = setup(), load_table("Size_sweep")
    fig, ax = plt.subplots(figsize=(PART_W, 2.7), constrained_layout=True)
    for m in data.MODULE_SIZES_T:
        pts = sorted((r["target_mw"], r["launches_per_year"]) for r in rows if r["module_mass_t"] == m)
        hollow = m in HOLLOW
        ax.scatter(*zip(*pts), marker=MASS_MARKS[m], s=34 if hollow else 12, facecolors="none" if hollow else MASS_COLORS[m],
                   edgecolors=MASS_COLORS[m], linewidths=0.9, label=f"{m:g} t modules", zorder=2 if hollow else 3)
    xmin = min(r["target_mw"] for r in rows)
    for cap, txt, ls in tiers():
        ax.axhline(cap, color=TDCM_DARK, lw=0.9, ls=ls)
        ax.text(xmin, cap * 1.12, f"{txt.replace(' U.S. Starship cadence', '')}: {cap:,.0f}/yr", fontsize=5.8, color="#5C4800")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Orbital IT capacity (MW), randomly sampled")
    ax.set_ylabel("Starship launches per year\n(deployment and refresh)")
    ax.legend(loc="lower right", handletextpad=0.2)
    save(fig, "fig_size_sweep")


def deployable_capacity():
    """Supplementary (not cited in the manuscript; Table 6 gives the same numbers)."""
    plt, rows = setup(), load_table("Cadence")
    cols = [k for k in rows[0] if k.startswith("gw_")]
    colors = [ODCM_COLOR, "#0B2E4F", "#6FA3C8", NEUTRAL]
    fig, ax = plt.subplots(figsize=(PART_W, 2.8), constrained_layout=True)
    x, w = np.arange(len(rows)), 0.8 / len(cols)
    for i, (col, c) in enumerate(zip(cols, colors)):
        vals = [r[col] for r in rows]
        bars = ax.bar(x + (i - (len(cols) - 1) / 2) * w, vals, w, color=c, hatch=("", "//", "..", "xx")[i % 4], edgecolor="white",
                      linewidth=0.4,
                      label=col[3:].replace("_t_per_MW_", " t/MW, ").replace("_", " ").replace("inclined LEO", "Inclined LEO,")
                      .replace("dawn dusk", "Dawn\u2013dusk orbit,").replace("lighter modules", "Lighter modules,") + " modules")
        if i == 0:
            for b, v in zip(bars, vals):
                ax.text(b.get_x() + b.get_width() / 2, v * 1.12, f"{v:,.1f}", ha="center", fontsize=5.5)
    ax.set_yscale("log")
    ax.set_xticks(x, [f"{r['launches_per_yr']:,.0f}/yr\n" + textwrap.fill(r["tier"], 16) for r in rows], fontsize=6)
    ax.set_ylabel("Orbital IT capacity sustained (GW)")
    ax.legend(fontsize=5.8, loc="upper left")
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
    hatch = {"Launch": "////", "Grid electricity": "....", "Electricity generation": "////"}
    fig, axes = plt.subplots(1, 2, figsize=(FULL_W, 2.7), constrained_layout=True)
    for ax, comps, unit, ttl in ((axes[0], ghg, "Conventional GHG, GWP100 (kgCO$_2$e per MWh IT)", "(a) Conventional GHG"),
                                 (axes[1], wat, "Water consumption (L per MWh IT)", "(b) Water consumption")):
        panel(ax, ttl)
        seen = set()
        for i, c in enumerate(comps):
            left = 0.0
            for k, v in c.items():
                ax.barh(i, v, left=left, height=0.62, color=col[k], hatch=hatch.get(k), edgecolor="white", linewidth=0.4,
                        label=None if k in seen else k)
                seen.add(k)
                left += v
            ax.text(left + 0.01 * ax.get_xlim()[1], i, f"{left:,.0f}", va="center", fontsize=6.5)
        ax.set_yticks(range(len(names)), names, fontsize=6.5)
        ax.invert_yaxis()
        ax.set_xlabel(unit)
        ax.set_xlim(0, max(sum(c.values()) for c in comps) * 1.18)
        ax.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, handlelength=1.4)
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
    # Drawn at full width with the legend beside the plot: at 0.6\textwidth the ten-entry legend printed at ~4 pt.
    fig, ax = plt.subplots(figsize=(FULL_W, 2.8), constrained_layout=True)
    for (pc, ls) in zip(dict.fromkeys(c["power_case"] for c in cases), (":", "-", "--")):
        g0 = next(c["odcm_gwp_kg_per_MWh"] for c in cases if c["power_case"] == pc)
        ax.plot(ei, g0 + bc_per_gpkg * ei, color=ODCM_COLOR, ls=ls, lw=1.3, label=f"Orbital cost-optimal (Starship), {pc}")
    oc = next((r for r in rows if r["design"].startswith("ODCM") and "conventional-GHG" in r["design"]), None)
    if oc is not None:
        ax.plot(ei, oc["gwp_kg_per_MWh"] + oc["gwp_strat_bc_kg_per_MWh"] / base_ei * ei, color="#6FA3C8", lw=1.3,
                label=f"Orbital conventional-GHG-optimal ({oc['vehicles']}), base power case")
    for r in rows:
        if r["design"].startswith("TDCM"):
            ax.axhline(r["gwp_kg_per_MWh"], color=TDCM_DARK, lw=1.0, ls="-" if "cost" in r["design"] else "-.",
                       label=f"{r['design'].replace('TDCM', 'Terrestrial')}: {r['gwp_kg_per_MWh']:,.0f} kgCO$_2$e/MWh")
    lo_f, hi_f = 1000 * p["bc_ei_methane_flare_median"]["value"], base_ei
    ax.axvspan(lo_f, hi_f, color=NEUTRAL, alpha=0.25, lw=0, label=f"M1 natural-gas flare analog, {lo_f:g}\u2013{hi_f:g} g/kg fuel")
    esa, quarter = p["bc_ei_methane_esa"], p["bc_ei_methane"]
    for name, prop, x, ls in (("M2 ESA-funded study", esa["propellant_basis"], esa["value"], "--"),
                              ("M3 quarter-of-kerosene bound", quarter["high_propellant_basis"], quarter["high"], "-.")):
        ax.axvline(1000 * x, color=NEUTRAL, ls=ls, lw=0.9,
                   label=f"{name}: {1000 * prop:g} g/kg propellant = {1000 * x:.{2 if 1000 * x < 10 else 1}f} g/kg fuel")
    thr = next(r["value"] for r in load_table("LCA_thresholds") if "equals the terrestrial cost-optimal" in r["threshold"])
    ax.axvline(thr, **THRESHOLD, label=f"Break-even, cost-optimal design: {thr:.2f} g/kg fuel")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Methane-engine black-carbon emission index (g BC per kg fuel)")
    ax.set_ylabel("BC-inclusive screening climate impact\n(kgCO$_2$e per MWh IT)")
    ax.legend(fontsize=6, loc="center left", bbox_to_anchor=(1.01, 0.5), handlelength=2.4,
              labelspacing=0.6, title="Screening values, not measurements", title_fontsize=6)
    save(fig, "fig_climate_tipping")


def scarcity():
    """Figure 6: cost, GHG and water per MW of the cheapest feasible portfolio vs target / K_T.
    The minimum orbital share nu_min = max(0, 1 - 1/x) depends only on the x-axis, so it is given as a second
    x-axis scale instead of the three right-hand y-axes (and repeated dotted curve) of the earlier version."""
    plt, rows = setup(), load_table("Scarcity_sweep")
    if not rows:
        return
    names = list(dict.fromkeys(r["scenario"] for r in rows))
    blues = ["#A9C7DE", "#6FA3C8", ODCM_COLOR, "#1F4E79", "#0B2E4F"]
    lss = ["-", (0, (4, 1.5)), "-.", ":", (0, (6, 1, 1, 1, 1, 1))]
    style = {}
    for i, n in enumerate(names):
        if i == 0:
            style[n] = dict(color=TDCM_DARK, marker="o", ls="-")
        elif i == 1:
            style[n] = dict(color="#C0504D", marker="s", ls="--")
        else:
            style[n] = dict(color=blues[(i - 2) % len(blues)], marker="^DvPX"[(i - 2) % 5], ls=lss[(i - 2) % len(lss)])
    panels = (("portfolio_cost_musd_per_mw", "Cost ($M PV per MW of target)"),
              ("portfolio_ghg_t_per_mw", "Conv. GHG (tCO$_2$e per MW of target)"),
              ("portfolio_water_ml_per_mw", "Water (ML per MW of target)"))
    from matplotlib.ticker import FuncFormatter
    fig, axes = plt.subplots(1, 3, figsize=(FULL_W, 2.6), constrained_layout=True)
    marks = [1.0, 1.25, 1.5, 2.0]
    for k, (ax, (key, lab), ttl) in enumerate(zip(axes, panels, ("(a) Cost", "(b) Conventional GHG", "(c) Water"))):
        for n in names:
            pts = sorted((r["headroom_factor"], r[key]) for r in rows if r["scenario"] == n)
            ax.plot(*zip(*pts), ms=3, lw=1.0, mfc="white" if n == names[1] else None, label=n, **style[n])
        ax.axvline(1.0, **THRESHOLD)
        ax.set_xlabel("Target / terrestrial headroom $\\bar K_T$")
        ax.set_ylabel(lab)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}" if abs(v) >= 1000 else f"{v:g}"))
        ax.grid(True, ls="--", alpha=0.25)
        top = ax.secondary_xaxis("top")
        top.set_xticks(marks, [f"{max(0.0, 1 - 1 / m):.2f}".rstrip("0").rstrip(".") for m in marks])
        top.tick_params(labelsize=6)
        top.set_xlabel("Minimum orbital share $\\nu_{\\min}$", fontsize=6.5)
        panel(ax, ttl)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=4, fontsize=6.3, handlelength=3)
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
                        color="white" if c in DARK_FILLS else "#111111")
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
    PREVIEW = "--preview" in sys.argv
    generate_all()
    print(f"Figures written to {MANUSCRIPT_DIR} and {POSTER_DIR}" + (f"; previews in {PREVIEW_DIR}" if PREVIEW else ""))
