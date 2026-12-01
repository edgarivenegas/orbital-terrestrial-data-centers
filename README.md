# Orbital vs. Terrestrial Data Centers: Optimization Models and Reproducibility Package

Code, inputs and results for *Orbital versus Terrestrial Data Center Infrastructure: A Multi-Objective Mixed-Integer Optimization and Life-Cycle Assessment Framework* (Edgar Venegas and Siqian Shen, University of Michigan).

![ODCM/TDCM cost ratio over launch price and non-compute spacecraft cost](figures/poster/fig_parity_map.png)

*Cost-parity map at 74 MW (paper Figure 5). Each cell is the orbital/terrestrial life-cycle cost ratio; every combination studied stays above parity (1.0). Parity needs 2.15 c_L + 1.15 c_nc ≤ $362/kg.*

## Layout

```
data/Parameter_Traceability_Workbook.xlsx   every input, with source and evidence status
data.py              input layer: reads the workbook, derives inputs, builds instances, reads/writes results
odcm.py              orbital MILP (suppliers -> integrators -> launch sites -> port orbits -> slots)
tdcm.py              terrestrial MILP (site selection and capacity)
multiobjective.py    payoff tables, Tchebycheff frontiers, hypervolume, mixed portfolios
sensitivity.py       bound tests, break-evens, parity map, terrestrial-baseline test, Monte Carlo
lca.py               life-cycle assessment and black-carbon screening
scarcity.py          constrained terrestrial expansion: headroom, cheapest feasible portfolios, scarcity premium
figures.py           every figure, drawn from results/results.xlsx
study.py             runs every phase in order and writes the summary sheets
results/results.xlsx every result (one sheet per table; written by the code)
figures/manuscript/  paper figures (PDF)
figures/poster/      poster figures (PNG)
requirements.txt     pinned package versions
CITATION.cff         citation metadata
LICENSE              MIT License
```

## Run

From the project folder:

```bash
pip install -r requirements.txt     # pinned package versions
pip list --outdated                 # optional: check for newer versions
python3 study.py                    # full study
```

`requirements.txt` pins the versions that produced the published results. Upgrading a package (scipy in particular, which bundles the HiGHS solver) can change solve times and, at the margin, which of several equally good solutions the solver returns, so reinstall the pinned versions to reproduce the results exactly.

Shortcuts that skip the solving:

```bash
python3 study.py --report           # rebuild the Summary and Cadence sheets and all figures from existing results
python3 figures.py                  # redraw the figures only
```

`python3 study.py` first validates the code: the multi-objective self-test checks the frontier engine on small problems with known Pareto sets, and an isolation check confirms that every scenario and Monte Carlo input changes only its intended parameters. It then runs the phases below in order. Every ODCM and TDCM solve also checks flow conservation, payload, reachability, activation and that its cost components sum to the objective, and the LCA asserts its climate-metric identities. Any failed check stops the run.

| Phase | Module | Sheets written to `results/results.xlsx` |
|---|---|---|
| 1. Cost by scale (both models at every capacity and module mass) | `study.py` | `Cost_by_scale` |
| 2. Scenarios S1–S13 | `study.py` | `Scenarios` |
| 3. Size sweep (random capacities vs. launch cadence) | `study.py` | `Size_sweep` |
| 4. Frontiers and mixed portfolios | `multiobjective.py` | `Portfolios`, `Frontiers` |
| 5. Bounds, break-evens, parity map, terrestrial-baseline test, Monte Carlo | `sensitivity.py` | `Bounds`, `Thresholds`, `Parity_map`, `Terrestrial_sensitivity`, `MC_samples`, `Uncertainty` |
| 6. Life-cycle assessment | `lca.py` | `LCA`, `LCA_cases`, `LCA_sensitivity`, `LCA_thresholds`, `LCA_bc_vehicles`, `LCA_bc_optimization` |
| 7. Terrestrial scarcity | `scarcity.py` | `Headroom`, `Scarcity_sweep` |
| Run record | `study.py` | `Run_info` |
| 8. Report | `study.py`, `figures.py` | `Summary`, `Cadence`, all figures |

`Summary` lists the key findings with their units and meaning.

## Terrestrial scarcity (S8–S13)

S8–S13 keep the S1 costs and change only where terrestrial capacity can be built: a 50% cap on a 5 GW target (S8), a water-stress threshold of 3 (S9), the same on the worse of the baseline and 2050 scores (S10), half the queue completion share (S11), regions with local data center restrictions excluded (S12, sheet `TDCM_Restrictions`), and S10–S12 together (S13). S9–S13 run at 1.25 times their own terrestrial headroom, so 20% of each target must go to orbit. An excluded region's queue share is not reassigned. `scarcity.py` reports the headroom, the cheapest feasible portfolio (ground up to the headroom, the rest in orbit), and the break-even value v* of a MW-year of computing that the ground cannot supply.

## Changes in 1.1.0

- **Eclipse sizing and orbital slots use the same orbit.** Batteries are sized for the longest eclipse at `eclipse_ref_alt_km` = 400 km (eclipse = η × orbital period, β = 0), giving σ = 49.77 t/MW. Slots below that altitude are inadmissible while eclipse storage is on (`data.slot_admissible`), so the batteries cover every slot a design can occupy. Every cost-optimal design in `Cost_by_scale` occupies the 400 km, 28.5° slot, so the deorbit burn starts from the orbit the batteries are sized for. `Cost_by_scale` reports the occupied slot altitude (`odcm_slot_alt_km`).
- **Dawn–dusk scenario (S6) is physically consistent.** Without eclipse storage only sun-synchronous slots (inclination ≥ `dawn_dusk_min_incl_deg` = 96°) are admissible, because any other orbit passes through Earth's shadow. They are reached from a hypothetical Starship pad at Vandenberg SLC-6 (L09; `ODCM_SiteVehicles`, Availability "Hypothetical (S6 only)"), which enters only when `polar_starship_pad` = 1 (S6 and the dawn–dusk bound). Before, S6 removed the batteries but kept the 28.5° slot.
- **Reuse launch cost.** The third-party fully reused Starship case is entered as $10M per flight (`launch_price_reuse_musd`; Jones et al. 2026, reported by Clark 2026). The source's $67/kg divides that cost by a 150 t fully reusable payload; on the model's 100 t design payload it is $100/kg (`launch_usd_per_kg_target`, derived).
- **Land area.** Meta Hyperion enters at its planned 2 GW IT capacity rather than the 2,262 MW of generation built to serve it (median 0.83 acre/MW).
- **Monte Carlo frontiers** use the same simplex grids as the pure-architecture frontiers (ODCM 3 steps, TDCM 4 steps).
- **Closed-form parity rule.** At fixed design the cost ratio is exactly linear in the Starship price per kg and the non-compute spacecraft cost per kg: R = 0.638 + 0.215·(c_L/$100/kg) + 0.115·(c_nc/$100/kg) at 74 MW. `study.py` fits it to the `Parity_map` sheet, asserts the fit is exact, and reports `ParityFloor`, `ParityPerHundredLaunch`, `ParityPerHundredNC`, `ParityLaunchWeight`, `ParityLaunchAtNCLow` and `ParityNCAtLaunchLow`. Use it to screen a launch and spacecraft price pair without the solver; any change in mass, module size, scale or orbit needs a new run.
- **Terrestrial-baseline test.** `sensitivity.terrestrial_baseline` re-solves the 74 MW TDCM with every region at the highest hub price and the highest state land price in the workbook, at twice that hub price, and with the cost-optimal region excluded (sheet `Terrestrial_sensitivity`; `TerrHubLandRatio`, `TerrTwiceHubLandRatio`, `TerrExclRatio` and `TerrExclRegion` in `Summary`). The ODCM design stays the same, so only the terrestrial cost moves.
- **Reporting.** `GHGreduction` and `WaterShare` both compare the cost-optimal designs; `GHGreductionBest`, `WaterShareBest`, `HVpureBase` and `HVmcMedian` are added to `Summary`.

## Launch cadence

Cadence is reported, not constrained. The headline is the 2030 analyst forecast of 2,750 Starship launches per year (scalar `starship_launches_2030_forecast`); today's authorized 145 and SpaceX's 2030 target of 8,000 bound it. Each level assumes every flight serves orbital data centers, so it is an upper bound.

## Reproducibility

- **Deterministic.** The Monte Carlo seed is 20260924 and the size-sweep seed is 42. All Monte Carlo draws are made before solving, so the number of cores changes only the run time.
- **Study settings.** The number of Monte Carlo samples, the size-sweep range and count, and the portfolio share step are on the workbook's `Scalars` sheet.
- **Solver.** HiGHS through `scipy.optimize.milp`, with these relative MIP gaps:

  | Solves | Gap | Time limit |
  |---|---|---|
  | Cost by scale, scenarios and terrestrial scarcity | 1e-6 (ODCM), 1e-7 (TDCM) | none |
  | Size sweep | 5e-3 | none |
  | Frontiers and portfolios | 1e-6 | 60 s |
  | Sensitivity and LCA | 1e-4 | 60 s |

- **Reference run.** Python 3.13.5, NumPy 2.5.3, SciPy 1.18.1 (HiGHS 1.12.0), openpyxl 3.1.5 and matplotlib 3.11.2 on an 18-core Apple M5 Pro with 48 GB under macOS 26.6.2. The full study took 85.7 s.
- **Parallelism.** The Monte Carlo uses every core. Frontier solves run on one worker unless `HYBRID_WORKERS` is set; `HYBRID_TIME_LIMIT_S` changes their time limit.
- **Alternative inputs.** `TRACEABILITY_WORKBOOK` points the code at a different workbook.
- **Run record.** `Run_info` records the machine, software versions, MIP gaps, and total and per-phase run times. `Cost_by_scale` records each solve's model size, gap, node count and timing.

Numbers in the code are limited to unit conversions, Aqueduct class definitions, solver settings, seeds and plot styling. Every research input lives in the workbook. This research was conducted under the guidance of Prof. Siqian Shen at the University of Michigan.
