# Orbital vs. Terrestrial Data Centers: Optimization Models and Reproducibility Package

Code, inputs and results for *Orbital vs. Terrestrial Data Center Infrastructure: A Multi-Objective Mixed-Integer Optimization and Life-Cycle Assessment* (Edgar Venegas and Siqian Shen, University of Michigan).

## Layout

```
data/Parameter_Traceability_Workbook.xlsx   every input, with source and evidence status
data.py              input layer: reads the workbook, derives inputs, builds instances, reads/writes results
odcm.py              orbital MILP (suppliers -> integrators -> launch sites -> port orbits -> slots)
tdcm.py              terrestrial MILP (site selection and capacity)
multiobjective.py    payoff tables, Tchebycheff frontiers, hypervolume, mixed portfolios
sensitivity.py       bound tests, break-evens, parity map, Monte Carlo
lca.py               life-cycle assessment and black-carbon screening
scarcity.py          constrained terrestrial expansion: headroom, cheapest feasible portfolios, scarcity premium
figures.py           every figure, drawn from results/results.xlsx
study.py             runs every phase in order and writes the summary sheets
results/results.xlsx every result (one sheet per table; written by the code)
figures/manuscript/  paper figures (PDF)
figures/poster/      poster figures (PNG)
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

`python study.py` first validates the code: the multi-objective self-test checks the frontier engine on small problems with known Pareto sets, and an isolation check confirms that every scenario and Monte Carlo input changes only its intended parameters. It then runs the phases below in order. Every ODCM and TDCM solve also checks flow conservation, payload, reachability, activation and that its cost components sum to the objective, and the LCA asserts its climate-metric identities. Any failed check stops the run.

| Phase | Module | Sheets written to `results/results.xlsx` |
|---|---|---|
| 1. Cost by scale (both models at every capacity and module mass) | `study.py` | `Cost_by_scale` |
| 2. Scenarios S1–S13 | `study.py` | `Scenarios` |
| 3. Size sweep (random capacities vs. launch cadence) | `study.py` | `Size_sweep` |
| 4. Frontiers and mixed portfolios | `multiobjective.py` | `Portfolios`, `Frontiers` |
| 5. Bounds, break-evens, parity map, Monte Carlo | `sensitivity.py` | `Bounds`, `Thresholds`, `Parity_map`, `MC_samples`, `Uncertainty` |
| 6. Life-cycle assessment | `lca.py` | `LCA`, `LCA_cases`, `LCA_sensitivity`, `LCA_thresholds`, `LCA_bc_vehicles`, `LCA_bc_optimization` |
| 7. Terrestrial scarcity | `scarcity.py` | `Headroom`, `Scarcity_sweep` |
| Run record | `study.py` | `Run_info` |
| 8. Report | `study.py`, `figures.py` | `Summary`, `Cadence`, all figures |

`Summary` lists the key findings with their units and meaning.

## Terrestrial scarcity (S8–S13)

S8–S13 keep the S1 costs and change only where terrestrial capacity can be built: a 50% cap on a 5 GW target (S8), a water-stress threshold of 3 (S9), the same on the worse of the baseline and 2050 scores (S10), half the queue completion share (S11), regions with local data center restrictions excluded (S12, sheet `TDCM_Restrictions`), and S10–S12 together (S13). S9–S13 run at 1.25 times their own terrestrial headroom, so 20% of each target must go to orbit. An excluded region's queue share is not reassigned. `scarcity.py` reports the headroom, the cheapest feasible portfolio (ground up to the headroom, the rest in orbit), and the break-even value v* of a MW-year of computing that the ground cannot supply.

## Launch cadence

Cadence is reported, not constrained. The headline is the 2030 analyst forecast of 2,750 Starship launches per year (scalar `starship_launches_2030_forecast`); today's authorized 145 and SpaceX's 2030 target of 8,000 bound it. Each level assumes every flight serves orbital data centers, so it is an upper bound.

## Reproducibility

- **Deterministic.** The Monte Carlo seed is 20260924 and the size-sweep seed is 42. All Monte Carlo draws are made before solving, so the number of cores changes only the run time.
- **Study settings.** The number of Monte Carlo samples, the size-sweep range and count, and the portfolio share step are on the workbook's `Scalars` sheet.
- **Solver.** HiGHS through `scipy.optimize.milp`, with these relative MIP gaps:

  | Solves | Gap | Time limit |
  |---|---|---|
  | Cost by scale and scenarios | 1e-6 (ODCM), 1e-7 (TDCM) | none |
  | Size sweep | 5e-3 | none |
  | Frontiers and portfolios | 1e-6 | 60 s |
  | Sensitivity and LCA | 1e-4 | 60 s |

- **Parallelism.** The Monte Carlo uses every core. Frontier solves run on one worker unless `HYBRID_WORKERS` is set; `HYBRID_TIME_LIMIT_S` changes their time limit.
- **Alternative inputs.** `TRACEABILITY_WORKBOOK` points the code at a different workbook.
- **Run record.** `Run_info` records the machine, software versions, MIP gaps, and total and per-phase run times. `Cost_by_scale` records each solve's model size, gap, node count and timing.

Numbers in the code are limited to unit conversions, Aqueduct class definitions, solver settings, seeds and plot styling. Every research input lives in the workbook. This research was conducted under the guidance of Prof. Siqian Shen at the University of Michigan.
