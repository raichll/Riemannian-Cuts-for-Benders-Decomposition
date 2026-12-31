# Riemannian Cuts for Benders Decomposition

Code, inputs and results for the five computational comparisons in Section 5.
There are 157 instances and six methods per instance, for 942 recorded runs.
The method identifiers are C, CW, MW, MIS, Lp (Euclidean deepest cuts) and
RC (Riemannian cuts).

| Benchmark | Instances | Runs | Source |
| --- | ---: | ---: | --- |
| NetExp | 30 | 180 | Network expansion instances used by Seo et al. (2022) |
| FLACP | 12 | 72 | OR-Library, large instances; original directory name: FLCAP |
| NDR | 45 | 270 | R benchmark set, Crainic et al. (2001) |
| p-median | 40 | 240 | OR-Library |
| MIPLIB | 30 | 180 | Selected MIPLIB instances |
| Total | 157 | 942 | |

## Inspect the results

- [Results/summary.csv](Results/summary.csv) contains the 30 class-by-method rows of Tables 2 to 6, before display rounding.
- [Results/instances.csv](Results/instances.csv) links each run to its archived solver output in `Results/solutions/`. For Figure 6, count the solved rows with `seconds <= t` for each method and class, then divide by the full class size.
- [Data/index.csv](Data/index.csv) identifies each original input and its source URL where recorded. Prepared models are supplied for NetExp, p-median and MIPLIB.
- [Code/Settings/runs.json](Code/Settings/runs.json) identifies the build profile, arguments, generation/ranking metric, stopping policy and environment overrides for each run. The original `project` field now selects a profile within a single project. Paths beginning with `@` are relative to this repository. `$OUT` denotes a new output directory.

Run the following from the repository root with Python 3.12. No solver or external Python packages are needed to check the archived results.

```text
python Code/verify.py
python Code/run.py list NetExp
```

The verifier checks coverage, input and source links, archived statuses, objectives, bounds, gaps, times and the summary arithmetic. It does not re-solve models or independently prove feasibility. The recorded solved totals are C 89, CW 94, MW 95, MIS 68, Lp 96 and RC 112.

## Run a selected experiment

The tested environment is Windows x64, the .NET 10 SDK, Python 3.12 and a licensed IBM ILOG CPLEX 22.1.1 installation. No IBM binaries or license files are included. Set `CPLEX_BIN` to the directory containing `ILOG.CPLEX.dll`, `ILOG.Concert.dll` and `cplex2211.dll`. For example, in PowerShell:

```powershell
$env:CPLEX_BIN = Join-Path $env:CPLEX_STUDIO_DIR2211 'cplex\bin\x64_win64'
python Code/run.py build
python Code/run.py smoke NDR r01.1.dow RC
python Code/run.py run NetExp nexp.100.20.2.1 RC
```

The build step is optional. Each invocation of `smoke` or `run` builds the selected profile and executes one job. The short startup check uses a 3- or 10-second solver limit, depending on the profile; finding no incumbent in that interval is possible. The last command is a full run with a 3,600-second limit. All generated files go under `work/`, separate from the archived results. Runtimes and search trajectories may differ across machines.

## Source guide

All runs use [one C# project](Code/RiemannianCuts.csproj). Use `Code/run.py` as the common entry point. The launcher selects a recorded profile and builds in a separate directory for each profile. There is no need to select compiler symbols by hand.

| Source | Role |
| --- | --- |
| [Main.cs](Code/Main.cs) | Benders search, shared state, callbacks and terminal validation |
| [Benders.cs](Code/Benders.cs) | Master model, instance representation and subproblem logic |
| [ClassicalCuts.cs](Code/ClassicalCuts.cs) | Baseline separation and conversion to master inequalities |
| [DeepestCuts.cs](Code/DeepestCuts.cs) | Euclidean projection models |
| [RiemannianCuts.cs](Code/RiemannianCuts.cs) | History-dependent metric, cut normalization and projection |
| [Separation.cs](Code/Separation.cs) | Shared candidate generation and ranking loop |
| [Parameters.cs](Code/Parameters.cs), [Settings/](Code/Settings/) | Parameter profiles, runtime options and recorded job settings |
| [Instances/](Code/Instances/), [Support/](Code/Support/) | Instance adapters, method parameters, diagnostics and utilities |

The 14 profiles retain differences in the recorded implementations without duplicating the solver. For example, `COMPACT_DIAGONAL` selects diagonal storage, `CHECK_EVERY_INTEGER` selects a candidate-check policy, and `MIPLIB_MIS` retains the certificate repair for the eight applicable runs. These are not additional experiments or new tuning parameters. Some shared routines retain their original internal class names.

The original local path in the prepared models' unused `original_model` metadata field was cleared. For MIPLIB instance `gsvm2rl3`, Lp and RC use the supplied `variant2` reference point; the other methods use the default one. Both belong to the reported comparison.

## Reporting conventions

The paper uses one thread, a 3,600-second limit and a target gap of 0.1%. The archived method-specific parameters are retained, including differences in the maximum number of cuts returned. There is one run per instance and method.

- `terminal_gap_pct` is the recorded terminal gap in percent; `Gap` in a solver JSON is a ratio. `paper_reported_gap_pct` is 0.1 for solved runs and otherwise uses the recorded gap. The archived solved flag is preserved rather than recomputed from rounded values.
- There are 554 solved runs and 388 time-limit runs. Seven of the latter have no validated incumbent. Their gap and objective fields in the CSV are blank. Only defined gaps enter gap means.
- Time and cut means include all runs. `cuts` counts recorded submissions, not distinct or accepted cuts. Use the unrounded means for computations. For example, the p-median MW cut mean is 2506.975, displayed as 2506.97 in the paper.

## Attribution

The Euclidean deepest-cut baseline follows Hosseini and Turner, *Deepest Cuts for Benders Decomposition*. The shared implementation includes third-party source material. The original copyright notice in [Tools.cs](Code/Shared/Tools.cs) is retained. No license for third-party software or benchmark data is granted by this package.
