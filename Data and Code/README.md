# Bounding missed fatigue damage at fixed locations in offshore wind turbine jackets

## Where to begin

Keep this directory and all its subdirectories together. Use an extracted working copy in a short, writable path. Run the following command from this directory with Python. It uses only the standard library and requires `hashlib.file_digest`.

```text
python -B verify_package.py
```

The program reads [the file manifest](files.csv), checks the byte counts and SHA-256 digests, traces action files to complete response streams and reconstructs the annual fields from record damage and independently assigned weights. Location arrays in its output give joint number, member number and angle in degrees. The maximum permitted relative difference in annual damage is 1e-12. The lower and upper bounds determine the two minimum point counts.

| Question | Entry point or data |
| --- | --- |
| Which simulated records contribute to a year? | [State probabilities](Analysis/inputs/environment.csv), [physical runs](Analysis/inputs/jobs.csv) and [aligned weights](Supplement/results/studies/T_D/records.csv) |
| What are the annual fields at the same material points? | [Dynamic transfer](Supplement/results/studies/T_D/fixed.csv), [static transfer](Supplement/results/studies/T_I/fixed.csv) and [addresses](Supplement/results/studies/T_D/locations.csv) |
| How many direct counts are required? | [Aligned dynamic comparison](Supplement/results/studies/T_D/screen_cost.csv) and [range tests](Supplement/results/studies/T_D/audit.csv) |
| What proves the minimum number of readings? | [Attainable and excluded values](Supplement/results/readings/frontier/frontier.csv), [pairwise upper bounds](Supplement/results/readings/frontier/overlap.csv) and [fixed sites](Supplement/results/readings/frontier/sites.csv) |
| Which settings tolerate angular error? | [Settings](Supplement/results/readings/integer/sites.csv), [retained fractions](Supplement/results/readings/integer/retained.csv) and [radius brackets](Supplement/results/readings/integer/critical.csv) |
| How do the field and shell checks connect to the paper? | [S series index](Supplement/Evidence.csv) and [data dictionary](Supplement/Data_dictionary.md) |
| Can the chosen end change before the continuous peak moves? | [Static peak differences](Supplement/results/factors/continuous.csv), [grid choices](Supplement/results/factors/grid.csv) and [tie values](Supplement/results/factors/tie.csv) |
| Can rounded probabilities explain the two different choices? | [Worst margins](Supplement/results/factors/state_margins.csv), [loss intervals](Supplement/results/factors/state_loss.csv) and [joint loss pairs](Supplement/results/factors/state_vertices.csv) |
| Does one five-point layout cover the specified local factor change? | [Interval bounds](Supplement/results/factors/retention.csv) and [convex weights](Supplement/results/factors/mixtures.csv) |
| How are the main illustrations and tables rebuilt? | [Fig. 1](Main%20Figures/Workflow/README.md), [Fig. 2](Main%20Figures/Geometry/README.md) and [Figs. 3 to 9 and Tables 1 and 2](Main%20Figures/Results/README.md) |

## Starting inputs and dependencies

Run the standard library check above before creating any analysis outputs. It also checks the uniqueness of record and location keys, case-specific modal and time settings, the zero exposure assigned to numerical substitutions and the consistency of the coverage bounds with the retained settings. The separate angular calculation checks the underlying inequalities.

| Starting point | Reproduction route |
| --- | --- |
| Full wind fields, solver decks and paired settings | [Assemble a coupled case and compare complete time series](Simulation/README.md) |
| Extracted elastic fields for the junction and the two specimen sets | [Recover signed influence coefficients, surface paths and gauge comparisons](Finite%20elements/README.md) |
| Simulation, observation and published numerical inputs | [Sources, third-party terms and Python installation](Sources.md) |

Use `Raw` for unmodified wind and measurement files, `Simulation` and `Finite elements/Models` for solver inputs, and `Derived/Fields` for extracted mechanical fields. The full solver responses are under `Analysis/inputs/response`. The six short streams under `Analysis/inputs/preflight` and their shared wind field in `Raw/Example` are for the numerical examples only. Results calculated from the responses and fields are stored separately. The annual comparison can start from the response streams without a new turbine simulation. The junction recount can start from the supplied signed coefficients without a new finite element solution.

## Precision of the resampling frequencies

Run the following command with the standard Python library. It reads the 20,000 paired draws for each curve, maps the static winner to its joint and member, and reports the frequency of a strict lead by J6 on M36. The companion columns give bounds calculated from the integer counts of ordered outcomes at the greatest available enumeration depth for each resolution.

```text
python -B sampling_precision.py
```

The frequency and interval limits are percentages. The estimated Monte Carlo standard error in percentage points is `100 * sqrt(p * (1 - p) / n)`, where `p` is the proportion and `n` is the number of draws. It describes simulation noise in estimating a resampling probability. The signed difference compares a sampled frequency with the lower probability bound on the same grid. The continuous bounds apply to a different angular domain. The three laws share draw indices.

## Timing of blade indicators and stress reversals

[The endpoint calculation](endpoint_overlap.py) reconstructs the air damage at 185.625 degrees on J14 at the end of M58. It reads the 33 aligned and 11 oblique response files directly. The two sets with one realization per state use the same wind and wave seeds. The aligned R07 histories also occur in the full set. These calculations use NumPy.

```text
python -B endpoint_overlap.py
```

[The six annual comparisons](Derived/endpoint_overlap.csv) give the reference output. T combines three aligned histories per state. R and W each retain R07 and assign the entire state weight to it, at zero and 45 degrees wave heading respectively. Each row gives the number of histories and flagged histories, the dimensionless annual index, the fractions of annual damage with at least one flagged cycle endpoint and the mean of this fraction over circular shifts. The last column is the observed fraction minus that mean in percentage points. Each shift moves the indicator within the record and leaves the stress and rainflow pairs fixed. The rotation mask uses the saved intervals above 0.4 rad. The Mach mask uses the 27 output channels at a threshold of 0.3 and must match the saved intervals exactly.

The program enumerates all short binary masks through eight samples to check the circular calculation. It assumes the supplied uniform 0.01 s sampling, nonrepeated consecutive stress values at this location and open histories. The expected relative tolerance for annual damage is 1e-11. The absolute tolerances for fractions and percentage points are 1e-11 and 1e-9, respectively.

## Limiting settings on M36

Run the following command with the standard Python library to reproduce the [setting bounds](Derived/angular_limits.csv) in Eq. (23) and Section S10.1. Angles and error radii are in degrees. The target is 99.9% of the continuous peak for each admissible allocation of exposure.

```text
python -B angular_limits.py
```

The [first five scenarios](Supplement/results/readings/integer/necessary.csv) require five distinct points. A five-point layout therefore has just one centre on M36. The [interval intersections](Supplement/results/readings/integer/intersection.csv) count grid candidates in the closed intervals used for an initial lower bound. [Bounds on the two end segments](Supplement/results/readings/integer/endcaps.csv) exclude equality. Subtract the radius from the upper limit and add it to the lower limit. Count only settings strictly between them. At a radius of 0.625 degrees the closed count includes 357 degrees. That setting can reach the excluded upper endpoint of 357.625 degrees.

The strict candidates satisfy a necessary condition. The last two columns also use the [specified layouts](Supplement/results/readings/integer/sites.csv) and [verified lower bounds](Supplement/results/readings/integer/retained.csv). A layout qualifies on a given grid if every centre lies on the grid and the requested radius is at most the certified radius. Blank entries indicate that these layouts provide no matching construction. The minimum is reported only when the necessary and demonstrated counts coincide.

## Tower observations

The ten HDF5 files in `Raw/aventa_normal_operation_for_system_identification` reproduce the corresponding members of the normal operation archive without changes. The [file index](Supplement/inputs/observation/files.csv) lists their sizes and checksums. See the [data record](https://doi.org/10.5281/zenodo.8223010) and the [authors, licence and transformations](Supplement/inputs/observation/SOURCE.md). These files and the extracted signals carry the [Creative Commons Attribution licence](https://creativecommons.org/licenses/by/4.0/).

Use [the extraction program](rebuild_observations.py) with NumPy and h5py. Choose a new output directory outside the supplied package. Omitting `--out` performs the same comparisons without writing files.

```text
python -B rebuild_observations.py --out ../tower_blocks
```

The [group index](Supplement/inputs/observation/groups.csv) covers all 487 groups. Four lack the requested channel pair and eight contain fewer than 120,000 paired samples. Each of the other 475 groups yields one complete 600 s block at 200 Hz. The program compares the two clocks and preserves the recorded values of `L1_FBSG_01` and `L1_FBSG_02`. It checks the time intervals and compares each reconstructed block with the [block index](Supplement/inputs/observation/blocks.csv) and the corresponding file in `Supplement/inputs/observation/series`. The directions in this test refer to the recorded channel axes. The scores have no stress calibration.

The 56 response files in `Analysis/inputs/response` are simulation outputs. They comprise 33 aligned records, 11 oblique records and 12 numerical substitutions. Files in `Supplement/inputs/actions` are derived from the 33 aligned records. The annual comparison uses the simulated records. The measured blocks provide a separate check of directional selection.

## Calculation environment

The numerical entry point is [run_research.m](run_research.m). MATLAB on 64-bit Windows requires Signal Processing Toolbox, Optimization Toolbox and Statistics and Machine Learning Toolbox for the complete analysis. Parallel Computing Toolbox is optional for a parallel shell recount. The drawing programs use Windows, Times New Roman, PowerShell (pwsh) and desktop Microsoft PowerPoint. The Python routines for supplementary calculations and drawing geometry use NumPy. Action extraction and the independent stress calculations use SciPy. Reading the calculated MATLAB array file also requires h5py. Keep assertions enabled. No network service or user account is needed to read the data.

Start MATLAB in this directory. Use a clean search path. A new process can be started with the following command in a terminal.

```text
matlab -singleCompThread -batch "run_research('smoke')"
```

The smoke calculation runs analytic cases and six short trial histories. The short histories have 501 samples and carry no annual weight. MATLAB writes the analysis products to `Analysis/results` and intermediate arrays to `Analysis/working`. A writable local directory may be assigned to the environment variable `FJ_CACHE` before starting MATLAB. Use a separate cache and output tree for a change in inputs, parameters, source code or software. History keys depend on the response, model, grid, code, configuration and numerical environment. Repeating the same command in the same working copy allows validated intermediate results to be reused. Keep the supplied result tables separate from newly computed ones.

## Reconstruct the annual comparison

For a complete numerical run including the trials, use the following command in MATLAB.

```matlab
report = run_research("all")
```

For the main comparison alone, the shorter route below reads the 33 aligned records twice, once for each transfer model. It recreates the two aligned result directories under `Analysis/results/studies`.

```matlab
run_research("main","T_D")
run_research("main","T_I")
```

To include the paired heading test and the independent prescribed loads, continue with the commands below. The source check depends on all preceding studies. The amplitude and trace routines read operating intervals from `Analysis/inputs/operating`.

```matlab
run_research("main","R_D")
run_research("main","R_I")
run_research("main","W_D")
run_research("main","W_I")
run_research("analysis","diagnostics")
run_research("analysis","X")
run_research("analysis","sources")
run_research("analysis","amplitude")
run_research("analysis","traces")
```

The shorter name `run_research("main")` runs all six T, R and W studies. The `science` option runs the ordered research calculations without the preliminary tests. The `design` option starts the selection and allocation studies and requires previously computed physical and prescribed-load results. Use `all` for a new complete working directory. The drawing, timing and independent recount routines are separate. The `analysis` option passes its second argument to [the numerical dispatcher](Analysis/run_jacket.m). For example, `timing` and `space_time` measure new execution times on the current hardware. Keep single-threaded time comparisons separate from parallel work. Times depend on the hardware and cache state.

### Record keys and units

* T uses 11 wind and wave states with three aligned realizations each. R uses the R07 subset of T. W pairs those R07 seeds with a wave heading of 45°. N consists of twelve numerical substitutions. A substitution replaces only the specified record in its comparison. X uses six prescribed histories on the four-leg frame. R, W, N and X add no exposure to T.
* The job list records annual blocks for T. For R and W the analysis assigns the full probability of a state to its sole realization. Read the weights in each study directory. The year has 52,560 ten-minute blocks. Keep the address fixed through the weighted sum before taking a maximum. The reference allocation divides each state equally. The selection bounds vary those shares while preserving the state totals.
* D uses elastic member actions. I uses the six simultaneous actions at the tower interface. A stream in `Analysis/inputs/response` contains 484 response channels at 0.01 s intervals. Removing the first 10,000 samples retains the endpoints of 60,000 intervals. The 56 full records are OpenFAST simulation outputs. [The extraction map](Supplement/inputs/actions/channels.csv) gives the names, physical units, axes and order of 42 simultaneous channels retained at J6.
* Column names identify the local indices. For example, SubDyn slot 16 contains the second end of M26 at J6. This end occupies slice 1 of the six-cut array and the first row in `Analysis/inputs/structure/output_slots.csv`. In the fatigue tables a position identifies the section and the angle. A record slot in those tables indexes the weights.
* Forces and moments in the streams use N and N m. The shell maps use MN and MN m and return MPa. The first six columns after the key in each shell coefficient table refer to the interface. The following five blocks of six refer to M26, M23, M33, M36 and M3. The equilibrium calculation eliminates M6. The shell coefficients come from finite element solutions. The supplied signed influence matrices and physical histories are the starting inputs for the response calculations. Solver details are given in the [supplementary guide](Supplement/README.md).
* [Numerical settings](Analysis/parameters.json) include a 64-angle reference grid, four initial directions, a 16 mm reference thickness and the three fatigue curves in the order air, cathodic protection and free corrosion. The grouped bootstrap uses 20,000 draws with Twister seed 20261214. The seeds for prescribed loads are in [the four-leg settings](Analysis/inputs/innwind/options.json).
* The AV-7 observations are paired measurements in recorded units. All 475 non-overlapping blocks remain grouped by their source. See the [measurement attribution and transformations](Supplement/inputs/observation/SOURCE.md). The [operating samples](Analysis/inputs/operating/states.csv) and [excursions](Analysis/inputs/operating/excursions.csv) describe the simulation streams.

## Local stress concentration at J22 on M31

The following calculation reproduces Section S16, Figs. S48 and S49 and Table S12. It starts from the 33 aligned histories and the distributed design profiles. Keep the 60 section definitions, environmental inputs and load records together. The calculation uses the same three components and the same positive multiplier in both maps at J22 on M31. The other 59 ends retain their prescribed factors. It does not run a coupled simulation.

From this directory choose two unused output paths in MATLAB.

```matlab
a = run_research("factor_smoke",fullfile(pwd,"..","factor_one"));
b = run_research("factors",fullfile(pwd,"..","factor_full"));
```

The first call checks one record. The second calculates the equal-share grid and continuous comparisons and the bounds over all within-state shares. It creates twelve CSV files and a MATLAB array file named `integrals.mat`. The twelve tables are also supplied in [the results folder](Supplement/results/factors). The array file contains intermediate costs needed by the independent checks. The calculation combines the positive range scaling rule with 64 intervals for the common multiplier. Each interval uses 1,024 arcs, four upper rows per arc and three fatigue curves. In the probability calculation, the 11 tabulated state weights vary by at most 0.00005 each while retaining their sum. The calculations for Fig. S49 use equal realization shares in air. The interval bounds on the fixed layout use the tabulated probabilities and allow every within-state allocation. Use this branch separately from the general `all` calculation.

From the same directory in a terminal, compare the new arrays with a separate frame calculation and a stack count of the retained histories. The Python command also checks the fixed-point comparison, environment and geometry, underlying scores and tables. The output directory must be empty or new.

```text
python -B Supplement/run_checks.py --out ../checked --factors ../factor_full
```

The [supplementary guide](Supplement/README.md) gives shorter commands for individual checks. The annual grid loss uses the score at the static choice in the dynamic field. The five-point result under local scaling uses exact locations. The placement tolerance calculations use the original stress factors.

## Direct checks and data extraction

Run the following terminal commands from this directory, choosing new output directories. The first reconstructs the supplementary tables and tests the numerical evidence, including the angular design bounds. The second re-extracts the 33 synchronized action histories from the supplied streams. Compare the arrays and time coordinates because MAT file headers contain creation times.

```text
python -B Supplement/run_checks.py --out ../supplement_checks
python -B Supplement/extract_actions.py Analysis/inputs ../extracted_actions
```

The following requests are independent of the full MATLAB run. Assign the output to a variable to retain its temporary folder. For the junction, the options `record`, `beam` and `full` select a single history, the annual section calculation and the annual calculation including the shell. The second tower option is `full`. See the [recount instructions](Supplement/README.md) for the output columns and a separate numerical comparison.

```matlab
examples = run_research("examples")
local = run_research("junction","record")
tower = run_research("tower","record")
fullLocal = run_research("junction","full",0)
fullTower = run_research("tower","full")
run_research("reference_tests")
run_research("observed")
run_research("analysis","influence")
```

## Recreate the figures

The following command uses the supplied study tables, writes the quantitative figures and exports both main tables to a new directory. Empty fields in the reference data denote inapplicable comparisons. Each centre column in Table 2 is a space-separated list. Read these columns as strings. The plotting program checks the individual centres and the values read back after export.

```matlab
figures = run_research("figures",fullfile(pwd,"..","rebuilt_plots"))
```

Run the following commands in PowerShell on Windows for the five editable diagrams. The Python programs compute the coordinates. The drawing scripts create the shapes, labels, groups and connectors in PowerPoint. Choose fresh output folders.

```powershell
python -B "Main Figures/Workflow/figures/diagram.py"
pwsh -NoProfile -File "Main Figures/Workflow/figures/draw.ps1" -OutputDirectory "../workflow_drawing"
python -B "Main Figures/Geometry/figures/diagram.py"
pwsh -NoProfile -File "Main Figures/Geometry/figures/draw.ps1" -OutputDirectory "../geometry_drawing"
python -B "Supplementary Diagrams/diagram.py"
pwsh -NoProfile -File "Supplementary Diagrams/draw.ps1" -OutputDirectory "../supplementary_drawings"
```

The main and supplementary drawings are grouped in `Figures/Main_Manuscript` and `Figures/Supplementary_Information`. Each numbered directory contains the editable MATLAB or PowerPoint source and the corresponding PDF, EMF and SVG files. The separate methodology directory holds the same opening figure, its caption and its drawing inputs. The quantitative tables in `Main Figures/Results/display` and `Supplement/display` retain the plotted values. Percentages use unrounded denominators. Upper bounds on missed damage in Table 2 are rounded upwards for reporting.

### Graphical abstract

Use Microsoft PowerPoint for Windows, Times New Roman, Cambria Math, PowerShell (pwsh) and Python with the packages listed in `requirements.txt`. The following commands run from a working copy of `Data and Code`. Choose an unused output directory.

```powershell
python -B "Graphical Abstract/prepare.py"
python -B "Graphical Abstract/extract.py" ".." "Graphical Abstract"
pwsh -NoProfile -File "Graphical Abstract/build.ps1" -OutputDirectory "../abstract_drawing"
pwsh -NoProfile -File "Graphical Abstract/export_emf.ps1" -PresentationPath "../abstract_drawing/graphical_abstract_final.pptx" -EmfPath "../abstract_drawing/graphical_abstract_final.emf"
```

The first command combines the geometry, state probabilities, record damage and angular limits with the layouts in `Supplement/results/readings/integer`. The second reconstructs both annual damage profiles, the exact layout comparison and the geometry in `drawing_data.json`. The supplied projection comes from Fig. S30. The full package permits an additional cross-check against the editable model, the displayed equation and the manuscript and supplementary text. The data package alone includes the same projection and the native equation. Use an independent working copy so that any generated outputs remain separate from the distributed checksums.

Both polar traces give dynamic annual damage in air. The orange trace uses the brace end selected by the static model. Within a state the three records receive equal shares for this comparison. The layout calculation allows every within-state split. The drawing commands construct an editable slide with an embedded chart and a native equation, then export the vector PDF and EMF.

## Vector export

Each figure has its own directory. Edit text and data in the native source or the drawing program. The SVG export uses the curves, strokes and glyph paths stored in the vector PDF. Letter shapes in the SVG preserve their geometry across systems. Use the native drawing to edit a label as text.

With PyMuPDF and MuPDF, the following command exports each single-page PDF into the matching subdirectory of a separate output tree. This optional step is independent of the calculations. Choose a new output directory.

```text
python -B export_vectors.py "../Figures" "../exported_svg"
```
