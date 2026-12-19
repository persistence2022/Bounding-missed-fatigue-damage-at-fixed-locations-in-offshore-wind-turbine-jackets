# Data and Code

## Bounding missed fatigue damage at fixed locations in offshore wind turbine jackets

This folder contains the inputs for Sections S1 to S16, the numerical values behind the supplementary figures and tables, and executable checks. Keep its subdirectories together. Extract the files to a writable disk before running a calculation. Choose new output directories. Each entry point leaves the input files in place.

[Data dictionary](Data_dictionary.md) · [File fingerprints](files.csv) · [Sources and uses](Evidence.csv)

## Choose a calculation

| Question | Starting point | Result |
| --- | --- | --- |
| Do the files match the distributed data? | Python file check | Byte counts and SHA-256 comparisons |
| Can the printed tables be recovered? | Stored scientific results | Twelve unrounded and twelve formatted CSV tables |
| Which result rows support the numerical statements? | Unrounded CSV inputs | 177 values from 102 result files with selectors, precision rules and input hashes |
| Do the proposed readings meet the annual target? | Angular profiles, allocation witnesses and bounds | Coverage, incompatible regions and tolerances |
| Can the section and shell results at J6 be reproduced from actions? | 33 paired sets of simultaneous interface and cut histories | Rainflow cycle checks, fixed-point sums, angular peaks and shell maxima |
| Do the tower directions persist under changes in weighting? | 475 paired signal blocks | Directional sums, peak positions and omission tests |
| Does local scaling change the leading brace? | Signed histories for both maps and the other 59 fixed ends | Grid tie, dynamic loss and continuous peak differences |
| How much damage can five fixed readings miss over the multiplier interval? | Arc costs and a fixed layout | Lower bounds for all admissible shares and upper bounds on loss |
| Can probability rounding explain different static winners? | Contrasts by state at equal shares in air | Exact leads and joint limits on both losses |
| Can the quantitative plots be regenerated? | Figure input tables and histories | Editable MATLAB figures, vector exports and display data |

## Environment

The numerical analyses use MATLAB. Both rainflow calculations require Signal Processing Toolbox. The optional process pool in the J6 calculation uses Parallel Computing Toolbox. Pass zero workers for a serial run. The figure scripts use Times New Roman. Open the three schematic sources in Microsoft PowerPoint.

The Python checks use NumPy and SciPy. Reading the MATLAB cost arrays requires h5py. Run Python with assertions enabled. The checks create fresh outputs and require no online service, database or external solver. Use the supplied input tables without editing their text encoding or row order.

## Check the tables and quantitative evidence

Change to this folder before running the following commands. The first command checks the files listed in the manifest. The second runs every Python check that starts from the distributed inputs.

```text
python -B run_checks.py --part files
python -B run_checks.py --out ../checked
```

The manifest covers the files in this folder apart from the manifest itself. The run records the manifest digest and the time spent in each check. A failed assertion stops the process. Only a completed run writes `completed.json`. Select `--part tables`, `--part evidence` or `--part design` to restrict the calculation. Omitting `--out` selects a new temporary directory.

* `tables` calls `rebuild_tables.py` and `verify_numbers.py`. The files named `Table_S` followed by the table number contain the unrounded data. The `Printed_S` files hold the displayed values. The second check exports the exact row selections, calculations and reporting rules to `quantities/quantities.csv`. A lower or upper bound is rounded outwards.
* `evidence` covers the constructed histories, missed sector, range counting, retention and exposure bounds, junction comparisons, measurement weightings, changes of grid and the annual cycle ledger. The two static tubular joint comparisons use the reported measurements and the individual model profiles. The same option calls `check_conditions.py` and `local_recount.py` to reconstruct state probabilities, check solver inputs, test geometry and reproduce the static grid tie.
* `design` constructs the inequalities for the selected readings, recomputes the admissible angular regions and tests physical setting errors. The program uses the angular arrays in `results/readings`, the 64-angle study tables and the intermediate bounds in `results/mapping/azimuth`. The output includes feasible scores, adverse allocations and the smallest margins. The direct input is a set of counted ranges and bounds. Running this check requires no optimization solver.

## Check the change of end and the five fixed readings

The [main entry point](../run_research.m) builds the point and corner costs from the coupled outputs. In MATLAB change to the parent of this folder and run the following command with a new directory.

```matlab
b = run_research("factors",fullfile(pwd,"..","factor_full"));
```

In a terminal change to this folder. The command below checks the additional calculations without repeating the other numerical checks.

```text
python -B run_checks.py --part files --factors ../../factor_full --out ../../checked_factors
```

* `check_local_bounds.py` reads the point and corner arrays in `integrals.mat`, checks the nominal profiles, then verifies the stored convex weights and the residuals for 786,432 static inequalities. It also bounds the dynamic alternative and checks the partition study using the HiGHS linear programming solver in SciPy when a direct comparison or an available mixture is insufficient.
* `check_arcs.py` reconstructs the static histories and sorts the counted ranges to evaluate the branch costs and the hinge. It checks the point and corner costs at 70 multipliers, the two strict continuous comparisons and the angular winner on the coarse grid. The grid test in `local_recount.py` also reconstructs the dynamic histories at the 64 angles on M31 and performs a separate count on all 4,224 scaled angle histories at a 0.3000% increase for the three curves.
* `check_conditions.py` checks all 56 sea input files and the 33 distinct wind parameter files. It writes five tables to `conditions`. Within each wind state the annual coefficient equals the state probability multiplied by 52,560 and the realization share. The script compares rounded and unrounded bin masses at equal shares. Geometric ratios refer to the listed host and the supplied member dimensions.

* `check_precision.py` compares all 23,930 inequalities with all 2,772 extreme probability vectors. It also recounts scaled histories at the new choice and checks both losses with a shared denominator. The program checks the six probability tables from the MATLAB calculation against the distributed results. The independent margins must agree within 1e-11 in dimensionless annual damage and the loss fractions within 1e-12.

The full `--factors` check requires a fresh calculation with all 33 records. The shorter `factor_smoke` task tests one record. The branch for local scaling uses the retained transfer histories and the prescribed dimensions of the numerical model. Interpret the intervals as deterministic bounds at the stated settings.

## Reconstruct the J6 end of M26

Set the MATLAB current folder to the directory containing this file. Run a single record first. The middle command checks the complete section grid. The last command adds all shell paths. Eight processes are optional. Use a fresh session or a pool with enough workers. Use distinct output folders for the three calls.

```matlab
a = recount_junction("record",0,fullfile(tempdir,"junction_one"));
b = recount_junction("beam",0,fullfile(tempdir,"junction_section"));
c = recount_junction("full",8,fullfile(pwd,"..","junction_all"));
```

The one-record calculation uses F01_R07, eight section azimuths, 17 shell positions and all ten local variants. The annual calculation uses all 33 aligned histories and 512 directions for each of two section maps. The full calculation also processes 4,207 paths for ten variants and three fatigue laws. It reconstructs stresses from retained signed actions and elastic influence coefficients. Each call recomputes the rainflow counts. The stored cycle tables and damage tables serve as comparison values. The comparison checks endpoint times to within 1 ns, verifies cycle weights exactly and tests relative damage differences below 0.0000001. The grid maximum is compared with the sampled lower endpoint of the continuous bound in Table S2.

The full run writes `section_annual.csv`, `section_peaks.csv`, `shell_annual.csv`, `shell_peaks.csv`, `record_checks.csv` and `summary.json`. The following independent check matches J6 and member 26 by physical address, sums archived record values at 64 common angles and checks 540 shell maxima. The accumulator is Python math.fsum.

```text
python -B check_recount.py ../junction_all --report ../junction_check.json
```

## Recompute AV-7 directions

```matlab
d = recount_tower("record",fullfile(tempdir,"tower_one"));
e = recount_tower("full",fullfile(pwd,"..","tower_all"));
```

The initial record is block 324. The full call checks the clocks and signal hashes, projects each pair onto 32 directions modulo 180 degrees and counts the positive rainflow ranges. It calculates the cubic and fifth-power sums in native signal units. It then reconstructs three weighting rules, one-second summary windows and 1,134 omission results. The outputs are `record_checks.csv`, `directions.csv` and `summary.json`. The change of normalization affects the direction of the peak. These scores describe the tower signals.

## Recreate the figures

```matlab
run_supplement(fullfile(pwd,"..","drawings"))
```

The call creates 46 quantitative figures. It compares the regenerated display tables against `display`. Integer entries must match. A finite noninteger may differ by at most eight floating-point spacings at the larger of its absolute value and one. The random stream for the drawings uses the Twister generator with seed 20261214. The statistical inputs are fixed result files. The drawings do not resample the records. For Figs. S1, S20 and S30 the editable sources are the PowerPoint files in the companion Figures folder. The coordinates and source series are in `figures/geometry`.

## Starting from complete solver channels

The coupled simulations used OpenFAST in single precision, TurbSim and ROSCO. The output streams store uncompressed doubles. The static shell influence matrices come from Abaqus/Standard. The calculations above use retained records, influence matrices, counted profiles or numerical witnesses. The [coupled input sets](../Simulation/README.md) and [field recovery programs](../Finite%20elements/README.md) give the procedures for starting from the wind fields and the elastic model results.

The extraction program reads the supplied OpenFAST streams at `../Analysis/inputs/response/aligned/F01_R07/base.outb` and the corresponding paths for the other records. Its first argument is the directory that contains `response`. Its second argument must be new or empty.

```text
python -B extract_actions.py ../Analysis/inputs ../../selected_actions --limit 1
python -B extract_actions.py ../Analysis/inputs ../../all_selected_actions
```

The extractor reads a binary stream with identifier 3, checks that all 484 channel names are distinct, verifies the 42 retained names and their units, removes 10,000 initial samples and checks exact numerical agreement after writing and rereading each MAT file. The input digest identifies each complete stream. MAT headers can include a creation time. Compare the loaded arrays when checking a fresh extraction.
