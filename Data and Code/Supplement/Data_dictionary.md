# Data dictionary

## Record keys and interpretation

[Source index](Evidence.csv) links the S series of sections and objects to the data in this folder. Its page numbers count the title page of the Supplementary Information as page 1. Links within the manuscript use the S numbers. Use UTF-8 to read the CSV tables and preserve the supplied row order. Indices start at one unless the table specifies an angle, time offset or zero-based grid index.

| Key or path | Meaning |
| --- | --- |
| `inputs/environment.csv` | Significant wave height in m, peak period in s, hub and reference wind speeds in m/s and joint state probability |
| `inputs/jobs.csv` | Physical run, wind and wave seeds, wave heading in degrees, retained modes, member divisions, integration step, simulation duration and reporting interval in seconds |
| `series` and `record` | The two fields together identify a history. The state and seed pair are encoded in each record ID. A slot is local to its table. |
| T | Three aligned realizations in each of eleven joint states. Within a state each receives one third of its probability in the reference year. |
| R and W | R uses R07 from T. W changes the wave heading to +45° for the same seed pairs. Each year assigns the state probability to its own record. |
| N | Twelve matched changes of numerical settings in three states. Each replaces an R07 record in a paired calculation. |
| X | Nonproportional static loads on the separate four-leg frame of Section S13.1. The dimensional data and load parameters are under `inputs/innwind`. |
| I and D | Static transfer of six interface actions and direct elastic member actions. The local calculation also compares two alternative ways of enforcing equilibrium. |
| `position` | An address within one specified frame or array. For the aligned 64-angle frame, use `results/studies/T_D/locations.csv` or its I counterpart to obtain the section, joint, member, side and angle. |
| `parameters.json` | Grid, thresholds, fatigue parameters, angular search tolerance and sampling configuration. The 20,000 resamples use the seed in this file. |

There are 56 histories in the solver inventory. The 11 histories of R recur in T. The 11 paired W histories and the 12 numerical variants support matched comparisons. Only T supplies the 33 reference histories. The probability of a state multiplies 52,560 ten-minute intervals. A realization share divides the state total. The maximum is taken after summing at one physical position. Annual damage is a dimensionless sum for this operating mixture.

## Simultaneous loads and section stresses

The reference turbine and jacket are identified in [S1] and [S2] of the Supplementary Information. See also the [three-leg reference model](https://github.com/mmrocze2/IEA-15-240-RWT/tree/da77a393569b6c5ddf7aa424e5b0a92d37eba833) and the [model study](https://doi.org/10.5194/wes-8-807-2023).

* `inputs/actions/index.csv` gives the record order, realization shares in annual blocks and hashes for the full channels and distributed arrays. The 33 MAT files preserve samples from 100 through 700 s inclusive at 0.01 s. Each contains 60,001 time values, a six-column global interface array and a cut array of size 60,001 by 6 by 6.
* `inputs/actions/channels.csv` maps each extracted channel to its one-based position among the 484 outputs excluding time. Columns within a cut are the three local forces in N followed by three local moments in N m. The final array index selects M26, M23, M33, M36, M3 and M6 in that order. Their output slots are 16, 15, 17, 18, 61 and 62. Slot 16 is the second end of M26 at J6.
* `inputs/structure` supplies the global coordinates, member sections, support stiffnesses and transformations. The numerical section map in `results/synchronous/section_matrix.csv` is checked against the recovered transformation. The force and bending terms in Eq. (S1) give MPa. The correction for wall thickness enters once.
* `results/synchronous/T/cycles` contains weights, ranges and means in MPa, endpoint times in seconds and the three weighted damage increments for every counted pair. Path 1 is I and path 2 is D. The eight points start at 0° with 45° increments. The individual record and annual tables use the same point order.
* `results/section` contains the 512-angle calculation. On the eight-angle grid P4 is 135°. The file `section_peaks.csv` compares P4 with the best sampled angle. The continuous peak is enclosed by the lower and upper values in `results/angles/T/M26.csv`. The last column of Table S2 gives the upper bound on the deficit relative to the continuous peak.

The range law index in these section and shell files is 1 for air, 2 for cathodic protection and 3 for free corrosion. The cubic intercepts on the base-ten logarithmic scale are 12.48, 12.18 and 12.03. Air and cathodic protection also use the fifth-power term with intercept 16.13. Apply the smaller cost at each positive range for these two laws. The free-corrosion calculation uses only the cubic term. Completed and residual half cycles carry weights of one and one half under the open-history rule of [S9]. Count each record separately.

## Angular decisions

* The full 64-angle study tables use five measures in order, the cubic and fifth-power sums followed by air, cathodic protection and free corrosion. Select these columns by name. `results/studies` stores location, weight and score tables. `results/angles` and `results/mapping` distinguish a grid decision from bounds over the circle. A selected maximum under one field can be scored under another.
* `results/theory` holds the histories and interval witnesses for Section S3. `results/space` contains the comparisons based on the static influence vectors. `timing` and `timing_repeat` under `results` are two series of recorded execution times in seconds. Table S4 uses matched runs.
* `results/mechanism`, `projection` and `stability` hold changes of components, residual directions, amplitudes and within-state shares. Tables S6 to S8 give different comparisons. The switch of an angle and the switch of a complete end have different admissible sets.
* `results/resampling` gives integer masses for ordered within-state resamples. Three draws in each of eleven states give 3 to the power 33 ordered outcomes. The upper and lower bounds in Table S9 count unresolved outcomes on opposite sides and use units per million. A finite Monte Carlo frequency estimates a different quantity from the width of an integer bound.
* `results/readings/profiles` uses the map and section in each folder name. Sections 18, 52 and 46 correspond to J6 on M36, J22 on M31 and J14 on M58. Each record has 1,024 equally spaced directions. The cost, lower and upper values, then the two endpoints of the lower and upper bounds on each half arc are stored in triples by law. The finer I52 and I18 arrays under `focus` and `tolprofile` use 4,096 and 8,192 directions. To recover annual coefficients multiply each realization by its full state total and then apply the shares.
* `design_1024` records feasible lists and conflicts. `frontier` holds fixed designs, dual weights and adverse allocations. `integer` contains the setting errors, necessary regions, clipped arc checks and retained fractions. A basis point represents 0.01 percentage point. The 99.9% target refers to the annual maximum over 60 ends with fixed state totals. Section S10.2 treats the different denominators for individual states and records.

## Shell paths and test data

For each of the three attachment orders, take the same location throughout the year. Use `results/local/locations.csv` to distinguish the station, wall, receiving tube and path. Coordinates and clearance values in that file use metres apart from fields marked in mm. The local thickness and nominal mesh size are in mm. Rows in `inputs/shell/clearance` and `inputs/shell/refinement` align by their matching keys. The stress maps act on loads in MN and MN m and return MPa. Local bending is already present in the shell response.

In `results/local/variants.csv`, variants 1 through 8 alternate I and D at mesh sizes of 12, 9, 6.75 and 5.0625 mm. The direct cases close equilibrium at M6. The last two use M3 or share the imbalance equally. Each `readouts` table holds one row per path and variant for a single realization. In `fixed.csv` the field suffix identifies the variant. The peak table orders constructions A, B and C as 1 through 3. Guard 1 includes the open paths and guard 2 enforces the wall criterion. Side 1 includes both sides, 2 the brace and 3 the receiving tube.

The two static tubular test comparisons use [S45] and [S46]. The input tables under `inputs/reference_tests` preserve the gauge addresses, observations and computed responses. The bending comparison averages the paired branches within each specimen before comparing specimens. The fitted common gain in Eq. (S51) tests the effect of rescaling a profile. It does not transfer an experimental load to the jacket.

## Tower measurements

The [AV-7 source and attribution](inputs/observation/SOURCE.md) correspond to [S47]. The pair L1_FBSG_01 and L1_FBSG_02 comes from the normal-operation archive. The file `inputs/observation/source.json` records its hashes. The file, group, candidate and block tables retain the inclusion decisions, offsets, discarded tails and times. The 475 files in `series` are little-endian single-precision triples in sample order. Each triple holds the acquisition clock in seconds and the two readings. Each block contains 120,000 paired samples at 200 Hz and excludes the right endpoint. The measured clocks are checked before analysis.

`results/observation/directions.csv` gives the unscaled cubic and fifth-power sums for 32 distinct axes in each record. The 64 directions include opposite pairs. An angular step is 5.625°. The three rules average raw record sums, record sums divided by their individual maxima, and the ten separate file means. The four deletion units are record, date, file and chronological group. All records belong to one turbine. The signal scores retain their native units raised to the indicated power.

## Local stress factors

The folder `results/factors` connects Section S16 with the input checks in Section S1. A multiplier of one uses the three prescribed factors. A multiplier of 1.003 represents a common increase of 0.3000% at J22 on M31 for both maps. A record is a paired realization within a wind state. Multiplier values, angles, interval endpoints, interpolation corners and mixtures are repeated evaluations of the same records.

| File | Units and interpretation |
| --- | --- |
| `state_inputs.csv` | Hub and reference wind speeds in m/s, wave heights in m and peak periods in s. Columns marked 2013 refer to modes evaluated from the published conditional distributions. Input columns are the actual solver settings. Bin masses refer to hub speeds within one metre per second of the bin centre. |
| `weights.csv` | Probability mass within the operating range, fixed grid indices, dimensionless peak damage and percentage of dynamic damage missed using either the tabulated weights or the unrounded conditional weights. |
| `section_screen.csv` | Brace and host diameters and wall thicknesses in m, ratios d/D, t/T and D/(2T), angle in degrees and the axial, in-plane and out-of-plane stress factors. The flag records which geometric ranges are exceeded if the host is the chord. |
| `damage_screen.csv` | Peak among the flagged ends relative to the global peak. The percentage with equal shares uses 64 angles. Grid and arc caps are upper bounds over all shares. Residuals are dimensionless damage differences from the feasible comparison. |
| `witness_check.csv` | Reconstructed maxima of the assignment bounds for the six comparison scenarios. The first five exclude four readings at the 99.9% target. |
| `grid.csv` and `tie.csv` | Annual air damage with equal shares. One-based positions refer to `results/studies/T_I/locations.csv` and the matching dynamic addresses. The difference is static M31 minus M36. The two losses at the tie evaluate the dynamic field at the competing static choices. |
| `continuous.csv` | Lower and upper scores for the continuous static peak on each of M31 and M36. The signed lower gap subtracts the upper score on M36 from the lower score on M31. The upper gap interchanges bound types. Angles in degrees locate sampled lower bounds. The last columns compare the dynamic ends. |
| `retention.csv` | Each row represents a multiplier interval and one fatigue curve. The static guarantee divides the comparison ratio by the squared ratio of interval endpoints and subtracts the numerical allowance. The final lower bound is the smallest of the static, dynamic and unchanged-end bounds. |
| `mixtures.csv` | Linear-program rows by multiplier interval, law, one-based arc and corner. The last four columns are convex weights on the M36 reading and the three M31 readings in order of increasing angle. These are proof weights, distinct from realization shares. |
| `subdivision.csv` | Number and percentage width of multiplier intervals, guaranteed fraction, loss in basis points and governing law. One basis point equals 0.01 percentage point. |

Table S12 scales the grid difference and both continuous bounds by 1,000. Positive values favour M31. Fig. S48 uses `display/Figure_S48/a.csv` through `f.csv`. The lower bound on coverage applies at the exact five angles. Tests of position error use the original factors.

## Precision of the state probabilities

The last six tables in `results/factors` use the air curve and equal shares. Changes to state probabilities sum to zero and have an absolute value no greater than 0.00005 per state. The 11 columns in increasing order of hub wind speed correspond to 4 to 24 m/s in steps of 2 m/s.

| File | Content |
| --- | --- |
| `state_margins.csv` | Each group contains row contrasts in annual damage. Row numbers start at one. The nominal contrast and penalty slope refer to the least favourable row at the stated radius. The last column is the minimum nominal contrast divided by its own slope across all rows, before imposing nonnegative probabilities. Strict leads follow below this radius. |
| `state_contrasts.csv` | Annual contrast with one state supplying all blocks. The columns compare the chosen grid point on M31 at a 0.2750% increase with M36, then a sampled point on M36 with the limiting M31 arc at 0.3000%. |
| `state_radius.csv` | Minimum contrast for groups 5, 6, 4 and 7, respectively, over 41 probability radii including the two endpoints. |
| `state_damage.csv` | Scores in the dynamic field at the original static grid choice, at the new choice after the 0.3000% increase and at the unchanged dynamic peak. Each row assigns all 52,560 blocks to one state. |
| `state_vertices.csv` | Eleven probabilities, the two missed fractions and their paired reduction at each of 2,772 vertices. Each row uses the same probabilities in both comparisons. |
| `state_loss.csv` | Nominal fraction and extreme fractions for the original loss, the loss after the increase and the paired reduction, in that order. Multiply fractions by 100 to obtain percentages or a reduction in percentage points. |

The nine rows in `state_margins.csv` use the following comparisons. The two sampled angles on M36 are 354.375 degrees on the grid and 356.484375 degrees for the continuous test. The two on M31 are 315 and 316.40625 degrees, respectively.

1. Static grid point on M36 against the arc bounds of the 58 other ends apart from M31.
2. The same point against the other 63 angles on M36.
3. Dynamic grid point on M58 at 185.625 degrees against every grid rival, using the fifth power of 1.004 on M31.
4. Static grid point on M36 against the 64 M31 readings at a 0.25625% increase.
5. Static grid point on M31 against the grid point on M36 at a 0.2750% increase on M31.
6. Sampled static point on M36 against every M31 corner at a 0.3000% increase.
7. Sampled static point on M31 at a 0.3200% increase against every M36 corner.
8. Sampled static point on M36 against the same 58 ends as in group 1.
9. Static grid point on M31 against the 63 other grid readings on that end over 69 intervals, using the scaled bounds of Eq. (S62).

Fig. S49 uses `display/Figure_S49`. The data in `a.csv` to `d.csv` supply the four panels. In `weights.csv` the two loss percentages locate the markers for the tabulated probabilities (rule 1) and the unrounded bin masses (rule 2).

## Reading the displayed material

`display` contains the 272 data tables behind the MATLAB figures and twelve unrounded publication tables. The three PowerPoint drawings use the coordinate files in `figures/geometry`. The mathematical expressions and data tables are editable in the main Supplementary Information document. The file `display/table_cells.json` gives the corresponding text, rows, headers and table notes. Table S5 groups the 99% designs by end. Its unrounded data retain all 52 entries across targets. The input fields for Table S9 are integer counts. Its displayed rates use directed rounding to preserve enclosure.
