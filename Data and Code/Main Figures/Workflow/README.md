# Reproducing the introductory examples and Figure 1

Open this directory in a working copy. Its relative paths are part of the example. The MATLAB function reads the supplied data without changing any file. The two drawing commands regenerate the geometry and place the new PowerPoint, PDF and EMF files in a separate directory. None of these steps calls the turbine or shell solver.

## Check the scientific examples

Run the following command from this directory on a computer with MATLAB and Signal Processing Toolbox. All operations are deterministic.

~~~text
matlab -batch "report = check_introduction(); disp(jsonencode(report))"
~~~

The function returns seven groups of results. It stops on a failed comparison. Counts, discrete indices and the constructed binary fractions are checked exactly. Values read from decimal tables are compared at the tolerances specified next to each check. Threshold decisions use the unrounded bounds.

* **Order.** The two dimensionless histories in `results/theory/order` each have 17 samples. The axial term plus or minus the bending term gives the histories at opposite ends of a diameter. The function recomputes the component range counts and all pair products at nonnegative lags. A negative lag transposes the product matrix. The cubic range sums at the two ends are 189 and 153 in the first case and 153 and 189 in the second. The comparison uses the original samples, designated by a hold of one.
* **Mixture.** The sequence 0, 2, 0 gives two half cycles. Each full cycle of range 2 contributes 32 when the squared knee range is 4. Averaging the two illustrative counts gives 1.25 full cycle equivalents and a score of 40 per record.
* **Exposure.** The paired rows labelled `T_D` and `T_I` in `results/checks/source/formal/identity.csv` use identical load records. Their 33 reference weights per field represent 52,560 ten-minute blocks in a 365-day operating year. Weights are shared equally within each state for the bars in panel (c). The placement calculation in panel (d) permits all nonnegative shares that sum to one within each state.
* **Grid.** The position column is a one-based index into `results/studies/T_D/locations.csv` for both fields. It covers 60 brace ends with 64 equally spaced angles per end. The static choice is position 1152 on M36 and the dynamic choice is 2914 on M58. The reported percentage is 100 times one minus dynamic damage at the static choice divided by dynamic damage at the dynamic choice. Both values come from the air column of the same dynamic table. The result is 74.0623%. The program also maximizes dynamic damage separately over all 64 positions on the selected end. The unique maximizer on M36 is position 1152. The entire loss in this comparison arises from the choice of end. This comparison also checks the three plotted sites, the screening audit tables and the tower profile.
* **Budget.** The layout sizes 3 and 5 apply to exact angular settings and continuous peak references. The program reads the saved bounds in `results/readings/frontier`. It recombines the per-law guarantees for each proposed layout and checks every pair in the specified incompatible sets of scenarios. A point cannot meet the target for both members of any such pair. Three incompatible scenarios at 0.99 and five at 0.999 establish the lower bounds on list size. The supplied configurations attain these sizes. The returned matrix gives the stored upper bound with one fewer point and the lower bound for the proposed layout. The program checks the implications of the saved angular bounds. It does not rerun the interval subdivisions.
* **Angular settings.** The seven scenarios in `results/readings/integer/necessary.csv` bound the acceptable locations from outside at 99.9% retention. The first five intervals require distinct readings. Only one of those five can lie on M36. Its centre must satisfy three intervals after reducing each side by the allowed one-degree error. Their intersection runs from 356.555 to 356.625 degrees. It contains no whole degree and just one tenth-degree setting, 356.6 degrees. The program compares the admissible integer and tenth-degree layouts with the saved lower bounds for all three curves. The minima are six and five readings respectively. The numbers refer to computed locations and bounded, independently variable errors.
* **Controls.** The function reconstructs the centred dynamic and reflected signals over the plotted time window and checks the recorded local root mean square errors. In the air calculation on the reference grid, the matched reflection changes the governing position from 2914 to 3319. The load exchange check verifies the record and pair coverage, the balance residual and the best common retention of 92.1508% for the M33 and M36 exchange on the third attachment sequence with the wall constraint in air. This local result and the global layout thresholds refer to different domains.

## Rebuild the editable diagram

Use Python, python-pptx, lxml, PowerShell (pwsh), Microsoft PowerPoint for Windows and Times New Roman. The parent data directory lists the Python dependencies. Run these commands from a working copy of the directory containing this guide.

~~~powershell
python -B figures/diagram.py
pwsh -NoProfile -File figures/draw.ps1 -OutputDirectory "./reconstructed"
~~~

The first command computes `figures/drawing.json` from the tables and coordinates. It checks paired record identities, angular indices, sample intervals, reference damage, matched rankings, count totals and the bounds on the number of locations. The second uses this dataset to create a single slide with native text, lines, freeform paths and groups. PowerPoint sets the arrowheads and exports the final slide to PDF and EMF. The EMF frame uses the slide dimensions in hundredths of a millimetre. The editable primitives retain their original coordinates.

The two traces use every time sample from the plotted interval. Member axes, rigid links, supports and the six cuts use the vector coordinates in `figures/geometry/members.json` from Fig. 2. The turbine drawing uses the model geometry and the projection of Fig. S30. `counts.csv` and `damage_ratios.csv` retain the plotted data from Figs. 6(a) and 5(f). The angular bisection and residual vectors illustrate operations. The end views use the actual angles in the five-point layout.

## Reading the data

All tabular results here are derived quantities except for the specified model inputs and constructed examples. Results from the turbine model describe the three-leg jacket. The four-leg frame and the tower observations are separate checks.

* `inputs/environment.csv` stores significant wave height in metres, peak period in seconds, the hub wind speed and the original wind speed field `Uw_ms` in metres per second and dimensionless state probabilities. `inputs/structure` gives three-leg joint coordinates, member endpoints and properties with units in the headers. `inputs/shell/refinement/points.csv` identifies the local paths, faces and tube sides.
* The four-leg coordinates in `results/Xmodel/nodes.csv` are in metres. The first four columns of the corresponding member table give one-based node indices, diameter and wall thickness in metres. Both tables have no header. The source geometry is identified in `inputs/innwind/options.json`.
* The `T_D` and `T_I` fixed tables contain annual sums of range powers and dimensionless damage. The air, cp and free columns refer to air, seawater with cathodic protection and free corrosion. The angular coordinate is in degrees. In the layout tables, the size counts fixed computational sites. Rows indexed by law 1, 2 and 3 refer respectively to the same three fatigue curves. Each consecutive triplet of share columns belongs to one environmental state.
* `figures/geometry/response_window.csv` contains the first four retained seconds of F05 R07 at 12 m/s. Time runs from 100 to 104 s with a sampling interval of 0.01 s. The suffixes 58 and 31 identify positions 2914 and 3319. The five series at each point give static transfer I, dynamic stress D, projection K, residual B and the amplitude matched reflection, all in MPa. The full-record gain multiplies the difference between K and B. `response_check.csv` and `response_bands.csv` give the corresponding checks and the split of damage under cathodic protection.
* `results/mechanism/T/matched` contains the grid decisions and errors for the controlled changes. Branch 3 is the reflected residual. `results/local/exchange/swaps.csv` maps pair indices to member numbers. The local example uses variant 8, sequence 3, wall 1 and law 1. The balance column is a scaled residual.
* `results/observation` contains timing checks and aggregate range sums for 475 ten-minute records from the [Aventa AV-7 archive](https://doi.org/10.5281/zenodo.8223010). Panel (e) divides each cubic range sum by the largest of the 64 angular values. The records describe a single measured tower.
