# Results figures and tables

Use MATLAB on Windows with Times New Roman installed. Open this folder as the current folder and call the function below. Its optional argument is a new or empty output folder.

    run_results(fullfile(pwd,'Recreated'))

The seven figure functions read the tabulated study results, recreate the editable graphics and export vector files. The entry point compares every plotted data table against the corresponding file in display. It normalizes line endings before the comparison. It also checks the six rows of each results table and writes the columns used in the manuscript. The Windows graphics driver supplies EMF output. Native figures and vector PDFs from the study accompany the manuscript in Figures.

## Numerical checks

Three output tables connect the figures to additional quantities reported in the text.

* Range_costs.csv gives the two relative losses for the cubic example and the smooth cost at zero degrees in the pulse example. The integral uses the survival function of the distribution of squared knee ranges.
* Conditional_precision.csv compares sampled frequencies on the grid of 64 angles with lower and upper bounds computed from ordered multiplicities. The standard error uses the observed proportion in the binomial formula and is expressed in percentage points. It measures the sampling error of a frequency conditional on the available histories.
* Peak_matching.csv scores the calibrated choice in the dynamic map. The multiplier and the calibrated location come from the saved gain calculation. The check verifies the matched maximum and recomputes the loss at that location from the dynamic field.

Law indices 1, 2 and 3 denote air, cathodic protection and free corrosion, respectively.

## Inputs and interpretation

The files in results start at the computational outputs used by the plots. Running this entry point requires no turbine or shell simulation. The spectra, timing rounds, exposure draws, search certificates and shell responses are inputs to this step. The seed fixes the MATLAB random stream. The reference sampling intervals use the saved paired resampling quantiles.

The display folder contains the coordinates for each panel and the source rows for the two tables. The additional files contain timing components, paired draw counts, the revised angle setting and the intervals across curves. The six rows in inputs/ring_pulses.csv give the axial, cosine and sine components of each pulse and its multiplicity. Every pulse starts and ends at zero.

Each slot in the aligned record tables denotes one ten-minute history. The annual weights sum to 52,560 blocks. Angle units are degrees. One reading is a fixed material point except in the local station test, where it includes all admissible paths at that angle. Annual damage and retained fractions are dimensionless. A basis point is one part in 10,000. Missing values in the paths mark unavailable readings.

The annual checks recompute the weighted fields and the excess from maximizing each record separately. The accepted absolute differences are below 1e-10 for the fields and 1e-9 for the table values in their stated units. The setting checks compare loss bounds to the retained fractions and verify the number of listed centres. The manuscript rounds upper bounds on missed fractions upwards. Keep the source rows at full precision when changing a display format.
