# Data, models and software

## Coupled simulations

The [15 MW turbine definition](https://doi.org/10.2172/1603478) by E. Gaertner and colleagues and the [three-leg jacket design](https://doi.org/10.5194/wes-8-807-2023) by M. M. Mroczek, S. R. Arwade and M. A. Lackner supply the reference geometry and operating model. The [reference inputs](https://github.com/mmrocze2/IEA-15-240-RWT/tree/da77a393569b6c5ddf7aa424e5b0a92d37eba833/OpenFAST) include the 60 m jacket, shared rotor and airfoil properties, pile-head matrices and fixed-bottom tower and controller data. Some rotor, tower and controller files retain the original turbine file headers. The structural connectivity in `sd.dat` defines the three-leg jacket.

The [OpenFAST regression examples](https://github.com/OpenFAST/r-test/tree/dd5feaaaa500ba7283140107806300d551cff0a7) and the OpenFAST distribution supply input conventions. The reference model and example licenses accompany their respective files under [Licences](Licences). The [adaptation list](Licences/Adaptations.csv) distinguishes copied model inputs from inputs configured for this study. The study-specific changes include the 60 m hydrodynamic base elevation, coupled solver parameters, environmental forcing, initial conditions, output slots and case-dependent modal and integration settings. The inputs in `Simulation` retain the actual solver text. The raw wind grids are TurbSim outputs. OpenFAST generated the 56 full response streams. Six five-second streams with a separate wind field support the short examples and carry no annual weight. The [coupled run guide](Simulation/README.md) gives the exact dependencies and the conversion of the wind read flag. The [OpenFAST](https://github.com/OpenFAST/openfast/blob/v4.2.1/LICENSE) solver and [ROSCO](https://github.com/NatLabRockies/ROSCO/blob/v2.5.0/LICENSE) controller are separately distributed.

The study uses the environmental probabilities and component factors in [environment.csv](Analysis/inputs/environment.csv) and [table_A1.csv](Analysis/inputs/table_A1.csv). Each environmental row specifies one state. Each row of the component table refers to a physical brace end. The order of the entries, the local reference vectors, the section thicknesses and the stress concentration factors must remain paired. The design-curve constants follow the edition of [DNV-RP-C203](https://www.dnv.com/energy/standards-guidelines/dnv-rp-c203-fatigue-design-of-offshore-steel-structures/) cited in the article. The [parameter file](Analysis/parameters.json) specifies the numerical values used.

## Mechanical comparisons

The [INNWIND.EU interface report](https://www.innwind.eu/-/media/sites/innwind/publications/deliverables/deliverabled1-21preliminaryjacket_rev02_innwind-eu.pdf) supplies the four-leg frame dimensions. The idealization, boundary conditions and six prescribed histories belong to the study. They have no site probability.

Mostafa Atteya, Ove Mikkelsen, John Wintle and Gerhard Ersdal reported [the axial test](https://doi.org/10.3390/ma14154220) in 2021. It supplies directional strain concentration summaries and the reported stress corrections. The numerical comparisons use the values from Tables 2 and 3. The article carries a [Creative Commons Attribution licence](https://creativecommons.org/licenses/by/4.0/). The [DTU bending report](https://orbit.dtu.dk/en/publications/fatigue-life-of-high-strength-steel-offshore-tubular-joints/) by R. I. Petersen, H. Agerskov and L. Lopez Martinez (1996) supplies the specimen grouping and signed gauge readings from Table 3.1. The inputs use tabulated numerical values. The numerical model responses, position-wise differences and statistics are calculations for this study. The [field recovery guide](Finite%20elements/README.md) identifies the two specimen sets and the distinct junction model. Abaqus/Standard and Abaqus Python require access to the appropriate software from Dassault Systèmes.

## Tower measurements

The ten HDF5 files in [Raw](Raw/aventa_normal_operation_for_system_identification) are unchanged members of the [Aventa AV-7 normal operation archive](https://doi.org/10.5281/zenodo.8223010). The [attribution and transformation note](Supplement/inputs/observation/SOURCE.md) identifies the six named creators and the Creative Commons Attribution 4.0 International licence. The time series under `Supplement/inputs/observation/series` are derived blocks. The [group register](Supplement/inputs/observation/groups.csv) includes every source group and gives the eligibility decision.

## Running the programs

Use an extracted copy in a short path. The [main guide](README.md) lists the MATLAB toolboxes and optional drawing software. The core file and annual checks use only the Python standard library. For the numerical Python programs and optional figure rebuild, create an isolated Python environment and install [the listed packages](requirements.txt) from the package index. One example for Windows is shown below. The project files contain the inputs and scripts. Each external program and Python package retains its own licence.

```powershell
python -m venv ../jacket_python
& ../jacket_python/Scripts/python.exe -m pip install -r requirements.txt
& ../jacket_python/Scripts/python.exe -B verify_package.py
```

The journal figures, the graphical abstract and the analysis use different input files. The commands under [Recreate the figures](README.md#recreate-the-figures) identify the appropriate starting tables and drawing tools.
