# Reconstructing a 15 MW operating case

The [case table](../Analysis/inputs/jobs.csv) lists all 56 combinations of simulation family and record. Reusing a record in another family preserves its wind grid and wave seed. The header of `sea.dat` is common to both headings. Read the numerical `WaveDir` entry for the wave heading. The reconstruction uses one independent directory per case. The sample calculation below uses the aligned state F04, seed pair R07.

## Inputs and full fields

* [Common inputs](common) contain the airfoil data, blade, tower, hydrodynamic coefficients, supports and controller parameters shared by the applicable cases. [Case inputs](cases) specify the run time and integration step, initial rotor state, inflow parameters, wave spectrum and structural discretization. The [input list](inputs.csv) identifies each file. An asterisk in both key columns denotes a shared file.
* [TurbSim](TurbSim) contains the 33 seeded input decks. [Raw wind](../Raw/Wind) holds the corresponding unmodified full fields. The 31 by 31 grid extends from 15 m to 285 m above mean sea level. Each record has 16,000 instants at 20 Hz. The archive retains all three velocity components and the original scaling.
* The [wind index](wind.csv) gives the two file digests for each grid. The assembly program changes the two-byte little-endian header identifier from 8 to 7 in the working copy to select nonperiodic reading. All subsequent bytes, including the velocities, are identical. The field covers the 700 s response and advection delay. To regenerate a wind record separately, copy its input to a new directory as `wind.inp` and run TurbSim there. Compare the numerical field and its scaling separately from the creation timestamp.
* The structural reaction joints are at an elevation of −60 m. The three lowest hydrodynamic joints use the same elevation. Inflow at 150 m, wave properties, the 60 output slots for brace ends and the two additional slots at J6 are specified in the supplied inputs. For a channel such as `M16N1FKze`, the 16 denotes an output slot. [The physical address map](../Analysis/inputs/structure/output_slots.csv) associates that slot with end 2 of M26.

## Required binaries for a coupled run on 64-bit Windows

Use the official [OpenFAST distribution](https://github.com/OpenFAST/openfast/releases/tag/v4.2.1) and the Windows [ROSCO controller library](https://github.com/mmrocze2/IEA-15-240-RWT/blob/da77a393569b6c5ddf7aa424e5b0a92d37eba833/OpenFAST/IEA-15-240-RWT/ServoData/libdiscon.dll). Download the binary file itself using the source page. The supplied time series use the single precision solver with uncompressed double precision output. The existing wind files allow a coupled replay without regenerating turbulence. The optional [TurbSim binary](https://github.com/OpenFAST/openfast/releases/tag/v5.0.0) is available separately. The upstream licenses and input changes are documented in [Sources](../Sources.md).

| File | SHA-256 for the executable or library |
| --- | --- |
| `openfast_x64.exe` | `dbae80560269c00f4a1f3529b5bb3ffcd111faa6d6791f4cce6dcf321679d924` |
| `libdiscon.dll` | `61ba418128e115fbf8cb8e9ef29ce6fbaad1ce5cd0d2a5405ce89befce6eef1e` |
| `TurbSim.exe` | `95c0b8867e2b2f322899975229e2b4358e88f2ddc26f1defd19504451c80dfe0` |

## Assemble and compare

From the parent `Data and Code` directory, use Python. The first command verifies the text inputs for the 56 full cases and both forms of the 33 wind grids using only the standard library. The second takes the explicit path to the controller and constructs a new directory with 116 files for this case. The following PowerShell example assumes that the two verified binaries are in a sibling directory named `tools`. The assembler does not download or execute them.

```powershell
python -B Simulation/assemble.py
python -B Simulation/assemble.py --case aligned F04_R07 --out ../aligned_F04_R07 --controller ../tools/libdiscon.dll
$engine = (Resolve-Path -LiteralPath ../tools/openfast_x64.exe).Path
if ((Get-FileHash -Algorithm SHA256 -LiteralPath $engine).Hash -ne 'dbae80560269c00f4a1f3529b5bb3ffcd111faa6d6791f4cce6dcf321679d924') { throw 'Unexpected solver' }
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
Push-Location ../aligned_F04_R07
try {
    & $engine base.fst
    if ($LASTEXITCODE -ne 0) { throw 'OpenFAST stopped' }
} finally {
    Pop-Location
}
python -B Simulation/compare_response.py Analysis/inputs/response/aligned/F04_R07/base.outb ../aligned_F04_R07/base.outb
```

The comparison uses NumPy and checks the binary identifier, initial time, sample interval, channel order, units and 70,001 samples in each of 484 channels. The time axis is implicit. The creation string can change. A comparison reports the number of unequal numerical samples and the largest absolute difference for each affected channel. The final two columns give the maximum absolute reference value and the difference divided by that value when it is positive. A nonzero count stops the exact replay test. Keep the comparison files separate from the supplied streams.

The coupled solver reports aerodynamic and blade rotation indicators. Section S2.2 defines the corresponding sample tests and separates record, endpoint and span contributions. The retained response starts at 100 s and ends at 700 s inclusive. Use the [main guide](../README.md) for extraction and annual weighting.


## Blade motion and aerodynamic operating conditions

Rebuild the flags directly from the coupled responses. The example below reads the full aligned F04_R07 case. The second command reads all 56 complete responses and writes the recovered values outside the input tree. Choose a new output directory.

```powershell
python -B Simulation/rebuild_flags.py --example
python -B Simulation/rebuild_flags.py --out ../operating_samples
```

The blade model uses element midpoints, the spanwise twist and the three displacement polynomials in the ElastoDyn inputs. The first integral of curvature gives the modal slopes. The second gives a tip displacement for comparison with both transverse displacement channels on all three blades. The input file maps the nine aerodynamic channels on each blade to nodes 42 through 50. The sample tests use the largest absolute rotation component over the blade stations and tips and the largest Mach number over the 27 output stations.

The program counts complete windows from 0 to 700 s and retained windows from 100 to 700 s, inclusive. It compares the state maxima, sample counts, displacement errors and all retained intervals in [the event data](../Analysis/inputs/operating/excursions.csv). The integer counts must agree. Event times in seconds, rotations in radians and dimensionless values are compared with an absolute tolerance of 1e-10. The tip displacement error is a relative Euclidean norm over the complete histories. Time intervals refer to output samples at 0.01 s spacing. The first message in a solver log can come from an intermediate integration step. Damage attribution uses only retained samples.

The operating thresholds follow the [blade transformations](https://github.com/OpenFAST/openfast/blob/v4.2.1/modules/elastodyn/src/ElastoDyn.f90), the [small-rotation routine](https://github.com/OpenFAST/openfast/blob/v4.2.1/modules/nwtc-library/src/NWTC_Num.f90) and the [unsteady airfoil model](https://github.com/OpenFAST/openfast/blob/v4.2.1/modules/aerodyn/src/UnsteadyAero.f90) in OpenFAST.

## Five-second examples

The [short response files](../Analysis/inputs/preflight) let the numerical checks run before an annual analysis. They use seed pair F04_R01 for one 10 m/s wind state and six solver configurations. Each file contains 501 instants including the initial time. None contributes to the annual exposure. The examples use the [example wind field](../Raw/Example/F04_R01.bts), the [TurbSim deck](examples/wind.inp) and the [six short input sets](examples/settings.csv). They inherit the settings of the full aligned F04_R07 case except for the wind field and the three files listed for each example. The two wind records have different seeds.

Run the commands below from `Data and Code` with the same verified binaries and single-thread settings as above. Replace `aligned` in the first and last commands with `oblique`, `modes06`, `modes30`, `mesh03` or `timehalf` and use a fresh output directory for each case.

```powershell
python -B Simulation/example.py --case aligned --out ../example_aligned --controller ../tools/libdiscon.dll
$engine = (Resolve-Path -LiteralPath ../tools/openfast_x64.exe).Path
if ((Get-FileHash -Algorithm SHA256 -LiteralPath $engine).Hash -ne 'dbae80560269c00f4a1f3529b5bb3ffcd111faa6d6791f4cce6dcf321679d924') { throw 'Unexpected solver' }
Push-Location ../example_aligned
try {
    & $engine base.fst
    if ($LASTEXITCODE -ne 0) { throw 'OpenFAST stopped' }
} finally {
    Pop-Location
}
python -B Simulation/compare_response.py --seconds 5 Analysis/inputs/preflight/aligned/F04_R01/base.outb ../example_aligned/base.outb
```
