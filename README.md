# Bounding missed fatigue damage at fixed locations in offshore wind turbine jackets

A fatigue assessment compares damage at fixed material points around the ends of tubular braces. These programs trace how a static choice of location performs under coupled loading and bound the damage missed by a finite set of points.

## Get the complete study

The repository contains the programs, guides and smaller tables. The [research archive](https://github.com/persistence2022/Bounding-missed-fatigue-damage-at-fixed-locations-in-offshore-wind-turbine-jackets/releases/tag/fixed-locations) contains the complete matching directory, including the simulation records, wind fields, finite element inputs, observations and analysis results.

Download the repository or clone it to a short local path. Run the following commands from the repository root with Python and its standard library. The interpreter must provide `hashlib.file_digest`. Allow at least 65 GB of free space.

```text
python -B fetch_data.py
python -B "Data and Code/verify_package.py"
```

The first command downloads 83 parts into `parts`, verifies their [SHA-256 checksums](parts.csv), reads them as a single ZIP archive and extracts the study into `Data and Code`. Running the command again reuses complete parts. Existing study files must match the archive. Use `--destination study` to extract the whole directory under `study` instead. For a manual download, save all 83 parts in `parts` with their original names and run `python -B fetch_data.py --offline`.

The second command verifies the file manifest and reconstructs the annual damage fields from the individual records and their exposure weights. The printed locations give joint, member and angle in degrees.

| Contents | Size |
| --- | --- |
| Combined ZIP archive | 22,212,794,025 bytes |
| 2,769 extracted files | 37,411,748,837 bytes |

The SHA-256 digest of the concatenated parts in numerical order is `bb2b45cddcc967fa5c0846643eafeca841a94eb56a7a1d504510e1a4ed27b2a1`.

## Local stress concentration and choice of location

The [factor calculations](Data%20and%20Code/Analysis/fj_local_factors.m) scale the three stress concentration factors at J22–M31 in both transfer models. They compare a grid of 64 angles per end with continuous bounds on the circumference. A [separate calculation](Data%20and%20Code/Analysis/fj_state_precision.m) varies all eleven state probabilities within their rounding intervals at fixed total probability and equal shares within each state. The [five-point bounds](Data%20and%20Code/Supplement/results/factors/retention.csv) use the tabulated probabilities, all allocations within each state and exact angular settings. The [evidence index](Data%20and%20Code/Supplement/Evidence.csv) links the figures, equations and tables to the programs and numerical results.

## Reproduce the analyses

* The [research guide](Data%20and%20Code/README.md) describes the numerical entry point, the analysis settings and the figure programs.
* The [coupled simulation guide](Data%20and%20Code/Simulation/README.md) identifies model inputs and software for regenerating responses.
* The [finite element guide](Data%20and%20Code/Finite%20elements/README.md) describes the elastic comparisons and the stress recovery procedures.
* The [supplementary analyses](Data%20and%20Code/Supplement/README.md) cover additional calculations, numerical checks and the separate tower measurements.

The coupled jacket records are simulations. The [Aventa AV-7 measurements](https://doi.org/10.5281/zenodo.8223010) are tower signals used to examine directional sampling. The [source guide](Data%20and%20Code/Sources.md) gives attribution, licence terms for external materials and the transformations applied to source data.
