# Elastic fields, signed influences and gauge comparisons

The [model index](models.csv) identifies a finite element calculation by study and model. Different studies reuse short model names. A model is a discretization or a mechanical assumption. Replicates in the test summaries are physical specimens. [Models](Models) contains the solver decks, geometric inputs and spatial indices. The [derived arrays](../Derived/Fields) contain the corresponding extracted finite element results. The [readers](Extract) use Abaqus Python. The measurement sources and transformations are listed in [Sources](../Sources.md).

| Study | Input and field data | Calculated quantity |
| --- | --- | --- |
| Junction | 12 J6 models, three attachment orders and four mesh sizes | Signed normal stresses, accessible strips and the 36 coefficients for each strip |
| Axial | 19 models of the balanced tubular specimen | Directional strain concentration and principal stress concentration at four angles |
| Bending | 25 models of the in-plane test | Signed stresses at two chord and two branch positions under opposite loads |

## Recovery without a finite element solver

Work from `Data and Code` with Python, NumPy and SciPy. Run with assertions enabled. Each command writes to a new directory. Use a separate working copy to preserve the supplied files.

```text
python -B "Finite elements/recover.py" --scope tests --out ../gauge_tables
python -B "Finite elements/recover.py" --scope junction --out ../shell_tables
```

Omit `--scope` for all three studies. For each table the program checks the column names, row count and categorical fields and compares numerical entries against `Supplement/inputs`. The absolute tolerance is 1e−10 plus 1e−9 times the magnitude of the reference entry. For shell elements in the bending comparison, `stress_face_relative` is undefined because the check compares two methods of extrapolating solid stresses through the thickness. The comparison summary lists the count of unequal numerical values and the largest difference scaled by the greater of one and the reference magnitude. An error beyond tolerance stops the calculation.

### Junction

In `mesh.npz`, the node coordinates are in metres relative to J6. The element and integration point indices connect the surface in `stress.npz` to the mesh. The array `S` stores stresses in Pa in the order 11, 22 and 12 at the positive shell surface. `dirs` supplies the local basis. The first 30 load cases span five cuts with six force and moment components each. The last two check superposition. The reaction at the remaining cut balances the isolated model.

The program checks equilibrium, reciprocal work, strain energy and the two mixed load cases. It projects the stress tensor into cylindrical coordinates, fits stresses to each exposed surface and extrapolates normal stress from two distances to the intersection. The sampling and extrapolation use the positive shell surface and developed midsurface distances specified in the Supplementary Information. Each of 1,024 azimuths produces potential host and brace readings. The clearance test bounds the distance along the full strip. Matched readings retain the same angle, side, arm and receiving tube across mesh sizes.

The two output directories `clearance` and `refinement` contain the recovered coefficients, locations and support counts. The first six coefficients map tower interface actions in MN and MN m to MPa. The next 30 map the five cuts in the order M26, M23, M33, M36 and M3. The stored basis maps interface actions to these cuts. Use the [junction recount](../Supplement/README.md) to apply the signed histories and count stress cycles.

The local intersection geometry uses reflected pairs of brace axes as defined in Section S11.1. Azimuth increases about the inward normal on a brace cut. The transverse material axis points along increasing azimuth on a brace and in the opposite sense on the chord. Recover each surface separately to preserve the normal direction at the seam.

### Static tests

The specimen decks use N and mm. The axial calculation resolves the surface stress tensor at the gauge orientations and compares directional strains with reported means. The bending calculation recovers the chord and branch stresses at both gauge distances, extrapolates to the toe and compares the signed values. Each of the three specimens has two branches. The calculation takes the antisymmetric part of the two signed readings and averages the branches within each specimen before estimating between-specimen spread.

The axial array uses 0° at the saddle and 90° at the crown. Its columns count the contributing specimens and gauge positions, then give the mean and standard deviation before and after the reported correction. For solid elements the recovery averages four integration values per natural face and extrapolates through the thickness. The bending input stores the positive reading before the negative one. The chord uses the global 33 component and the branch uses 11. The exterior test keeps only faces whose four nodes lie on the external cylinder.

## Optional solution and field extraction

Use a licensed Abaqus/Standard installation with the Abaqus Python interpreter. Work only in a new directory outside the package for each study and model. Copy the three files for that model from `Models` and the reader listed in `models.csv`. Keep the name `joint` for the junction job and `bench` for the specimen jobs. The examples below run from the individual working directory. For an existing database, only the reader command is needed.

```text
abaqus job=joint input=joint.inp cpus=1 memory=3600mb interactive
abaqus python read_odb.py
```

For the axial and bending specimens, run `abaqus job=bench input=bench.inp cpus=1 output_precision=full interactive`. Use `abaqus python odb_dt.py` for axial loading and `abaqus python odb_ipb.py` for bending. The reference calculations reserved 2600 MB for the axial model and 2350 MB for the bending model. Both specimen jobs requested full output precision. The junction reader extracts the 32 load cases in order, checks positive surface normals and records stress, displacement and reaction fields. The two test readers use the probe indices to recover the specimen values.

Supply a new field directory to `recover.py` with `--fields` to substitute extracted arrays. Mirror the structure of `Derived/Fields` for the selected studies. Each model directory contains `stress.npz` for a junction or `field.npz` for a test. Use the unchanged geometric and probe indices with the corresponding decks. Compare array contents, as creation metadata can vary. A change in the mechanical model requires matching new geometry, sampling and response data.
