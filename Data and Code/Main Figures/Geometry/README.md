# Geometry and drawings for Fig. 2

The files reproduce the jacket geometry, views of joint J6 and the angular convention on member M26. The package covers the drawing used in Methods. The coupled response histories and fatigue calculations belong to the full research dataset.

## Inputs and coordinates

* The three files in `inputs/structure` have headers. They give 30 joints in Cartesian coordinates, 63 ordered member connections and the associated section properties. Lengths are in metres, moduli in pascals and densities in kilograms per cubic metre. Elevations refer to mean sea level. The member axis of M26 runs from J21 to J6. The direction towards J3 sets the zero of the cross section after projection.
* The two files in `results/Xmodel` contain the geometry of the comparison frame. They have no header. Rows of the node file give the three coordinates of 52 joints in metres with one-based row indices. Elevations refer to lowest astronomical tide. The first four columns of the 100 member rows give the first and second joint indices, outside diameter and wall thickness. Both dimensions are in metres. The remaining three columns are model identifiers. The drawing reads only the first four.
* `inputs/innwind/options.json` identifies the four-leg reference drawing. The geometry sources also appear in the slide notes. The projected drawing uses points as its unit of length. Each panel has its own projection or scale.

## Drawing the figure

Use a writable copy of this directory on Windows. Python with NumPy computes the geometry. PowerShell (pwsh), desktop Microsoft PowerPoint and Times New Roman are required for native slide construction and export. Run the following commands from this directory.

~~~powershell
python -B figures/diagram.py
pwsh -NoProfile -File figures/draw.ps1
~~~

The first command writes `figures/geometry/Figure_2.json`. The second draws editable text, shapes and connectors in PowerPoint. It writes a presentation, a vector PDF and an enhanced metafile into `reconstructed`. Specify an empty destination with `-OutputDirectory` for another export. The script stops if a figure file already exists at the destination.

The delivered slide contains 641 drawing elements including 35 editable labels and 514 connectors. Check the view from J6 towards J21, the projected zero, the 135° radius and the distinct elevation datums after any change to the inputs. The figure uses no random draws.
