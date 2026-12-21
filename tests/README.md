# Checking the CG mapping

These checks read reconstructed OpenFOAM cases using Python 3.10+, NumPy
and VTK. Run `reconstructPar` first and create an empty `.foam` file in each
CFD case directory. Time zero is skipped. Use enough write precision to
resolve small differences from a void fraction of one.

For the volume and drag checks, set `unstructured true;` and
`TopologyAccel false;` in `CGProps`, with `treeSearch true;` in
`engineProps`. The grid and decomposition counts can be omitted.

## Backward compatibility

Run a short settling case with the original library. Repeat with the new
library, first omitting `unstructured`, then setting it to `false`. Keep
the mesh, MPI split, solver settings and output precision identical.
Compare reconstructed `voidfraction`, `Us`, `Ksl`, `U`, `p`, `phi` and
`rho` at each saved time. Repeat on a uniform Cartesian grid with
`TopologyAccel true;` and matching grid and decomposition counts.
Setting both switches to `true` should fail at startup even without counts.

## Volume

Use a closed tank with a fixed amount of solids. Keep particle centres inside
the mesh, disable smoothing and check that `alphaMin` is never reached.
The check integrates `(1 - voidfraction) * cell volume` over the mesh at
every saved time. Supply the total particle volume including any volume
scaling. This example uses one 15 mm sphere with unit scaling.

```sh
python3 tests/check_mapped_volume.py tank/CFD/case.foam \
    --solid-volume 1.7671458676442584e-6 --end-time 0.6
```

For a wall test, place the sphere more than one radius and less than four
radii from an inclined face. Some markers should be outside the tank while
still inside its bounding box. Keep the sphere clear of physical contact.
Use the time of the last saved field for `--end-time`.

## Drag across a processor patch

Run a single moving sphere twice with the same tetrahedra and cell ordering.
In the first run keep its full cloud on one rank. In the second, move the
processor patch through the cloud by changing only the CFD decomposition.
Use `solveFlow false`, zero fluid velocity, `implicitCouple`, explicit DEM
drag and one CFD step per coupling. Keep nonzero slip and avoid smoothing,
void-fraction clipping and limiting of `Ksl`. Save `U`, `Us`, `Ksl` and
`voidfraction` at the same times.

```sh
python3 tests/check_split_drag.py axial/CFD/case.foam transverse/CFD/case.foam \
    --diameter 0.015 --end-time 0.3
```

In this control the cell drag magnitude is `Ksl * |Us| * cell volume`.
The check compares it across partitions and compares the fraction of total
drag in each cell with the fraction of solid volume there. It also checks
that every occupied cell has the same `Us` for this single sphere. An
incorrectly weighted velocity can pass the drag check alone because
`implicitCouple` divides by the local slip speed when computing `Ksl`.
