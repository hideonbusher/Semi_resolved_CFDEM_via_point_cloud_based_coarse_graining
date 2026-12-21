# Semi-resolved-CFDEM-via-point-cloud-based-coarse-graining
This repository contains the development code for the point-cloud-based coarse-graining method in the semi-resolved CFDEM framework.

For each particle, a Fibonacci point cloud is first generated in the CGvoidFractionModel. The generated point clouds are then used in the force model for particle–fluid coupling calculations. 

Two force-model variants are provided: CGlucy12Dgidaspow is intended for small-scale simulations, while CGlucy15Dgidaspow is designed for large-scale parallel simulations. Select only one according to the computational scale and computational core number; both must be used with CGVoidFraction.

The two-way coupling between CFD and DEM is controlled through the cfdemCloud class and the cfdemSolverGravity (a modified solver including fluid gravity).

The virtual mass force model is implemented by Guo's Model, working on DEM side.

Cite: Liu, Y., Jing, L., Fu, X., & Shi, H. (2026). Enhancing semi-resolved CFD-DEM for dilute to dense particle-fluid systems: A point cloud based, two-step mapping strategy via coarse graining. Journal of Computational Physics, 115227.

## Unstructured meshes

Build `CGVoidFraction`, `denseCG` and one of the two CG drag models together.
Include `forceModel/CGDragExchange.H` in the host library's header search
path, for example by copying it alongside the selected drag model before
regenerating `lnInclude`. Rebuild the library after updating the headers.

For a tetrahedral mesh, use these entries in `constant/couplingProperties`
along with your existing drag and coupling settings.

```foam
voidFractionModel CG;
averagingModel denseCG;
locateModel engine;
engineProps { treeSearch true; }
CGProps
{
    alphaMin 0.1;
    TopologyAccel false;
    unstructured true;
}
```

`unstructured` defaults to `false`. Leaving it out keeps the original
mapping, averaging and drag transfer. The mesh type is not detected
automatically. Both switches belong in `CGProps`.

| `unstructured` | `TopologyAccel` | Cell lookup |
| --- | --- | --- |
| `false` | `false` | Original OpenFOAM neighbour search |
| `false` | `true` | Cartesian indexing, requires grid and decomposition counts |
| `true` | `false` | Neighbour search with fallback and shared cloud handling |
| `true` | `true` | Invalid combination, rejected at startup |

With `unstructured true`, a failed neighbour search is retried without a
starting cell so the engine can use its search tree. A marker moves towards
the particle centre in half-radius steps only if no rank can locate it at
its original position. It retains its original weight.

In this mode, `denseCG` starts the cell's mean particle velocity with the
first particle's velocity and stores its weight separately. For a single
sphere, all occupied cells therefore have the same particle velocity even
when their shares of the particle volume differ.

When the cloud spans a processor patch, all
supporting ranks contribute to interpolation and receive their share of the
fluid reaction. Only the centre owner returns nonzero drag to DEM.

The parallel search assumes the same particle indices and positions on every
rank, as in `twoWayMPI`. See [the regression checks](tests/README.md).
