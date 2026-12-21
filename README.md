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
}
```

Only the Cartesian lookup (`TopologyAccel true`) needs the grid and
decomposition counts. With mesh search, an unsuccessful neighbour walk is
retried without a seed. A marker moves towards the particle centre in
half-radius steps only if no rank can locate it at its original position.
It retains its original weight. When the cloud spans a processor patch, all
supporting ranks contribute to interpolation and receive their share of the
fluid reaction. Only the centre owner returns nonzero drag to DEM.

The parallel search assumes the same particle indices and positions on every
rank, as in `twoWayMPI`. See [the regression checks](tests/README.md).
