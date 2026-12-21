#!/usr/bin/env python3
"""Check solid-volume conservation in a reconstructed, closed settling case.

Requires Python VTK and NumPy. Run after reconstructPar; the expected solid
volume must stay constant and alphaMin clipping must not be active. This checks
the computed void-fraction field, independently of CG's particle-weight arrays.
"""
import argparse
import math
from pathlib import Path

import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("foam_file", type=Path)
    parser.add_argument("--solid-volume", type=float, required=True, help="Expected total particle volume in m^3")
    parser.add_argument("--end-time", type=float, required=True, help="Required last saved time in seconds")
    parser.add_argument("--rtol", type=float, default=1e-5, help="Relative volume tolerance (default: 1e-5)")
    args = parser.parse_args()
    if not args.foam_file.is_file():
        parser.error("OpenFOAM reader file does not exist")
    if not all(math.isfinite(x) and x > 0 for x in (args.solid_volume, args.end_time, args.rtol)):
        parser.error("solid volume, end time and tolerance must be finite and positive")

    reader = vtk.vtkOpenFOAMReader()
    reader.SetFileName(str(args.foam_file.resolve()))
    reader.UpdateInformation()
    reader.EnableAllCellArrays()
    reader.CreateCellToPointOff()
    times = reader.GetTimeValues()
    if times is None:
        raise SystemExit("FAIL: no output times")
    times = vtk_to_numpy(times)
    times = times[times > 0]  # t=0 is the uncoupled initial condition.
    if not len(times) or not math.isclose(float(times[-1]), args.end_time, rel_tol=1e-9, abs_tol=1e-12):
        raise SystemExit("FAIL: required final time is missing")

    worst = (0.0, 0.0)
    for time in times:
        reader.UpdateTimeStep(float(time))
        mesh = reader.GetOutput().GetBlock(0)
        if mesh is None or not mesh.GetNumberOfCells():
            raise SystemExit(f"FAIL: empty internal mesh at t={time:g}")
        alpha_array = mesh.GetCellData().GetArray("voidfraction")
        if alpha_array is None:
            raise SystemExit(f"FAIL: missing voidfraction at t={time:g}")
        alpha = vtk_to_numpy(alpha_array).astype(float)
        size = vtk.vtkCellSizeFilter()
        size.SetInputData(mesh)
        size.Update()
        volumes = vtk_to_numpy(size.GetOutput().GetCellData().GetArray("Volume"))
        if not (np.isfinite(alpha).all() and np.isfinite(volumes).all()
                and (volumes > 0).all() and (alpha >= 0).all() and (alpha <= 1).all()):
            raise SystemExit(f"FAIL: invalid volume or voidfraction at t={time:g}")
        mapped = float(np.dot(1-alpha, volumes))
        relative_error = abs(mapped/args.solid_volume-1)
        print(f"t={time:g} mapped={mapped:.12g} m^3 error={relative_error*100:.8g}%")
        if relative_error > worst[0]:
            worst = (relative_error, float(time))
    if worst[0] > args.rtol:
        raise SystemExit(f"FAIL: maximum relative error {worst[0]:.8g} at t={worst[1]:g} exceeds {args.rtol:g}")
    print(f"PASS: {len(times)} saved times; maximum volume error {worst[0]*100:.8g}%")


if __name__ == "__main__":
    main()
