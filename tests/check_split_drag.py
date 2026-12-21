#!/usr/bin/env python3
"""Single moving sphere in a stationary fluid, with implicit CFD momentum exchange.

Compare two reconstructed runs on the same mesh with solveFlow false, zero U,
no smoothing/clipping, nonzero slip and one CFD step per coupling. The CFD
force magnitude in each cell must follow the deposited share of sphere volume.
Requires NumPy and Python VTK.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy


def fields(path):
    if not path.is_file():
        raise ValueError(f"missing {path}")
    reader = vtk.vtkOpenFOAMReader()
    reader.SetFileName(str(path.resolve()))
    reader.UpdateInformation()
    reader.EnableAllCellArrays()
    reader.CreateCellToPointOff()
    times = reader.GetTimeValues()
    if times is None:
        raise ValueError(f"no output times in {path}")
    for time in vtk_to_numpy(times).copy():
        if time <= 0:
            continue
        reader.UpdateTimeStep(float(time))
        mesh = reader.GetOutput().GetBlock(0)
        sizes = vtk.vtkCellSizeFilter()
        sizes.SetInputData(mesh)
        sizes.Update()
        vol = vtk_to_numpy(sizes.GetOutput().GetCellData().GetArray("Volume")).astype(float)
        data = {}
        for key in ("voidfraction", "U", "Us", "Ksl"):
            arr = mesh.GetCellData().GetArray(key)
            if arr is None:
                raise ValueError(f"missing {key} in {path} at {time}")
            data[key] = vtk_to_numpy(arr).astype(float)
        if not all(np.isfinite(a).all() for a in [vol, *data.values()]) or np.any(vol <= 0):
            raise ValueError("invalid field or cell volume")
        if np.any(data["U"] != 0):
            raise ValueError("this diagnostic requires a stationary fluid")
        solid = (1-data["voidfraction"])*vol
        # In this control the pre-solve slip is also the saved slip.
        force = vol*data["Ksl"]*np.linalg.norm(data["Us"], axis=1)
        if (force < 0).any() or force.sum() <= 0 or (solid < 0).any() or solid.sum() <= 0:
            raise ValueError("invalid force or solid volume")
        # A single particle has the same mean velocity in every occupied cell.
        # Checking drag alone can miss a weight applied twice, since Ksl
        # contains the inverse of the local slip speed.
        occupied = solid > 0
        if not occupied.any():
            raise ValueError(f"no occupied cells at {time}")
        us = data["Us"][occupied]
        mean = np.average(us, axis=0, weights=solid[occupied])
        speed = np.linalg.norm(mean)
        if speed == 0:
            raise ValueError(f"expected a moving sphere at {time}")
        spread = np.linalg.norm(us - mean, axis=1).max() / speed
        yield float(time), vol, solid, force, float(spread)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("split", type=Path)
    parser.add_argument("--end-time", type=float, required=True)
    parser.add_argument("--diameter", type=float, default=0.015, help="sphere diameter in metres")
    parser.add_argument("--rtol", type=float, default=1e-5)
    args = parser.parse_args()
    if not all(x > 0 and math.isfinite(x) for x in (args.rtol, args.diameter, args.end_time)):
        parser.error("end time, diameter and tolerance must be positive and finite")
    for name in ("points", "faces", "owner", "neighbour"):
        rel = Path("constant/polyMesh") / name
        if (args.reference.parent / rel).read_bytes() != (args.split.parent / rel).read_bytes():
            parser.error(f"mismatched meshes or cell order in {name}")
    expected = math.pi/6 * args.diameter**3
    rows = []
    failed = False
    for left, right in zip(fields(args.reference), fields(args.split), strict=True):
        t, vol, solid, force, spread = left
        t2, vol2, solid2, force2, spread2 = right
        if t != t2 or not np.array_equal(vol, vol2):
            raise ValueError("mismatched times or cell volumes")
        # The fraction of drag that would need to be moved between cells
        # for its normalized distribution to match the solid volume.
        mismatch = [float(0.5*np.abs(f/f.sum()-s/s.sum()).sum())
                    for s, f in [(solid, force), (solid2, force2)]]
        volume_error = max(abs(s.sum()/expected-1) for s in (solid, solid2))
        drag_error = float(np.abs(force-force2).sum()/force.sum())
        rows.append(dict(time_s=t, drag_magnitude_N=[float(force.sum()), float(force2.sum())],
                         fraction_misallocated=mismatch, max_volume_rel_error=float(volume_error),
                         max_relative_Us_spread=max(spread, spread2),
                         partition_relative_L1_drag=drag_error))
        if max(spread, spread2) > args.rtol:
            raise SystemExit(f"FAIL: Us varies across cells for a single sphere at t={t:g} s")
        failed |= max(volume_error, drag_error, *mismatch) > args.rtol
    print(json.dumps(rows, indent=2, allow_nan=False))
    if not rows or not math.isclose(rows[-1]["time_s"], args.end_time):
        raise SystemExit("FAIL: missing final time")
    if failed:
        raise SystemExit("FAIL: volume, force distribution or partition mismatch")


if __name__ == "__main__":
    main()
