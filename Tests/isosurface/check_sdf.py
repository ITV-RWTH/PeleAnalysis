#!/usr/bin/env python3
"""Check the distance function isosurface writes with build_distance_function.

Reads a single-level, single-component 3D AMReX plotfile and, for every pair of
neighbouring cells whose distances differ in sign (wrapping across the domain
faces, so periodic boundaries are included), requires both |distances| to be at
most --tol. The isosurface passes between the two cell centres, so neither can
be further from it than a cell diagonal. A vertex placed in the wrong periodic
image makes the cells at a periodic face see the surface a domain length away.

Usage:
  check_sdf.py PLOTFILE --tol 0.0271
"""

import argparse
import os
import re
import sys

import numpy as np


def read_level0(plt):
    lev = os.path.join(plt, "Level_0")
    with open(os.path.join(lev, "Cell_H")) as f:
        cellh = f.read()
    boxes = [
        tuple(map(int, m))
        for m in re.findall(
            r"\(\((\d+),(\d+),(\d+)\) \((\d+),(\d+),(\d+)\) \(0,0,0\)\)", cellh
        )
    ]
    fods = re.findall(r"FabOnDisk: (\S+) (\d+)", cellh)
    shape = tuple(max(b[3 + i] for b in boxes) + 1 for i in range(3))
    d = np.full(shape, np.nan)
    for b, (fn, off) in zip(boxes, fods):
        with open(os.path.join(lev, fn), "rb") as f:
            f.seek(int(off))
            f.readline()  # FAB header
            n = (b[3] - b[0] + 1, b[4] - b[1] + 1, b[5] - b[2] + 1)
            a = np.fromfile(f, dtype="<f8", count=int(np.prod(n)))
            # Fortran order: i fastest
            d[b[0] : b[3] + 1, b[1] : b[4] + 1, b[2] : b[5] + 1] = a.reshape(
                n[::-1]
            ).transpose()
    if np.isnan(d).any():
        sys.exit("check_sdf.py: level 0 does not cover the domain")
    return d


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("plotfile")
    parser.add_argument("--tol", type=float, required=True)
    args = parser.parse_args()

    d = read_level0(args.plotfile)
    worst, nbad = 0.0, 0
    for ax in range(3):
        nb = np.roll(d, -1, axis=ax)
        cross = np.sign(d) != np.sign(nb)
        m = np.maximum(np.abs(d), np.abs(nb))[cross]
        nbad += int((m > args.tol).sum())
        worst = max(worst, float(m.max(initial=0.0)))
    print(
        f"cells = {d.shape}, largest |d| at a sign change = {worst:.6g}, "
        f"pairs above {args.tol:g} = {nbad}"
    )
    sys.exit(1 if nbad else 0)


if __name__ == "__main__":
    main()
