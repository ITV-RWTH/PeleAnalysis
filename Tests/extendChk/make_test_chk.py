#!/usr/bin/env python3
"""Write a small synthetic 2D PeleLMeX-style checkpoint for the extendChk tests.

Usage: make_test_chk.py OUTDIR [--eb]

Three levels (ref. ratio 2) on [0,1]x[0,2], 32x64 level-0 cells, with fine
boxes touching the low and the high y boundary and the high x boundary.
MultiFabs, written in the VisMF version-1 format PeleLMeX uses:

    state   cell-centred, 3 components, 2 ghost cells
    gradp   cell-centred, 2 components, 1 ghost cell
    p       nodal,        1 component,  1 ghost cell
    aux     cell-centred, 1 component,  0 ghost cells

Values are f = 1000*comp + 3*x + 7*y + 0.1*level at the cell centre or node
(x, y), so every cell of a level has a unique value. The Header follows
PeleLMeX (title, finest level, step, time, dt, dt_prev, prob_lo, prob_hi,
BoxArrays, P_amb, typical values). A job-info file and an extra file in
Level_0 check that other files are copied. With --eb the Header has the
additional line of checkpoints written by builds with embedded boundaries.
"""

import os
import sys

import numpy as np

PROB_LO = (0.0, 0.0)
PROB_HI = (1.0, 2.0)
N0 = (32, 64)
RR = 2
# Cell-centred boxes per level, ((ilo, jlo), (ihi, jhi))
GRIDS = [
    [((0, 0), (15, 31)), ((16, 0), (31, 31)), ((0, 32), (15, 63)), ((16, 32), (31, 63))],
    [((8, 96), (39, 127)), ((0, 0), (15, 15)), ((32, 40), (63, 63))],
    [((24, 208), (63, 255)), ((0, 0), (15, 15)), ((96, 96), (127, 111))],
]
MFS = [  # name, ncomp, ngrow, nodal
    ("state", 3, 2, False),
    ("gradp", 2, 1, False),
    ("p", 1, 1, True),
    ("aux", 1, 0, False),
]
RD = "((8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1)))"


def box_str(lo, hi, nodal):
    t = 1 if nodal else 0
    return f"(({lo[0]},{lo[1]}) ({hi[0]},{hi[1]}) ({t},{t}))"


def values(lev, comp, lo, hi, nodal):
    dx = [(PROB_HI[d] - PROB_LO[d]) / (N0[d] * RR**lev) for d in range(2)]
    off = 0.0 if nodal else 0.5
    i = np.arange(lo[0], hi[0] + 1)
    j = np.arange(lo[1], hi[1] + 1)
    x = PROB_LO[0] + (i + off) * dx[0]
    y = PROB_LO[1] + (j + off) * dx[1]
    return 1000.0 * comp + 3.0 * x[None, :] + 7.0 * y[:, None] + 0.1 * lev  # [j, i]


def write_mf(levdir, lev, name, ncomp, ngrow, nodal):
    boxes = []
    for lo, hi in GRIDS[lev]:
        if nodal:
            hi = (hi[0] + 1, hi[1] + 1)
        boxes.append((lo, hi))
    dfile = f"{name}_D_00000"
    offsets, mins, maxs = [], [], []
    with open(os.path.join(levdir, dfile), "wb") as f:
        for lo, hi in boxes:
            glo = (lo[0] - ngrow, lo[1] - ngrow)
            ghi = (hi[0] + ngrow, hi[1] + ngrow)
            offsets.append(f.tell())
            f.write(f"FAB {RD}{box_str(glo, ghi, nodal)} {ncomp}\n".encode())
            data = np.stack([values(lev, c, glo, ghi, nodal) for c in range(ncomp)])
            f.write(data.astype("<f8").tobytes())  # x fastest, then y, then comp
            valid = np.stack([values(lev, c, lo, hi, nodal) for c in range(ncomp)])
            mins.append(valid.min(axis=(1, 2)))
            maxs.append(valid.max(axis=(1, 2)))
    n = len(boxes)
    with open(os.path.join(levdir, f"{name}_H"), "w") as h:
        h.write(f"1\n1\n{ncomp}\n{ngrow}\n({n} 0\n")
        for lo, hi in boxes:
            h.write(box_str(lo, hi, nodal) + "\n")
        h.write(f")\n{n}\n")
        for off in offsets:
            h.write(f"FabOnDisk: {dfile} {off}\n")
        for arr in (mins, maxs):
            h.write(f"\n{n},{ncomp}\n")
            for v in arr:
                h.write("".join(f"{x:.17e}," for x in v) + "\n")


def main():
    out = sys.argv[1]
    eb = "--eb" in sys.argv[2:]
    os.makedirs(out, exist_ok=True)
    nlev = len(GRIDS)
    with open(os.path.join(out, "Header"), "w") as h:
        h.write(f"Checkpoint version: 1\n{nlev - 1}\n1234\n")
        if eb:
            h.write(f"{nlev - 1}\n")  # finest level of the EB generation
        h.write("0.5\n1e-05\n1e-05\n")
        h.write(f"{PROB_LO[0]} {PROB_LO[1]} \n{PROB_HI[0]} {PROB_HI[1]} \n")
        for boxes in GRIDS:
            h.write(f"({len(boxes)} 0\n")
            for lo, hi in boxes:
                h.write(box_str(lo, hi, False) + "\n")
            h.write(")\n")
        h.write("101325\n0.5\n1.25\n300\n")
    with open(os.path.join(out, "PeleLMeX_job_info"), "w") as f:
        f.write("synthetic checkpoint for the extendChk tests\n")
    for lev in range(nlev):
        levdir = os.path.join(out, f"Level_{lev}")
        os.makedirs(levdir, exist_ok=True)
        for name, ncomp, ngrow, nodal in MFS:
            write_mf(levdir, lev, name, ncomp, ngrow, nodal)
    with open(os.path.join(out, "Level_0", "extra_file"), "w") as f:
        f.write("copied verbatim\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
