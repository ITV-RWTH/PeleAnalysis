#!/usr/bin/env python3
"""Check a checkpoint extended by extendChk against the original.

Usage: check_chk.py IN OUT --dir D --side lo|hi --mode extrude|duplicate
                    --nadd N [--rr 2] [--same OTHER]

Reads the Header and every Level_*/<mf> (VisMF versions 1-4) directly and
checks
  - Header: lines before prob_lo and after the BoxArrays unchanged, prob_lo /
    prob_hi moved by N level-0 cells on the extended side;
  - every valid cell of every MultiFab: original data where the cell lies in
    the original domain (shifted by N for side=lo); in the added part the
    boundary value of the same column (extrude) or the periodic copy
    (duplicate);
  - level nesting: every fine box, coarsened, lies in the level below;
  - all data including ghost cells are finite;
  - all other files are identical.
--same OTHER additionally requires OUT and OTHER to hold identical data
(e.g. serial and MPI runs). Exits 0 on success.
"""

import argparse
import filecmp
import glob
import os
import re
import sys

import numpy as np

BOX_RE = re.compile(r"\(\(([-\d,\s]+)\)\s*\(([-\d,\s]+)\)\s*\(([-\d,\s]+)\)\)")
RD_RE = re.compile(r"\(\((\d+),\s*\(([\d\s]+)\)\),\((\d+),\s*\(([\d\s]+)\)\)\)")


def ints(s):
    return [int(v) for v in s.replace(",", " ").split()]


def dtype_from_rd(nbytes, order):
    return np.dtype((">" if order[0] == 1 else "<") + f"f{nbytes}")


def read_mf(path):
    """Return ncomp, nodal flag and a list of (valid lo, valid hi, grown lo, data[c, j, i])."""
    text = open(path + "_H").read()
    lines = text.splitlines()
    vers, ncomp = int(lines[0]), int(lines[2])
    ngrow = ints(lines[3].strip("()")) if "(" in lines[3] else [int(lines[3])] * 2
    head = text.split("FabOnDisk:")[0]
    boxes = [(ints(a), ints(b), ints(t)) for a, b, t in BOX_RE.findall(head)]
    fods = re.findall(r"FabOnDisk:\s+(\S+)\s+(\d+)", text)
    rd = None
    if vers != 1:
        m = RD_RE.findall(text)
        rd = dtype_from_rd(int(m[-1][2]), ints(m[-1][3]))
    fabs = []
    for (vlo, vhi, _), (fname, off) in zip(boxes, fods):
        with open(os.path.join(os.path.dirname(path), fname), "rb") as df:
            df.seek(int(off))
            if vers == 1:
                hdr = df.readline().decode()
                m = RD_RE.search(hdr)
                dt = dtype_from_rd(int(m.group(3)), ints(m.group(4)))
                b = BOX_RE.search(hdr)
                glo, ghi = ints(b.group(1)), ints(b.group(2))
            else:
                dt = rd
                glo = [v - g for v, g in zip(vlo, ngrow)]
                ghi = [v + g for v, g in zip(vhi, ngrow)]
            shape = (ncomp, ghi[1] - glo[1] + 1, ghi[0] - glo[0] + 1)
            data = np.fromfile(df, dtype=dt, count=int(np.prod(shape))).reshape(shape)
        fabs.append((vlo, vhi, glo, data.astype(np.float64)))
    nodal = bool(boxes) and boxes[0][2][0] == 1
    return ncomp, nodal, fabs


def dense(fabs, ncomp, shape):
    """Valid data of a level on a dense array [c, j, i] (NaN where no box)."""
    a = np.full((ncomp,) + shape, np.nan)
    for vlo, vhi, glo, d in fabs:
        sj = slice(vlo[1] - glo[1], vhi[1] - glo[1] + 1)
        si = slice(vlo[0] - glo[0], vhi[0] - glo[0] + 1)
        a[:, vlo[1] : vhi[1] + 1, vlo[0] : vhi[0] + 1] = d[:, sj, si]
    return a


def read_header(path):
    text = open(os.path.join(path, "Header")).read()
    lines = text.splitlines()
    k = next(
        i
        for i in range(3, len(lines))
        if len(lines[i - 1].split()) == 2 and len(lines[i].split()) == 2
    )
    head = lines[: k - 1]
    lo = [float(v) for v in lines[k - 1].split()]
    hi = [float(v) for v in lines[k].split()]
    rest = "\n".join(lines[k + 1 :])
    nlev = int(lines[1]) + 1
    grids, pos = [], 0
    for _ in range(nlev):
        end = rest.index("\n)", pos) + 2
        grids.append([(ints(a), ints(b)) for a, b, _ in BOX_RE.findall(rest[pos:end])])
        pos = end
    return head, lo, hi, grids, rest[pos:].strip()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--dir", type=int, required=True)
    ap.add_argument("--side", required=True)
    ap.add_argument("--mode", required=True)
    ap.add_argument("--nadd", type=int, required=True)
    ap.add_argument("--rr", type=int, default=2)
    ap.add_argument("--same", default=None)
    a = ap.parse_args()
    d, hi_side, dup = a.dir, a.side == "hi", a.mode == "duplicate"
    errors = []

    hin, loin, hiin, gin, tin = read_header(a.inp)
    hout, loout, hiout, gout, tout = read_header(a.out)
    if hin != hout or tin != tout:
        errors.append("Header lines other than prob_lo/prob_hi/BoxArrays changed")
    n0 = [max(b[1][dd] for b in gin[0]) + 1 for dd in range(2)]
    dx0 = (hiin[d] - loin[d]) / n0[d]
    exp_lo, exp_hi = list(loin), list(hiin)
    if hi_side:
        exp_hi[d] += a.nadd * dx0
    else:
        exp_lo[d] -= a.nadd * dx0
    if not (np.allclose(loout, exp_lo, rtol=1e-14) and np.allclose(hiout, exp_hi, rtol=1e-14)):
        errors.append(f"prob_lo/prob_hi {loout} {hiout}, expected {exp_lo} {exp_hi}")

    nlev = len(gin)
    for lev in range(nlev):
        r = a.rr**lev
        nold, nadd = n0[d] * r, a.nadd * r
        shp_out = [n0[0] * r, n0[1] * r]
        shp_out[d] += nadd
        olo = 0 if hi_side else nadd
        # nesting
        if lev > 0:
            mask = np.zeros(tuple(s // a.rr for s in shp_out[::-1]), bool)
            for lo, hi in gout[lev - 1]:
                mask[lo[1] : hi[1] + 1, lo[0] : hi[0] + 1] = True
            for lo, hi in gout[lev]:
                if not mask[lo[1] // a.rr : hi[1] // a.rr + 1, lo[0] // a.rr : hi[0] // a.rr + 1].all():
                    errors.append(f"level {lev} box {lo}-{hi} not inside level {lev - 1}")
        for h in sorted(glob.glob(os.path.join(a.inp, f"Level_{lev}", "*_H"))):
            name = os.path.basename(h)[:-2]
            rel = os.path.join(f"Level_{lev}", name)
            nc, nodal, fin = read_mf(os.path.join(a.inp, rel))
            nco, nodalo, fout = read_mf(os.path.join(a.out, rel))
            if nco != nc or nodalo != nodal:
                errors.append(f"{rel}: ncomp or index type changed")
                continue
            e = 1 if nodal else 0
            Din = dense(fin, nc, (n0[1] * r + e, n0[0] * r + e))
            Dout = dense(fout, nc, (shp_out[1] + e, shp_out[0] + e))
            if any(not np.isfinite(f[3]).all() for f in fout):
                errors.append(f"{rel}: non-finite values (incl. ghost cells)")
            # expected value for every valid out cell
            Din_d = np.moveaxis(Din, 2 - d, 1)  # axis 1 = direction d
            Dout_d = np.moveaxis(Dout, 2 - d, 1)
            nerr = 0
            for jo in range(Dout_d.shape[1]):
                jr = jo - olo  # index relative to the original domain
                tile_edge = dup and nodal and jr % nold == 0 and (jr >= nold if hi_side else jr <= 0)
                if tile_edge:
                    # Node shared by two copies: the one written last (nearer
                    # the original) wins where it has data, the other fills in
                    order = [nold, 0] if hi_side else [0, nold]
                elif 0 <= jr <= nold - 1 + e:
                    order = [jr]
                elif dup:
                    order = [jr % nold]
                else:
                    order = [(nold - 1 + e) if hi_side else 0]
                got = Dout_d[:, jo, :]
                exp = Din_d[:, order[0], :]
                for alt in order[1:]:
                    exp = np.where(np.isnan(exp), Din_d[:, alt, :], exp)
                have = ~np.isnan(got)
                if np.isnan(exp[have]).any() or not np.array_equal(got[have], exp[have]):
                    nerr += 1
            if nerr:
                errors.append(f"{rel}: {nerr} rows differ from the expected values")
            print(f"{rel}: {len(fin)} -> {len(fout)} boxes, {nc} comps{', nodal' if nodal else ''}")
            if a.same:
                _, _, fsame = read_mf(os.path.join(a.same, rel))
                Dsame = dense(fsame, nc, (shp_out[1] + e, shp_out[0] + e))
                if not np.array_equal(np.nan_to_num(Dout, nan=-1e300), np.nan_to_num(Dsame, nan=-1e300)):
                    errors.append(f"{rel}: differs from {a.same}")

    # other files
    for root, _, files in os.walk(a.inp):
        for f in files:
            p = os.path.relpath(os.path.join(root, f), a.inp)
            if p == "Header" or re.match(r"Level_\d+/.+_(H|D_\d+)$", p):
                continue
            if not filecmp.cmp(os.path.join(a.inp, p), os.path.join(a.out, p), shallow=False):
                errors.append(f"{p} not copied verbatim")

    for e in errors:
        print("FAIL:", e)
    print("PASS" if not errors else "FAIL")
    return 0 if not errors else 1


if __name__ == "__main__":
    sys.exit(main())
