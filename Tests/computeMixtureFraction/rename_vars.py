#!/usr/bin/env python3
"""
rename_vars.py <plt_dir> <mechanism.yaml>

Replaces the placeholder variable names s<i> written by generateTestPlt in the
plotfile Header with Y(<species i>), species in mechanism order. Only the name
lines (lines 3 .. 2+nComp of the Header) are touched.
"""
import os
import sys

from make_inputs import species_list


def main():
    if len(sys.argv) != 3:
        sys.exit("Usage: rename_vars.py <plt_dir> <mechanism.yaml>")
    hdr = os.path.join(sys.argv[1], "Header")
    species = species_list(sys.argv[2])
    lines = open(hdr).read().split("\n")
    ncomp = int(lines[1])
    for k in range(ncomp):
        name = lines[2 + k].strip()
        if not name.startswith("s"):
            sys.exit(f"Unexpected variable name {name!r} in {hdr}")
        lines[2 + k] = f"Y({species[int(name[1:])]})"
    open(hdr, "w").write("\n".join(lines))


if __name__ == "__main__":
    main()
