"""Exact restart check for the vtk raw format (I3/F6).

Compares, file by file and byte by byte, the OUTPUT/ tree of an uninterrupted
run with the OUTPUT/ tree of a run that stopped half way and restarted
(newrun=false). vtk raw stores every value with all its bits, so the two trees
must be identical: the solutions written along the way (numbered files), the
final solution with its TIME, and residual-history.dat, whose first column is
the global iteration counter. Logs are not compared.

The block files of a vtk output take in turn two sets of names, vtk/<block>.vts
and vtk/<block>.b.vts (ORION writes the set that the .vtm does not list), so
two runs that wrote an output a different number of times end on different
sets. The comparison takes <block>.b.vts as <block>.vts, and the .vtm without
the set: a DataSet of the second set, file="vtk/fieldBlock1.b.vts" with the
name of its block, name="Block1" (the end of the name of the file), as
file="vtk/fieldBlock1.vts"; another name is compared as written. A tree that
holds both sets of a block fails.

Usage: python check_restart_vtk.py <OUTPUT of the full run> <OUTPUT of the restarted run> [<file> ...]
With files (paths relative to OUTPUT/, a block file by its name of the first set), only those are compared, and each
must be in both trees.
Exit 0 = pass, 1 = fail.
"""
import re
import sys
from pathlib import Path

full, rest = Path(sys.argv[1]), Path(sys.argv[2])
only = sys.argv[3:]
SECOND = re.compile(r"\.b\.vts$")
DATASET = re.compile(rb"<DataSet\b[^>]*>")


def tree(root):
    """The files of root as {name without the set: path}; the names of both sets of a block, if any."""
    files, both = {}, []
    for p in sorted(root.rglob("*")):
        if not p.is_file() or p.name.endswith(".log"):
            continue
        name = SECOND.sub(".vts", p.relative_to(root).as_posix())
        if name in files:
            both.append(name)
        files[name] = p
    return files, both


def content(path):
    """The bytes of a file; those of a .vtm without the set of its block files."""
    data = path.read_bytes()
    if path.suffix != ".vtm":
        return data

    def first_set(m):
        # A file of the second set with the name of its block (the end of the name of the file without .b.vts, as the
        # ORION reader takes it) is that file of the first set; another name is left, to differ
        return re.sub(rb'file="([^"]*?)([^"/]+)\.b\.vts"\s+name="\2"', rb'file="\1\2.vts"', m.group(0))

    return DATASET.sub(first_set, data)


(a, both_a), (b, both_b) = tree(full), tree(rest)
if only:
    both_a = [n for n in both_a if n in only]
    both_b = [n for n in both_b if n in only]
    for name in only:
        a.setdefault(name, None)
        b.setdefault(name, None)
    a = {n: p for n, p in a.items() if n in only}
    b = {n: p for n, p in b.items() if n in only}
if not a:
    print(f"Restart (vtk raw): FAIL — no output in {full}")
    sys.exit(1)
fail = False
for root, both in ((full, both_a), (rest, both_b)):
    for name in both:
        print(f"  both sets of block files in {root}: {name}")
        fail = True
for name in sorted(a.keys() - b.keys()):
    print(f"  missing after the restart: {name}")
    fail = True
for name in sorted(b.keys() - a.keys()):
    print(f"  only after the restart:    {name}")
    fail = True
for name in sorted(a.keys() & b.keys()):
    if a[name] is None or b[name] is None:
        print(f"  missing in {full if a[name] is None else rest}: {name}")
        fail = True
    elif content(a[name]) != content(b[name]):
        print(f"  differs:                   {name}")
        fail = True
if fail:
    print("Restart (vtk raw): FAIL — the restarted run does not reproduce the uninterrupted one bit for bit")
    sys.exit(1)
print(f"Restart (vtk raw): ok — {len(a)} output files identical bit for bit")
sys.exit(0)
