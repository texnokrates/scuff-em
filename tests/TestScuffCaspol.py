#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #223 (scuff-caspol --geometry: all-NaN
# Casimir-Polder output). Two locked behaviors:
#  1. The reporter's original open single-sided PEC plate attachments
#     (UnitPlate_52.msh + CasPolPlate_Open.scuffgeo + EPFile) must now fail
#     with the *named* singular-matrix diagnostic (their model is genuinely
#     underdetermined), with no crash and no silent NaN output.
#  2. A closed PEC plate box (CasPolBox.msh) must produce fully finite
#     .byXi rows: this exercises the two-point GetDyadicGFs path whose
#     complex-stride wrapper bug (double[6] buffer wrapped as LHM_COMPLEX)
#     previously corrupted/garbage'd every evaluation on that path.

import math
import os
import subprocess
import sys


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def run_exe(exe, args, cwd):
    env = dict(os.environ)
    env.setdefault("OMP_NUM_THREADS", "2")
    return subprocess.run([exe, *args], cwd=cwd, env=env,
                          capture_output=True, text=True)


def main():
    if len(sys.argv) != 3:
        print(f"usage: {sys.argv[0]} <scuff-caspol> <tests-dir>")
        return 2
    caspol = os.path.abspath(sys.argv[1])
    tdir = os.path.abspath(sys.argv[2])

    import tempfile
    with tempfile.TemporaryDirectory(prefix="scuff-caspol-") as tmp:
        for f in ("UnitPlate_52.msh", "CasPolPlate_Open.scuffgeo", "EPFile",
                  "CasPolBox.msh", "CasPolBox.scuffgeo"):
            src = os.path.join(tdir, f)
            check(os.path.exists(src), f"missing asset {f}")
            with open(src) as fin, open(os.path.join(tmp, f), "w") as fout:
                fout.write(fin.read())

        # (1) reporter's open plate: clean named singular error, no crash
        p = run_exe(caspol, ["--geometry", "CasPolPlate_Open.scuffgeo",
                             "--EPFile", "EPFile", "--Atom", "Rb",
                             "--BZIMethod", "TC", "--BZIOrder", "5",
                             "--FileBase", "open"], tmp)
        out = p.stdout + p.stderr
        check(p.returncode != 0, "open-plate run unexpectedly succeeded")
        check("received signal" not in out and "Sanitizer" not in out,
              f"crash (not clean error) on open plate:\n{out[-500:]}")
        check("singular" in out.lower(),
              f"missing singular-matrix diagnostic:\n{out[-500:]}")
        print("part 1 ok: open plate -> named singular error, no crash/NaN")

        # (2) closed box plate: finite outputs through the two-point DGF path
        p = run_exe(caspol, ["--geometry", "CasPolBox.scuffgeo",
                             "--EPFile", "EPFile", "--Atom", "Rb",
                             "--xi", "1.0",
                             "--BZIMethod", "TC", "--BZIOrder", "4",
                             "--FileBase", "box"], tmp)
        out = p.stdout + p.stderr
        check("received signal" not in out, f"crash on closed plate:\n{out[-400:]}")
        byxi = os.path.join(tmp, "box.byXi")
        check(os.path.exists(byxi), "missing box.byXi")
        rows = []
        with open(byxi) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                rows.append([float(x) for x in line.split()])
        check(len(rows) >= 8, f"too few .byXi rows: {len(rows)}")
        for row in rows:
            for v in row[4:]:   # polarizability + CP potential columns
                check(math.isfinite(v), f"non-finite column: {row}")
        print(f"part 2 ok: closed plate -> {len(rows)} finite .byXi rows")

    print("PASSED: scuff-caspol regressions (upstream #223)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
