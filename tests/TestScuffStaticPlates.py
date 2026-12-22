#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #120: scuff-static returned
# potentials shifted by a constant ~+1.0 (the 0 V plate read
# 1.000120 V, the 1 V plate 2.020082 V, the midpoint 1.428543 V) for
# the reporter's parallel-plate geometry. On this branch the reported
# values are gauge-correct: each conductor interior reproduces its
# imposed potential. The midpoint (~0.43) is physical, not a bug:
# two finite isolated plates held at 0 V and 1 V against a V->0
# far field carry net charge, which legitimately breaks the naive
# V(y) = 1 - V(-y) mirror symmetry (that transform would flip the
# far-field reference to V->1).
#
# Guards: conductor-interior readback (the actual #120 symptom),
# monotonic finite profile along the axis, and clean exit.

import math
import os
import subprocess
import sys
import tempfile


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def main():
    if len(sys.argv) != 3:
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-static> "
                         f"<ParallelPlates.msh>\n")
        return 1
    scuff_static = os.path.abspath(sys.argv[1])
    mesh_src = os.path.abspath(sys.argv[2])
    check(os.path.isfile(mesh_src), f"missing mesh {mesh_src}")

    with tempfile.TemporaryDirectory(prefix="scuff-plates.") as tmp:
        # the reporter's setup: two 1x1x0.01 plate boxes at y = -+0.5
        with open(os.path.join(tmp, "plate.msh"), "wb") as f:
            f.write(open(mesh_src, "rb").read())
        with open(os.path.join(tmp, "parallel_plates.scuffgeo"), "w") as f:
            f.write("OBJECT LeftPlate\n"
                    "  MESHFILE plate.msh\n"
                    "  DISPLACED 0 -0.5 0\n"
                    "ENDOBJECT\n\n"
                    "OBJECT RightPlate\n"
                    "  MESHFILE plate.msh\n"
                    "  DISPLACED 0 0.5 0\n"
                    "ENDOBJECT\n")
        with open(os.path.join(tmp, "potentials"), "w") as f:
            f.write("LeftPlate 0.0\nRightPlate 1.0\n")
        # probe axis: inside each conductor, in-gap, and beyond both
        with open(os.path.join(tmp, "EP"), "w") as f:
            f.write("0.0 -0.5 0.0\n0.0 -0.25 0.0\n0.0 0.0 0.0\n"
                    "0.0 0.25 0.0\n0.0 0.5 0.0\n0.0 2.0 0.0\n")

        env = dict(os.environ)
        env.setdefault("OMP_NUM_THREADS", "2")
        p = subprocess.run(
            [scuff_static, "--Geometry", "parallel_plates.scuffgeo",
             "--PotentialFile", "potentials", "--EPFile", "EP",
             "--FileBase", "plates"],
            cwd=tmp, env=env, capture_output=True, text=True)
        check(p.returncode == 0,
              f"scuff-static failed (exit {p.returncode}):\n{p.stderr[-600:]}")

        rows = []
        with open(os.path.join(tmp, "plates.EP.out")) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                c = line.split()
                rows.append((float(c[1]), float(c[3])))
        check(len(rows) == 6, f"expected 6 rows, got {len(rows)}")
        for y, phi in rows:
            check(math.isfinite(phi), f"non-finite potential at y={y}")

        phi_left = rows[0][1]   # inside 0 V conductor
        phi_right = rows[4][1]  # inside 1 V conductor
        check(abs(phi_left) < 0.05,
              f"0 V plate reads {phi_left:.4f} (the #120 gauge defect)")
        check(abs(phi_right - 1.0) < 0.05,
              f"1 V plate reads {phi_right:.4f} (the #120 gauge defect)")

        # monotonic 0 -> 1 profile along +y through the gap
        axis = [phi for y, phi in rows[:5]]
        for a, b in zip(axis, axis[1:]):
            check(b >= a - 1e-3, f"potential not monotonic on axis: {axis}")
        check(-0.05 < axis[0] < axis[2] < axis[4] < 1.05,
              f"implausible potential profile {axis}")
        # far outside both plates the potential decays toward 0
        check(0.0 < rows[5][1] < 0.6,
              f"far-field potential not decaying: {rows[5][1]:.4f}")
        print(f"plates ok: V(left)={phi_left:.5f} V(right)={phi_right:.5f} "
              f"V(mid)={rows[2][1]:.4f}")

    print("PASSED: scuff-static parallel-plate gauge regression (upstream #120)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
