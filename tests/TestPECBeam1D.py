#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #243: scuff-scatter produced
# all-NaN scattered fields for a 1D-periodic PEC beam (the reporter's
# RoundedBeamUnitCell mesh, lambda = 1 um, normal incidence,
# x-polarization). On this branch the 1D Ewald / GBar-accelerator
# hardening landed with #218 renders the case finite; this locks that
# in on the reporter's exact geometry.
#
# Verifies:
#  1. The reproduction command exits cleanly under sanitizers.
#  2. Every scattered/total field value is finite (was all NaN).
#  3. The scattered field is nonzero on the observation ray.
#  4. PFT energy sanity for a lossless PEC scatterer: PAbs ~ 0 and
#     PExt = PScat > 0.

import math
import os
import subprocess
import sys
import tempfile


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def read_table(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            rows.append([float(x) for x in line.split()])
    return rows


def main():
    if len(sys.argv) != 3:
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-scatter> "
                         f"<RoundedBeamUnitCell.msh>\n")
        return 1
    scuff_scatter = os.path.abspath(sys.argv[1])
    mesh_src = os.path.abspath(sys.argv[2])
    check(os.path.isfile(mesh_src), f"missing mesh file {mesh_src}")

    with tempfile.TemporaryDirectory(prefix="scuff-pecbeam1d.") as tmp:
        mesh = os.path.join(tmp, "RoundedBeamUnitCell.msh")
        with open(mesh_src, "rb") as f:
            data = f.read()
        with open(mesh, "wb") as f:
            f.write(data)

        # reporter's geometry (issue #243)
        with open(os.path.join(tmp, "beam.scuffgeo"), "w") as f:
            f.write("""LATTICE
	VECTOR 1.0  0.0
ENDLATTICE

REGION Exterior           MATERIAL VACUUM
REGION Inner              MATERIAL PEC
SURFACE S1
    MESHFILE RoundedBeamUnitCell.msh
    REGIONS Exterior Inner
ENDSURFACE
""")
        # observation ray below the beam along the reporter's diagonal
        with open(os.path.join(tmp, "ObservePoints.txt"), "w") as f:
            for n in range(12):
                t = n / 11.0
                f.write(f"0.0 {-99.6 + 30.0 * t:.9f} {8.7 + 60.0 * t:.9f}\n")

        env = dict(os.environ)
        env.setdefault("OMP_NUM_THREADS", "2")
        cmd = [scuff_scatter, "--geometry", "beam.scuffgeo",
               "--Lambda", "1",
               "--pwDirection", "0", "0", "-1",
               "--pwPolarization", "1", "0", "0",
               "--EPFile", "ObservePoints.txt",
               "--OPFTFile", "pft"]
        proc = subprocess.run(cmd, cwd=tmp, env=env,
                              capture_output=True, text=True)
        check(proc.returncode == 0,
              f"scuff-scatter failed (exit {proc.returncode}):\n{proc.stdout[-800:]}")

        for name in ("beam.ObservePoints.scattered", "beam.ObservePoints.total"):
            path = os.path.join(tmp, name)
            check(os.path.isfile(path), f"missing output {name}")
            rows = read_table(path)
            check(len(rows) == 12, f"{name}: expected 12 rows, got {len(rows)}")
            for r in rows:
                for v in r:
                    check(math.isfinite(v), f"{name}: non-finite value in row {r}")

        scat = read_table(os.path.join(tmp, "beam.ObservePoints.scattered"))
        max_scat = max(math.hypot(r[3], r[4], r[5]) for r in scat)
        check(max_scat > 1e-6,
              f"scattered field vanishes everywhere (max |E| {max_scat:.3e})")
        print(f"fields finite; max |E_scat| on ray = {max_scat:.4e}")

        # PFT sanity (OPFT: EMTPFT does not support periodic geometries):
        # PEC is lossless -> PAbs ~ 0, PScat > 0.
        # Columns: omega, surface label, PAbs, PScat, 3 forces, 3 torques.
        pft_name = os.path.join(tmp, "pft")
        check(os.path.isfile(pft_name), "missing --OPFTFile output 'pft'")
        rows_pft = []
        with open(pft_name) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                c = line.split()
                rows_pft.append((float(c[0]), c[1],
                                 *[float(x) for x in c[2:]]))
        check(rows_pft, "empty PFT file")
        om, label, pabs, pscat = rows_pft[-1][:4]
        check(abs(om - 2.0 * math.pi) < 1e-4, f"unexpected omega {om}")
        check(pabs <= 1e-3 * pscat, f"PEC absorbs power: PAbs {pabs:.4e}")
        check(pscat > 0.0, f"PEC scattering must be positive: {pscat:.4e}")
        print(f"PFT ok: PAbs={pabs:.3e} PScat={pscat:.3e}")

    print("PASSED: 1D-periodic PEC beam scattering regression (upstream #243)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
