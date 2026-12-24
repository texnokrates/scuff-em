#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #24 (2015: scuff-transmission SIGSEGV
# during GBarV/accelerator assembly for a periodic nanocube array on a thin
# film). The original crash lived in DestroyGBarAccelerator code that the
# #217/#218-era rework replaced, and the reporter's files were never
# attached, so this test locks the issue CLASS instead: a 2D-periodic
# cube-on-film unit cell (closed dielectric cubes on a closed lossy-metal
# film, both meshes vendored) must run to completion under scuff-
# transmission at normal incidence and produce physical amplitudes:
#   - near-zero transmission through the metal film,
#   - |r| close to 1,
#   - vanishing cross-polarization at normal incidence on the square
#     lattice,
#   - all output columns finite.
# Part 2 (issue #64): free-standing Ge nanodisk array; monitors now auto-
# place one wavelength beyond the bounding box, calibrated with a
# near-invisible disk and asserted energy-physical (T,R in [0,1] within
# tolerance, T+R <= 1+tol) at Lambda = 8, 10 um on a 12 um pitch.

import math
import os
import subprocess
import sys


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def main():
    if len(sys.argv) != 3:
        print(f"usage: {sys.argv[0]} <scuff-transmission> <tests-dir>")
        return 2
    scuff_trans = os.path.abspath(sys.argv[1])
    tdir = os.path.abspath(sys.argv[2])

    import tempfile
    with tempfile.TemporaryDirectory(prefix="scuff-transmission-") as tmp:
        for f in ("CubeOnFilm_film.msh", "CubeOnFilm_cube.msh"):
            src = os.path.join(tdir, f)
            check(os.path.exists(src), f"missing vendored mesh {f}")
            with open(src) as fin, open(os.path.join(tmp, f), "w") as fout:
                fout.write(fin.read())
        with open(os.path.join(tmp, "cof.scuffgeo"), "w") as f:
            f.write(
                "LATTICE\n"
                "\tVECTOR 0.3 0\n"
                "\tVECTOR 0 0.3\n"
                "ENDLATTICE\n\n"
                "REGION Exterior MATERIAL VACUUM\n"
                "REGION Film    MATERIAL CONST_EPS_-100+5i\n"
                "REGION Cube    MATERIAL CONST_EPS_12+0.1i\n\n"
                "SURFACE FilmSurface\n"
                "\tMESHFILE CubeOnFilm_film.msh\n"
                "\tREGIONS Exterior Film\n"
                "ENDSURFACE\n\n"
                "SURFACE CubeSurface\n"
                "\tMESHFILE CubeOnFilm_cube.msh\n"
                "\tREGIONS Exterior Cube\n"
                "ENDSURFACE\n"
            )
        with open(os.path.join(tmp, "Ls.txt"), "w") as f:
            f.write("1.0\n1.5\n")

        cmd = [scuff_trans, "--geometry", "cof.scuffgeo",
               "--LambdaFile", "Ls.txt", "--FileBase", "T"]
        env = dict(os.environ)
        env.setdefault("OMP_NUM_THREADS", "2")
        proc = subprocess.run(cmd, cwd=tmp, env=env,
                              capture_output=True, text=True)
        check(proc.returncode == 0,
              f"scuff-transmission failed: {proc.stdout[-400:]} {proc.stderr[-400:]}")
        out = os.path.join(tmp, "T.transmission")
        check(os.path.exists(out), "missing T.transmission")

        rows = []
        with open(out) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                rows.append([float(x) for x in line.split()])
        check(len(rows) == 2, f"expected 2 lambda rows, got {len(rows)}")
        for row in rows:
            check(all(math.isfinite(x) for x in row), "non-finite column")
            t_up, tm_up = row[2], row[4]         # upward flux (TE, TM)
            a_te = row[6]                        # |a_Upper(TE->TE)|
            x1, x2 = row[8], row[10]             # TE->TM, TM->TE cross pol
            # opaque lossy film: transmission fluxes tiny (magnitudes;
            # the downward flux columns carry sign-encoded direction and
            # are not compared here)
            check(abs(t_up) < 1e-4 and abs(tm_up) < 1e-4,
                  f"unexpected transmission {t_up},{tm_up}")
            # reflection amplitude near unity (lossy metal mirror)
            check(0.95 < a_te <= 1.05, f"|r_TE|={a_te}, expected ~1")
            # mirror symmetry of the square lattice at normal incidence:
            # cross-polarized amplitudes vanish
            check(abs(x1) < 0.05 and abs(x2) < 0.05,
                  f"unexpected cross-polarization {x1},{x2}")
    # ---- part 2 (upstream issue #64): free-standing Ge nanodisk array,
    # unphysical T/R caused by near-field monitor planes. Defaults now
    # place the flux monitors one free-space wavelength beyond the
    # geometry bounding box: assert energy-physical fluxes (T,R within
    # [0,1], T+R <= 1+tol) away from Rayleigh anomalies, plus a
    # near-invisible-disk calibration (T=1, R=0 to 3e-3).
    with tempfile.TemporaryDirectory(prefix="scuff-transmission-64-") as tmp:
        src = os.path.join(tdir, "GeDiskArray.msh")
        check(os.path.exists(src), "missing vendored GeDiskArray.msh")
        with open(src) as fin, open(os.path.join(tmp, "disk.msh"), "w") as fout:
            fout.write(fin.read())
        geo = ("LATTICE\n\tVECTOR 12 0\n\tVECTOR 0 12\nENDLATTICE\n\n"
               "REGION Exterior MATERIAL VACUUM\n"
               "REGION Disk     MATERIAL %s\n\n"
               "SURFACE DiskSurface\n\tMESHFILE disk.msh\n"
               "\tREGIONS Exterior Disk\nENDSURFACE\n")

        def run_disks(mat, base):
            with open(os.path.join(tmp, "d.scuffgeo"), "w") as f:
                f.write(geo % mat)
            with open(os.path.join(tmp, "Ls.txt"), "w") as f:
                f.write("8.0\n10.0\n")
            cmd = [scuff_trans, "--geometry", "d.scuffgeo",
                   "--LambdaFile", "Ls.txt", "--FileBase", base]
            proc = subprocess.run(cmd, cwd=tmp, env=env,
                                  capture_output=True, text=True)
            check(proc.returncode == 0,
                  f"scuff-transmission disk run failed: {proc.stderr[-300:]}")
            rows = []
            with open(os.path.join(tmp, f"{base}.transmission")) as f:
                for line in f:
                    line = line.strip()
                    if line and not line.startswith("#"):
                        rows.append([float(x) for x in line.split()])
            return rows

        # calibration: index-matched disk = vacuum
        for row in run_disks("CONST_EPS_1.000001", "clear"):
            t = row[2]
            r = row[3] + 1.0
            check(abs(t - 1.0) < 3e-3 and abs(r) < 3e-3,
                  f"monitor-plane calibration off: T={t} R={r}")

        for row in run_disks("CONST_EPS_16.8+0.01i", "ge"):
            t, r = row[2], row[3] + 1.0
            check(all(math.isfinite(x) for x in row), "non-finite column")
            check(-1e-3 <= t <= 1.0 + 2e-2, f"unphysical transmission T={t}")
            check(-1e-3 <= r <= 1.0 + 2e-2, f"unphysical reflection R={r}")
            check(t + r <= 1.0 + 2e-2,
                  f"energy violation T+R={t + r:.4f} for a passive array")
    print("PASSED: scuff-transmission regressions (upstream #24, #64)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
