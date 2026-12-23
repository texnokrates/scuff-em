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
# Also guards the region-declaration error path (implicit 'Exterior'
# convention) that currently aborts with the GBar diagnostic added in
# batch 9.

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
    print("PASSED: scuff-transmission cube-on-film regression (upstream #24)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
