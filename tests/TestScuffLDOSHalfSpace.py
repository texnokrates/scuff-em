#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #171: scuff-ldos --HalfSpace with
# --SkipBZIntegration produced all-NaN .DGFs output.
#
# Verifies:
#  1. A PEC half-space via --HalfSpace PEC --SkipBZIntegration reproduces
#     the exact image-method (--GroundPlane) result for all 18 DGF
#     components and both LDOS columns at several heights and two
#     frequencies (independent code paths for the same physics; the
#     polar-branch q2/Jacobian/Bessel-limit bugs all show up here).
#  2. A lossy metallic half-space (eps = -13+0.4i) matches the
#     nonretarded quasi-static image result
#       Im tr G^scat = Im[(eps-1)/(eps+1)] / (32 pi z^3)
#     at Omega=2, z <= 0.01, and gives a positive (enhancing)
#     scattered electric LDOS, with in-plane isotropy at rho=0.
#  3. The issue's own command shape -- an empty .scuffgeo passed via
#     --geometry -- runs cleanly and writes finite numbers.

import math
import os
import subprocess
import sys
import tempfile


def run(binary, args, cwd):
    proc = subprocess.run([binary] + args, cwd=cwd,
                          capture_output=True, text=True)
    return proc


def load_dgfs(path):
    """Return (rows, header_ncol) of a .DGFs file: one entry per data row,
    each entry a list of floats. Blank lines (frequency-block separators)
    are skipped; '#' lines are comments."""
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append([float(x) for x in line.split()])
    return rows


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def main():
    if len(sys.argv) != 2:
        print(f"usage: {sys.argv[0]} /path/to/scuff-ldos")
        return 1
    scuff_ldos = os.path.abspath(sys.argv[1])

    with tempfile.TemporaryDirectory(prefix="scuff-ldos-halfspace-") as tmp:
        # ---- inputs (issue #171 shape: plain point list, real Omegas) ----
        with open(os.path.join(tmp, "EPFile"), "w") as f:
            f.write("0.0 0.0 0.001\n0.0 0.0 0.010\n0.0 0.0 0.100\n")
        with open(os.path.join(tmp, "OmegaValues.dat"), "w") as f:
            f.write("2.0\n6.0\n")
        # the issue used an (empty) geometry file via --geometry
        open(os.path.join(tmp, "HalfSpace.scuffgeo"), "w").close()

        common = ["--EPFile", "EPFile", "--OmegaFile", "OmegaValues.dat",
                  "--SkipBZIntegration", "--RelTol", "1e-7",
                  "--AbsTol", "1e-11"]

        # ---- part 1: PEC half-space vs exact image method ----
        for exe, out in (("PEC", "EPFile.PEC.DGFs"),
                         ("GroundPlane", "EPFile.GroundPlane.DGFs")):
            args = common[:]
            if exe == "PEC":
                args += ["--HalfSpace", "PEC"]
            else:
                args += ["--GroundPlane"]
            p = run(scuff_ldos, args, tmp)
            check(p.returncode == 0, f"scuff-ldos --{exe} failed: {p.stderr[-400:]}")
            check(os.path.exists(os.path.join(tmp, out)),
                  f"missing output {out}")

        im = load_dgfs(os.path.join(tmp, "EPFile.GroundPlane.DGFs"))
        po = load_dgfs(os.path.join(tmp, "EPFile.PEC.DGFs"))
        check(len(im) == len(po) == 6, f"unexpected row counts {len(im)} {len(po)}")

        labels = ["GExx", "GExy", "GExz", "GEyx", "GEyy", "GEyz",
                  "GEzx", "GEzy", "GEzz",
                  "GMxx", "GMxy", "GMxz", "GMyx", "GMyy", "GMyz",
                  "GMzx", "GMzy", "GMzz"]
        worst = 0.0
        for r_im, r_po in zip(im, po):
            z, omega = r_im[2], r_im[3]
            check(abs(z - r_po[2]) < 1e-15 and abs(omega - r_po[3]) < 1e-12,
                  "row misalignment")
            for n, lab in enumerate(labels):
                gi = r_im[7 + 2 * n] + 1j * r_im[8 + 2 * n]
                gp = r_po[7 + 2 * n] + 1j * r_po[8 + 2 * n]
                check(math.isfinite(gp.real) and math.isfinite(gp.imag),
                      f"non-finite half-space {lab} at z={z}")
                if abs(gi) == 0.0:
                    check(abs(gp) < 1e-6 * abs(r_im[7]),
                          f"nonzero half-space {lab} vs zero image at z={z}")
                    continue
                worst = max(worst, abs(gi - gp) / abs(gi))
            for col, name in ((5, "LDOS_e"), (6, "LDOS_m")):
                check(math.isfinite(r_po[col]), f"non-finite {name}")
                rel = abs(r_im[col] - r_po[col]) / abs(r_im[col])
                worst = max(worst, rel)
        check(worst < 5e-4,
              f"PEC half-space deviates from image method by {worst:.3e}")
        print(f"part 1 ok: PEC half-space matches image method "
              f"(worst rel. deviation {worst:.2e})")

        # ---- part 2: lossy metal vs quasi-static image formula ----
        eps = complex(-13.0, 0.4)
        fres = (eps - 1.0) / (eps + 1.0)
        p = run(scuff_ldos, common + ["--HalfSpace", "CONST_EPS_-13+0.4i"], tmp)
        check(p.returncode == 0, f"scuff-ldos lossy failed: {p.stderr[-400:]}")
        ro = load_dgfs(os.path.join(tmp, "EPFile.CONST_EPS_-13+0.4i.DGFs"))
        check(len(ro) == 6, "lossy: unexpected rows")
        # Rows are ordered Omega-major: 0..2 = Omega 2 at z=0.001..0.1.
        # The quasi-static limit holds at Omega=2, z <= 0.01 where the
        # evanescent tail q ~ 1/(2z) >> k0 dominates; with SCUFF's
        # Im-eps-positive convention Im tr G^scat = +Im(f)/(32 pi z^3)
        # (positive = passive enhancement of the electric LDOS).
        for idx in (0, 1):
            r = ro[idx]
            z, omega = r[2], r[3]
            gxx = r[7] + 1j * r[8]
            gyy = r[15] + 1j * r[16]
            gzz = r[23] + 1j * r[24]
            trace = gxx + gyy + gzz
            qs = fres.imag / (32.0 * math.pi * z ** 3)
            check(abs(trace.imag - qs) <= 0.05 * abs(qs),
                  f"lossy Im tr G^scat = {trace.imag:.4e} at z={z},"
                  f" Omega={omega}, quasi-static expects {qs:.4e}")
            ldos_e = (omega / math.pi) * trace.imag
            check(ldos_e > 0.0, "passive lossy half-space must enhance LDOS"
                  f" (got {ldos_e:.3e} at z={z})")
            check(abs(gxx - gyy) < 1e-3 * abs(gxx),
                  "in-plane isotropy broken at rho=0")
        print("part 2 ok: lossy half-space matches the quasi-static image"
              " limit with positive LDOS enhancement")

        # ---- part 3: the issue's command shape (empty --geometry file) ----
        p = run(scuff_ldos, common + ["--geometry", "HalfSpace.scuffgeo",
                                      "--HalfSpace", "CONST_EPS_-13+0.4i"], tmp)
        check(p.returncode == 0, f"issue-shape command failed: {p.stderr[-400:]}")
        for r in load_dgfs(os.path.join(tmp, "EPFile.CONST_EPS_-13+0.4i.DGFs")):
            check(all(math.isfinite(x) for x in r),
                  "non-finite numbers in issue-shape output")
        print("part 3 ok: empty-geometry issue reproduction produces finite output")

        # ---- part 4 (upstream issues #57 / #171-BZ-half): validate the
        # BZ-integrated --HalfSpace route against the exact image method.
        # Historically this route silently TRUNCATED its reciprocal-lattice
        # shell sum at the --MaxEvals-derived cell budget (default 10000 ->
        # real parts of the DGF tens of percent low at small z, matching
        # #57's small-z-only disagreement). Batch 9 added the exhaustion
        # warning; with an adequate budget the route must reproduce the
        # image result. A=20 um, z=0.1 um, Omega=2: the evanescent tail
        # needs |q| <~ 1/(2z) = 5 1/um ~ 16 shells.
        with open(os.path.join(tmp, "lat20.scuffgeo"), "w") as f:
            f.write("LATTICE\n  VECTOR 20 0 0\n  VECTOR 0 20 0\nENDLATTICE\n"
                    "REGION Vacuum MATERIAL VACUUM\n")
        with open(os.path.join(tmp, "EPz1"), "w") as f:
            f.write("0.0 0.0 0.100\n")
        with open(os.path.join(tmp, "Om2"), "w") as f:
            f.write("2.0\n")
        p = run(scuff_ldos, ["--geometry", "lat20.scuffgeo",
                             "--HalfSpace", "PEC",
                             "--EPFile", "EPz1", "--OmegaFile", "Om2",
                             "--FileBase", "bz",
                             "--BZIOrder", "11", "--MaxEvals", "260000",
                             "--RelTol", "1e-7", "--AbsTol", "1e-11"], tmp)
        check(p.returncode == 0, f"scuff-ldos BZ route failed: {p.stderr[-400:]}")

        def load_mixed(path):
            rows = []
            with open(path) as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split()
                    if "DEFAULT" in parts:
                        parts = [x for x in parts if x != "DEFAULT"]
                    try:
                        rows.append([float(x) for x in parts])
                    except ValueError:
                        continue        # header variants etc.
            return rows

        # (the BZ-integrated route writes its DGF columns into the .LDOS file)
        bz = load_mixed(os.path.join(tmp, "bz.PEC.LDOS"))
        check(len(bz) == 1, f"unexpected BZ row count {len(bz)}")
        row = bz[0]
        check(abs(row[2] - 0.100) < 1e-12 and abs(row[3] - 2.0) < 1e-12,
              f"unexpected BZ row layout: {row[:6]}")
        im_row = next(r for r in im
                      if abs(r[2] - 0.100) < 1e-12 and abs(r[3] - 2.0) < 1e-12)
        check(abs(row[5] - im_row[5]) <= 3e-3*abs(im_row[5]),
              f"BZ LDOS_e {row[5]} vs image {im_row[5]}")
        for gi, name in ((7, "GE_xx"), (23, "GE_zz"), (41, "GM_zz")):
            got = complex(row[gi], row[gi+1])
            want = complex(im_row[gi], im_row[gi+1])
            check(abs(got - want) <= 3e-3*abs(want),
                  f"BZ {name}: {got} vs image {want}")
        print("part 4 ok: BZ-integrated --HalfSpace route matches exact image method")

    print("PASSED: scuff-ldos --HalfSpace regression tests (upstream issues #171, #57)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
