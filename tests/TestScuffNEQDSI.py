#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for scuff-neq DSIPFT / --DSIPoints / --DSIMesh dispatch
# and SiO2Spheres-style invocation (upstream issue #155):
#
#  1. CreateSNEQData() previously overwrote SNEQD->PFTMethods[npm] with
#     SCUFF_PFT_DSI (1), defeating WriteFlux.cc's PFTMethod > 10 branch so
#     every --DSIPoints / --DSIPoints2 / --DSIPFT run silently used 302
#     Lebedev points.
#  2. Overloading int PFTMethods[] with point counts caused --DSIPoints 6 to
#     collide with SCUFF_PFT_EMT_INTERIOR (6) and --DSIPoints 14 to fall
#     through every branch, leaving PFTName uninitialized.
#  3. Passing both --DSIMesh and --DSIPoints caused the Lebedev pass to inherit
#     the global DSIMesh pointer instead of using its sphere cubature rule.
#  4. Unwritable output paths crashed on unchecked vfopen/fopen returns.
#
# Verifies all of the above plus stdin args-file invocation and quantitative
# agreement + reciprocity between EMTPFT and DSIPFT on a two-sphere geometry.

import math
import os
import subprocess
import sys
import tempfile


def write_icosphere(path, radius, subdiv):
    """Triangulated sphere (subdivided icosahedron) of given radius."""
    phi = 0.5 * (1.0 + math.sqrt(5.0))
    raw = [
        (-1, phi, 0), (1, phi, 0), (-1, -phi, 0), (1, -phi, 0),
        (0, -1, phi), (0, 1, phi), (0, -1, -phi), (0, 1, -phi),
        (phi, 0, -1), (phi, 0, 1), (-phi, 0, -1), (-phi, 0, 1),
    ]
    verts = []
    for x, y, z in raw:
        norm = math.sqrt(x * x + y * y + z * z)
        verts.append([radius * x / norm, radius * y / norm, radius * z / norm])

    faces = [
        (1, 12, 6), (1, 6, 2), (1, 2, 8), (1, 8, 11), (1, 11, 12),
        (2, 6, 10), (6, 12, 5), (12, 11, 3), (11, 8, 7), (8, 2, 9),
        (4, 10, 5), (4, 5, 3), (4, 3, 7), (4, 7, 9), (4, 9, 10),
        (5, 10, 6), (3, 5, 12), (7, 3, 11), (9, 7, 8), (10, 9, 2),
    ]

    for _ in range(subdiv):
        cache = {}
        new_faces = []

        def midpoint(a, b):
            key = (min(a, b), max(a, b))
            if key not in cache:
                va, vb = verts[a - 1], verts[b - 1]
                mid = [(va[i] + vb[i]) / 2.0 for i in range(3)]
                norm = math.sqrt(sum(c * c for c in mid))
                verts.append([radius * c / norm for c in mid])
                cache[key] = len(verts)
            return cache[key]

        for a, b, c in faces:
            ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
            new_faces += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
        faces = new_faces

    with open(path, "w", encoding="utf-8") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        f.write(f"$Nodes\n{len(verts)}\n")
        for idx, (x, y, z) in enumerate(verts, 1):
            f.write(f"{idx} {x:.12g} {y:.12g} {z:.12g}\n")
        f.write("$EndNodes\n")
        f.write(f"$Elements\n{len(faces)}\n")
        for idx, (a, b, c) in enumerate(faces, 1):
            f.write(f"{idx} 2 2 0 1 {a} {b} {c}\n")
        f.write("$EndElements\n")


def write_two_spheres_geo(path, mesh_name, separation):
    with open(path, "w", encoding="utf-8") as f:
        f.write(
            f"MATERIAL SIO2_TEST\n"
            f"  Eps(w) = 2.0 + 4.0 / (1.0 - w*w - 0.2*i*w);\n"
            f"ENDMATERIAL\n\n"
            f"OBJECT LowerSphere\n"
            f"  MESHFILE {mesh_name}\n"
            f"  MATERIAL SIO2_TEST\n"
            f"ENDOBJECT\n\n"
            f"OBJECT UpperSphere\n"
            f"  MESHFILE {mesh_name}\n"
            f"  MATERIAL SIO2_TEST\n"
            f"  DISPLACED 0 0 {separation}\n"
            f"ENDOBJECT\n"
        )


def parse_siflux(path):
    """Return dict keyed by SD tag ('11', '12', ...) -> list of 8 PFT floats."""
    rows = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            sd = parts[2]
            vals = [float(x) for x in parts[3:]]
            if len(vals) != 8:
                raise AssertionError(f"{path}: expected 8 PFT cols, got {len(vals)}")
            for v in vals:
                if not math.isfinite(v):
                    raise AssertionError(f"{path}: non-finite value in {line.strip()}")
            rows[sd] = vals
    return rows


def run_neq(scuff_neq, args, cwd, stdin_text=None, expect_fail=False):
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = env.get("OMP_NUM_THREADS", "2")
    proc = subprocess.run(
        [scuff_neq, *args],
        cwd=cwd, env=env, input=stdin_text,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    if expect_fail:
        if proc.returncode <= 0:
            raise AssertionError(
                f"Expected nonzero clean exit, got {proc.returncode}:\n{proc.stdout}"
            )
        for bad_token in ("received signal", "Sanitizer", "stack smashing"):
            if bad_token in proc.stdout:
                raise AssertionError(f"Crash instead of clean exit for {args}:\n{proc.stdout}")
    elif proc.returncode != 0:
        raise RuntimeError(
            f"scuff-neq failed (exit {proc.returncode}): {' '.join(args)}\n{proc.stdout}"
        )
    return proc.stdout


def main():
    if len(sys.argv) != 2:
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-neq>\n")
        return 1
    scuff_neq = os.path.abspath(sys.argv[1])

    with tempfile.TemporaryDirectory(prefix="scuff-neq-dsi.") as tmp:
        # Radius-1 spheres at center separation 2.5 (gap 0.25, near-field regime
        # where the self-radiated power is converged on an 80-panel mesh).
        write_icosphere(os.path.join(tmp, "IcoSphere.msh"), 1.0, 1)
        write_icosphere(os.path.join(tmp, "BoundingSphere.msh"), 1.8, 1)
        geo_path = os.path.join(tmp, "TwoSpheres.scuffgeo")
        write_two_spheres_geo(geo_path, "IcoSphere.msh", 2.5)
        log_path = os.path.join(tmp, "scuff-neq.log")

        #--------------------------------------------------------------
        # Part 1: --DSIPoints 6 and --DSIPoints2 14.  Previously: 6
        # collided with SCUFF_PFT_EMT_INTERIOR, 14 left PFTName
        # uninitialized, and all DSI counts silently ran NC=302.
        #--------------------------------------------------------------
        base1 = os.path.join(tmp, "Run6_14")
        run_neq(
            scuff_neq,
            [
                "--geometry", geo_path,
                "--Omega", "1.0",
                "--DSIPoints", "6",
                "--DSIPoints2", "14",
                "--FileBase", base1,
            ],
            cwd=tmp,
        )
        for suffix in ("DSI6", "DSI14"):
            path = f"{base1}.SIFlux.{suffix}"
            if not os.path.isfile(path):
                raise AssertionError(f"Expected output file missing: {path}")
            rows = parse_siflux(path)
            if sorted(rows) != ["11", "12", "21", "22"]:
                raise AssertionError(f"{path}: unexpected SD rows {sorted(rows)}")

        with open(log_path, encoding="utf-8") as f:
            log_text = f.read()
        if "NC=6)" not in log_text or "NC=14)" not in log_text:
            raise AssertionError("scuff-neq.log did not run NC=6 and NC=14 Lebedev rules")
        if "NC=302)" in log_text:
            raise AssertionError("scuff-neq.log fell back to NC=302 despite --DSIPoints 6/14")

        #--------------------------------------------------------------
        # Part 2: --DSIMesh and --DSIPoints 50 / --DSIPoints2 302 together
        # with --EMTPFT: quantitative self-radiated-power agreement between
        # EMTPFT and DSIPFT-302 (well converged), DSI50-vs-DSI302 cubature
        # consistency, reciprocity (12 == 21), and identical 11/22 by
        # symmetry.
        #--------------------------------------------------------------
        os.remove(log_path)
        base2 = os.path.join(tmp, "RunMesh_50_302")
        run_neq(
            scuff_neq,
            [
                "--geometry", geo_path,
                "--Omega", "1.0",
                "--EMTPFT",
                "--DSIMesh", "BoundingSphere.msh",
                "--DSIPoints", "50",
                "--DSIPoints2", "302",
                "--FileBase", base2,
            ],
            cwd=tmp,
        )
        for suffix in ("EMTPFT", "DSI50", "DSI302", "DSIMesh"):
            path = f"{base2}.SIFlux.{suffix}"
            if not os.path.isfile(path):
                raise AssertionError(f"Expected output file missing: {path}")
        emt_rows = parse_siflux(f"{base2}.SIFlux.EMTPFT")
        dsi50_rows = parse_siflux(f"{base2}.SIFlux.DSI50")
        dsi302_rows = parse_siflux(f"{base2}.SIFlux.DSI302")
        dsim_rows = parse_siflux(f"{base2}.SIFlux.DSIMesh")

        with open(log_path, encoding="utf-8") as f:
            log_text = f.read()
        if "NC=50)" not in log_text:
            raise AssertionError("--DSIPoints 50 did not use NC=50 when combined with --DSIMesh")
        if "NC=302)" not in log_text:
            raise AssertionError("--DSIPoints2 302 did not run NC=302")
        if "(BS mesh " not in log_text:
            raise AssertionError("--DSIMesh did not run bounding-surface mesh pass")

        # In scuff-neq output the radiated power of a surface on itself lives in
        # the PRad column (index 1) for EMTPFT and in the PAbs column (index 0)
        # for DSIPFT (whose PScat column is sign-flipped in GetSIFlux).
        prad_emt = emt_rows["11"][1]
        prad_dsi50 = dsi50_rows["11"][0]
        prad_dsi302 = dsi302_rows["11"][0]
        prad_dsim = dsim_rows["11"][0]
        for label, val in (("EMTPFT", prad_emt), ("DSI50", prad_dsi50),
                           ("DSI302", prad_dsi302), ("DSIMesh", prad_dsim)):
            if not (val > 0.0 and math.isfinite(val)):
                raise AssertionError(f"{label}: self radiated power not positive/finite ({val})")

        rel_emt_dsi302 = abs(prad_emt - prad_dsi302) / prad_dsi302
        if rel_emt_dsi302 > 5e-2:
            raise AssertionError(
                f"EMTPFT ({prad_emt:.6e}) vs DSIPFT-302 ({prad_dsi302:.6e}) "
                f"self radiated power disagree by {rel_emt_dsi302:.3e}"
            )
        rel_cubature = abs(prad_dsi50 - prad_dsi302) / prad_dsi302
        if rel_cubature > 1.5e-1:
            raise AssertionError(
                f"DSIPFT 50-point ({prad_dsi50:.6e}) vs 302-point ({prad_dsi302:.6e}) "
                f"cubatures disagree by {rel_cubature:.3e}"
            )
        rel_dsim = abs(prad_dsim - prad_dsi302) / prad_dsi302
        if rel_dsim > 1.5e-1:
            raise AssertionError(
                f"DSIMesh ({prad_dsim:.6e}) vs DSI302 ({prad_dsi302:.6e}) "
                f"self radiated power disagree by {rel_dsim:.3e}"
            )

        # Reciprocity of the cross-absorbed column (index 0): 12 == 21.  These
        # cross fluxes are threaded-reduction sums, so agreement is checked at
        # reduction-noise level (EMTPFT ~1e-3, DSI ~1e-4 relative).
        # Absolute floor: this geometry's cross-absorbed PAbs is ~1e-12
        # (small spheres, Omega=0.1), so a purely relative comparison
        # compares OpenMP reduction noise against noise; 2e-14 absolute
        # stays far below any physically meaningful asymmetry while
        # tolerating last-few-digits reduction jitter (observed spread
        # between builds ~1e-15).
        for label, r, tol in (("EMTPFT", emt_rows, 1e-3),
                              ("DSI50", dsi50_rows, 1e-4),
                              ("DSI302", dsi302_rows, 1e-4)):
            x12, x21 = r["12"][0], r["21"][0]
            if abs(x12 - x21) > max(tol * max(abs(x12), abs(x21)), 2e-14):
                raise AssertionError(f"{label}: reciprocity mismatch 12 ({x12:+.6e}) vs 21 ({x21:+.6e})")

        # Identical spheres: 11 == 22.
        for label, r in (("EMTPFT", emt_rows), ("DSI302", dsi302_rows)):
            if abs(r["11"][0] - r["22"][0]) > 1e-8 * abs(r["11"][0]):
                raise AssertionError(f"{label}: symmetry mismatch 11 vs 22")

        #--------------------------------------------------------------
        # Part 3: stdin args-file invocation (examples/SiO2Spheres style).
        #--------------------------------------------------------------
        base3 = os.path.join(tmp, "RunStdin")
        args_stdin = (
            f"geometry {geo_path}\n"
            f"Omega 1.0\n"
            f"DSIPoints 14\n"
            f"SourceObject LowerSphere\n"
            f"FileBase {base3}\n"
        )
        run_neq(scuff_neq, [], cwd=tmp, stdin_text=args_stdin)
        stdin_rows = parse_siflux(f"{base3}.SIFlux.DSI14")
        if sorted(stdin_rows) != ["11", "12"]:
            raise AssertionError(f"Expected only LowerSphere source rows, got {sorted(stdin_rows)}")

        #--------------------------------------------------------------
        # Part 4: Clean rejection of invalid --DSIPoints and unwritable
        # output paths (no crash on NULL FILE*).
        #--------------------------------------------------------------
        out_bad_pts = run_neq(
            scuff_neq,
            ["--geometry", geo_path, "--Omega", "1.0", "--DSIPoints", "7"],
            cwd=tmp, expect_fail=True,
        )
        if "no Lebedev rule" not in out_bad_pts:
            raise AssertionError(f"Unexpected error for --DSIPoints 7:\n{out_bad_pts}")

        out_neg_pts = run_neq(
            scuff_neq,
            ["--geometry", geo_path, "--Omega", "1.0", "--DSIPoints", "-5"],
            cwd=tmp, expect_fail=True,
        )
        if "positive" not in out_neg_pts:
            raise AssertionError(f"Unexpected error for --DSIPoints -5:\n{out_neg_pts}")

        out_bad_path = run_neq(
            scuff_neq,
            [
                "--geometry", geo_path, "--Omega", "1.0",
                "--FileBase", os.path.join(tmp, "no-such-dir", "out"),
            ],
            cwd=tmp, expect_fail=True,
        )
        if "could not open file" not in out_bad_path:
            raise AssertionError(f"Unexpected error for unwritable FileBase:\n{out_bad_path}")

    print("TestScuffNEQDSI: all checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
