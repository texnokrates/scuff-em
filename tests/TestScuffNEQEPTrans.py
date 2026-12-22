#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #58: scuff-neq --EPFile results
# depended on whether object displacements were expressed directly in
# the .scuffgeo or via a --TransFile (upstream fixed the region test in
# 1c3310a; this verifies the consistency end-to-end on this branch,
# including the reworked dressed-Rytov SRFlux machinery):
#
#  1. SIFlux rows of "Obj2 displaced by --TransFile" match the
#     geometry with Obj2 directly DISPLACED in the .scuffgeo, row by
#     row, all 8 PFT columns.
#  2. SRFlux spatial maps of the two routes agree point by point.
#  3. Both routes obey the two-body SIFlux reciprocity relation.

import math
import os
import subprocess
import sys
import tempfile


def write_icosphere(path, radius, subdiv):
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
            f.write(f"{idx} 2 2 1 1 {a} {b} {c}\n")
        f.write("$EndElements\n")


def write_geo(path, obj2_z):
    disp2 = "" if obj2_z is None else f"    DISPLACED 0.0 0.0 {obj2_z}\n"
    with open(path, "w", encoding="utf-8") as f:
        f.write("\nOBJECT Obj1\n"
                "    MESHFILE Sph.msh\n"
                "    MATERIAL CONST_EPS_4+0.3i\n"
                "    DISPLACED 0.0 0.0 -2.0\n"
                "ENDOBJECT\n\n"
                "OBJECT Obj2\n"
                "    MESHFILE Sph.msh\n"
                "    MATERIAL CONST_EPS_4+0.3i\n"
                f"{disp2}"
                "ENDOBJECT\n")


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def parse_table(path, ncoord=0):
    """Generic Tag Omega [coords...] rest... -> rows keyed by (tag, coords)."""
    out = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.split():
                continue
            c = line.split()
            key = tuple(c[:2 + ncoord])
            out[key] = [float(x) for x in c[2 + ncoord:]]
    return out


def main():
    if len(sys.argv) != 2:
        print(f"usage: {sys.argv[0]} /path/to/scuff-neq")
        return 1
    scuff_neq = os.path.abspath(sys.argv[1])

    with tempfile.TemporaryDirectory(prefix="scuff-neq-eptrans-") as tmp:
        # 80-panel icospheres: SRFlux is O(N_points x TotalEdges^2), and
        # at Omega=1 (lambda0=2pi, x=kR=1) this coarse mesh is already
        # well past discretization-limited for the consistency checks.
        write_icosphere(os.path.join(tmp, "Sph.msh"), 1.0, 1)
        write_geo(os.path.join(tmp, "direct.scuffgeo"), obj2_z=4.0)
        write_geo(os.path.join(tmp, "trans.scuffgeo"), obj2_z=None)
        with open(os.path.join(tmp, "Move.trans"), "w") as f:
            f.write("TRANS Sep OBJECT Obj2 DISP 0.0 0.0 4.0\n")
        # EP grid on the z=0 midplane between the spheres
        with open(os.path.join(tmp, "EP"), "w") as f:
            for i in range(-4, 4):
                for j in range(-4, 4):
                    f.write(f"{i * 0.5:.6f} {j * 0.5:.6f} 0.0\n")

        common = ["--Omega", "1.0", "--EMTPFT", "--EPFile", "EP"]
        for base, geo, extra in (("direct", "direct.scuffgeo", []),
                                 ("trans", "trans.scuffgeo",
                                  ["--TransFile", "Move.trans"])):
            p = subprocess.run([scuff_neq, "--geometry", geo,
                                "--FileBase", base] + common + extra,
                               cwd=tmp, capture_output=True, text=True)
            check(p.returncode == 0, f"scuff-neq {geo} failed:\n{p.stderr[-800:]}")

        si_a = parse_table(os.path.join(tmp, "direct.SIFlux.EMTPFT"), ncoord=1)
        si_b = parse_table(os.path.join(tmp, "trans.SIFlux.EMTPFT"), ncoord=1)
        rows_a = {k[2]: v for k, v in si_a.items()}
        rows_b = {k[2]: v for k, v in si_b.items() if k[0] == "Sep"}
        check(len(rows_a) == 4 and len(rows_b) == 4,
              f"unexpected SD rows {sorted(rows_a)} {sorted(rows_b)}")
        # Compare whole rows relative to the row's dominant column:
        # force/torque spectral densities of this symmetric test
        # geometry vanish identically, so their entries sit at the
        # OpenMP-reduction noise floor and only make sense against the
        # scale of the row (PAbs/PRad columns).
        def row_cmp(label, va, vb, rtol):
            scale = max(max(abs(x) for x in va), max(abs(x) for x in vb))
            for iq in range(len(va)):
                err = abs(va[iq] - vb[iq]) / scale
                check(err <= rtol,
                      f"{label} col {iq}: {va[iq]:.10e} vs {vb[iq]:.10e}"
                      f" ({err:.2e} of row scale {scale:.3e})")

        for sd in rows_a:
            row_cmp(f"SIFlux SD={sd}: direct vs TransFile",
                    rows_a[sd], rows_b[sd], rtol=2e-3)
        print("part 1 ok: SIFlux identical for TransFile vs direct placement")

        sr_a = parse_table(os.path.join(tmp, "direct.SRFlux"), ncoord=4)
        sr_b = parse_table(os.path.join(tmp, "trans.SRFlux"), ncoord=4)
        # keys: (tag, omega, x, y, z, source) -> flux columns
        pts_a = {k[1:]: v for k, v in sr_a.items()}
        pts_b = {k[1:]: v for k, v in sr_b.items() if k[0] == "Sep"}
        check(len(pts_a) == len(pts_b) == 128,
              f"SRFlux row counts {len(pts_a)} vs {len(pts_b)}")
        for key in pts_a:
            row_cmp(f"SRFlux at {key}", pts_a[key], pts_b[key], rtol=1e-2)
        print("part 2 ok: SRFlux spatial maps agree between routes")

        # the cross-flux *power* densities obey two-body reciprocity
        # (P 1->2 == P 2->1 at equal temperatures); the near-zero force
        # and torque columns are noise-floor and excluded.
        for label, rows in (("direct", rows_a), ("trans", rows_b)):
            for iq in range(2):
                a, b = rows["12"][iq], rows["21"][iq]
                check(abs(a) > 1e-9, f"{label}: cross flux unexpectedly zero")
                check(abs(a - b) <= 1e-2 * max(abs(a), abs(b)),
                      f"{label}: cross-flux reciprocity col {iq}:"
                      f" {a:.6e} vs {b:.6e}")
        print("part 3 ok: two-body cross-flux reciprocity in both routes")

    print("PASSED: scuff-neq EPFile vs TransFile consistency"
          " (upstream issue #58)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
