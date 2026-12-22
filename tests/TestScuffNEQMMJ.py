#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #96 (multi-material junctions in
# scuff-neq) and the sanitizer-visible defect found while reproducing
# it: with SCUFF_HALF_RWG=1, RWGSurface::InitRWGSurface memcpy'd from
# the null HalfRWGEdges array of every fully closed surface
# (mallocEC(0) == nullptr), i.e. any geometry mixing junction shells
# with closed bodies tripped UB.
#
# Model (per doc/docs/reference/Geometries.md section 2): a slab built
# from two open half-shells (materials MA, MB) plus the shared
# interface face (MA|MB) faces a uniform closed slab (MC) across a
# vacuum gap. Verifies:
#  1. the run completes cleanly under sanitizers,
#  2. the junction detection pass reports the expected triple-edge
#     junction lines (4*GRID) of the square interface ring,
#  3. all spectral flux rows are finite, and
#  4. bounded two-body flux asymmetry (the residual ~0.22 half-RWG flux
#     accounting gap of #96 is documented, see the body of this file).

import math
import os
import subprocess
import sys
import tempfile

# 1x1 grids per face: 4 junction line segments around the interface
# ring; keeps the O(Edges^2) EMT loop tractable under ASan.
GRID = 1


def lerp4(a, b, c, d, s, t):
    return tuple((1 - s) * (1 - t) * a[k] + s * (1 - t) * b[k]
                 + s * t * c[k] + (1 - s) * t * d[k] for k in range(3))


class Mesher:
    def __init__(self):
        self.nodes = []
        self.idx = {}
        self.tris = []

    def vid(self, c):
        k = tuple(round(v, 12) for v in c)
        if k not in self.idx:
            self.idx[k] = len(self.nodes) + 1
            self.nodes.append(k)
        return self.idx[k]

    def face(self, a, b, c, d, n=GRID):
        pts = {}
        for i in range(n + 1):
            for j in range(n + 1):
                pts[(i, j)] = self.vid(lerp4(a, b, c, d, i / n, j / n))
        for i in range(n):
            for j in range(n):
                A, B, C, D = (pts[(i, j)], pts[(i + 1, j)],
                              pts[(i + 1, j + 1)], pts[(i, j + 1)])
                self.tris.append((A, B, C))
                self.tris.append((A, C, D))

    def write(self, path):
        with open(path, "w", encoding="utf-8") as f:
            f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
            f.write(f"$Nodes\n{len(self.nodes)}\n")
            for i, (x, y, z) in enumerate(self.nodes, 1):
                f.write(f"{i} {x:.12g} {y:.12g} {z:.12g}\n")
            f.write("$EndNodes\n")
            f.write(f"$Elements\n{len(self.tris)}\n")
            for i, (a, b, c) in enumerate(self.tris, 1):
                f.write(f"{i} 2 2 1 1 {a} {b} {c}\n")
            f.write("$EndElements\n")


def write_geometries(tmp):
    # half-slab A1: x in [-0.5,0], open at x=0 (faces: +z,-z,-x,-y,+y)
    m = Mesher()
    m.face((-0.5, -0.5, -0.5), (0.0, -0.5, -0.5), (0.0, 0.5, -0.5), (-0.5, 0.5, -0.5))
    m.face((-0.5, -0.5, -0.6), (-0.5, 0.5, -0.6), (0.0, 0.5, -0.6), (0.0, -0.5, -0.6))
    m.face((-0.5, -0.5, -0.6), (-0.5, -0.5, -0.5), (-0.5, 0.5, -0.5), (-0.5, 0.5, -0.6))
    m.face((0.0, -0.5, -0.6), (0.0, -0.5, -0.5), (-0.5, -0.5, -0.5), (-0.5, -0.5, -0.6))
    m.face((0.0, 0.5, -0.6), (-0.5, 0.5, -0.6), (-0.5, 0.5, -0.5), (0.0, 0.5, -0.5))
    m.write(os.path.join(tmp, "ShellA1.msh"))
    # half-slab A2: x in [0,0.5], open at x=0
    m = Mesher()
    m.face((0.0, -0.5, -0.5), (0.5, -0.5, -0.5), (0.5, 0.5, -0.5), (0.0, 0.5, -0.5))
    m.face((0.0, -0.5, -0.6), (0.0, 0.5, -0.6), (0.5, 0.5, -0.6), (0.5, -0.5, -0.6))
    m.face((0.5, -0.5, -0.6), (0.5, 0.5, -0.6), (0.5, 0.5, -0.5), (0.5, -0.5, -0.5))
    m.face((0.0, -0.5, -0.6), (0.5, -0.5, -0.6), (0.5, -0.5, -0.5), (0.0, -0.5, -0.5))
    m.face((0.0, 0.5, -0.6), (0.0, 0.5, -0.5), (0.5, 0.5, -0.5), (0.5, 0.5, -0.6))
    m.write(os.path.join(tmp, "ShellA2.msh"))
    # interface face x=0 between MA and MB
    m = Mesher()
    m.face((0.0, -0.5, -0.6), (0.0, 0.5, -0.6), (0.0, 0.5, -0.5), (0.0, -0.5, -0.5))
    m.write(os.path.join(tmp, "Interface.msh"))
    # closed slab B at z in [0.5,0.6]
    m = Mesher()
    m.face((-0.5, -0.5, 0.6), (0.5, -0.5, 0.6), (0.5, 0.5, 0.6), (-0.5, 0.5, 0.6))
    m.face((-0.5, -0.5, 0.5), (-0.5, 0.5, 0.5), (0.5, 0.5, 0.5), (0.5, -0.5, 0.5))
    m.face((0.5, -0.5, 0.5), (0.5, 0.5, 0.5), (0.5, 0.5, 0.6), (0.5, -0.5, 0.6))
    m.face((-0.5, -0.5, 0.5), (-0.5, -0.5, 0.6), (-0.5, 0.5, 0.6), (-0.5, 0.5, 0.5))
    m.face((-0.5, 0.5, 0.5), (-0.5, 0.5, 0.6), (0.5, 0.5, 0.6), (0.5, 0.5, 0.5))
    m.face((-0.5, -0.5, 0.5), (0.5, -0.5, 0.5), (0.5, -0.5, 0.6), (-0.5, -0.5, 0.6))
    m.write(os.path.join(tmp, "SlabB.msh"))
    with open(os.path.join(tmp, "mmj.scuffgeo"), "w") as f:
        f.write("REGION MA MATERIAL CONST_EPS_4+1i\n"
                "REGION MB MATERIAL CONST_EPS_9+2i\n"
                "REGION MC MATERIAL CONST_EPS_4+1i\n\n"
                "SURFACE S1\n MESHFILE ShellA1.msh\n REGIONS Exterior MA\nENDSURFACE\n\n"
                "SURFACE S2\n MESHFILE ShellA2.msh\n REGIONS Exterior MB\nENDSURFACE\n\n"
                "SURFACE S3\n MESHFILE Interface.msh\n REGIONS MA MB\nENDSURFACE\n\n"
                "SURFACE S4\n MESHFILE SlabB.msh\n REGIONS Exterior MC\nENDSURFACE\n")


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def main():
    if len(sys.argv) != 2:
        print(f"usage: {sys.argv[0]} /path/to/scuff-neq")
        return 1
    scuff_neq = os.path.abspath(sys.argv[1])

    with tempfile.TemporaryDirectory(prefix="scuff-neq-mmj-") as tmp:
        write_geometries(tmp)
        env = dict(os.environ)
        env["SCUFF_HALF_RWG"] = "1"
        env["SCUFF_LOGLEVEL"] = "verbose2"
        env.setdefault("OMP_NUM_THREADS", "2")
        p = subprocess.run([scuff_neq, "--geometry", "mmj.scuffgeo",
                            "--Omega", "1.0", "--EMTPFT", "--FileBase", "mmj"],
                           cwd=tmp, env=env, capture_output=True, text=True)
        check(p.returncode == 0, f"scuff-neq failed:\n{p.stderr[-800:]}")

        log = ""
        for cand in ("scuff-neq.log", "mmj.log"):
            path = os.path.join(tmp, cand)
            if os.path.exists(path):
                log += open(path, errors="replace").read()
        n_ring = 4 * GRID
        check(f"Detected {n_ring} multi-material junctions" in log,
              f"expected {n_ring} MMJs not found in log:\n"
              f"{[l for l in log.splitlines() if 'junction' in l][:4]}")

        rows = {}
        with open(os.path.join(tmp, "mmj.SIFlux.EMTPFT")) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                c = line.split()
                rows[c[2]] = [float(x) for x in c[3:11]]
        check(len(rows) == 16, f"expected 16 SD rows, got {sorted(rows)}")
        for sd, vals in rows.items():
            for v in vals:
                check(math.isfinite(v), f"non-finite SIFlux entry SD={sd}")

        # Body-to-body flux sanity. NOTE: half-RWG surfaces currently
        # violate two-body reciprocity of the EMTPFT spectral PAbs
        # densities by ~2e-1 relative (measured 2026-12-22; the identical
        # test on a non-junction two-box geometry holds to 7e-7). The
        # flux bookkeeping is not half-RWG aware (per-surface edge/KN
        # slot assumptions in the bilinear/DR machinery) -- the open
        # part of upstream #96, tracked in
        # ai_notes/upstream-issues-batch8-2026-12-22.md. The memory
        # fixes (null memcpy, promoted-edge double free, MMJData
        # malloc/delete mismatch) are what this test's clean exit under
        # ASan/UBSan guards; the bound below additionally locks the
        # asymmetry from growing into gross breakdown.
        p_a2b = sum(rows[f"{i}4"][0] for i in (1, 2, 3))
        p_b2a = sum(rows[f"4{i}"][0] for i in (1, 2, 3))
        check(abs(p_a2b) > 0, "no flux at all between the slabs")
        rel = abs(p_a2b - p_b2a) / abs(p_a2b)
        check(rel < 0.4,
              f"MMJ reciprocity asymmetry degenerated beyond the documented"
              f" ~0.22 gap: sum P(slabA->B)={p_a2b:.6e} vs "
              f"sum P(B->slabA)={p_b2a:.6e} (rel {rel:.2e})")
        print(f"MMJ ok: {n_ring} junctions, finite rows, "
              f"reciprocity asymmetry {rel:.2e} (documented #96 remnant)")

    print("PASSED: scuff-neq multi-material junction regression (upstream #96)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
