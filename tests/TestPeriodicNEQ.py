#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #217 and periodic (LATTICE) support in
# scuff-neq:
#
#  1. 2D periodic finite-thickness lossy slabs with --OmegaKBFile, --OPFT, and
#     --EPFile: verifies reciprocity (12 == 21, 11 == 22, ZForce 12 == -21) at
#     both kBloch = 0 and nonzero kBloch (previously InsertBlockTranspose broke
#     the asymmetric BEM matrix), kBloch <-> -kBloch symmetry, agreement of
#     OPFT (with Bloch-phased straddler overlaps) and SRFlux (Pz * A_cell)
#     against the exact analytical multilayer Fresnel / Polder-van Hove
#     evanescent heat-transfer formula, and consistent lateral momentum sign.
#  2. 1D periodic lossy beams with a 2-column --OmegaKBFile (Omega, kx),
#     --OPFT, and --EPFile: verifies 1D column handling, 1D GBarAccelerator,
#     reciprocity, and kx <-> -kx symmetry.
#  3. Brillouin-zone integration (--Omega without --OmegaKBFile) for both 2D
#     and 1D periodic geometries, defaulting to --OPFT and writing both
#     BZ-integrated output (no kBloch columns) and .byOmegakBloch samples.
#  4. Clean error handling for --EMTPFT on periodic geometries, --OmegaKBFile
#     on compact geometries, and wrong column counts in --OmegaKBFile.

import cmath
import math
import os
import subprocess
import sys
import tempfile


def write_periodic_slab_msh(path, L, h, N=2):
    """Closed 2D-periodic slab occupying [-h, 0] in z, [0, L] x [0, L] in xy."""
    nodes = []
    idx_top = {}
    idx_bot = {}
    nid = 1
    for i in range(N + 1):
        for j in range(N + 1):
            x = L * i / N
            y = L * j / N
            nodes.append((nid, x, y, 0.0))
            idx_top[(i, j)] = nid
            nid += 1
            nodes.append((nid, x, y, -h))
            idx_bot[(i, j)] = nid
            nid += 1
    tris = []
    eid = 1
    for i in range(N):
        for j in range(N):
            a, b, c, d = (
                idx_top[(i, j)],
                idx_top[(i + 1, j)],
                idx_top[(i + 1, j + 1)],
                idx_top[(i, j + 1)],
            )
            tris.append((eid, a, b, c))
            eid += 1
            tris.append((eid, a, c, d))
            eid += 1
            a, b, c, d = (
                idx_bot[(i, j)],
                idx_bot[(i + 1, j)],
                idx_bot[(i + 1, j + 1)],
                idx_bot[(i, j + 1)],
            )
            tris.append((eid, a, c, b))
            eid += 1
            tris.append((eid, a, d, c))
            eid += 1
    with open(path, "w", encoding="utf-8") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        f.write(f"$Nodes\n{len(nodes)}\n")
        for n, x, y, z in nodes:
            f.write(f"{n} {x:.12g} {y:.12g} {z:.12g}\n")
        f.write("$EndNodes\n")
        f.write(f"$Elements\n{len(tris)}\n")
        for e, n1, n2, n3 in tris:
            f.write(f"{e} 2 2 1 1 {n1} {n2} {n3}\n")
        f.write("$EndElements\n")


def write_periodic_beam_msh(path, Lx=1.0, wy=0.6, wz=0.6):
    """Closed 1D-periodic square beam unit cell along x in [0, Lx] (8 panels)."""
    hy, hz = 0.5 * wy, 0.5 * wz
    # 4 corners at x=0 (nodes 1..4) and x=Lx (nodes 5..8), CCW in yz when viewed from +x.
    ring = [(-hy, -hz), (hy, -hz), (hy, hz), (-hy, hz)]
    nodes = []
    for k, (y, z) in enumerate(ring, start=1):
        nodes.append((k, 0.0, y, z))
    for k, (y, z) in enumerate(ring, start=5):
        nodes.append((k, Lx, y, z))
    tris = []
    eid = 1
    for side in range(4):
        i0 = 1 + side
        i1 = 1 + (side + 1) % 4
        j0 = 5 + side
        j1 = 5 + (side + 1) % 4
        # Outward normals on the 4 lateral faces
        tris.append((eid, i0, j0, j1))
        eid += 1
        tris.append((eid, i0, j1, i1))
        eid += 1
    with open(path, "w", encoding="utf-8") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        f.write(f"$Nodes\n{len(nodes)}\n")
        for n, x, y, z in nodes:
            f.write(f"{n} {x:.12g} {y:.12g} {z:.12g}\n")
        f.write("$EndNodes\n")
        f.write(f"$Elements\n{len(tris)}\n")
        for e, n1, n2, n3 in tris:
            f.write(f"{e} 2 2 1 1 {n1} {n2} {n3}\n")
        f.write("$EndElements\n")


def write_octahedron_msh(path):
    """Small closed compact mesh (8 panels) for compact-geometry guard tests."""
    with open(path, "w", encoding="utf-8") as f:
        f.write(
            "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
            "$Nodes\n6\n"
            "1  1.0  0.0  0.0\n2 -1.0  0.0  0.0\n3  0.0  1.0  0.0\n"
            "4  0.0 -1.0  0.0\n5  0.0  0.0  1.0\n6  0.0  0.0 -1.0\n"
            "$EndNodes\n$Elements\n8\n"
            "1 2 2 1 1 1 3 5\n2 2 2 1 1 3 2 5\n3 2 2 1 1 2 4 5\n4 2 2 1 1 4 1 5\n"
            "5 2 2 1 1 3 1 6\n6 2 2 1 1 2 3 6\n7 2 2 1 1 4 2 6\n8 2 2 1 1 1 4 6\n"
            "$EndElements\n"
        )


def pvh_finite_slabs_bragg(omega, kx, ky, eps, h, d, L):
    """Exact Polder-van Hove heat-transfer flux between two identical finite
    slabs of thickness h and permittivity eps separated by vacuum gap d,
    summed over 2D square-lattice Bragg orders of period L."""
    G = 2.0 * math.pi / L
    total = 0.0
    for m in range(-6, 7):
        for n in range(-6, 7):
            qx = kx + m * G
            qy = ky + n * G
            qp2 = qx * qx + qy * qy
            kz0 = cmath.sqrt(omega * omega - qp2)
            if kz0.imag < 0:
                kz0 = -kz0
            kz1 = cmath.sqrt(eps * omega * omega - qp2)
            if kz1.imag < 0:
                kz1 = -kz1
            r01_te = (kz0 - kz1) / (kz0 + kz1)
            r01_tm = (eps * kz0 - kz1) / (eps * kz0 + kz1)
            ph = cmath.exp(2j * kz1 * h)
            for r01 in (r01_te, r01_tm):
                denom = 1.0 - r01 * r01 * ph
                r = r01 * (1.0 - ph) / denom
                t = (1.0 - r01 * r01) * cmath.exp(1j * kz1 * h) / denom
                if qp2 < omega * omega:
                    A = 1.0 - abs(r) ** 2 - abs(t) ** 2
                    den = abs(1.0 - r * r * cmath.exp(2j * kz0 * d)) ** 2
                    total += (A * A) / den
                else:
                    gamma = kz0.imag
                    num = 4.0 * (r.imag ** 2) * math.exp(-2.0 * gamma * d)
                    den = abs(1.0 - r * r * math.exp(-2.0 * gamma * d)) ** 2
                    total += num / den
    return total / (2.0 * math.pi)


def run_cmd(cmd, cwd, expect_fail=False):
    proc = subprocess.run(
        cmd,
        cwd=cwd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if expect_fail:
        if proc.returncode == 0:
            raise AssertionError(f"Expected non-zero exit for: {' '.join(cmd)}")
        return proc.stdout + proc.stderr
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc.stdout + proc.stderr


def assert_close(label, got, expected, rtol=1e-4, atol=1e-9):
    if not math.isfinite(got) or not math.isfinite(expected):
        raise AssertionError(f"{label}: non-finite got={got}, expected={expected}")
    tol = atol + rtol * max(abs(got), abs(expected))
    if abs(got - expected) > tol:
        raise AssertionError(
            f"{label}: got {got:.10e}, expected {expected:.10e} "
            f"(diff {abs(got - expected):.3e} > tol {tol:.3e})"
        )


def parse_siflux(path, ldim):
    """Parse .SIFlux.* -> dict keyed by (k_tuple, sd_int) -> list[float] of 8 PFT values."""
    rows = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != 2 + ldim + 1 + 8:
                raise AssertionError(
                    f"{path}: unexpected column count {len(parts)} (expected {11 + ldim}): {line}"
                )
            k = tuple(round(float(parts[2 + d]), 5) for d in range(ldim))
            sd = int(parts[2 + ldim])
            vals = [float(x) for x in parts[3 + ldim :]]
            rows[(k, sd)] = vals
    return rows


def parse_srflux(path, ldim):
    """Parse .SRFlux -> dict keyed by (k_tuple, src_int) -> list[float] of 12 SRFlux values."""
    rows = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != 2 + ldim + 4 + 12:
                raise AssertionError(
                    f"{path}: unexpected column count {len(parts)} (expected {18 + ldim}): {line}"
                )
            k = tuple(round(float(parts[2 + d]), 5) for d in range(ldim))
            src = int(parts[2 + ldim + 3])
            vals = [float(x) for x in parts[2 + ldim + 4 :]]
            rows[(k, src)] = vals
    return rows


def main():
    if len(sys.argv) != 2:
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-neq>\n")
        return 2

    scuff_neq = os.path.abspath(sys.argv[1])

    with tempfile.TemporaryDirectory(prefix="scuff-periodic-neq-test-") as tmp:
        # ------------------------------------------------------------------
        # 1. 2D periodic finite-thickness lossy slabs with --OmegaKBFile
        # ------------------------------------------------------------------
        L, h, d = 2.0, 1.5, 2.0
        omega = 0.5
        eps = 4.0 + 1.0j
        write_periodic_slab_msh(os.path.join(tmp, "Slab2.msh"), L, h, N=2)
        slabs2_geo = os.path.join(tmp, "Slabs2.scuffgeo")
        with open(slabs2_geo, "w", encoding="utf-8") as f:
            f.write(
                f"LATTICE\n  VECTOR {L} 0.0\n  VECTOR 0.0 {L}\nENDLATTICE\n\n"
                "OBJECT LowerSlab\n  MESHFILE Slab2.msh\n  MATERIAL CONST_EPS_4+1I\nENDOBJECT\n\n"
                f"OBJECT UpperSlab\n  MESHFILE Slab2.msh\n  MATERIAL CONST_EPS_4+1I\n  DISPLACED 0 0 {h + d}\nENDOBJECT\n"
            )

        kpts_2d = [(0.0, 0.0), (0.3, 0.2), (-0.3, -0.2), (0.6, 0.0)]
        okb_2d = os.path.join(tmp, "okb2d.dat")
        with open(okb_2d, "w", encoding="utf-8") as f:
            for kx, ky in kpts_2d:
                f.write(f"{omega} {kx} {ky}\n")
        ep_2d = os.path.join(tmp, "ep2d.dat")
        with open(ep_2d, "w", encoding="utf-8") as f:
            f.write(f"0.5 0.5 {0.5 * d}\n")

        run_cmd(
            [
                scuff_neq,
                "--geometry", slabs2_geo,
                "--OmegaKBFile", okb_2d,
                "--OPFT",
                "--EPFile", ep_2d,
                "--FileBase", "slabs2_kb",
            ],
            tmp,
        )

        opft2 = parse_siflux(os.path.join(tmp, "slabs2_kb.SIFlux.OPFT"), ldim=2)
        sr2 = parse_srflux(os.path.join(tmp, "slabs2_kb.SRFlux"), ldim=2)

        for k in kpts_2d:
            p11 = opft2[(k, 11)][0]
            p12 = opft2[(k, 12)][0]
            p21 = opft2[(k, 21)][0]
            p22 = opft2[(k, 22)][0]
            assert p11 < 0.0, f"2D k={k}: self PAbs 11 should be negative, got {p11}"
            assert p12 > 0.0, f"2D k={k}: transfer PAbs 12 should be positive, got {p12}"
            assert_close(f"2D k={k} reciprocity PAbs 12 vs 21", p12, p21, rtol=1e-4)
            assert_close(f"2D k={k} symmetry PAbs 11 vs 22", p11, p22, rtol=1e-4)
            assert_close(
                f"2D k={k} ZForce 12 vs -21",
                opft2[(k, 12)][4],
                -opft2[(k, 21)][4],
                rtol=1e-4,
            )
            assert_close(
                f"2D k={k} SRFlux Pz s0 vs -s1",
                sr2[(k, 0)][2],
                -sr2[(k, 1)][2],
                rtol=1e-4,
            )

        # k <-> -k symmetry
        assert_close(
            "2D PAbs (+0.3,+0.2) vs (-0.3,-0.2)",
            opft2[((0.3, 0.2), 12)][0],
            opft2[((-0.3, -0.2), 12)][0],
            rtol=1e-4,
        )
        # Lateral momentum transfer and Poynting flux align with +kBloch
        assert opft2[((0.3, 0.2), 12)][2] > 0.0, "2D XForce(12) should be > 0 for kx > 0"
        assert opft2[((0.3, 0.2), 12)][3] > 0.0, "2D YForce(12) should be > 0 for ky > 0"
        assert sr2[((0.3, 0.2), 0)][0] > 0.0, "2D SRFlux Px should be > 0 for kx > 0"
        assert sr2[((0.3, 0.2), 0)][1] > 0.0, "2D SRFlux Py should be > 0 for ky > 0"

        # Evanescent k=(0.6, 0.0): OPFT 12 and SRFlux Pz*A_cell both match exact Polder-van Hove
        exact_ev = pvh_finite_slabs_bragg(omega, 0.6, 0.0, eps, h, d, L)
        assert_close("2D evanescent OPFT vs exact PVH", opft2[((0.6, 0.0), 12)][0], exact_ev, rtol=0.03)
        assert_close(
            "2D evanescent SRFlux*A vs OPFT",
            sr2[((0.6, 0.0), 0)][2] * (L * L),
            opft2[((0.6, 0.0), 12)][0],
            rtol=0.02,
        )

        # ------------------------------------------------------------------
        # 2. 1D periodic square beams with 2-column --OmegaKBFile
        # ------------------------------------------------------------------
        write_periodic_beam_msh(os.path.join(tmp, "Beam8.msh"))
        beams_geo = os.path.join(tmp, "Beams1D.scuffgeo")
        with open(beams_geo, "w", encoding="utf-8") as f:
            f.write(
                "LATTICE\n  VECTOR 1.0 0.0\nENDLATTICE\n\n"
                "OBJECT Beam1\n  MESHFILE Beam8.msh\n  MATERIAL CONST_EPS_4+1I\nENDOBJECT\n\n"
                "OBJECT Beam2\n  MESHFILE Beam8.msh\n  MATERIAL CONST_EPS_4+1I\n  DISPLACED 0 0 2.0\nENDOBJECT\n"
            )
        kpts_1d = [(0.0,), (0.4,), (-0.4,)]
        okb_1d = os.path.join(tmp, "okb1d.dat")
        with open(okb_1d, "w", encoding="utf-8") as f:
            for (kx,) in kpts_1d:
                f.write(f"{omega} {kx}\n")
        ep_1d = os.path.join(tmp, "ep1d.dat")
        with open(ep_1d, "w", encoding="utf-8") as f:
            f.write("0.25 0.0 1.0\n")

        run_cmd(
            [
                scuff_neq,
                "--geometry", beams_geo,
                "--OmegaKBFile", okb_1d,
                "--OPFT",
                "--EPFile", ep_1d,
                "--FileBase", "beams1d_kb",
            ],
            tmp,
        )
        opft1 = parse_siflux(os.path.join(tmp, "beams1d_kb.SIFlux.OPFT"), ldim=1)
        sr1 = parse_srflux(os.path.join(tmp, "beams1d_kb.SRFlux"), ldim=1)
        for k in kpts_1d:
            assert opft1[(k, 11)][0] < 0.0
            assert opft1[(k, 12)][0] > 0.0
            assert_close(f"1D k={k} reciprocity PAbs 12 vs 21", opft1[(k, 12)][0], opft1[(k, 21)][0], rtol=1e-4)
            assert_close(f"1D k={k} symmetry PAbs 11 vs 22", opft1[(k, 11)][0], opft1[(k, 22)][0], rtol=1e-4)
            assert_close(f"1D k={k} SRFlux Pz s0 vs -s1", sr1[(k, 0)][2], -sr1[(k, 1)][2], rtol=1e-4)
        assert_close(
            "1D PAbs (+0.4) vs (-0.4)",
            opft1[((0.4,), 12)][0],
            opft1[((-0.4,), 12)][0],
            rtol=2e-3,
        )

        # ------------------------------------------------------------------
        # 3. Brillouin-zone integration (--Omega without --OmegaKBFile)
        #    and automatic OPFT default on LATTICE geometries
        # ------------------------------------------------------------------
        write_periodic_slab_msh(os.path.join(tmp, "Slab1.msh"), L, h, N=1)
        slabs1_geo = os.path.join(tmp, "Slabs1.scuffgeo")
        with open(slabs1_geo, "w", encoding="utf-8") as f:
            f.write(
                f"LATTICE\n  VECTOR {L} 0.0\n  VECTOR 0.0 {L}\nENDLATTICE\n\n"
                "OBJECT LowerSlab\n  MESHFILE Slab1.msh\n  MATERIAL CONST_EPS_4+1I\nENDOBJECT\n\n"
                f"OBJECT UpperSlab\n  MESHFILE Slab1.msh\n  MATERIAL CONST_EPS_4+1I\n  DISPLACED 0 0 {h + d}\nENDOBJECT\n"
            )
        # No --OPFT flag: periodic geometry must default to OPFT (not EMTPFT).
        run_cmd(
            [
                scuff_neq,
                "--geometry", slabs1_geo,
                "--Omega", "0.5",
                "--BZIMethod", "TC",
                "--BZIOrder", "1",
                "--BZSymmetryFactor", "8",
                "--FileBase", "slabs1_bzi",
            ],
            tmp,
        )
        bzi2 = parse_siflux(os.path.join(tmp, "slabs1_bzi.SIFlux.OPFT"), ldim=0)
        bzi2_byk = parse_siflux(os.path.join(tmp, "slabs1_bzi.SIFlux.OPFT.byOmegakBloch"), ldim=2)
        assert len(bzi2_byk) == 4, f"Expected 4 rows in 2D byOmegakBloch, got {len(bzi2_byk)}"
        assert bzi2[((), 12)][0] > 0.0 and bzi2[((), 11)][0] < 0.0
        assert_close("2D BZI reciprocity 12 vs 21", bzi2[((), 12)][0], bzi2[((), 21)][0], rtol=1e-4)
        assert_close("2D BZI symmetry 11 vs 22", bzi2[((), 11)][0], bzi2[((), 22)][0], rtol=1e-4)

        run_cmd(
            [
                scuff_neq,
                "--geometry", beams_geo,
                "--Omega", "0.5",
                "--BZIOrder", "11",
                "--BZSymmetryFactor", "2",
                "--FileBase", "beams1d_bzi",
            ],
            tmp,
        )
        bzi1 = parse_siflux(os.path.join(tmp, "beams1d_bzi.SIFlux.OPFT"), ldim=0)
        bzi1_byk = parse_siflux(os.path.join(tmp, "beams1d_bzi.SIFlux.OPFT.byOmegakBloch"), ldim=1)
        assert len(bzi1_byk) >= 4, "Expected sampled kBloch rows in 1D byOmegakBloch"
        assert bzi1[((), 12)][0] > 0.0 and bzi1[((), 11)][0] < 0.0
        assert_close("1D BZI reciprocity 12 vs 21", bzi1[((), 12)][0], bzi1[((), 21)][0], rtol=1e-4)
        assert_close("1D BZI symmetry 11 vs 22", bzi1[((), 11)][0], bzi1[((), 22)][0], rtol=1e-4)

        # ------------------------------------------------------------------
        # 4. CLI error guards
        # ------------------------------------------------------------------
        err = run_cmd(
            [scuff_neq, "--geometry", beams_geo, "--Omega", "0.5", "--EMTPFT", "--FileBase", "err_emt"],
            tmp,
            expect_fail=True,
        )
        assert "EMTPFT" in err, f"Expected EMTPFT error message, got: {err}"

        write_octahedron_msh(os.path.join(tmp, "Oct.msh"))
        compact_geo = os.path.join(tmp, "Compact.scuffgeo")
        with open(compact_geo, "w", encoding="utf-8") as f:
            f.write("OBJECT S1\n  MESHFILE Oct.msh\n  MATERIAL CONST_EPS_4+1I\nENDOBJECT\n")
        err = run_cmd(
            [scuff_neq, "--geometry", compact_geo, "--OmegaKBFile", okb_1d, "--FileBase", "err_compact"],
            tmp,
            expect_fail=True,
        )
        assert "--OmegaKBFile" in err, f"Expected --OmegaKBFile in error message, got: {err}"

        err = run_cmd(
            [scuff_neq, "--geometry", slabs1_geo, "--OmegaKBFile", okb_1d, "--FileBase", "err_cols"],
            tmp,
            expect_fail=True,
        )
        assert "expected 3 columns" in err, f"Expected column-count error, got: {err}"

    print("PASSED: PeriodicNEQ regression tests (1D & 2D LATTICE, OPFT, SRFlux, BZI)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
