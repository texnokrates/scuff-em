#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #245: geometric transformations via
# --TransFile in scuff-scatter and scuff-ldos.
#
# Verifies:
#  1. scuff-scatter with a 2-transform TransFile (Default + rigid translation)
#     matches the no-TransFile baseline for both objects (positive, symmetric
#     absorbed power; previously InsertBlockAdjoint corrupted the lower
#     off-diagonal BEM block and produced negative absorbed power on Obj2).
#  2. scuff-scatter with a 1-transform TransFile applies G->Transform before
#     assembling the BEM matrix and matches a directly displaced .scuffgeo.
#  3. scuff-scatter with a 2-transform TransFile containing rotation and
#     displacement matches a directly transformed .scuffgeo.
#  4. scuff-ldos with both 1-transform and 2-transform TransFiles matches the
#     corresponding no-TransFile baselines.

import math
import os
import subprocess
import sys
import tempfile


# Closed unit-radius regular octahedron with consistent outward-pointing normals
# (6 vertices, 8 triangular panels, 12 edges -> 24 RWG BFs per dielectric body).
OCTAHEDRON_MSH = """\
$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
6
1  1.0  0.0  0.0
2 -1.0  0.0  0.0
3  0.0  1.0  0.0
4  0.0 -1.0  0.0
5  0.0  0.0  1.0
6  0.0  0.0 -1.0
$EndNodes
$Elements
8
1 2 2 1 1 1 3 5
2 2 2 1 1 3 2 5
3 2 2 1 1 2 4 5
4 2 2 1 1 4 1 5
5 2 2 1 1 3 1 6
6 2 2 1 1 2 3 6
7 2 2 1 1 4 2 6
8 2 2 1 1 1 4 6
$EndElements
"""

GOLD_MATERIAL = """\
MATERIAL GOLD
    wp = 1.37e16;
    gamma = 5.32e13;
    Eps(w) = 1 - wp^2 / (w * (w + i*gamma));
ENDMATERIAL
"""


def run_cmd(cmd, cwd):
    proc = subprocess.run(
        cmd,
        cwd=cwd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )


def parse_pft(path, has_trans):
    """Return dict keyed by (transform_label_or_None, surface_label) -> list[float]."""
    rows = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if has_trans:
                trans, surf = parts[1], parts[2]
                vals = [float(x) for x in parts[3:]]
            else:
                trans, surf = None, parts[1]
                vals = [float(x) for x in parts[2:]]
            rows[(trans, surf)] = vals
    return rows


def parse_ldos(path):
    """Return dict keyed by (transform_label, point_index) -> list[float]."""
    rows = {}
    counts = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            # Format: x y z Re(Omega) Im(Omega) TransformTag ELDOS MLDOS ...
            trans = parts[5]
            vals = [float(x) for x in parts[6:]]
            idx = counts.get(trans, 0)
            counts[trans] = idx + 1
            rows[(trans, idx)] = vals
    return rows


def assert_close(label, got, expected, rtol=1e-5, atol=1e-9):
    if len(got) != len(expected):
        raise AssertionError(f"{label}: length mismatch {len(got)} vs {len(expected)}")
    for i, (g, e) in enumerate(zip(got, expected)):
        if not math.isfinite(g) or not math.isfinite(e):
            raise AssertionError(f"{label}[{i}]: non-finite value got={g}, expected={e}")
        tol = atol + rtol * max(abs(g), abs(e))
        if abs(g - e) > tol:
            raise AssertionError(
                f"{label}[{i}]: got {g:.10e}, expected {e:.10e} "
                f"(diff {abs(g - e):.3e} > tol {tol:.3e})"
            )


def main():
    if len(sys.argv) != 3:
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-scatter> <scuff-ldos>\n")
        return 2

    scuff_scatter = os.path.abspath(sys.argv[1])
    scuff_ldos = os.path.abspath(sys.argv[2])

    with tempfile.TemporaryDirectory(prefix="scuff-transfile-test-") as tmp:
        with open(os.path.join(tmp, "Oct.msh"), "w", encoding="utf-8") as f:
            f.write(OCTAHEDRON_MSH)

        # Base geometry: two identical gold octahedra side-by-side along x.
        base_geo = os.path.join(tmp, "Base.scuffgeo")
        with open(base_geo, "w", encoding="utf-8") as f:
            f.write(
                GOLD_MATERIAL
                + "\nOBJECT Obj1\n  MESHFILE Oct.msh\n  MATERIAL GOLD\n  DISPLACED -1.5 0 0\nENDOBJECT\n"
                + "\nOBJECT Obj2\n  MESHFILE Oct.msh\n  MATERIAL GOLD\n  DISPLACED  1.5 0 0\nENDOBJECT\n"
            )

        # Reference geometry for 1-transform test: Obj2 shifted by (+1.0, +0.5, 0).
        moved_geo = os.path.join(tmp, "Moved.scuffgeo")
        with open(moved_geo, "w", encoding="utf-8") as f:
            f.write(
                GOLD_MATERIAL
                + "\nOBJECT Obj1\n  MESHFILE Oct.msh\n  MATERIAL GOLD\n  DISPLACED -1.5 0 0\nENDOBJECT\n"
                + "\nOBJECT Obj2\n  MESHFILE Oct.msh\n  MATERIAL GOLD\n  DISPLACED  2.5 0.5 0\nENDOBJECT\n"
            )

        # Reference geometry for rotation + displacement test.
        rot_geo = os.path.join(tmp, "RotMoved.scuffgeo")
        with open(rot_geo, "w", encoding="utf-8") as f:
            f.write(
                GOLD_MATERIAL
                + "\nOBJECT Obj1\n  MESHFILE Oct.msh\n  MATERIAL GOLD\n  DISPLACED -1.5 0 0\nENDOBJECT\n"
                + "\nOBJECT Obj2\n  MESHFILE Oct.msh\n  MATERIAL GOLD\n"
                + "  DISPLACED 1.5 0 0\n  ROTATED 37 ABOUT 0 1 0\n  DISPLACED 0.5 0.3 -0.2\nENDOBJECT\n"
            )

        trans_2 = os.path.join(tmp, "TwoTrans.trans")
        with open(trans_2, "w", encoding="utf-8") as f:
            f.write(
                "TRANS Default\n"
                "TRANS Shifted OBJECT Obj1 DISP 0 1 0 OBJECT Obj2 DISP 0 1 0\n"
            )

        trans_1 = os.path.join(tmp, "OneTrans.trans")
        with open(trans_1, "w", encoding="utf-8") as f:
            f.write("TRANS Moved OBJECT Obj2 DISP 1.0 0.5 0\n")

        trans_rot = os.path.join(tmp, "RotTrans.trans")
        with open(trans_rot, "w", encoding="utf-8") as f:
            f.write(
                "TRANS Default\n"
                "TRANS RotMoved OBJECT Obj2 ROTATED 37 ABOUT 0 1 0 DISPLACED 0.5 0.3 -0.2\n"
            )

        common_scatter = [
            scuff_scatter,
            "--Omega", "1.1",
            "--pwDirection", "0", "0", "1",
            "--pwPolarization", "1", "0", "0",
            "--DSIPoints", "50",
        ]

        # 1. Baseline vs 2-transform TransFile (issue #245)
        run_cmd(
            common_scatter + [
                "--geometry", base_geo,
                "--PFTFile", "base.pft",
                "--DSIPFTFile", "base.dsipft",
                "--OPFTFile", "base.opft",
            ],
            tmp,
        )
        run_cmd(
            common_scatter + [
                "--geometry", base_geo,
                "--TransFile", trans_2,
                "--PFTFile", "two.pft",
                "--DSIPFTFile", "two.dsipft",
                "--OPFTFile", "two.opft",
            ],
            tmp,
        )

        base_emt = parse_pft(os.path.join(tmp, "base.pft"), False)
        two_emt = parse_pft(os.path.join(tmp, "two.pft"), True)
        base_dsi = parse_pft(os.path.join(tmp, "base.dsipft"), False)
        two_dsi = parse_pft(os.path.join(tmp, "two.dsipft"), True)
        base_opft = parse_pft(os.path.join(tmp, "base.opft"), False)
        two_opft = parse_pft(os.path.join(tmp, "two.opft"), True)

        for surf in ("Obj1", "Obj2"):
            assert base_emt[(None, surf)][0] > 0.0, f"baseline {surf} PAbs not positive"
            assert two_emt[("Default", surf)][0] > 0.0, f"Default {surf} PAbs not positive"
            assert two_emt[("Shifted", surf)][0] > 0.0, f"Shifted {surf} PAbs not positive"
            # Compare power + force (indices 0..4) for EMTPFT, and full 8-column PFT for DSIPFT.
            assert_close(f"EMTPFT Default {surf}", two_emt[("Default", surf)][:5], base_emt[(None, surf)][:5])
            assert_close(f"EMTPFT Shifted {surf}", two_emt[("Shifted", surf)][:5], base_emt[(None, surf)][:5])
            assert_close(f"DSIPFT Default {surf}", two_dsi[("Default", surf)], base_dsi[(None, surf)])
            assert_close(f"DSIPFT Shifted {surf}", two_dsi[("Shifted", surf)], base_dsi[(None, surf)])
            assert_close(f"OPFT Default {surf}", two_opft[("Default", surf)][:5], base_opft[(None, surf)][:5])
            assert_close(f"OPFT Shifted {surf}", two_opft[("Shifted", surf)][:5], base_opft[(None, surf)][:5])

        # Obj1 and Obj2 are symmetric partners under x -> -x.
        assert_close("EMTPFT Obj1 vs Obj2 PAbs/PScat", two_emt[("Default", "Obj1")][:2], two_emt[("Default", "Obj2")][:2])
        assert_close("EMTPFT Shifted Obj1 vs Obj2 PAbs/PScat", two_emt[("Shifted", "Obj1")][:2], two_emt[("Shifted", "Obj2")][:2])

        # 2. 1-transform TransFile vs directly displaced .scuffgeo
        run_cmd(
            common_scatter + [
                "--geometry", base_geo,
                "--TransFile", trans_1,
                "--PFTFile", "one.pft",
                "--DSIPFTFile", "one.dsipft",
            ],
            tmp,
        )
        run_cmd(
            common_scatter + [
                "--geometry", moved_geo,
                "--PFTFile", "moved_ref.pft",
                "--DSIPFTFile", "moved_ref.dsipft",
            ],
            tmp,
        )
        one_emt = parse_pft(os.path.join(tmp, "one.pft"), True)
        moved_emt = parse_pft(os.path.join(tmp, "moved_ref.pft"), False)
        one_dsi = parse_pft(os.path.join(tmp, "one.dsipft"), True)
        moved_dsi = parse_pft(os.path.join(tmp, "moved_ref.dsipft"), False)
        for surf in ("Obj1", "Obj2"):
            assert_close(f"1-trans EMTPFT {surf}", one_emt[("Moved", surf)][:5], moved_emt[(None, surf)][:5])
            assert_close(f"1-trans DSIPFT {surf}", one_dsi[("Moved", surf)], moved_dsi[(None, surf)])

        # 3. 2-transform with rotation + displacement vs directly transformed .scuffgeo
        run_cmd(
            common_scatter + [
                "--geometry", base_geo,
                "--TransFile", trans_rot,
                "--DSIPFTFile", "rot.dsipft",
            ],
            tmp,
        )
        run_cmd(
            common_scatter + [
                "--geometry", rot_geo,
                "--DSIPFTFile", "rot_ref.dsipft",
            ],
            tmp,
        )
        rot_dsi = parse_pft(os.path.join(tmp, "rot.dsipft"), True)
        rot_ref_dsi = parse_pft(os.path.join(tmp, "rot_ref.dsipft"), False)
        for surf in ("Obj1", "Obj2"):
            assert_close(f"RotMoved Default DSIPFT {surf}", rot_dsi[("Default", surf)], base_dsi[(None, surf)])
            assert_close(f"RotMoved DSIPFT {surf}", rot_dsi[("RotMoved", surf)], rot_ref_dsi[(None, surf)])

        # 4. scuff-ldos with 2-transform and 1-transform TransFiles
        ep_file = os.path.join(tmp, "EP.dat")
        with open(ep_file, "w", encoding="utf-8") as f:
            f.write("0.0 0.0 0.0\n0.0 1.0 0.0\n")

        run_cmd([scuff_ldos, "--geometry", base_geo, "--Omega", "1.1", "--EPFile", ep_file, "--FileBase", "ldos_base"], tmp)
        run_cmd([scuff_ldos, "--geometry", base_geo, "--Omega", "1.1", "--EPFile", ep_file, "--TransFile", trans_2, "--FileBase", "ldos_two"], tmp)
        run_cmd([scuff_ldos, "--geometry", base_geo, "--Omega", "1.1", "--EPFile", ep_file, "--TransFile", trans_1, "--FileBase", "ldos_one"], tmp)
        run_cmd([scuff_ldos, "--geometry", moved_geo, "--Omega", "1.1", "--EPFile", ep_file, "--FileBase", "ldos_moved"], tmp)

        ldos_base = parse_ldos(os.path.join(tmp, "ldos_base.LDOS"))
        ldos_two = parse_ldos(os.path.join(tmp, "ldos_two.LDOS"))
        ldos_one = parse_ldos(os.path.join(tmp, "ldos_one.LDOS"))
        ldos_moved = parse_ldos(os.path.join(tmp, "ldos_moved.LDOS"))

        # Default transform matches baseline at both points.
        assert_close("LDOS Default pt0", ldos_two[("Default", 0)], ldos_base[("DEFAULT", 0)])
        assert_close("LDOS Default pt1", ldos_two[("Default", 1)], ldos_base[("DEFAULT", 1)])
        # Shifted transform (both objects +1 in y) at (0,1,0) matches baseline at (0,0,0).
        assert_close("LDOS Shifted pt1 vs base pt0", ldos_two[("Shifted", 1)], ldos_base[("DEFAULT", 0)])
        # 1-transform matches directly displaced .scuffgeo.
        assert_close("LDOS 1-trans pt0", ldos_one[("Moved", 0)], ldos_moved[("DEFAULT", 0)])
        assert_close("LDOS 1-trans pt1", ldos_one[("Moved", 1)], ldos_moved[("DEFAULT", 1)])

    print("PASSED: TransFile regression tests (scuff-scatter & scuff-ldos)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
