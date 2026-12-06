#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #98: magnetic-dipole point sources
# (LIF_MAGNETIC_DIPOLE) are implemented in libIncField (and available via
# --IFFile MPS lines) but were not exposed in the scuff-scatter command
# line.  Verifies the new --mdLocation/--mdStrength options:
#  1. Duality check on a duality-symmetric lossless sphere (eps = mu = 4 in
#     vacuum): every PFT column (PAbs, PScat, forces, torques) of an
#     m-dipole run equals Z0^2 times the corresponding column of an
#     e-dipole run with the same strength vector, in all three methods.
#     Also checks vanishing absorbed power (lossless energy conservation).
#  2. Lossy-sphere (eps=4+1i, mu=1) m-dipole run: PAbs agrees across the
#     independent EMT/DSI/OPFT/moment methods (PScat is mesh-limited for
#     the moment-based OPFT/moment columns and is only checked EMT vs DSI),
#     and the result differs substantially from the e-dipole run (the
#     source type must be honored).
#  3. An --IFFile MPS line reproduces the --mdLocation/--mdStrength run
#     exactly (all methods, all columns).

import math
import os
import subprocess
import sys
import tempfile

Z0 = 376.73031346177
Z0SQ = Z0 * Z0

# Closed unit-radius regular octahedron with consistent outward-pointing normals
# (6 vertices, 8 triangular panels, 12 edges -> 24 RWG BFs per dielectric body).
# (Kept for the CLI-error check; the physics checks use Sphere_138.msh.)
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


def write_geo(path, mesh_file, material):
    with open(path, "w", encoding="utf-8") as f:
        f.write(
            f"OBJECT Body\n  MESHFILE {mesh_file}\n"
            f"  MATERIAL {material}\nENDOBJECT\n"
        )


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


def read_row(path):
    """Return the last data row's 8 PFT values (ignoring '#' comments and
    the leading omega / optional transform / IF-label / surface-label
    columns, whichever subset is present)."""
    last = None
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                last = line
    if last is None:
        raise AssertionError(f"{path}: no data rows")
    parts = last.split()
    if len(parts) < 9:
        raise AssertionError(f"{path}: too few columns ({len(parts)})")
    return [float(x) for x in parts[-8:]]


def assert_close(label, got, expected, rtol, atol=0.0):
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
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-scatter> <Sphere_138.msh>\n")
        return 2

    scuff_scatter = os.path.abspath(sys.argv[1])
    sphere_mesh = os.path.abspath(sys.argv[2])

    with tempfile.TemporaryDirectory(prefix="scuff-magneticdipole-test-") as tmp:
        with open(os.path.join(tmp, "Oct.msh"), "w", encoding="utf-8") as f:
            f.write(OCTAHEDRON_MSH)
        write_geo(os.path.join(tmp, "Octa.geo"), "Oct.msh", "CONST_EPS_4+1i")

        # Copied (not symlinked) because scuff-scatter resolves MESHFILE
        # relative to the .scuffgeo directory.
        mesh = "Sphere_138.msh"
        with open(os.path.join(tmp, mesh), "wb") as f:
            with open(sphere_mesh, "rb") as src:
                f.write(src.read())
        write_geo(os.path.join(tmp, "DualSphere.geo"), mesh, "CONST_EPS_4_MU_4")
        write_geo(os.path.join(tmp, "LossySphere.geo"), mesh, "CONST_EPS_4+1i")

        with open(os.path.join(tmp, "md.iffile"), "w", encoding="utf-8") as f:
            f.write("MD1 MPS 3 0 0 1 0 0\n")

        outputs = [
            "--PFTFile", "{tag}.pft",       # EMTPFT (via the --PFTFile alias)
            "--OPFTFile", "{tag}.opft",
            "--DSIPFTFile", "{tag}.dsipft",
            "--MomentPFTFile", "{tag}.moment",
        ]

        def run(tag, geometry, if_args):
            run_cmd(
                [scuff_scatter, "--geometry", geometry, "--Omega", "0.5",
                 "--DSIPoints", "50"]
                + if_args
                + [opt.format(tag=tag) for opt in outputs],
                tmp,
            )

        # 1. duality-symmetric lossless sphere: e-dipole vs m-dipole
        run("dual_e", "DualSphere.geo",
            ["--psLocation", "3", "0", "0", "--psStrength", "1", "0", "0"])
        run("dual_m", "DualSphere.geo",
            ["--mdLocation", "3", "0", "0", "--mdStrength", "1", "0", "0"])
        # 2. lossy sphere: m-dipole vs e-dipole, and IFFile MPS variant
        run("lossy_e", "LossySphere.geo",
            ["--psLocation", "3", "0", "0", "--psStrength", "1", "0", "0"])
        run("lossy_m", "LossySphere.geo",
            ["--mdLocation", "3", "0", "0", "--mdStrength", "1", "0", "0"])
        run("lossy_ifile", "LossySphere.geo", ["--IFFile", "md.iffile"])

        methods = {"EMTPFT": "pft", "OPFT": "opft", "DSIPFT": "dsipft",
                   "MomentPFT": "moment"}
        data = {}
        for name, ext in methods.items():
            data[name] = {tag: read_row(os.path.join(tmp, f"{tag}.{ext}"))
                          for tag in ("dual_e", "dual_m", "lossy_e",
                                      "lossy_m", "lossy_ifile")}

        # 1a. duality: every column of the m-dipole run = Z0^2 times the
        #     e-dipole run (EMT/DSI agree with Z0^2 to ~3e-7 here; OPFT's
        #     moment-based columns are a bit looser)
        for name, rtol in (("EMTPFT", 1e-6), ("DSIPFT", 1e-6), ("OPFT", 1e-5)):
            scaled = [Z0SQ * x for x in data[name]["dual_e"]]
            assert_close(f"{name} duality m vs Z0^2*e (all columns)",
                         data[name]["dual_m"], scaled, rtol=rtol)

        # 1b. lossless energy conservation: absorbed power vanishes
        #     (EMT quadrature residual ~2e-5 of PScat on this mesh; the DSI
        #     residual is cubature-limited to ~3e-3)
        for name, rtol in (("EMTPFT", 1e-4), ("DSIPFT", 2e-2)):
            pabs = data[name]["dual_m"][0]
            pscat = data[name]["dual_m"][1]
            if abs(pabs) > rtol * abs(pscat) + 1e-30:
                raise AssertionError(
                    f"{name} lossless sphere: |PAbs|={abs(pabs):.3e} exceeds "
                    f"{rtol} x |PScat|={abs(pscat):.3e}"
                )

        # 2a. lossy sphere, m-dipole: PAbs agrees across independent methods
        #     (EMT/DSI/OPFT to a few 1e-3; moment method is mesh-limited to
        #     a few percent on this 138-panel sphere).  PScat: EMT vs DSI.
        for name, rtol in (("DSIPFT", 5e-3), ("OPFT", 5e-3), ("MomentPFT", 5e-2)):
            assert_close(f"{name} vs EMTPFT PAbs (lossy m-dipole)",
                         [data[name]["lossy_m"][0]],
                         [data["EMTPFT"]["lossy_m"][0]], rtol=rtol)
        assert_close("DSIPFT vs EMTPFT PScat (lossy m-dipole)",
                     [data["DSIPFT"]["lossy_m"][1]],
                     [data["EMTPFT"]["lossy_m"][1]], rtol=1e-2)

        # 2b. the source type must be honored: an m-dipole is not silently
        #     turned into an e-dipole (PAbs differs by ~4 orders of magnitude)
        ratio = (data["EMTPFT"]["lossy_m"][0]
                 / data["EMTPFT"]["lossy_e"][0])
        if abs(ratio - 1.0) < 1.0 or ratio < 100.0:
            raise AssertionError(
                f"lossy sphere: PAbs(m)/PAbs(e)={ratio:.3e} suggests the "
                "magnetic-dipole type is not honored"
            )

        # 3. --IFFile MPS reproduces the --mdLocation/--mdStrength run
        #    exactly (same chain construction in libIncField)
        for name in methods:
            assert_close(f"{name} IFFile MPS vs CLI m-dipole (all columns)",
                         data[name]["lossy_ifile"],
                         data[name]["lossy_m"], rtol=1e-9)

        # 4. CLI agreement rule: --mdLocation without --mdStrength is an error
        proc = subprocess.run(
            [scuff_scatter, "--geometry", "Octa.geo", "--Omega", "0.5",
             "--mdLocation", "3", "0", "0"],
            cwd=tmp, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        if proc.returncode == 0:
            raise AssertionError(
                "--mdLocation without --mdStrength was accepted; "
                "expected a nonzero exit status"
            )

    print("PASSED: MagneticDipole regression tests (upstream issue #98)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
