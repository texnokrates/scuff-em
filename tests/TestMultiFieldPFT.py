#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #232: wrong --PFTFile / --EMTPFTFile
# (and --MomentPFTFile) results in scuff-scatter when the incident field
# is a sum of multiple sources.
#
# The extinction terms of the EMT and moment PFT methods evaluated only
# the first field source in the IncField chain, while the surface currents
# (and thus the scattered-PFT terms) correspond to the full incident-field
# sum; OPFT (RHS bilinears) and DSIPFT (chain-aware GetFields) were
# unaffected.  Verifies:
#  1. Two summed identical plane waves match a single plane wave of double
#     amplitude for all four PFT methods (all 8 columns).
#  2. The result is independent of the order in which the sources are
#     listed on the command line, including a mixed plane-wave + point-source
#     field (sources in different regions of the geometry).
#  3. For a sum of two distinct plane waves on the issue's Sphere_138 repro
#     geometry, the EMT and DSI methods agree with each other (PAbs/PScat);
#     the invariance checks 1-2 use a small self-contained octahedron mesh.

import math
import os
import shutil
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


def write_geo(path, mesh_file):
    with open(path, "w", encoding="utf-8") as f:
        f.write(
            f"OBJECT Body\n  MESHFILE {mesh_file}\n"
            "  MATERIAL CONST_EPS_4+1i\nENDOBJECT\n"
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


def parse_pft(path):
    """Return dict keyed by surface label -> list[float]."""
    rows = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            rows[parts[1]] = [float(x) for x in parts[2:]]
    return rows


def assert_close(label, got, expected, rtol, atol=1e-12):
    if isinstance(got, (int, float)):
        got = [got]
    if isinstance(expected, (int, float)):
        expected = [expected]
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
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-scatter> <Sphere_138.msh>\n")
        return 2

    scuff_scatter = os.path.abspath(sys.argv[1])
    sphere_mesh = os.path.abspath(sys.argv[2])

    with tempfile.TemporaryDirectory(prefix="scuff-multipfieldpft-test-") as tmp:
        with open(os.path.join(tmp, "Oct.msh"), "w", encoding="utf-8") as f:
            f.write(OCTAHEDRON_MSH)
        write_geo(os.path.join(tmp, "Octa.geo"), "Oct.msh")

        # Copied (not symlinked) because scuff-scatter resolves MESHFILE
        # relative to the .scuffgeo directory.
        shutil.copyfile(sphere_mesh, os.path.join(tmp, "Sphere_138.msh"))
        write_geo(os.path.join(tmp, "Sphere_138.geo"), "Sphere_138.msh")

        pw_x_z = ["--pwDirection", "0", "0", "1", "--pwPolarization", "1", "0", "0"]
        pw_x_z_rev = ["--pwPolarization", "1", "0", "0", "--pwDirection", "0", "0", "1"]
        pw_x_z_double = ["--pwDirection", "0", "0", "1", "--pwPolarization", "2", "0", "0"]
        pw_y_x = ["--pwDirection", "1", "0", "0", "--pwPolarization", "0", "1", "0.5"]
        ps_outside = ["--psLocation", "3", "0", "0", "--psStrength", "1", "0", "0"]

        outputs = [
            "--PFTFile", "{tag}.pft",       # EMTPFT (via the --PFTFile alias)
            "--OPFTFile", "{tag}.opft",
            "--DSIPFTFile", "{tag}.dsipft",
            "--MomentPFTFile", "{tag}.moment",
        ]
        tags = ("single", "two", "two_rev", "mixed", "mixed_rev", "distinct")

        def run(tag, geometry, if_args):
            run_cmd(
                [scuff_scatter, "--geometry", geometry, "--Omega", "0.5", "--DSIPoints", "50"]
                + if_args
                + [opt.format(tag=tag) for opt in outputs],
                tmp,
            )

        # Checks 1-2 on the octahedron; check 3 on the Sphere_138 repro geometry.
        run("single", "Octa.geo", pw_x_z_double)
        run("two", "Octa.geo", pw_x_z + pw_x_z)
        run("two_rev", "Octa.geo", pw_x_z_rev + pw_x_z_rev)
        run("mixed", "Octa.geo", pw_x_z + ps_outside)
        run("mixed_rev", "Octa.geo", ps_outside + pw_x_z)
        run("distinct", "Sphere_138.geo", pw_x_z + pw_y_x)

        methods = {
            "EMTPFT": "pft",
            "OPFT": "opft",
            "DSIPFT": "dsipft",
            "MomentPFT": "moment",
        }
        data = {}
        for name, ext in methods.items():
            data[name] = {}
            for tag in tags:
                data[name][tag] = parse_pft(os.path.join(tmp, f"{tag}.{ext}"))

        for name in methods:
            rows = data[name]
            assert "Body" in rows["single"], f"{name}: no Body row in output"
            # 1. superposition invariance, all 8 PFT columns
            assert_close(
                f"{name} two-summed vs single-doubled",
                rows["two"]["Body"], rows["single"]["Body"], rtol=1e-9,
            )
            # 2. order invariance, identical sources
            assert_close(
                f"{name} reversed source order (identical waves)",
                rows["two_rev"]["Body"], rows["two"]["Body"], rtol=1e-9,
            )
            # 2. order invariance, mixed PW + point source
            assert_close(
                f"{name} reversed source order (mixed PW+PS)",
                rows["mixed_rev"]["Body"], rows["mixed"]["Body"], rtol=1e-9,
            )
            assert rows["mixed"]["Body"][0] > 0.0, f"{name}: mixed-field PAbs not positive"

        # 3. EMT and DSI agreement for the distinct-wave superposition
        # (tolerance set by the DSI-50 cubature convergence; the pre-fix
        # EMT error was ~30%)
        for nq, col in (("PAbs", 0), ("PScat", 1)):
            assert_close(
                f"EMTPFT vs DSIPFT {nq} (distinct waves)",
                data["EMTPFT"]["distinct"]["Body"][col],
                data["DSIPFT"]["distinct"]["Body"][col],
                rtol=2e-3,
            )

    print("PASSED: MultiFieldPFT regression tests (upstream issue #232)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
