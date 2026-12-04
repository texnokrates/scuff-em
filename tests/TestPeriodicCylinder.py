#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #218 (1D periodic cylindrical fiber in
# scuff-scatter at wavelengths 0.2-2 um, x-polarized incidence):
#
#  1. Upstream GFullTwiddle1D() overflowed cdouble K[2] with 3 AmosBessel
#     orders whenever Rho*E > 4.5 (fixed by PR #222).
#  2. Upstream CreateGBarAccelerator() overflowed double RhoPoints[1000] on
#     fine 1D periodic cylinders at short wavelengths (fixed by std::vector).
#  3. GetRLBasis() let E2 = 1.2/Rho pull E below E1 and used H=10 (exp(100)),
#     causing exp(k^2/(4*E^2)) to overflow to Inf/NaN at short wavelengths
#     (e.g. lambda = 0.2 um, R = 1 um, L = 0.25 um).
#
# Verifies that scuff-scatter completes cleanly under sanitizers at
# lambda = 2.0 um, 0.2 um (normal incidence), and 0.5 um (oblique incidence),
# produces finite nonzero scattered fields everywhere, and satisfies exact
# period-invariance (L = 0.25 vs L = 0.50 with identical triangle aspect)
# for a uniform cylinder at normal incidence.

import math
import os
import subprocess
import sys
import tempfile


def write_cylinder_mesh(path, radius, length, n_phi, n_x):
    vertices = []
    for ix in range(n_x + 1):
        x = -0.5 * length + ix * (length / n_x)
        for ip in range(n_phi):
            phi = 2.0 * math.pi * ip / n_phi
            vertices.append((x, radius * math.cos(phi), radius * math.sin(phi)))

    def vid(ix, ip):
        return ix * n_phi + (ip % n_phi) + 1

    tris = []
    for ix in range(n_x):
        for ip in range(n_phi):
            v00 = vid(ix, ip)
            v10 = vid(ix + 1, ip)
            v01 = vid(ix, ip + 1)
            v11 = vid(ix + 1, ip + 1)
            tris.append((v00, v10, v11))
            tris.append((v00, v11, v01))

    with open(path, "w", encoding="utf-8") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        f.write(f"$Nodes\n{len(vertices)}\n")
        for idx, (x, y, z) in enumerate(vertices, 1):
            f.write(f"{idx} {x:.12g} {y:.12g} {z:.12g}\n")
        f.write("$EndNodes\n")
        f.write(f"$Elements\n{len(tris)}\n")
        for idx, (a, b, c) in enumerate(tris, 1):
            f.write(f"{idx} 2 2 0 1 {a} {b} {c}\n")
        f.write("$EndElements\n")


def write_scuffgeo(path, mesh_name, length):
    with open(path, "w", encoding="utf-8") as f:
        f.write(
            f"LATTICE\n"
            f"  VECTOR {length:.12g} 0.0\n"
            f"ENDLATTICE\n\n"
            f"OBJECT Cylinder\n"
            f"  MESHFILE {mesh_name}\n"
            f"  MATERIAL CONST_EPS_2.25\n"
            f"ENDOBJECT\n"
        )


def run_scatter(scuff_scatter, geo_path, ep_path, file_base, omega, pw_dir, pw_pol, cwd):
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = env.get("OMP_NUM_THREADS", "2")
    cmd = [
        scuff_scatter,
        "--geometry", geo_path,
        "--Omega", f"{omega:.10f}",
        "--pwDirection", *[str(x) for x in pw_dir],
        "--pwPolarization", *[str(x) for x in pw_pol],
        "--EPFile", ep_path,
        "--FileBase", file_base,
    ]
    proc = subprocess.run(
        cmd, cwd=cwd, env=env,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"scuff-scatter failed (exit {proc.returncode}): {' '.join(cmd)}\n{proc.stdout}"
        )

    out_path = file_base + ".EPFile.scattered"
    if not os.path.isfile(out_path):
        raise AssertionError(f"Missing scattered-field output: {out_path}")

    rows = []
    with open(out_path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            vals = [float(tok) for tok in line.split()]
            for v in vals:
                if not math.isfinite(v):
                    raise AssertionError(f"{out_path}: non-finite value in row: {line.strip()}")
            rows.append(vals)
    if len(rows) != 2:
        raise AssertionError(f"{out_path}: expected 2 rows, got {len(rows)}")
    return rows


def main():
    if len(sys.argv) != 2:
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-scatter>\n")
        return 1
    scuff_scatter = os.path.abspath(sys.argv[1])

    with tempfile.TemporaryDirectory(prefix="scuff-periodic-cyl.") as tmp:
        ep_path = os.path.join(tmp, "EPFile")
        with open(ep_path, "w", encoding="utf-8") as f:
            f.write("0.0 0.0 2.0\n0.0 2.0 0.0\n")

        # Cylinder R = 1.0 um, period L = 0.25 um (Nx = 1 axial slice, Nphi = 24).
        write_cylinder_mesh(os.path.join(tmp, "Cyl_025.msh"), 1.0, 0.25, 24, 1)
        geo_025 = os.path.join(tmp, "Cyl_025.scuffgeo")
        write_scuffgeo(geo_025, "Cyl_025.msh", 0.25)

        # Same triangulation doubled to period L = 0.50 um (Nx = 2 axial slices).
        write_cylinder_mesh(os.path.join(tmp, "Cyl_050.msh"), 1.0, 0.50, 24, 2)
        geo_050 = os.path.join(tmp, "Cyl_050.scuffgeo")
        write_scuffgeo(geo_050, "Cyl_050.msh", 0.50)

        # 1. Wavelength 2.0 um, normal incidence, x-polarized.
        rows_lam2 = run_scatter(
            scuff_scatter, geo_025, ep_path, os.path.join(tmp, "lam2"),
            math.pi, [0, 0, -1], [1, 0, 0], tmp,
        )
        if all(abs(rows_lam2[0][i]) < 1e-12 for i in (4, 5)):
            raise AssertionError(f"lam=2.0 um Ex_scat unexpectedly zero: {rows_lam2[0]}")

        # 2. Wavelength 0.2 um, normal incidence, x-polarized (previously NaN + stack overflow).
        rows_lam02 = run_scatter(
            scuff_scatter, geo_025, ep_path, os.path.join(tmp, "lam02"),
            10.0 * math.pi, [0, 0, -1], [1, 0, 0], tmp,
        )
        if all(abs(rows_lam02[0][i]) < 1e-12 for i in (4, 5)):
            raise AssertionError(f"lam=0.2 um Ex_scat unexpectedly zero: {rows_lam02[0]}")

        # 3. Wavelength 0.5 um, oblique incidence (kBloch_x != 0), TM/x-component polarization.
        rows_oblique = run_scatter(
            scuff_scatter, geo_025, ep_path, os.path.join(tmp, "lam05_obl"),
            4.0 * math.pi, [0.3, 0.0, -math.sqrt(1.0 - 0.09)],
            [math.sqrt(1.0 - 0.09), 0.0, 0.3], tmp,
        )
        if all(abs(rows_oblique[0][i]) < 1e-12 for i in (4, 5)):
            raise AssertionError(f"lam=0.5 um oblique Ex_scat unexpectedly zero: {rows_oblique[0]}")

        # 4. Physical period-invariance check at normal incidence (omega = 3.5*pi,
        #    chosen away from the L = 0.50 Rayleigh/Wood anomaly at omega = 4*pi,
        #    yet high enough that k_in = 5.25*pi hits the E1 > E2 regime):
        #    L = 0.25 (Nx = 1) vs L = 0.50 (Nx = 2) represent the exact same
        #    infinite cylinder and must yield matching scattered Ex fields.
        rows_p1 = run_scatter(
            scuff_scatter, geo_025, ep_path, os.path.join(tmp, "om35_L025"),
            3.5 * math.pi, [0, 0, -1], [1, 0, 0], tmp,
        )
        rows_p2 = run_scatter(
            scuff_scatter, geo_050, ep_path, os.path.join(tmp, "om35_L050"),
            3.5 * math.pi, [0, 0, -1], [1, 0, 0], tmp,
        )
        for pt_idx in range(2):
            ex1 = complex(rows_p1[pt_idx][4], rows_p1[pt_idx][5])
            ex2 = complex(rows_p2[pt_idx][4], rows_p2[pt_idx][5])
            if abs(ex1) < 1e-6:
                raise AssertionError(f"Period-invariance point {pt_idx}: Ex too small ({ex1})")
            rel_diff = abs(ex1 - ex2) / abs(ex1)
            if rel_diff > 2e-2:
                raise AssertionError(
                    f"Period-invariance mismatch at point {pt_idx}: "
                    f"L=0.25 gave {ex1}, L=0.50 gave {ex2} (rel_diff={rel_diff:.3e})"
                )

    print("TestPeriodicCylinder: all checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
