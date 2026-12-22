#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #141: scuff-tmatrix used to report
# sphere T-matrix elements differing from the analytic Mie coefficients
# by a constant factor -k/4 (a consequence of the wrong exterior-medium
# impedance in GetSphericalMoments, since fixed on this branch).
#
# Verifies the diagonal T-matrix entries of a dielectric sphere
# (eps=3, mu=1, R=1, Omega=2, lMax=3) against the closed-form
# expressions documented in the scuff-tmatrix manual,
#   T^M_l = -[mu j_l(na) jbar_l(a) - j_l(a) hbar_l(na)]
#           /[mu j_l(na) hbar_l(a) - h_l(a) jbar_l(na)], etc.
# to mesh-convergence accuracy, and that no systematic
# multiplicative factor is present. Also exercises relative
# MESHPATH .scuffgeo parsing (the former GeoFileDir
# use-after-free path under sanitizers).

import cmath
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


def analytic_t(eps, mu, a, lmax):
    """Diagonal T^M_l, T^N_l per the scuff-tmatrix manual formulas."""
    n = cmath.sqrt(eps * mu)

    def series(z):
        j = [cmath.sin(z) / z, cmath.sin(z) / z**2 - cmath.cos(z) / z]
        y = [-cmath.cos(z) / z, -cmath.cos(z) / z**2 - cmath.sin(z) / z]
        for ell in range(1, lmax):
            j.append((2 * ell + 1) * j[ell] / z - j[ell - 1])
            y.append((2 * ell + 1) * y[ell] / z - y[ell - 1])
        return j, [j[k] + 1j * y[k] for k in range(lmax + 1)]

    ja, ha = series(a)
    jn, hn = series(n * a)

    def d(fs, ell, x):
        return fs[ell - 1] - (ell + 1) / x * fs[ell] if ell > 0 else -fs[1]

    out = {}
    for ell in range(1, lmax + 1):
        jb_a = ja[ell] + a * d(ja, ell, a)
        jb_n = jn[ell] + n * a * d(jn, ell, n * a)
        hb_a = ha[ell] + a * d(ha, ell, a)
        hb_n = hn[ell] + n * a * d(hn, ell, n * a)
        out[(ell, "M")] = -((mu * jn[ell] * jb_a - ja[ell] * jb_n)
                            / (mu * jn[ell] * hb_a - ha[ell] * jb_n))
        out[(ell, "N")] = -((eps * jn[ell] * jb_a - ja[ell] * jb_n)
                            / (eps * jn[ell] * hb_a - ha[ell] * jb_n))
    return out


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def main():
    if len(sys.argv) != 2:
        print(f"usage: {sys.argv[0]} /path/to/scuff-tmatrix")
        return 1
    scuff_tmatrix = os.path.abspath(sys.argv[1])

    eps, mu, omega, lmax = 3.0, 1.0, 2.0, 3
    with tempfile.TemporaryDirectory(prefix="scuff-tmatrix-sphere-") as tmp:
        # mesh in a subdirectory reached via a *relative* MESHPATH, so
        # .scuffgeo parsing exercises the GeoFileDir lifetime path
        os.mkdir(os.path.join(tmp, "msh"))
        write_icosphere(os.path.join(tmp, "msh", "IcoSphere.msh"), 1.0, 2)
        with open(os.path.join(tmp, "Sphere.scuffgeo"), "w") as f:
            f.write("MESHPATH msh\n"
                    "OBJECT Sphere\n"
                    "\tMESHFILE IcoSphere.msh\n"
                    "\tMATERIAL CONST_EPS_3\n"
                    "ENDOBJECT\n")
        p = subprocess.run([scuff_tmatrix, "--geometry", "Sphere.scuffgeo",
                            "--Omega", str(omega), "--lMax", str(lmax),
                            "--FileBase", "Sphere"],
                           cwd=tmp, capture_output=True, text=True)
        check(p.returncode == 0, f"scuff-tmatrix failed: {p.stderr[-500:]}")

        ana = analytic_t(eps, mu, omega, lmax)
        diag, offdiag = {}, 0.0
        rows = 0
        with open(os.path.join(tmp, "Sphere.TMatrix")) as f:
            for line in f:
                if line.startswith("#") or not line.split():
                    continue
                c = line.split()
                check(abs(float(c[0]) - omega) < 1e-9, "unexpected omega row")
                al, L, M, P, be, L2, M2, P2 = (int(x) for x in c[1:9])
                re, im = float(c[9]), float(c[10])
                check(al == 2 * (L * (L + 1) + M - 1) + P,
                      f"alpha/index mismatch: {al} vs {L},{M},{P}")
                rows += 1
                if al == be:
                    check((L, M, P) == (L2, M2, P2), "diagonal index mismatch")
                    check(L >= 1, "ell=0 entries must not be written")
                    key = (L, "M" if P == 0 else "N")
                    diag[key] = complex(re, im)
                else:
                    offdiag = max(offdiag, abs(complex(re, im)))
        # D = 2(lmax+1)^2 - 2 entries per row/col sweep
        check(rows == (2 * (lmax + 1)**2 - 2)**2,
              f"expected full D x D sweep, got {rows} rows")

        for key in sorted(ana):
            d, a = diag[key], ana[key]
            rel = abs(d - a) / abs(a)
            print(f"  T{key[1]}_{key[0]}: scuff={d:.6f} analytic={a:.6f} "
                  f"reldiff={rel:.2e}")
            check(rel < 0.15,
                  f"T{key[1]}_{key[0]} deviates from analytic Mie by {rel:.2e}"
                  " (mesh-limited ~ few 1e-2; a systematic factor means the"
                  " #141 normalization regressed)")
        # a sphere has a diagonal T-matrix; the icosphere's residual
        # off-diagonal entries must stay well below the diagonal scale
        scale = min(abs(v) for v in diag.values())
        check(offdiag < 0.3 * scale,
              f"off-diagonal T entries too large: {offdiag:.2e} vs {scale:.2e}")

    print("PASSED: scuff-tmatrix sphere vs analytic Mie (upstream #141)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
