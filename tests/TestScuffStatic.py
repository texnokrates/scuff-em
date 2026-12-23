#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #54: parsing user input files with
# Windows (CRLF) line endings.  Upstream's crash itself was a MinGW-only
# defect in a hand-rolled tokenizer that this fork replaced with a clean
# strtok_r implementation long ago; the remaining defect on this fork was
# that \r was not in the default Tokenize() separator set, so CRLF files
# broke parsers that match whole-line keywords -- concretely, an
# excitation file whose ENDEXCITATION line carried a trailing \r was
# rejected with "syntax error".  Verifies:
#  1. A CRLF excitation file parses (LF reference gives identical numbers).
#  2. A CRLF potential file gives the same results as an LF one.
# Additionally (upstream issue #247): the --polfile polarizability output
# must be bit-invariant under OMP_NUM_THREADS, isotropic on the unit PEC
# octahedron, and pinned to its reference value.

import math
import os
import subprocess
import sys
import tempfile


# Closed unit-radius regular octahedron with consistent outward-pointing normals
# (6 vertices, 8 triangular panels, 12 edges -> 12 RWG BFs for a PEC body).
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

GEO = """\
OBJECT Cube
	MESHFILE Oct.msh
	MATERIAL PEC
ENDOBJECT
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


def parse_ep(path):
    """Return list of (label_or_None, [x, y, z, Phi, Ex, Ey, Ez]) rows.

    Runs driven by an excitation file prefix each row with the excitation
    label; runs driven by a bare potential file have no label column."""
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            try:
                float(parts[0])
                label, vals = None, [float(x) for x in parts]
            except ValueError:
                label, vals = parts[0], [float(x) for x in parts[1:]]
            rows.append((label, vals))
    return rows


def assert_close(label, got, expected, rtol=2e-6):
    """Compare printed-precision float lists (6 significant digits)."""
    for i, (g, e) in enumerate(zip(got, expected)):
        if not math.isfinite(g) or not math.isfinite(e):
            raise AssertionError(f"{label}[{i}]: non-finite value")
        if abs(g - e) > rtol * max(abs(g), abs(e)):
            raise AssertionError(f"{label}[{i}]: got {g}, expected {e}")


def read_pol(path):
    """Data rows of a .pol file as (label, [9 alpha components])."""
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            rows.append((parts[0], [float(x) for x in parts[1:10]]))
    return rows


def main():
    if len(sys.argv) != 2:
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-static>\n")
        return 2

    scuff_static = os.path.abspath(sys.argv[1])

    with tempfile.TemporaryDirectory(prefix="scuff-static-crlf-test-") as tmp:
        with open(os.path.join(tmp, "Oct.msh"), "w", encoding="utf-8") as f:
            f.write(OCTAHEDRON_MSH)
        geo = os.path.join(tmp, "Cube.scuffgeo")
        with open(geo, "w", encoding="utf-8") as f:
            f.write(GEO)

        with open(os.path.join(tmp, "EP.dat"), "w", encoding="utf-8") as f:
            f.write("0 0 2\n")

        # Files written with CRLF line endings, like those edited on Windows.
        with open(os.path.join(tmp, "crlf.exc"), "wb") as f:
            f.write(b"EXCITATION Uniting\r\nCube 1.0\r\nENDEXCITATION\r\n")
        with open(os.path.join(tmp, "lf.exc"), "wb") as f:
            f.write(b"EXCITATION Uniting\nCube 1.0\nENDEXCITATION\n")
        with open(os.path.join(tmp, "crlf.potential"), "wb") as f:
            f.write(b"Cube 1.0\r\n")
        with open(os.path.join(tmp, "lf.potential"), "wb") as f:
            f.write(b"Cube 1.0\n")

        def run(file_base, **kwargs):
            cmd = [scuff_static, "--geometry", geo, "--EPFile", "EP.dat",
                   "--FileBase", file_base]
            for key, value in kwargs.items():
                cmd += [f"--{key}", value]
            run_cmd(cmd, tmp)

        run("crlf_exc", excitationfile="crlf.exc")
        run("lf_exc", excitationfile="lf.exc")
        run("crlf_pot", potentialfile="crlf.potential")
        run("lf_pot", potentialfile="lf.potential")

        exc_crlf = parse_ep(os.path.join(tmp, "crlf_exc.EP.out"))
        exc_lf = parse_ep(os.path.join(tmp, "lf_exc.EP.out"))
        pot_crlf = parse_ep(os.path.join(tmp, "crlf_pot.EP.out"))
        pot_lf = parse_ep(os.path.join(tmp, "lf_pot.EP.out"))

        # one data row per run, at the evaluation point (0, 0, 2)
        for label, rows in (("crlf_exc", exc_crlf), ("lf_exc", exc_lf),
                            ("crlf_pot", pot_crlf), ("lf_pot", pot_lf)):
            if len(rows) != 1:
                raise AssertionError(f"{label}: expected 1 data row, got {len(rows)}")

        # the label must be clean (no \r) in the CRLF file's output;
        # the bare-potential-file route has no label column
        if exc_crlf[0][0] != "Uniting":
            raise AssertionError(f"CRLF excitation label corrupted: {exc_crlf[0][0]!r}")
        if pot_crlf[0][0] is not None:
            raise AssertionError(f"unexpected label in potential-file run: {pot_crlf[0][0]!r}")

        # CRLF and LF inputs must give identical numbers (values are
        # parsed from %e-formatted text, so allow rounding-level slack)
        assert_close("CRLF vs LF excitation", exc_crlf[0][1], exc_lf[0][1])
        assert_close("CRLF vs LF potential", pot_crlf[0][1], pot_lf[0][1])

        # physics sanity: Phi at (0,0,2) for the unit cube held at 1 V
        phi = exc_crlf[0][1][3]
        if not (0.0 < phi < 1.0) or not math.isfinite(phi):
            raise AssertionError(f"implausible potential Phi(0,0,2)={phi}")

        # the excitation and potential files describe the same configuration
        assert_close("excitation vs potential routes",
                     exc_crlf[0][1][3:], pot_crlf[0][1][3:])

        # ---- Part 3 (upstream issue #247): determinism of --polfile ----
        # The issue reports machine-dependent .pol values with an *identical
        # binary* and identical inputs; no repro files were attached. On this
        # branch the polarizability output is bit-stable across OpenMP thread
        # counts (probe: 10 runs at T=1,2,4,8,16 identical; valgrind
        # --track-origins clean), so any residual machine-to-machine spread
        # must come from the BLAS/LAPACK/libm environment (IFUNC dispatch),
        # not from code nondeterminism. Note the .pol header line carries the
        # hostname and timestamp by design: a raw `diff` of two .pol files
        # always "differs"; only the data rows are comparable.
        # Pinned here: thread invariance, isotropy, and the analytic-scale
        # diagonal alpha ~ 3.9467 um^3 of the unit PEC octahedron.
        pols = {}
        for threads in ("1", "4"):
            env = dict(os.environ)
            env["OMP_NUM_THREADS"] = threads
            cmd = [scuff_static, "--geometry", geo,
                   "--polfile", f"pol_{threads}.pol"]
            proc = subprocess.run(cmd, cwd=tmp, env=env,
                                  stdout=subprocess.PIPE,
                                  stderr=subprocess.PIPE, text=True)
            if proc.returncode != 0:
                raise RuntimeError(
                    f"scuff-static --polfile failed (T={threads}):\n"
                    f"{proc.stdout}\n{proc.stderr}")
            pols[threads] = read_pol(os.path.join(tmp, f"pol_{threads}.pol"))
        if pols["1"] != pols["4"]:
            raise AssertionError(f".pol not thread-invariant: {pols}")
        label, vals = pols["1"][0]
        if label != "Cube":
            raise AssertionError(f"unexpected .pol label {label!r}")
        for i in range(3):
            diag = vals[4 * i]
            if abs(diag - 3.946676) > 1e-5:
                raise AssertionError(f"alpha diag[{i}]={diag}, expected 3.946676")
        for i, off in enumerate(vals):
            if i in (0, 4, 8):  # diagonals checked above
                continue
            if abs(off) > 1e-9:
                raise AssertionError(f"alpha off-diagonal[{i}]={off}, expected ~0")

    print("PASSED: ScuffStatic CRLF + polfile-determinism regression tests "
          "(upstream issues #54, #247)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
