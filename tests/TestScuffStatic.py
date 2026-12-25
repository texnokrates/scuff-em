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
# Additionally (upstream issue #143): --SaveMatrix / --LoadMatrix cache the
# factorized BEM matrix across runs.  Verifies byte-identical results with
# and without the cache (assembly here writes each matrix entry exactly
# once, so results are thread-count independent), per-transform datasets
# under --TransFile, the --polfile route, and that stale/mismatched/missing
# cache files are rejected with clean diagnostics.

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

        def run(file_base, epfile=True, **kwargs):
            cmd = [scuff_static, "--geometry", geo, "--FileBase", file_base]
            if epfile:
                cmd += ["--EPFile", "EP.dat"]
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

        # ---- Part 4 (upstream issue #143): BEM-matrix cache ----
        # The electrostatic BEM matrix depends only on the geometry and the
        # surrounding regions' eps at Omega=0, so runs 2..N with changed
        # excitations can reuse the factorized matrix from run 1.  Static
        # assembly writes each matrix entry exactly once (no OpenMP
        # reductions), so loaded-matrix results are byte-identical to the
        # assembling run's results.
        log_path = os.path.join(tmp, "scuff-static.log")

        def log_count(pattern):
            try:
                with open(log_path, "r", encoding="utf-8") as f:
                    return sum(1 for line in f if pattern in line)
            except FileNotFoundError:
                return 0

        def run_expecting_failure(file_base, expect_in_stderr, **kwargs):
            cmd = [scuff_static, "--geometry", geo, "--FileBase", file_base]
            for key, value in kwargs.items():
                cmd += [f"--{key}", value]
            proc = subprocess.run(cmd, cwd=tmp, stdout=subprocess.PIPE,
                                  stderr=subprocess.PIPE, text=True)
            if proc.returncode == 0:
                raise AssertionError(f"{file_base}: expected nonzero exit, got 0")
            if expect_in_stderr not in proc.stderr:
                raise AssertionError(f"{file_base}: missing diagnostic "
                                     f"{expect_in_stderr!r} in:\n{proc.stderr}")        # save run: assemble, factorize, save, and produce normal outputs
        run("mc_save", potentialfile="lf.potential", SaveMatrix="M.hdf5")
        if not os.path.exists(os.path.join(tmp, "M.hdf5")):
            raise AssertionError("--SaveMatrix produced no file")

        # load run: identical data rows, no assembly, 'Loaded' logged
        n_assembled = log_count("Assembling BEM matrix block")
        run("mc_load", potentialfile="lf.potential", LoadMatrix="M.hdf5")
        if log_count("Assembling BEM matrix block") != n_assembled:
            raise AssertionError("--LoadMatrix run reassembled the BEM matrix")
        if log_count("Loaded BEM matrix (dataset BEMMatrix)") < 1:
            raise AssertionError("--LoadMatrix run did not log matrix load")
        with open(os.path.join(tmp, "mc_save.EP.out"), "r", encoding="utf-8") as f:
            data = [line for line in f if not line.startswith("#")]
        with open(os.path.join(tmp, "mc_load.EP.out"), "r", encoding="utf-8") as f:
            data2 = [line for line in f if not line.startswith("#")]
        if data != data2:
            raise AssertionError("loaded-matrix results differ from assembling run")

        # the matrix-only --polfile route (the ion-trap use case shape)
        run("mc_pol_save", epfile=False, polfile="pol_save.pol", SaveMatrix="M.hdf5")
        run("mc_pol_load", epfile=False, polfile="pol_load.pol", LoadMatrix="M.hdf5")
        if read_pol(os.path.join(tmp, "pol_save.pol")) != read_pol(os.path.join(tmp, "pol_load.pol")):
            raise AssertionError("--polfile results differ with cached matrix")

        # per-transform datasets under --TransFile: all rows (one per
        # transform, labelled in the transform-label column) in one file
        with open(os.path.join(tmp, "mc.trans"), "w", encoding="utf-8") as f:
            f.write("TRANS Default\nTRANS Moved OBJECT Cube DISP 0 0 3\n")
        run("mc_t_save", potentialfile="lf.potential", SaveMatrix="MT.hdf5",
            TransFile="mc.trans")
        run("mc_t_load", potentialfile="lf.potential", LoadMatrix="MT.hdf5",
            TransFile="mc.trans")
        for tag in ("Default", "Moved"):
            if log_count(f"Loaded BEM matrix (dataset BEMMatrix_{tag})") < 1:
                raise AssertionError(f"transform {tag}: matrix dataset not loaded")
        with open(os.path.join(tmp, "mc_t_save.EP.out"), "r", encoding="utf-8") as f:
            t_rows = [line for line in f if not line.startswith("#")]
        with open(os.path.join(tmp, "mc_t_load.EP.out"), "r", encoding="utf-8") as f:
            t_rows2 = [line for line in f if not line.startswith("#")]
        if t_rows != t_rows2:
            raise AssertionError("--TransFile: loaded-matrix results differ")
        if sum(1 for line in t_rows if line.split() and line.split()[0] == "Moved") != 1:
            raise AssertionError("--TransFile: expected one row for transform 'Moved'")

        # stale cache: same geometry file, modified mesh content -> mismatch
        oct_msh_path = os.path.join(tmp, "Oct.msh")
        with open(oct_msh_path, "r", encoding="utf-8") as f:
            msh = f.read()
        with open(oct_msh_path, "w", encoding="utf-8") as f:
            f.write(msh.replace("1.0  0.0  0.0", "1.1  0.0  0.0"))
        run_expecting_failure("mc_stale", "geometry/material mismatch",
                              LoadMatrix="M.hdf5", potentialfile="lf.potential",
                              EPFile="EP.dat")
        # restore the mesh for cleanliness (tmp dir is discarded anyway)
        with open(oct_msh_path, "w", encoding="utf-8") as f:
            f.write(msh)

        # missing cache file
        run_expecting_failure("mc_missing", "could not open file",
                              LoadMatrix="NoFile.hdf5",
                              potentialfile="lf.potential", EPFile="EP.dat")

        # ---- Part 5 (upstream issue #173): modern COMSOL mesh formats ----
        # The same unit PEC octahedron as Part 3, written in the modern
        # COMSOL .mphtxt (text) and .mphbin (binary) formats, must give
        # bit-identical polarizabilities to the GMSH .msh route (the
        # readers share the same panel data; static assembly has no
        # OpenMP reductions).
        oct_vertices = [(1, 0, 0), (-1, 0, 0), (0, 1, 0),
                        (0, -1, 0), (0, 0, 1), (0, 0, -1)]
        oct_panels = [(0, 2, 4), (2, 1, 4), (1, 3, 4), (3, 0, 4),
                      (2, 0, 5), (1, 2, 5), (3, 1, 5), (0, 3, 5)]

        def emit_mphtxt():
            out = ["# Created by COMSOL Multiphysics.\n\n",
                   "# Major & minor version\n0 1 \n",
                   "1 # number of tags\n# Tags\n5 mesh1 \n",
                   "1 # number of types\n# Types\n3 obj \n\n",
                   "# --------- Object 0 ----------\n\n0 0 1 \n",
                   "4 Mesh # class\n4 # version\n3 # sdim\n",
                   "6 # number of mesh vertices\n0 # lowest mesh vertex index\n\n",
                   "# Mesh vertex coordinates\n"]
            for x, y, z in oct_vertices:
                out.append(f"{x} {y} {z} \n")
            out.append("\n1 # number of element types\n\n# Type #0\n\n")
            out.append("3 tri # type name\n\n\n")
            out.append(f"3 # number of vertices per element\n"
                       f"{len(oct_panels)} # number of elements\n# Elements\n")
            for a, b, c in oct_panels:
                out.append(f"{a} {b} {c} \n")
            out.append(f"{len(oct_panels)} # number of geometric entity "
                       f"indices\n# Geometric entity indices\n")
            for _ in oct_panels:
                out.append("0 \n")
            return "".join(out)

        def emit_mphbin():
            import struct

            def bstr(text):
                return (len(text).to_bytes(4, "little")
                        + b"".join(ord(ch).to_bytes(4, "little") for ch in text))
            buf = b""
            buf += (0).to_bytes(4, "little") + (1).to_bytes(4, "little")
            buf += (1).to_bytes(4, "little") + bstr("mesh1")
            buf += (1).to_bytes(4, "little") + bstr("obj")
            buf += (0).to_bytes(4, "little") + (0).to_bytes(4, "little") \
                   + (1).to_bytes(4, "little") + bstr("Mesh")
            buf += (4).to_bytes(4, "little")   # Mesh version
            buf += (3).to_bytes(4, "little")   # sdim
            buf += (6).to_bytes(4, "little")   # number of vertices
            buf += (0).to_bytes(4, "little")   # lowest vertex index
            for x, y, z in oct_vertices:
                buf += struct.pack("<ddd", float(x), float(y), float(z))
            buf += (1).to_bytes(4, "little")   # number of element types
            buf += bstr("tri")
            buf += (3).to_bytes(4, "little")   # vertices per element
            buf += (len(oct_panels)).to_bytes(4, "little")
            for a, b, c in oct_panels:
                buf += b"".join(v.to_bytes(4, "little") for v in (a, b, c))
            buf += (len(oct_panels)).to_bytes(4, "little")
            for _ in oct_panels:
                buf += (0).to_bytes(4, "little")
            return buf

        with open(os.path.join(tmp, "Oct.mphtxt"), "w", encoding="utf-8") as f:
            f.write(emit_mphtxt())
        with open(os.path.join(tmp, "Oct.mphbin"), "wb") as f:
            f.write(emit_mphbin())

        comsol_pol_rows = {}
        for ext in ("mphtxt", "mphbin"):
            comsol_geo = os.path.join(tmp, f"Comsol.{ext}.scuffgeo")
            with open(comsol_geo, "w", encoding="utf-8") as f:
                f.write("OBJECT Cube\n\tMESHFILE Oct.%s\n\tMATERIAL PEC\n"
                        "ENDOBJECT\n" % ext)
            run(f"comsol_{ext}", geometry=comsol_geo, epfile=False,
                polfile=f"pol_comsol_{ext}.pol")
            comsol_pol_rows[ext] = read_pol(os.path.join(
                tmp, f"pol_comsol_{ext}.pol"))

        # identical to each other and to the pinned .msh reference values
        if comsol_pol_rows["mphtxt"] != comsol_pol_rows["mphbin"]:
            raise AssertionError("COMSOL text and binary parses disagree")
        label, vals = comsol_pol_rows["mphtxt"][0]
        if label != "Cube":
            raise AssertionError(f"unexpected .pol label {label!r}")
        for i in range(3):
            diag = vals[4 * i]
            if abs(diag - 3.946676) > 1e-5:
                raise AssertionError(f"COMSOL mesh alpha diag[{i}]={diag}, "
                                     f"expected 3.946676")
        for i, off in enumerate(vals):
            if i in (0, 4, 8):
                continue
            if abs(off) > 1e-9:
                raise AssertionError(f"COMSOL mesh alpha off-diagonal[{i}]={off}")

    print("PASSED: ScuffStatic CRLF + polfile-determinism + matrix-cache "
          "regression tests (upstream issues #54, #247, #143)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
