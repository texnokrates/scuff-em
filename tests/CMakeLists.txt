# Regression tests and the CheckSCUFFData helper.

add_executable(CheckSCUFFData CheckSCUFFData.cc)
target_link_libraries(CheckSCUFFData PRIVATE scuff scuff_common)

if(SCUFF_INSTALL_TESTS)
  install(TARGETS CheckSCUFFData
    RUNTIME DESTINATION "${CMAKE_INSTALL_DATADIR}/scuff-em/tests"
  )
endif()

set(MIE_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Mie")
set(MIE_BUILD_DIR "${CMAKE_CURRENT_BINARY_DIR}/Mie")
set(FRESNEL_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Fresnel")
set(FRESNEL_BUILD_DIR "${CMAKE_CURRENT_BINARY_DIR}/Fresnel")

set(MIE_DATA
  OmegaFile
  EPFile
  LossySphere_327.scuffgeo
  Sphere_327.msh
  Checklist.DSIPFT
  Checklist.EMTPFT
  Checklist.Moments
  Checklist.EPFile.total
)
set(MIE_REFERENCE_DATA
  LossySphere_327.DSIPFT
  LossySphere_327.EMTPFT
  LossySphere_327.Moments
  LossySphere_327.EPFile.total
  LossySphere_327.Runtime
)

set(FRESNEL_DATA
  E10HalfSpace_40.scuffgeo
  Square_40.msh
  Fresnel.Checklist
)
set(FRESNEL_REFERENCE_DATA
  E10HalfSpace_40.Runtime
  E10HalfSpace_40.transmission
)

file(MAKE_DIRECTORY "${MIE_BUILD_DIR}/reference")
file(MAKE_DIRECTORY "${FRESNEL_BUILD_DIR}/reference")
foreach(_file IN LISTS MIE_DATA)
  configure_file("${MIE_SOURCE_DIR}/${_file}" "${MIE_BUILD_DIR}/${_file}" COPYONLY)
endforeach()
foreach(_file IN LISTS MIE_REFERENCE_DATA)
  configure_file("${MIE_SOURCE_DIR}/reference/${_file}"
                 "${MIE_BUILD_DIR}/reference/${_file}" COPYONLY)
endforeach()
foreach(_file IN LISTS FRESNEL_DATA)
  configure_file("${FRESNEL_SOURCE_DIR}/${_file}"
                 "${FRESNEL_BUILD_DIR}/${_file}" COPYONLY)
endforeach()
foreach(_file IN LISTS FRESNEL_REFERENCE_DATA)
  configure_file("${FRESNEL_SOURCE_DIR}/reference/${_file}"
                 "${FRESNEL_BUILD_DIR}/reference/${_file}" COPYONLY)
endforeach()

if(SCUFF_INSTALL_TESTS)
  set(_mie_install_files "")
  foreach(_file IN LISTS MIE_DATA)
    list(APPEND _mie_install_files "${MIE_SOURCE_DIR}/${_file}")
  endforeach()
  set(_mie_reference_install_files "")
  foreach(_file IN LISTS MIE_REFERENCE_DATA)
    list(APPEND _mie_reference_install_files "${MIE_SOURCE_DIR}/reference/${_file}")
  endforeach()
  set(_fresnel_install_files "")
  foreach(_file IN LISTS FRESNEL_DATA)
    list(APPEND _fresnel_install_files "${FRESNEL_SOURCE_DIR}/${_file}")
  endforeach()
  set(_fresnel_reference_install_files "")
  foreach(_file IN LISTS FRESNEL_REFERENCE_DATA)
    list(APPEND _fresnel_reference_install_files "${FRESNEL_SOURCE_DIR}/reference/${_file}")
  endforeach()

  install(FILES ${_mie_install_files}
    DESTINATION "${CMAKE_INSTALL_DATADIR}/scuff-em/tests/Mie"
  )
  install(FILES ${_mie_reference_install_files}
    DESTINATION "${CMAKE_INSTALL_DATADIR}/scuff-em/tests/Mie/reference"
  )
  install(FILES ${_fresnel_install_files}
    DESTINATION "${CMAKE_INSTALL_DATADIR}/scuff-em/tests/Fresnel"
  )
  install(FILES ${_fresnel_reference_install_files}
    DESTINATION "${CMAKE_INSTALL_DATADIR}/scuff-em/tests/Fresnel/reference"
  )
  install(PROGRAMS
    "${MIE_SOURCE_DIR}/TestMie.sh"
    DESTINATION "${CMAKE_INSTALL_DATADIR}/scuff-em/tests/Mie"
  )
  install(PROGRAMS
    "${FRESNEL_SOURCE_DIR}/TestFresnel.sh"
    DESTINATION "${CMAKE_INSTALL_DATADIR}/scuff-em/tests/Fresnel"
  )
endif()

if(BUILD_TESTING)
  # The integration tests below run with OMP_NUM_THREADS set from the
  # SCUFF_TEST_OMP_THREADS cache variable (see cmake/ScuffOptions.cmake;
  # default 2, sized for the small CI runners).
  add_test(NAME Mie
    COMMAND "${CMAKE_COMMAND}" -E env
      "CHECKSCUFFDATA=${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/CheckSCUFFData"
      "PATH=${CMAKE_RUNTIME_OUTPUT_DIRECTORY}:$ENV{PATH}"
      "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
      bash "${MIE_SOURCE_DIR}/TestMie.sh"
  )
  set_tests_properties(Mie PROPERTIES
    WORKING_DIRECTORY "${MIE_BUILD_DIR}"
    TIMEOUT 1800
  )

  add_test(NAME Fresnel
    COMMAND "${CMAKE_COMMAND}" -E env
      "CHECKSCUFFDATA=${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/CheckSCUFFData"
      "PATH=${CMAKE_RUNTIME_OUTPUT_DIRECTORY}:$ENV{PATH}"
      "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
      bash "${FRESNEL_SOURCE_DIR}/TestFresnel.sh"
  )
  set_tests_properties(Fresnel PROPERTIES
    WORKING_DIRECTORY "${FRESNEL_BUILD_DIR}"
    TIMEOUT 1800
  )

  # Smoke test for the first typed CLI11 application migration.  It is a
  # small LMax=1 problem, so it runs quickly compared with the Mie suite.
  set(TMATRIX_CLI_DIR "${CMAKE_CURRENT_BINARY_DIR}/TMatrixCli")
  file(MAKE_DIRECTORY "${TMATRIX_CLI_DIR}")
  foreach(_file SphericalShell.scuffgeo Sphere_R1P0.msh Sphere_R0P5.msh)
    configure_file("${PROJECT_SOURCE_DIR}/examples/SphericalShell/${_file}"
                   "${TMATRIX_CLI_DIR}/${_file}" COPYONLY)
  endforeach()
  add_test(NAME TMatrixCli
    COMMAND scuff-tmatrix
      --geometry SphericalShell.scuffgeo
      --LMax 1
      --omega 0.001
      --FileBase "${TMATRIX_CLI_DIR}/TMatrixCli"
  )
  set_tests_properties(TMatrixCli PROPERTIES
    WORKING_DIRECTORY "${TMATRIX_CLI_DIR}"
    TIMEOUT 300
  )

  # Regression test for --TransFile handling in scuff-scatter and scuff-ldos
  # (upstream issue #245).
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(Python3_Interpreter_FOUND)
    add_test(NAME TransFile
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestTransFile.py"
        "$<TARGET_FILE:scuff-scatter>"
        "$<TARGET_FILE:scuff-ldos>"
    )
    set_tests_properties(TransFile PROPERTIES TIMEOUT 300)

    # Regression test for periodic (LATTICE) geometries in scuff-neq
    # (upstream issue #217).
    add_test(NAME PeriodicNEQ
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestPeriodicNEQ.py"
        "$<TARGET_FILE:scuff-neq>"
    )
    # Generous budget: under local -j 8 runs with SCUFF_TEST_OMP_THREADS=20
    # the test stays well within 900 s on an unloaded machine, but shared
    # workstations at co-user load ~180 (observed 2026-12-24, malakiitti)
    # push even a standalone ASan run past it: budget doubled to 1800 s.
    # the suite oversubscribes the machine (~8x20 threads on 80 cores).
    set_tests_properties(PeriodicNEQ PROPERTIES TIMEOUT 1800)

    # Regression test for scuff-rf --FVMesh field patterns and the
    # --ZParameters frequency sweep (upstream issue #231).
    add_test(NAME ScuffRF
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffRF.py"
        "$<TARGET_FILE:scuff-rf>"
        "${PROJECT_SOURCE_DIR}/examples/YagiUdaAntennas"
    )
    set_tests_properties(ScuffRF PROPERTIES TIMEOUT 300)

    # Regression test for scuff-rf port files in the documented
    # POSITIVE/NEGATIVE syntax, including point/multi-surface terminals,
    # missing negative terminals, and the --Moments Z-matrix corruption
    # (upstream issue #190).
    add_test(NAME ScuffRF190
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffRF190.py"
        "$<TARGET_FILE:scuff-rf>"
        "${PROJECT_SOURCE_DIR}/examples/MicrostripDevices"
    )
    set_tests_properties(ScuffRF190 PROPERTIES TIMEOUT 300)

    # Regression test for implicit substrate support in scuff-rf
    # (--substratefile and SUBSTRATE...ENDSUBSTRATE; texnokrates#1,
    # equivalently HomerReid #236/#211/#145).
    add_test(NAME ScuffRFSubstrate
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffRFSubstrate.py"
        "$<TARGET_FILE:scuff-rf>"
        "${PROJECT_SOURCE_DIR}/examples/MicrostripDevices"
    )
    set_tests_properties(ScuffRFSubstrate PROPERTIES TIMEOUT 600)

    # Regression test for scuff-integrate on scuff-neq .SIFlux files:
    # HMatrix::ImportFromText string-column alignment, HMatrix::Sort
    # comparator strict weak ordering, scuff-integrate temperature
    # indexing, and per-destination totals (upstream issues
    # #237/#229/#180).
    add_test(NAME ScuffIntegrate
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffIntegrate.py"
        "$<TARGET_FILE:scuff-integrate>"
    )
    set_tests_properties(ScuffIntegrate PROPERTIES TIMEOUT 300)

    # Regression test for 1D periodic cylindrical fibers at short wavelengths
    # in scuff-scatter (upstream issue #218: GFullTwiddle1D K[2] overflow,
    # CreateGBarAccelerator RhoPoints[1000] overflow, and 1D Ewald EOpt
    # overflow).
    add_test(NAME PeriodicCylinder
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestPeriodicCylinder.py"
        "$<TARGET_FILE:scuff-scatter>"
    )
    set_tests_properties(PeriodicCylinder PROPERTIES TIMEOUT 900)

    # Regression test for scuff-neq --DSIPoints / --DSIPoints2 / --DSIMesh
    # method dispatch, stdin args files, and unwritable output paths
    # (upstream issue #155).
    add_test(NAME ScuffNEQDSI
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffNEQDSI.py"
        "$<TARGET_FILE:scuff-neq>"
    )
    set_tests_properties(ScuffNEQDSI PROPERTIES TIMEOUT 900)

    # Regression test for SURFACE_IMPEDANCE sheets as thermal sources and
    # destinations in scuff-neq (upstream issue #117): dressed-Rytov sheet
    # source, PEC-aware FSC bilinear indexing, analytic two-sheet PvH flux,
    # DSIPFT-vs-EMTPFT cross agreement, OPFT NEQ gating, LATTICE rejection.
    add_test(NAME ScuffNEQImpedance
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffNEQImpedance.py"
        "$<TARGET_FILE:scuff-neq>"
        "$<TARGET_FILE:scuff-scatter>"
    )
    # Sanitizer trees are the slow regime (6-core desktop, OMP 2):
    # ~10 min standalone under ASan+UBSan after the 2026-12-22 part-B
    # mesh reduction; slower shared boxes get the full 4200 s budget.
    set_tests_properties(ScuffNEQImpedance PROPERTIES TIMEOUT 4200)

    # Regression test for scuff-scatter PFT methods with multiple summed
    # incident fields: EMTPFT/MomentPFT extinction must sum over the whole
    # IncField chain (upstream issue #232).
    add_test(NAME MultiFieldPFT
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestMultiFieldPFT.py"
        "$<TARGET_FILE:scuff-scatter>"
        "${PROJECT_SOURCE_DIR}/examples/SolidSphere/Sphere_138.msh"
    )
    set_tests_properties(MultiFieldPFT PROPERTIES TIMEOUT 300)

    # Regression test for magnetic-dipole point sources in scuff-scatter:
    # --mdLocation/--mdStrength options (upstream issue #98; libIncField's
    # LIF_MAGNETIC_DIPOLE PointSource support was previously reachable only
    # through --IFFile MPS lines).  Checks EM duality (m-dipole vs Z0^2 *
    # e-dipole PFT columns on an eps=mu sphere), lossless energy
    # conservation, cross-method PFT agreement, and --IFFile equivalence.
    add_test(NAME MagneticDipole
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestMagneticDipole.py"
        "$<TARGET_FILE:scuff-scatter>"
        "${PROJECT_SOURCE_DIR}/examples/SolidSphere/Sphere_138.msh"
    )
    set_tests_properties(MagneticDipole PROPERTIES TIMEOUT 900)

    # Regression test for --PlotFlux / --PlotPFTFlux with the EMTPFT
    # method: per-edge flux visualization files in scuff-neq and
    # scuff-scatter (upstream issue #115).
    add_test(NAME ScuffNEQPlotFlux
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffNEQPlotFlux.py"
        "$<TARGET_FILE:scuff-neq>"
        "$<TARGET_FILE:scuff-scatter>"
    )
    set_tests_properties(ScuffNEQPlotFlux PROPERTIES TIMEOUT 300)

    # Regression test for SURFACE_IMPEDANCE sheets as scuff-neq thermal
    # sources (upstream issue #117): EMT-method sheet emission with
    # reciprocity, exact lossless-sheet vanishing, PEC-limit behavior,
    # and rejection of the not-yet-supported OPFT/DSI/SRFlux paths.
    add_test(NAME ScuffNEQSheets
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffNEQSheets.py"
        "$<TARGET_FILE:scuff-neq>"
        "$<TARGET_FILE:scuff-scatter>"
    )
    set_tests_properties(ScuffNEQSheets PROPERTIES TIMEOUT 600)

    # Regression test for scuff-static with Windows (CRLF) line endings
    # in excitation and potential files (upstream issue #54).
    add_test(NAME ScuffStatic
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffStatic.py"
        "$<TARGET_FILE:scuff-static>"
    )
    set_tests_properties(ScuffStatic PROPERTIES TIMEOUT 300)

    # Regression test for scuff-ldos --HalfSpace --SkipBZIntegration:
    # PEC half-space DGFs vs the exact image method, lossy half-space
    # vs the quasi-static image limit (upstream issue #171).
    add_test(NAME ScuffLDOSHalfSpace
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffLDOSHalfSpace.py"
        "$<TARGET_FILE:scuff-ldos>"
    )
    set_tests_properties(ScuffLDOSHalfSpace PROPERTIES TIMEOUT 900)

    # Regression test for scuff-tmatrix normalization: sphere diagonal
    # T-matrix entries vs analytic Mie coefficients (upstream issue #141),
    # also covering relative MESHPATH .scuffgeo parsing.
    add_test(NAME TMatrixSphere
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestTMatrixSphere.py"
        "$<TARGET_FILE:scuff-tmatrix>"
    )
    set_tests_properties(TMatrixSphere PROPERTIES TIMEOUT 600)

    # Regression test for scuff-neq --EPFile consistency between
    # --TransFile displacements and direct .scuffgeo displacements
    # (upstream issue #58; also covers the region-membership
    # untransform path of #245's machinery).
    add_test(NAME ScuffNEQEPTrans
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffNEQEPTrans.py"
        "$<TARGET_FILE:scuff-neq>"
    )
    set_tests_properties(ScuffNEQEPTrans PROPERTIES TIMEOUT 1200)

    # Regression test for the 1D-periodic PEC beam all-NaN scattered
    # fields (upstream issue #243) on the reporter's mesh.
    add_test(NAME PECBeam1D
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestPECBeam1D.py"
        "$<TARGET_FILE:scuff-scatter>"
        "${CMAKE_CURRENT_SOURCE_DIR}/RoundedBeamUnitCell.msh"
    )
    set_tests_properties(PECBeam1D PROPERTIES TIMEOUT 600)

    # Regression test for the periodic cube-on-film scuff-transmission
    # abort (upstream issue #24): vendored unit-cell meshes, normal
    # incidence, physical amplitudes + the region-declaration error path.
    add_test(NAME ScuffTransmission
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffTransmission.py"
        "$<TARGET_FILE:scuff-transmission>"
        "${CMAKE_CURRENT_SOURCE_DIR}"
    )
    # ASan ScuffTransmission measured 837 s in-suite on a loaded (~180) box
    # (2026-12-24, build-full): budget raised.
    set_tests_properties(ScuffTransmission PROPERTIES TIMEOUT 1800)

    # Regression test for scuff-caspol geometry-file two-point DGF path
    # (upstream issue #223): named singular error on the reporter's open
    # plate; finite .byXi on a closed box plate.
    add_test(NAME ScuffCaspol
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffCaspol.py"
        "$<TARGET_FILE:scuff-caspol>"
        "${CMAKE_CURRENT_SOURCE_DIR}"
    )
    # ASan build-full measured 1717 s for this test on a loaded box (2026-12-24):
    set_tests_properties(ScuffCaspol PROPERTIES TIMEOUT 3600)

    # Regression test for the scuff-static parallel-plate constant
    # potential offset (upstream issue #120) on the reporter's mesh.
    add_test(NAME ScuffStaticPlates
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffStaticPlates.py"
        "$<TARGET_FILE:scuff-static>"
        "${CMAKE_CURRENT_SOURCE_DIR}/ParallelPlates.msh"
    )
    set_tests_properties(ScuffStaticPlates PROPERTIES TIMEOUT 600)

    # Regression test for scuff-neq multi-material junctions
    # (upstream #96): SCUFF_HALF_RWG geometry mixing open junction
    # shells with a closed body (former null-memcpy UB in
    # InitRWGSurface), junction detection count, and body reciprocity.
    add_test(NAME ScuffNEQMMJ
      COMMAND "${CMAKE_COMMAND}" -E env
        "OMP_NUM_THREADS=${SCUFF_TEST_OMP_THREADS}"
        "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/TestScuffNEQMMJ.py"
        "$<TARGET_FILE:scuff-neq>"
    )
    set_tests_properties(ScuffNEQMMJ PROPERTIES TIMEOUT 1200)
  endif()
endif()

add_subdirectory(unit)
