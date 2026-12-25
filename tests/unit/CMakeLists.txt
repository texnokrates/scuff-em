# Unit tests for libhrutil and the command-line migration.
#
# These tests link against the aggregate library so that they exercise the
# same code that the installed applications use.  They are intentionally
# dependency-free: a tiny assertion harness keeps the CI footprint small and
# avoids adding a test framework to the public build.

add_executable(scuff-unit-tests TestMain.cc)
target_link_libraries(scuff-unit-tests PRIVATE scuff scuff_common)

add_executable(scuff-typed-cli-tests ScuffCLITest.cc)
target_link_libraries(scuff-typed-cli-tests PRIVATE scuff scuff_common scuff_cli11)

add_executable(scuff-geometry-tests GeometryTest.cc)
target_link_libraries(scuff-geometry-tests PRIVATE scuff scuff_common)

add_executable(scuff-spherical-tests SphericalTest.cc)
target_link_libraries(scuff-spherical-tests PRIVATE scuff scuff_common)

add_executable(scuff-mesh-parser-tests MeshParserTest.cc)
target_link_libraries(scuff-mesh-parser-tests PRIVATE scuff scuff_common)

# Real COMSOL-exported .mphtxt fixtures for the modern COMSOL mesh reader
# (see ComsolTestData/README.md for provenance).
set(COMSOL_TEST_DATA_DIR "${CMAKE_CURRENT_BINARY_DIR}/ComsolTestData")
file(MAKE_DIRECTORY "${COMSOL_TEST_DATA_DIR}")
foreach(_file "${CMAKE_CURRENT_SOURCE_DIR}/ComsolTestData/busbar_with_selections.mphtxt"
              "${CMAKE_CURRENT_SOURCE_DIR}/ComsolTestData/mesh_example_intro.mphtxt"
              "${CMAKE_CURRENT_SOURCE_DIR}/ComsolTestData/mesh_example_with_domain_geom_info.mphtxt"
              "${CMAKE_CURRENT_SOURCE_DIR}/ComsolTestData/mesh_example_without_domain_geom_info.mphtxt")
  get_filename_component(_name "${_file}" NAME)
  configure_file("${_file}" "${COMSOL_TEST_DATA_DIR}/${_name}" COPYONLY)
endforeach()
target_compile_definitions(scuff-mesh-parser-tests PRIVATE
  SCUFF_MPH_TEST_DATA_DIR="${COMSOL_TEST_DATA_DIR}")
if(HAVE_LIBGMSH)
  if(SCUFF_GMSH_INCLUDE_DIRS)
    target_include_directories(scuff-mesh-parser-tests PRIVATE ${SCUFF_GMSH_INCLUDE_DIRS})
  endif()
  target_link_libraries(scuff-mesh-parser-tests PRIVATE ${SCUFF_GMSH_TARGETS})
endif()

add_executable(scuff-beyn-tests
  BeynTest.cc
  "${PROJECT_SOURCE_DIR}/applications/scuff-spectrum/libBeyn.cc"
)
target_include_directories(scuff-beyn-tests PRIVATE
  "${PROJECT_SOURCE_DIR}/applications/scuff-spectrum"
)
target_link_libraries(scuff-beyn-tests PRIVATE scuff scuff_common)

add_executable(scuff-bem-complex-omega-tests BEMComplexOmegaTest.cc)
target_link_libraries(scuff-bem-complex-omega-tests PRIVATE scuff scuff_common)

# The geometry tests need real geometry and mesh files at run time; they
# are copied into the build tree so the test does not depend on the
# caller's working directory.
set(GEOMETRY_TEST_DIR "${CMAKE_CURRENT_BINARY_DIR}/GeometryTestData")
file(MAKE_DIRECTORY "${GEOMETRY_TEST_DIR}")
foreach(_file "${PROJECT_SOURCE_DIR}/tests/Mie/LossySphere_327.scuffgeo"
              "${PROJECT_SOURCE_DIR}/tests/Mie/Sphere_327.msh"
              "${PROJECT_SOURCE_DIR}/tests/Fresnel/E10HalfSpace_40.scuffgeo"
              "${PROJECT_SOURCE_DIR}/tests/Fresnel/Square_40.msh"
              "${CMAKE_CURRENT_SOURCE_DIR}/TwoSpheres.scuffgeo"
              "${CMAKE_CURRENT_SOURCE_DIR}/TwoOctahedra.scuffgeo"
              "${CMAKE_CURRENT_SOURCE_DIR}/ImpedanceSheets.scuffgeo"
              "${CMAKE_CURRENT_SOURCE_DIR}/ImpedanceSheetsPBC.scuffgeo"
              "${CMAKE_CURRENT_SOURCE_DIR}/ImpedanceSheetsPBCref.scuffgeo"
              "${CMAKE_CURRENT_SOURCE_DIR}/Octahedron.msh")
  get_filename_component(_name "${_file}" NAME)
  configure_file("${_file}" "${GEOMETRY_TEST_DIR}/${_name}" COPYONLY)
endforeach()

# The complex-omega test needs its own .scuffgeo files and the meshes
# they reference.
set(BEM_COMPLEX_OMEGA_TEST_DIR "${CMAKE_CURRENT_BINARY_DIR}/BEMComplexOmegaTestData")
file(MAKE_DIRECTORY "${BEM_COMPLEX_OMEGA_TEST_DIR}")
foreach(_file "${CMAKE_CURRENT_SOURCE_DIR}/CROctahedron.scuffgeo"
              "${CMAKE_CURRENT_SOURCE_DIR}/CRDrudeSphere.scuffgeo"
              "${CMAKE_CURRENT_SOURCE_DIR}/Octahedron.msh"
              "${PROJECT_SOURCE_DIR}/examples/SolidSphere/Sphere_138.msh")
  get_filename_component(_name "${_file}" NAME)
  configure_file("${_file}" "${BEM_COMPLEX_OMEGA_TEST_DIR}/${_name}" COPYONLY)
endforeach()

if(BUILD_TESTING)
  add_test(NAME UnitTests COMMAND scuff-unit-tests)
  set_tests_properties(UnitTests PROPERTIES TIMEOUT 300)

  add_test(NAME TypedCli COMMAND scuff-typed-cli-tests)
  set_tests_properties(TypedCli PROPERTIES TIMEOUT 120)

  add_test(NAME Geometry COMMAND scuff-geometry-tests)
  set_tests_properties(Geometry PROPERTIES
    WORKING_DIRECTORY "${GEOMETRY_TEST_DIR}"
    TIMEOUT 120)

  add_test(NAME Spherical COMMAND scuff-spherical-tests)
  set_tests_properties(Spherical PROPERTIES TIMEOUT 120)

  add_test(NAME MeshParser COMMAND scuff-mesh-parser-tests)
  set_tests_properties(MeshParser PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    TIMEOUT 120)

  add_test(NAME Beyn COMMAND scuff-beyn-tests)
  set_tests_properties(Beyn PROPERTIES TIMEOUT 120)

  add_test(NAME BEMComplexOmega COMMAND scuff-bem-complex-omega-tests)
  set_tests_properties(BEMComplexOmega PROPERTIES
    WORKING_DIRECTORY "${BEM_COMPLEX_OMEGA_TEST_DIR}"
    TIMEOUT 1800)
endif()
