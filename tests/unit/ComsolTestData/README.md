# Real COMSOL-exported .mphtxt fixtures

Sample meshes exported by COMSOL Multiphysics, as distributed with the
deal.II test suite (`tests/grid/grids/comsol/` in
https://github.com/dealii/dealii, upstream of the COMSOL-documented
example meshes).  They exercise the modern `.mphtxt` reader
(`libs/libscuff/ParseMPHMesh.cc`) against genuine COMSOL output:

- `busbar_with_selections.mphtxt` -- 3D solid mesh (vtx/edg/tri/tet, Mesh
  v4) with three Selection objects; the tri elements carry 43 geometric
  entity indices (one per solid-boundary face), used to test MESHFILE
  tag selection.
- `mesh_example_intro.mphtxt` -- mixed tet/prism/vtx/edg/tri/quad mesh.
- `mesh_example_with_domain_geom_info.mphtxt` and
  `mesh_example_without_domain_geom_info.mphtxt` -- tet/prism meshes with
  and without per-element geometric entity indices; no surface elements,
  so the reader must report them as unusable for scuff-EM surfaces.

Files are redistributed here for regression testing only.
