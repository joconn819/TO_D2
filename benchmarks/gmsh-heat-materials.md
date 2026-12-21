# Named conductivities on structured Gmsh heat meshes

The 2D structured Gmsh heat case can assign a named conductivity to each
design or fixed-solid physical cell group. Keep-outs use the default
conductivity at the numerical density floor. All physical groups must
still have explicit roles. The material table and assignments are
recorded in the resolved case and domain-region artifact.

The runner maps physical groups to cell-aligned material rectangles and
the heat solver combines their coefficients with the imported role map.
The supported slice uses Q1, OC or MMA, and assembled or portable
operators. Imported material realization and unstructured meshes remain open.

The [fixture](../cases/heat-gmsh-materials-2d.json) is checked at two
refinement levels against independent Q1 assembly. The tests also compare
assembled and portable objective histories.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  build/reference-venv/bin/python tests/check_heat_gmsh_materials.py \
  --executable "$PWD/build/repo-serial/projection-bin/topd2" --backend serial
```

Repeat with the CUDA build and `--backend cuda`. See the
[verification archive](../docs/assets/data/gmsh-heat-materials-20261221/).
