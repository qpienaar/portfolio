# MS Research

This folder contains example code from my MS research, “Constructive Solid Geometry and Boundary Representation Modeling and Simulation for Nuclear Fission and Fusion,” as described in my [master’s thesis](Quinten_MS_Thesis.pdf).

## Overview

For decades, simulation and modeling in the nuclear community have coalesced around the use of constructive solid geometry, or CSG, as their solid modeling kernel. However, fusion and advanced fission reactors are difficult to describe with CSG, and are therefore generally modeled with a boundary representation, or BREP, modeling kernel. Nevertheless, many advanced nuclear simulation codes such as OpenMC and MCNP rely on CSG representations, which presents a barrier for those conducting BREP-based modeling. Recent developments performing GPU acceleration of neutronics on unstructured meshes have begun to make BREP a feasible alternative to CSG for advanced nuclear simulation, and have led to a number of works comparing the benefits and drawbacks of CSG and BREP neutronics. However, obtaining representations of a reactor in both CSG and BREP to conduct experimentation can be challenging, and many legacy reactor models exist solely in a CSG representation. This work presents a custom CSG to BREP conversion tool, QReverse, built off of the open-source GEOUNED CSG to BREP converter, with improvements to surface parameterization and construction, lattice handling, degenerate topology detection and repair, and material-wise solid fusion. QReverse is demonstrated on the C5CE model, and a partitioning strategy for converting large-scale models, developed through work on the ITER C-model, is described. Additionally, a comparison between CSG and mesh-based neutronics on C5CE is conducted with OpenMC and PUMI-Tally, and coupled neutronics-finite element simulation is demonstrated with MFEM. It was discovered that QReverse can convert simple CSG models with high accuracy, and volumetric error introduced in mesh generation can lead to disagreement between mesh and CSG neutronics. Finally, multiphysics simulation revealed that mesh-based neutronics better preserves the spatial distribution of neutronic quantities, such as neutron heating, than material-integrated CSG tallies.

## Directory layout

The six numbered folders match the six steps below. Generated files stay with the step that produces them. The `archive/` subfolders hold reference outputs and logs from the original run.

## Replicate the 6-point C5CE neutron-heating case

Run the commands from this directory. You’ll need GeoUNED, the Gmsh Python module, the Omega_h CLI, PUMITally-enabled OpenMC, and an ENDF/B-VIII.0 HDF5 cross-section library. The C++ tools require CMake, a C++17 compiler, MFEM, VTK, and HDF5 C++ libraries.

### 1. Convert OpenMC CSG to fused STEP

[01-csg-to-step/csgtostep.py](01-csg-to-step/csgtostep.py) reads the OpenMC geometry and materials in its folder and writes a fused `geometry.stp`.

```sh
(cd 01-csg-to-step && python csgtostep.py)
```

### 2. Generate the 6-point Gmsh mesh

[02-step-to-msh/mesh_v2.py](02-step-to-msh/mesh_v2.py) writes `02-step-to-msh/geometry_6pts.msh`.

```sh
(cd 02-step-to-msh && python mesh_v2.py ../01-csg-to-step/geometry.stp)
```

To start from the bundled reference STEP, run the same command with no STEP argument.

### 3. Convert the Gmsh mesh to Omega_h

In [03-msh-to-osh](03-msh-to-osh), convert the mesh, scale it from millimeters to centimeters, and check the resulting bounds against `04-pumitally/geometry.xml`. Some Omega_h builds call the last two tools `osh_scale` and `osh_describe`. [PUMITally mesh preparation instructions](https://gist.github.com/Fuad-HH/bf16253e70ae0122800f2128b9fd4a8f#file-install-pumi-tally-using-spack-md)

```sh
(
  cd 03-msh-to-osh &&
  msh2osh ../02-step-to-msh/geometry_6pts.msh geometry_6pts.osh &&
  scale geometry_6pts.osh geometry_6pts_cm.osh 0.1 &&
  describe geometry_6pts_cm.osh
)
```

### 4. Run PUMITally neutron heating

Copy the four OpenMC XML inputs from [04-pumitally](04-pumitally) into a run directory.

```sh
mkdir -p 04-pumitally/run
cp 04-pumitally/geometry.xml 04-pumitally/materials.xml \
  04-pumitally/settings.xml 04-pumitally/tallies.xml 04-pumitally/run/
```

Set `<cross_sections>` in `04-pumitally/run/materials.xml` to your local ENDF/B-VIII.0 library index, then run the 10,000-particle case.

```sh
(cd 04-pumitally/run && openmc --heating_tally --ohMesh ../../03-msh-to-osh/geometry_6pts_cm.osh)
```

### 5. Solve heat transfer with MFEM

[05-mfem/calc_HT.cpp](05-mfem/calc_HT.cpp) reads the Gmsh mesh and PUMITally heating field and writes the native MFEM mesh, temperature, raw tally, and heat source to `05-mfem/run-mfem/`. If CMake cannot locate your installed libraries, pass their installation prefixes with `-DCMAKE_PREFIX_PATH`.

```sh
cmake -S . -B build
cmake --build build --target calc_HT mfem_to_vtu
./build/calc_HT 02-step-to-msh/geometry_6pts.msh \
  04-pumitally/run/fluxresult.vtk/pieces/piece_0.vtu 05-mfem/run-mfem
```

### 6. Export the MFEM result to VTK

[06-vtk/mfem_to_vtu.cpp](06-vtk/mfem_to_vtu.cpp) exports temperature as point data and raw tally and heat source as cell data. Open `06-vtk/run-heating.vtu` in ParaView.

```sh
./build/mfem_to_vtu 05-mfem/run-mfem 06-vtk/run-heating.vtu
```
