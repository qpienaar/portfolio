# MS Research

This folder contains example code from my MS research, “Constructive Solid Geometry and Boundary Representation Modeling and Simulation for Nuclear Fission and Fusion,” as described in my [master’s thesis](Quinten_MS_Thesis.pdf).

## Overview

For decades, simulation and modeling in the nuclear community have coalesced around the use of constructive solid geometry, or CSG, as their solid modeling kernel. However, fusion and advanced fission reactors are difficult to describe with CSG, and are therefore generally modeled with a boundary representation, or BREP, modeling kernel. Nevertheless, many advanced nuclear simulation codes such as OpenMC and MCNP rely on CSG representations, which presents a barrier for those conducting BREP-based modeling. Recent developments performing GPU acceleration of neutronics on unstructured meshes have begun to make BREP a feasible alternative to CSG for advanced nuclear simulation, and have led to a number of works comparing the benefits and drawbacks of CSG and BREP neutronics [4, 5, 6]. However, obtaining representations of a reactor in both CSG and BREP to conduct experimentation can be challenging, and many legacy reactor models exist solely in a CSG representation. This work presents a custom CSG to BREP conversion tool, QReverse, built off of the open-source GEOUNED CSG to BREP converter, with improvements to surface parameterization and construction, lattice handling, degenerate topology detection and repair, and material-wise solid fusion [7, 8]. QReverse is demonstrated on the C5CE model, and a partitioning strategy for converting large-scale models, developed through work on the ITER C-model, is described [9, 10]. Additionally, a comparison between CSG and mesh-based neutronics on C5CE is conducted with OpenMC and PUMI-Tally, and coupled neutronics-finite element simulation is demonstrated with MFEM [11, 12, 13]. It was discovered that QReverse can convert simple CSG models with high accuracy, and volumetric error introduced in mesh generation can lead to disagreement between mesh and CSG neutronics. Finally, multiphysics simulation revealed that mesh-based neutronics better preserves the spatial distribution of neutronic quantities, such as neutron heating, than material-integrated CSG tallies.

## Directory layout

The top level contains the C5CE OpenMC inputs, the reference STEP model, and the Gmsh script. `csg-to-step/` contains the fused STEP converter and its inputs. `mesh-06/particles_10000/` contains archived run logs and tally summaries. `heat-transfer/` contains the MFEM solver and the VTU converter.

## Replicate the 6-point C5CE neutron-heating case

Run the following six steps from this directory. You’ll need GeoUNED, the Gmsh Python module, the Omega_h CLI, PUMITally-enabled OpenMC, and an ENDF/B-VIII.0 HDF5 cross-section library. The C++ tools require CMake, a C++17 compiler, MFEM, VTK, and HDF5 C++ libraries.

### 1. Convert OpenMC CSG to fused STEP

[csgtostep.py](csg-to-step/csgtostep.py) reads the conversion copies of `geometry.xml` and `materials.xml` and writes `csg-to-step/geometry.stp` with material fusion enabled.

```sh
(cd csg-to-step && python csgtostep.py)
```

### 2. Generate the 6-point Gmsh mesh

[mesh_v2.py](mesh_v2.py) reads the bundled top-level `geometry.stp` and writes `geometry_6pts.msh`. To mesh the STEP generated in step 1, copy it over the top-level STEP in a working copy.

```sh
python mesh_v2.py
```

### 3. Convert the Gmsh mesh to Omega_h

Convert the mesh and scale its coordinates from millimeters to centimeters. Check the resulting bounds against `geometry.xml`. Some Omega_h builds name the last two tools `osh_scale` and `osh_describe`. [PUMITally mesh preparation instructions](https://gist.github.com/Fuad-HH/bf16253e70ae0122800f2128b9fd4a8f#file-install-pumi-tally-using-spack-md)

```sh
msh2osh geometry_6pts.msh geometry_6pts.osh
scale geometry_6pts.osh geometry_6pts_cm.osh 0.1
describe geometry_6pts_cm.osh
```

### 4. Run PUMITally neutron heating

Copy the four OpenMC XML inputs into a run directory.

```sh
mkdir -p run
cp geometry.xml materials.xml settings.xml tallies.xml run/
```

Set `<cross_sections>` in `run/materials.xml` to your local ENDF/B-VIII.0 library index, then run the 10,000-particle case.

```sh
(cd run && openmc --heating_tally --ohMesh ../geometry_6pts_cm.osh)
```

### 5. Solve heat transfer with MFEM

[calc_HT.cpp](heat-transfer/calc_HT.cpp) reads the Gmsh mesh and the PUMITally heating field and writes the native MFEM mesh, temperature, raw tally, and heat-source fields to `run-mfem/`.

```sh
cmake -S heat-transfer -B build
cmake --build build --target calc_HT mfem_to_vtu
./build/calc_HT geometry_6pts.msh \
  run/fluxresult.vtk/pieces/piece_0.vtu run-mfem
```

### 6. Export the MFEM result to VTK

[mfem_to_vtu.cpp](heat-transfer/mfem_to_vtu.cpp) writes temperature as point data and raw tally and heat source as cell data. Open the resulting `run-heating.vtu` in ParaView.

```sh
./build/mfem_to_vtu run-mfem run-heating.vtu
```
