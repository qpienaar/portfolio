# MS Research

This folder contains example code from my MS research, “Constructive Solid Geometry and Boundary Representation Modeling and Simulation for Nuclear Fission and Fusion,” as described in my [master’s thesis](Quinten_MS_Thesis.pdf).

## Overview

For decades, simulation and modeling in the nuclear community have coalesced around the use of constructive solid geometry, or CSG, as their solid modeling kernel. However, fusion and advanced fission reactors are difficult to describe with CSG, and are therefore generally modeled with a boundary representation, or BREP, modeling kernel. Nevertheless, many advanced nuclear simulation codes such as OpenMC and MCNP rely on CSG representations, which presents a barrier for those conducting BREP-based modeling. Recent developments performing GPU acceleration of neutronics on unstructured meshes have begun to make BREP a feasible alternative to CSG for advanced nuclear simulation, and have led to a number of works comparing the benefits and drawbacks of CSG and BREP neutronics. However, obtaining representations of a reactor in both CSG and BREP to conduct experimentation can be challenging, and many legacy reactor models exist solely in a CSG representation. This work presents a custom CSG to BREP conversion tool, QReverse, built off of the open-source GEOUNED CSG to BREP converter, with improvements to surface parameterization and construction, lattice handling, degenerate topology detection and repair, and material-wise solid fusion. QReverse is demonstrated on the C5CE model, and a partitioning strategy for converting large-scale models, developed through work on the ITER C-model, is described. Additionally, a comparison between CSG and mesh-based neutronics on C5CE is conducted with OpenMC and PUMI-Tally, and coupled neutronics-finite element simulation is demonstrated with MFEM. It was discovered that QReverse can convert simple CSG models with high accuracy, and volumetric error introduced in mesh generation can lead to disagreement between mesh and CSG neutronics. Finally, multiphysics simulation revealed that mesh-based neutronics better preserves the spatial distribution of neutronic quantities, such as neutron heating, than material-integrated CSG tallies.

## Directory layout

The six numbered folders match the six steps below. Generated files stay with the step that produces them. The `archive/` subfolders hold reference outputs and logs from the original run.

## Replicate the 6-point C5CE neutron-heating case

### 1. Convert OpenMC CSG to fused STEP

[01-csg-to-step](01-csg-to-step) contains the GeoUNED script that converts the OpenMC CSG geometry into a STEP model with material fusion enabled.

### 2. Generate the 6-point Gmsh mesh

[02-step-to-msh](02-step-to-msh) contains the Gmsh script and a reference STEP model. The script generates the 6-point tetrahedral mesh.

### 3. Convert the Gmsh mesh to Omega_h

[03-msh-to-osh](03-msh-to-osh) describes how Omega_h converts the Gmsh mesh to an `.osh` mesh. The coordinates are scaled from millimeters to centimeters to match OpenMC.

### 4. Run PUMITally neutron heating

[04-pumitally](04-pumitally) contains the OpenMC inputs for the 10,000-particle case. The custom OpenMC–PUMITally build uses the Omega_h mesh to tally neutron heating and writes the heating field in VTK format. The materials input needs a local ENDF/B-VIII.0 cross-section index.

### 5. Solve heat transfer with MFEM

[05-mfem](05-mfem) contains the solver that uses the Gmsh mesh and the PUMITally heating field to calculate temperature. It saves the mesh, temperature, raw tally, and heat source in native MFEM format.

### 6. Export the MFEM result to VTK

[06-vtk](06-vtk) contains the converter that writes the MFEM results to VTU for visualization. Temperature is stored on points, and the raw tally and heat source are stored on cells.
