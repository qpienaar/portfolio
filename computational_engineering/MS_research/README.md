# MS Research: Comparison of Mesh Based and CSG based Particle Transport Simulations

## Overview

Particle transport simulations in the Nuclear community broadly rely on Constructive Solid Geometry (CSG) modeling
regimes. Although these regimes offer cheap particle localization computations, they prove a bottleneck for complex
geometry construction often demanded in next generation nuclear reactors. PUMI PIC, 
offers the capability for GPU accelerated particle transport simulations based on boundary repersentation (BREP) geometry. My ongoing research
seeks to develop a robust pipeline to convert CSG geometry to BREP geometry, before conducting a thorough analysis
on performance and accuracy discrepancies between BREP mesh based particle transport simulations and traditional CSG based simulations.

## Research Questions

- What are the performance and accuracy tradeoffs between conducting particle transport simulations on CSG based geometry and BREP basded geometry?
- Can a robust pipeline be constructed which can move from a CSG based geometry, to a BREP based geometry and simulation?

## Technical Approach

1. Develop a reliable method to convert from CSG geometry to BREP geometry
2. Develop a suite of test geometries which are equivallently repersented in CSG and BREP
3. Conduct equivalent particle transport simulations with traditional CSG based methods and GPU accelerated BREP based methods
4. Analyze performance and accuracy discrepancies between CSG based simulations and BREP based simulations
5. Compile findings into a thesis report

## Tools

1. Conversion utility  https://geouned-org.github.io/GEOUNED/dev/index.html
2. Meshing             https://www.simmetrix.com/index.php/about-us
3. BREP simulation     https://github.com/SCOREC/pumi-pic

## Thesis and 6-point C5CE sample

The [master’s thesis](Quinten_MS_Thesis.pdf) presents the results and plots. The files here show one complete example from the workflow, a 10,000-particle continuous-energy neutron heating run on the 6-point C5CE mesh, followed by an MFEM heat-transfer solve and VTK export.

Use GeoUNED and the Gmsh Python module to regenerate the geometry and mesh. Install the Omega_h command-line tools for mesh conversion. Running transport requires a PUMITally-enabled OpenMC build and an ENDF/B-VIII.0 HDF5 cross-section library. Building the heat-transfer tools requires CMake, a C++17 compiler, MFEM, VTK, and the HDF5 C++ libraries. The commands below assume you start in this directory.

### 1. Convert OpenMC CSG to STEP

`csg-to-step/` contains the OpenMC geometry and materials used by GeoUNED. The converter enables material fusion and maps the exported STEP labels to the OpenMC material names.

```sh
(cd csg-to-step && python csgtostep.py)
```

This creates `csg-to-step/geometry.stp`. The top-level `geometry.stp` is the archived STEP input used for the sample mesh.

### 2. Generate the Gmsh mesh

```sh
python mesh_v2.py
```

The script reads the top-level `geometry.stp`, tags the volumes by material, and writes `geometry_6pts.msh`. The generated mesh is kept outside version control.

### 3. Generate the Omega_h mesh

Convert the Gmsh mesh with Omega_h's `msh2osh`. Use its scaling tool to convert coordinates from millimeters to centimeters for OpenMC. Some installations prefix the scaling and inspection commands with `osh_`.

```sh
msh2osh geometry_6pts.msh geometry_6pts.osh
scale geometry_6pts.osh geometry_6pts_cm.osh 0.1
describe geometry_6pts_cm.osh
```

Compare the reported coordinate bounds with the outer surfaces in `geometry.xml` before running transport. Pass the full generated `geometry_6pts_cm.osh/` directory, including its `0.osh` partition and metadata, to OpenMC. This is a regeneration procedure. The exact historical conversion command was not recorded. [PUMITally mesh preparation instructions](https://gist.github.com/Fuad-HH/bf16253e70ae0122800f2128b9fd4a8f#file-install-pumi-tally-using-spack-md)

### 4. Run PUMITally neutron heating

Create a fresh run directory from the four top-level OpenMC XML inputs.

```sh
mkdir -p run
cp geometry.xml materials.xml settings.xml tallies.xml run/
```

In `run/materials.xml`, change the `<cross_sections>` path to the index for your local ENDF/B-VIII.0 library. With the PUMITally-enabled `openmc` on your path, run:

```sh
(cd run && openmc --heating_tally --ohMesh ../geometry_6pts_cm.osh)
```

The archived run under `mesh-06/particles_10000/` retains the original command log, statepoint, summary, and tally text. A fresh run generates the VTK heating field at `run/fluxresult.vtk/pieces/piece_0.vtu`, which is the input to the solver below.

### 5. Solve the heat-transfer problem with MFEM

```sh
cmake -S heat-transfer -B build
cmake --build build --target calc_HT mfem_to_vtu
./build/calc_HT geometry_6pts.msh \
  run/fluxresult.vtk/pieces/piece_0.vtu \
  run-mfem
```

The solver uses the Gmsh mesh and PUMITally heating field and normalizes the heat source to 125 kW. It writes the native MFEM `mesh`, `temperature_C`, `input_flux_raw`, and `heat_source_W_m3` files. All four fields are generated in `run-mfem/`.

### 6. Export the MFEM result to VTK

```sh
./build/mfem_to_vtu run-mfem run-heating.vtu
```

The converter writes a shared-topology VTU with temperature on mesh points and raw flux and volumetric heat source on cells. Open `run-heating.vtu` in ParaView to inspect the fields.

## Acknowledgments

Dr. Jacob Merson, Center for Scientific Computation (SCOREC): https://scorec.rpi.edu/
