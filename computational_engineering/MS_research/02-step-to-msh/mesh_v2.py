"""Generate the 6-point Gmsh mesh from a STEP model."""

import argparse

import gmsh

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("step", nargs="?", default="geometry.stp", help="input STEP file")
args = parser.parse_args()
material_runs = [
      (1, "UO2", 528),
      (2, "MOX_4_3pct", 128),
      (3, "MOX_7_0pct", 200),
      (4, "MOX_8_7pct", 200),
      (5, "Fission_Chamber", 4),
      (6, "Guide_Tube", 96),
      (7, "Water", 1),
  ]

# import
print("Importing geometry...")
gmsh.initialize()
gmsh.model.add("geometry")
imported_entities = gmsh.model.occ.importShapes(args.step)
gmsh.model.occ.synchronize()

# mesh settings
print("Setting mesh settings...")

# Coarse bulk mesh
gmsh.option.setNumber("Mesh.MeshSizeMax", 30.0)

# Preserve approximately 12 segments around circular pin boundaries
gmsh.option.setNumber("Mesh.MinCircleNodes", 6)
gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 6)

# Do not propagate fine pin-boundary sizes through entire volumes
gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)

gmsh.option.setNumber("Mesh.ElementOrder", 1)

# export as GMSH 2.2
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.option.setNumber("Mesh.Binary", 0)

# read in material ids and names
print("Fragmenting volumes...")
volumes = gmsh.model.getEntities(3)

material_by_input = {}
material_names = {}
offset = 0
for material_id, material_name, count, in material_runs:
    material_names[material_id] = material_name
    for volume in volumes[offset : offset + count]:
        material_by_input[volume] = material_id
    offset += count

# fragment volumes to ensure non-manifold volume
fragments, fragment_map = gmsh.model.occ.fragment(volumes[:1], volumes[1:], removeObject=True, removeTool=True)
gmsh.model.occ.synchronize()

# map fragments to materials
output_by_material = {}
for material_id in material_names:
    output_by_material[material_id] = []

for index in range(len(volumes)):
    input_volume = volumes[index]
    material_id = material_by_input[input_volume]
    mapped_entities = fragment_map[index]

    for mapped_entity in mapped_entities:
        dimension = mapped_entity[0]
        output_volume_tag = mapped_entity[1]
        if dimension == 3:
              output_tags = output_by_material[material_id]

              # Avoid adding the same output volume twice
              if output_volume_tag not in output_tags:
                  output_tags.append(output_volume_tag)

# Create one physical volume group for each material
for material_id in material_names:
    material_name = material_names[material_id]
    output_tags = output_by_material[material_id]

    gmsh.model.addPhysicalGroup(3, output_tags, tag=material_id, name=material_name)

# generate 3d mesh
print("Beginning mesh...")
# Parallel 3-D tetrahedral meshing
gmsh.option.setNumber("Mesh.Algorithm3D", 10)  # HXT
gmsh.option.setNumber("General.NumThreads", 0) # Use available CPU threads
gmsh.model.mesh.generate(3)
gmsh.model.mesh.optimize()

print("Writing output file...")
gmsh.write("geometry_6pts.msh")
gmsh.finalize()
