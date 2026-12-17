#!/usr/bin/env python3
"""Convert this case's OpenMC CSG XML to STEP with GeoUNED."""

from pathlib import Path
from xml.etree import ElementTree

import geouned


output_name = "geometry.stp"
converter = geouned.CsgToCad()
converter.read_csg_file(input_filename="geometry.xml", csg_format="openmc_xml")
converter.build_universe()
converter.export_cad(output_name, fuse_materials=True)

# Make imported STEP labels agree with OpenMC/PUMI material names.
material_names = {
    f"Material_{material.get('id')}": material.get("name")
    for material in ElementTree.parse("materials.xml").findall("material")
}
step_path = Path(output_name)
step_text = step_path.read_text()
for generated_name, material_name in material_names.items():
    step_text = step_text.replace(generated_name, material_name)
step_path.write_text(step_text)
print(f"Wrote {step_path}")
