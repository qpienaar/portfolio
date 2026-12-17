#!/usr/bin/env python3
"""Convert this case's OpenMC CSG XML to STEP with GeoUNED."""

import geouned


converter = geouned.CsgToCad()
converter.read_csg_file(input_filename="geometry.xml", csg_format="openmc_xml")
converter.build_universe()
converter.export_cad("geometry.stp", fuse_materials=True)
