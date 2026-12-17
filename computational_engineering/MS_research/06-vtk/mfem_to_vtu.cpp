#include "mfem.hpp"

#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkDoubleArray.h>
#include <vtkIntArray.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>

using namespace mfem;
using namespace std;

namespace
{

unique_ptr<GridFunction> load_grid_function(const filesystem::path &path,
                                            Mesh &mesh)
{
    ifstream input(path);
    MFEM_VERIFY(input, "Unable to open MFEM GridFunction: " << path);
    return make_unique<GridFunction>(&mesh, input);
}

real_t grid_function_value(const GridFunction &field, int signed_dof)
{
    if (signed_dof >= 0) {
        return field(signed_dof);
    }
    return -field(-1 - signed_dof);
}

void add_vertex_field(vtkUnstructuredGrid &vtk_mesh,
                      const string &name,
                      const GridFunction &field,
                      int number_of_vertices)
{
    const FiniteElementSpace *space = field.FESpace();
    MFEM_VERIFY(field.VectorDim() == 1,
                name << " must be a scalar GridFunction");
    MFEM_VERIFY(space->GetNDofs() == number_of_vertices,
                name << " has " << space->GetNDofs()
                     << " scalar degrees of freedom, but the mesh has "
                     << number_of_vertices << " vertices");
    MFEM_VERIFY(field.Size() == number_of_vertices,
                name << " has " << field.Size()
                     << " stored values, but the mesh has "
                     << number_of_vertices << " vertices");

    vtkNew<vtkDoubleArray> values;
    values->SetName(name.c_str());
    values->SetNumberOfComponents(1);
    values->SetNumberOfTuples(number_of_vertices);

    Array<int> vertex_dofs;
    for (int vertex = 0; vertex < number_of_vertices; ++vertex) {
        space->GetVertexDofs(vertex, vertex_dofs);
        MFEM_VERIFY(vertex_dofs.Size() == 1,
                    name << " is not a scalar H1 field with exactly one "
                         << "degree of freedom per mesh vertex");
        values->SetValue(vertex,
                         static_cast<double>(
                             grid_function_value(field, vertex_dofs[0])));
    }

    vtk_mesh.GetPointData()->AddArray(values);
}

void add_element_field(vtkUnstructuredGrid &vtk_mesh,
                       const string &name,
                       const GridFunction &field,
                       int number_of_elements)
{
    const FiniteElementSpace *space = field.FESpace();
    MFEM_VERIFY(field.VectorDim() == 1,
                name << " must be a scalar GridFunction");
    MFEM_VERIFY(space->GetNE() == number_of_elements,
                name << " is defined on a different mesh");

    vtkNew<vtkDoubleArray> values;
    values->SetName(name.c_str());
    values->SetNumberOfComponents(1);
    values->SetNumberOfTuples(number_of_elements);

    Array<int> element_dofs;
    for (int element = 0; element < number_of_elements; ++element) {
        space->GetElementDofs(element, element_dofs);
        MFEM_VERIFY(element_dofs.Size() == 1,
                    name << " is not a piecewise-constant L2 field with "
                         << "exactly one degree of freedom per element");
        values->SetValue(element,
                         static_cast<double>(
                             grid_function_value(field, element_dofs[0])));
    }

    vtk_mesh.GetCellData()->AddArray(values);
}

}

int main(int argc, char *argv[])
{
    namespace fs = filesystem;

    if (argc != 3) {
        cerr << "Usage: " << argv[0]
             << " <mfem-output-directory> <output.vtu>" << endl;
        return 2;
    }

    const fs::path input_directory(argv[1]);
    const fs::path output_file(argv[2]);

    MFEM_VERIFY(fs::is_directory(input_directory),
                "MFEM output directory not found: " << input_directory);
    MFEM_VERIFY(output_file.extension() == ".vtu",
                "Output filename must have a .vtu extension: " << output_file);

    ifstream mesh_input(input_directory / "mesh");
    MFEM_VERIFY(mesh_input,
                "Unable to open MFEM mesh: " << input_directory / "mesh");
    Mesh mesh(mesh_input, 1, 1);

    unique_ptr<GridFunction> temperature =
        load_grid_function(input_directory / "temperature_C", mesh);
    unique_ptr<GridFunction> raw_flux =
        load_grid_function(input_directory / "input_flux_raw", mesh);
    unique_ptr<GridFunction> heat_source =
        load_grid_function(input_directory / "heat_source_W_m3", mesh);

    vtkNew<vtkPoints> points;
    points->SetDataTypeToDouble();
    points->SetNumberOfPoints(mesh.GetNV());
    for (int vertex = 0; vertex < mesh.GetNV(); ++vertex) {
        const real_t *coordinate = mesh.GetVertex(vertex);
        const double x = static_cast<double>(coordinate[0]);
        const double y = mesh.SpaceDimension() > 1
                             ? static_cast<double>(coordinate[1]) : 0.0;
        const double z = mesh.SpaceDimension() > 2
                             ? static_cast<double>(coordinate[2]) : 0.0;
        points->SetPoint(vertex, x, y, z);
    }

    vtkNew<vtkUnstructuredGrid> vtk_mesh;
    vtk_mesh->SetPoints(points);
    vtk_mesh->Allocate(mesh.GetNE());

    vtkNew<vtkIntArray> attributes;
    attributes->SetName("attribute");
    attributes->SetNumberOfComponents(1);
    attributes->SetNumberOfTuples(mesh.GetNE());

    Array<int> vertices;
    for (int element = 0; element < mesh.GetNE(); ++element) {
        MFEM_VERIFY(mesh.GetElementGeometry(element) == Geometry::TETRAHEDRON,
                    "Only tetrahedral meshes are supported; element "
                        << element << " has geometry "
                        << mesh.GetElementGeometry(element));
        mesh.GetElementVertices(element, vertices);
        MFEM_VERIFY(vertices.Size() == 4,
                    "Tetrahedron does not have four vertices at element "
                        << element);

        vtkIdType vtk_vertices[4] = {
            static_cast<vtkIdType>(vertices[0]),
            static_cast<vtkIdType>(vertices[1]),
            static_cast<vtkIdType>(vertices[2]),
            static_cast<vtkIdType>(vertices[3])
        };
        vtk_mesh->InsertNextCell(VTK_TETRA, 4, vtk_vertices);
        attributes->SetValue(element, mesh.GetAttribute(element));
    }

    vtk_mesh->GetCellData()->AddArray(attributes);
    add_vertex_field(*vtk_mesh, "temperature_C", *temperature, mesh.GetNV());
    add_element_field(*vtk_mesh, "input_heating_J_m3_raw", *raw_flux,
                      mesh.GetNE());
    add_element_field(*vtk_mesh, "heat_source_W_m3", *heat_source,
                      mesh.GetNE());

    if (!output_file.parent_path().empty()) {
        fs::create_directories(output_file.parent_path());
    }

    vtkNew<vtkXMLUnstructuredGridWriter> writer;
    writer->SetFileName(output_file.string().c_str());
    writer->SetInputData(vtk_mesh);
    writer->SetDataModeToAppended();
    writer->EncodeAppendedDataOff();
    writer->SetCompressorTypeToZLib();
    MFEM_VERIFY(writer->Write() == 1,
                "Failed to write VTU output: " << output_file);

    cout << "Wrote shared-topology VTU: " << output_file << '\n'
         << "Points: " << vtk_mesh->GetNumberOfPoints() << '\n'
         << "Cells: " << vtk_mesh->GetNumberOfCells() << endl;
    return 0;
}
