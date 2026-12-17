#include "mfem.hpp"

#include <vtkCellData.h>
#include <vtkDataArray.h>
#include <vtkNew.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridReader.h>

#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
#include <array>
#include <unordered_map>

using namespace mfem;
using namespace std;

bool spatial_normalization = false;

class ElementHeatingCoefficient: public Coefficient {
    public:
        explicit ElementHeatingCoefficient(vector<real_t> heating_source) : heating_source_(std::move(heating_source)) {}

        real_t Eval(ElementTransformation &transformation, const IntegrationPoint &) override {
            const int element = transformation.ElementNo;
            MFEM_ASSERT(element >= 0 && element < static_cast<int>(heating_source_.size()),
                        "Invalid element number while evaluating the heat source.");
            return heating_source_[element];
        }

    private:
        vector<real_t> heating_source_;
};


struct HeatingData
{
    vector<real_t> raw_flux;
    vector<real_t> heat_source;
};

void scale_mm2m(const Vector &input, Vector &output){
    output.SetSize(input.Size());
    for (int i = 0; i < input.Size(); i++){
        output[i] = input[i]*1.0e-3;
    }
}

HeatingData read_data(const string &vtk_file, Mesh &mesh, const double target_power){

    unordered_map<int, array<double, 2>> material_heating;
    vtkNew<vtkXMLUnstructuredGridReader> reader;
    reader->SetFileName(vtk_file.c_str());
    reader->Update();

    vtkUnstructuredGrid *vtk_mesh = reader -> GetOutput();
    vtkDataArray *heating = vtk_mesh -> GetCellData()->GetArray("flux");
    vtkDataArray *volume = vtk_mesh -> GetCellData()->GetArray("volume");

    vector<real_t> raw_flux(mesh.GetNE());
    double unnormalized_power = 0.0;
    for (int el = 0; el < mesh.GetNE(); el++){
        double cell_heating = (heating->GetComponent(el, 0)/1.0e-6)*1.60218e-19; // ev/cm3 * cm3/m3 * joules/ev = joules/m3
        const double cell_volume = volume->GetComponent(el, 0)*1.0e-6; // cm3 * m3/cm3 = m3
        raw_flux[el] = static_cast<real_t>(cell_heating); // joules/m3 - unormalized
        unnormalized_power += cell_heating*cell_volume; // joules/m3 * m3 = joules

        if (spatial_normalization){
            const int material_id = mesh.GetAttribute(el);
            material_heating[material_id][0] += cell_heating*cell_volume; // joules/m3 * m3 = joules
            material_heating[material_id][1] += cell_volume; // m3
        }
    }
    const double normalization = target_power / unnormalized_power; // Assuming steady state W/(joules/s) = W/W = constant
    vector<real_t> heat_source(mesh.GetNE());

    for (int el = 0; el < mesh.GetNE(); el++){
        const double cell_heating = raw_flux[el]; // joules/m3
        const double normalized_cell_heating = cell_heating*normalization; // joules/m3 * normalization = J/s*m3 - steady state --> W/m3
        heat_source[el] = normalized_cell_heating;
        if (spatial_normalization) {
                const int material_id = mesh.GetAttribute(el);
                const double material_power = material_heating[material_id][0] * normalization; // joules*normalization = W
                const double material_volume = material_heating[material_id][1];
                heat_source[el] = static_cast<real_t>(material_power/material_volume);
            }
    }
    return {std::move(raw_flux), std::move(heat_source)};
}

enum BoundaryAttribute
{
    XMinus = 1,
    XPlus  = 2,
    YMinus = 3,
    YPlus  = 4,
    ZMinus = 5,
    ZPlus  = 6
};

void classify_boundaries(Mesh &mesh){
    Vector minimum;
    Vector maximum;
    mesh.GetBoundingBox(minimum, maximum);

    const double tolerance = 1.0e-9;

    for (int bdr = 0; bdr < mesh.GetNBE(); bdr++){
        ElementTransformation *transformation = mesh.GetBdrElementTransformation(bdr);

        const Geometry::Type geometry = mesh.GetBdrElementGeometry(bdr);
        const IntegrationPoint &reference_center = Geometries.GetCenter(geometry);

        Vector center;
        transformation -> Transform(reference_center, center);

        int attribute = 0;
        if (std::abs(center[0] - minimum[0]) < tolerance)
              attribute = XMinus;
          else if (std::abs(center[0] - maximum[0]) < tolerance)
              attribute = XPlus;
          else if (std::abs(center[1] - minimum[1]) < tolerance)
              attribute = YMinus;
          else if (std::abs(center[1] - maximum[1]) < tolerance)
              attribute = YPlus;
          else if (std::abs(center[2] - minimum[2]) < tolerance)
              attribute = ZMinus;
          else if (std::abs(center[2] - maximum[2]) < tolerance)
              attribute = ZPlus;
        mesh.SetBdrAttribute(bdr, attribute);
    }

    mesh.SetAttributes(false, true);

}

int main(int argc, char *argv[]){
    namespace fs = std::filesystem;

    vector<string> positional_arguments;
    for (int argument = 1; argument < argc; ++argument) {
        const string value(argv[argument]);
        if (value == "--spatial-normalization") {
            spatial_normalization = true;
        } else if (!value.empty() && value[0] == '-') {
            cerr << "Unknown option: " << value << endl;
            return 2;
        } else {
            positional_arguments.push_back(value);
        }
    }

    if (positional_arguments.size() > 3){
        cerr << "Usage: " << argv[0]
             << " [--spatial-normalization]"
                " [mesh.msh] [heating.vtu] [mfem-output-directory]" << endl;
        return 2;
    }

    // Resolve defaults from the source directory, not the caller's working directory.
    const fs::path source_dir(CALC_HT_SOURCE_DIR);

    string mesh_file;
    if (positional_arguments.size() > 0) {
        mesh_file = positional_arguments[0];
    } else {
        mesh_file = (
            source_dir / "../geometry_specification/geometry_6pts.msh"
        ).lexically_normal().string();
    }

    string vtk_file;
    if (positional_arguments.size() > 1) {
        vtk_file = positional_arguments[1];
    } else {
        vtk_file = (
            source_dir
            / "results/runs/2026-10-10_regenerated-v1/"
              "source-data/pumitally/mesh-06/particles_10000/"
              "fluxresult.vtk/pieces/piece_0.vtu"
        ).string();
    }

    string output_name;
    if (positional_arguments.size() > 2) {
        output_name = positional_arguments[2];
    } else {
        output_name = "mfem_unscaled_mesh";
    }

    MFEM_VERIFY(fs::is_regular_file(mesh_file), "Mesh file not found: " << mesh_file);
    MFEM_VERIFY(fs::is_regular_file(vtk_file), "VTK heating file not found: " << vtk_file);

    cout << "Mesh: " << mesh_file << '\n'
         << "Heating data: " << vtk_file << '\n'
         << "Spatial normalization: " << (spatial_normalization ? "enabled" : "disabled") << endl;

    Mesh mesh(mesh_file, 1, 1);
    mesh.Transform(scale_mm2m);
    classify_boundaries(mesh);

    // set constants
    const double target_power = 0.125e6; // 0.125 MW
    Vector conductivity_values(7);
    // Constant conductivities evaluated at the 570 K reference temperature.
    // C5CE represents all four fuel regions as enriched UO2 and the fission
    // chamber, guide tube, and moderator regions with the same water
    // composition.
    conductivity_values[0] = 5.32;
    conductivity_values[1] = 5.32;
    conductivity_values[2] = 5.32;
    conductivity_values[3] = 5.32;
    conductivity_values[4] = .587;
    conductivity_values[5] = .587;
    conductivity_values[6] = .587;
    PWConstCoefficient conductivity(conductivity_values);

    // Init heating coefficient
    HeatingData heating_data = read_data(vtk_file, mesh, target_power);
    vector<real_t> &raw_flux = heating_data.raw_flux;
    vector<real_t> &heat_source = heating_data.heat_source;

    // Element-wise fields for diagnostic output (piecewise-constant, one value per element)
    L2_FECollection element_data_collection(0, mesh.Dimension());
    FiniteElementSpace element_data_space(&mesh, &element_data_collection);

    GridFunction raw_flux_gf(&element_data_space);
    GridFunction heat_source_gf(&element_data_space);
    Array<int> element_dofs;
    for (int el = 0; el < mesh.GetNE(); el++){
        element_data_space.GetElementDofs(el, element_dofs);
        raw_flux_gf(element_dofs[0]) = raw_flux[el];
        heat_source_gf(element_dofs[0]) = heat_source[el];
    }

    cout << "Mesh vertices (mesh.GetNV()): " << mesh.GetNV() << '\n'
         << "Mesh elements (mesh.GetNE()): " << mesh.GetNE() << '\n'
         << "Input flux field size: " << raw_flux.size() << '\n'
         << "raw_flux_gf size: " << raw_flux_gf.Size() << '\n'
         << "heat_source_gf size: " << heat_source_gf.Size() << endl;

    ElementHeatingCoefficient heat_source_coefficient(std::move(heat_source));

    // Init first order hilbert space weighting functions
    H1_FECollection temperature_collection(1, mesh.Dimension());
    FiniteElementSpace temperature_space(&mesh, &temperature_collection);

    // Apply BCs
    Array<int> fixed_temp_bdr(mesh.bdr_attributes.Max());
    fixed_temp_bdr = 0;
    fixed_temp_bdr[XPlus  - 1] = 1;
    fixed_temp_bdr[YMinus - 1] = 1;
    fixed_temp_bdr[ZPlus - 1] = 1;

    Array<int> essential_true_dofs;

    temperature_space.GetEssentialTrueDofs(fixed_temp_bdr, essential_true_dofs);

    const double fixed_temperature_c = 296.85;

    GridFunction temperature(&temperature_space);
    temperature = fixed_temperature_c;
    ConstantCoefficient boundary_temperature(fixed_temperature_c);
    temperature.ProjectBdrCoefficient(boundary_temperature, fixed_temp_bdr);

    cout << "temperature (output field) size: " << temperature.Size() << endl;

    // Assemble heat-source vector and diffusion matrix
    LinearForm rhs(&temperature_space);
    rhs.AddDomainIntegrator(new DomainLFIntegrator(heat_source_coefficient));
    rhs.Assemble();

    BilinearForm lhs(&temperature_space);
    lhs.AddDomainIntegrator(new DiffusionIntegrator(conductivity));
    lhs.Assemble();

    // Form and solve system
    SparseMatrix system_matrix;
    Vector system_solution;
    Vector system_rhs;
    lhs.FormLinearSystem(essential_true_dofs, temperature, rhs, system_matrix, system_solution,  system_rhs);

    GSSmoother preconditioner(system_matrix);

    CGSolver solver;
    solver.SetOperator(system_matrix);
    solver.SetPreconditioner(preconditioner);
    solver.SetRelTol(1.0e-10);
    solver.SetAbsTol(0.0);
    solver.SetMaxIter(5000);
    solver.SetPrintLevel(1);
    solver.Mult(system_rhs, system_solution);

     MFEM_VERIFY(solver.GetConverged(), "Temperature solve did not converge");

    // Process and save results in MFEM's native finite-element format. The
    // native representation preserves shared H1 degrees of freedom and keeps
    // the L2(0) diagnostic fields associated with individual elements. A
    // separate converter can create shared-topology VTU output from these
    // files without ParaViewDataCollection's element-local point expansion.
    lhs.RecoverFEMSolution(system_solution, rhs, temperature);

    // Compute the physical volume-weighted mean directly from the MFEM
    // GridFunction, before writing or converting any output files.
    ConstantCoefficient unit_coefficient(1.0);
    LinearForm temperature_volume_weights(&temperature_space);
    temperature_volume_weights.AddDomainIntegrator(
        new DomainLFIntegrator(unit_coefficient)
    );
    temperature_volume_weights.Assemble();

    const double model_volume_m3 = temperature_volume_weights.Sum();
    const double mean_temperature_c =
        (temperature_volume_weights * temperature) / model_volume_m3;

    cout << setprecision(12)
         << "Model volume: " << model_volume_m3 << " m^3\n"
         << "Volume-weighted mean temperature: " << mean_temperature_c
         << " C" << endl;

    const string &mfem_output_name = output_name;
    DataCollection output(mfem_output_name, &mesh);

    output.SetPrecision(17);
    output.RegisterField("temperature_C", &temperature);
    output.RegisterField("input_flux_raw", &raw_flux_gf);
    output.RegisterField("heat_source_W_m3", &heat_source_gf);
    output.Save();

    MFEM_VERIFY(output.Error() == DataCollection::No_Error,
                "Failed to save native MFEM output: " << mfem_output_name);
    cout << "Native MFEM output: " << mfem_output_name << endl;
}
