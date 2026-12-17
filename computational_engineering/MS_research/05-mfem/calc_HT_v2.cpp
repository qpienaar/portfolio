// This file uses OpenMC CSG results on the mesh to calculate HT results, rather than direct PumiTally results

#include "mfem.hpp"
#include <H5Cpp.h>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

using namespace mfem;
using namespace std;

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

void scale_mm2m(const Vector &input, Vector &output){
    output.SetSize(input.Size());
    for (int i = 0; i < input.Size(); i++){
        output[i] = input[i]*1.0e-3;
    }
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
        transformation->Transform(reference_center, center);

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

    if (argc > 4) {
        cerr << "Usage: " << argv[0]
             << " [mesh.msh] [statepoint.h5] [mfem-output-directory]"
             << endl;
        return 2;
    }

    const fs::path source_dir(CALC_HT_SOURCE_DIR);
    const string mesh_file = argc > 1
        ? argv[1]
        : (source_dir / "../geometry_specification/geometry_6pts.msh")
              .lexically_normal().string();
    const string statepoint_file = argc > 2
        ? argv[2]
        : (source_dir
           / "results/runs/2026-10-10_regenerated-v1/"
             "source-data/openmc/statepoint.1.h5").string();
    const string output_name = argc > 3
        ? argv[3]
        : (source_dir
           / "results/runs/2026-10-10_regenerated-v1/"
             "heat-transfer/openmc/mesh-06/native").string();

    MFEM_VERIFY(fs::is_regular_file(mesh_file),
                "Mesh file not found: " << mesh_file);
    MFEM_VERIFY(fs::is_regular_file(statepoint_file),
                "OpenMC statepoint not found: " << statepoint_file);

    cout << "Mesh: " << mesh_file << '\n'
         << "OpenMC statepoint: " << statepoint_file << endl;

    Mesh mesh(mesh_file, 1, 1);
    mesh.Transform(scale_mm2m);
    classify_boundaries(mesh);

    // set constants
    const double target_power = 0.125e6; // 0.125 MW
    constexpr double ev_to_joules = 1.60218e-19;
    Vector conductivity_values(7);
    // Constant conductivities evaluated at the 570 K reference temperature.
    // C5CE represents all four fuel regions as enriched UO2 and the fission
    // chamber, guide tube, and moderator regions with the same water
    // composition.
    conductivity_values[0] = 5.32;
    conductivity_values[1] = 5.32;
    conductivity_values[2] = 5.32;
    conductivity_values[3] = 5.32;
    conductivity_values[4] = 0.587;
    conductivity_values[5] = 0.587;
    conductivity_values[6] = 0.587;
    PWConstCoefficient conductivity(conductivity_values);

    // Read material-integrated heating from the OpenMC statepoint.
    H5::Exception::dontPrint();
    H5::H5File statepoint(statepoint_file, H5F_ACC_RDONLY);
    H5::DataSet material_bins_dataset = statepoint.openDataSet("/tallies/filters/filter 1/bins");
    H5::DataSpace material_bins_space = material_bins_dataset.getSpace();
    hsize_t material_bins_shape[1];
    MFEM_VERIFY(material_bins_space.getSimpleExtentNdims() == 1, "The material filter bins must be one-dimensional.");
    material_bins_space.getSimpleExtentDims(material_bins_shape);
    vector<int> material_ids(material_bins_shape[0]);
    material_bins_dataset.read(material_ids.data(), H5::PredType::NATIVE_INT);

    H5::DataSet score_bins_dataset = statepoint.openDataSet("/tallies/tally 1/score_bins");
    H5::DataSpace score_bins_space = score_bins_dataset.getSpace();
    hsize_t score_bins_shape[1];
    MFEM_VERIFY(score_bins_space.getSimpleExtentNdims() == 1, "The tally score bins must be one-dimensional.");
    score_bins_space.getSimpleExtentDims(score_bins_shape);
    const size_t score_width = score_bins_dataset.getStrType().getSize();
    vector<char> score_names(score_bins_shape[0]*score_width, '\0');
    score_bins_dataset.read(score_names.data(), score_bins_dataset.getStrType());

    int heating_score = -1;
    for (hsize_t score = 0; score < score_bins_shape[0]; score++){
        const char *name = score_names.data() + score*score_width;
        if (string(name, strnlen(name, score_width)) == "heating"){
            heating_score = static_cast<int>(score);
        }
    }
    MFEM_VERIFY(heating_score >= 0, "Tally 1 does not contain a heating score.");

    H5::DataSet realizations_dataset = statepoint.openDataSet("/tallies/tally 1/n_realizations");
    int num_realizations = 0;
    realizations_dataset.read(&num_realizations, H5::PredType::NATIVE_INT);
    MFEM_VERIFY(num_realizations > 0, "The statepoint tally has no realizations.");

    H5::DataSet results_dataset = statepoint.openDataSet("/tallies/tally 1/results");
    H5::DataSpace results_space = results_dataset.getSpace();
    hsize_t results_shape[3];
    MFEM_VERIFY(results_space.getSimpleExtentNdims() == 3, "The tally results must be three-dimensional.");
    results_space.getSimpleExtentDims(results_shape);
    MFEM_VERIFY(results_shape[0] == material_bins_shape[0], "The material filter and tally result sizes do not match.");
    MFEM_VERIFY(results_shape[1] == score_bins_shape[0] && results_shape[2] == 2, "The tally result shape is invalid.");
    vector<double> tally_results(results_shape[0]*results_shape[1]*results_shape[2]);
    results_dataset.read(tally_results.data(), H5::PredType::NATIVE_DOUBLE);

    const int max_material_id = mesh.attributes.Max();
    vector<double> material_heating_j(max_material_id + 1, 0.0);
    vector<bool> material_in_statepoint(max_material_id + 1, false);
    for (hsize_t bin = 0; bin < material_bins_shape[0]; bin++){
        const int material_id = material_ids[bin];
        MFEM_VERIFY(material_id > 0 && material_id <= max_material_id, "The statepoint contains a material ID that is absent from the mesh.");
        MFEM_VERIFY(!material_in_statepoint[material_id], "The statepoint contains a duplicate material ID.");
        const size_t result_index = (bin*results_shape[1] + heating_score)*results_shape[2];
        const double material_heating_ev =
            tally_results[result_index]/num_realizations; // eV/source
        material_heating_j[material_id] =
            material_heating_ev*ev_to_joules; // J/source
        material_in_statepoint[material_id] = true;
    }

    H5::DataSet model_score_bins_dataset = statepoint.openDataSet("/tallies/tally 4/score_bins");
    H5::DataSpace model_score_bins_space = model_score_bins_dataset.getSpace();
    hsize_t model_score_bins_shape[1];
    MFEM_VERIFY(model_score_bins_space.getSimpleExtentNdims() == 1, "The model-total score bins must be one-dimensional.");
    model_score_bins_space.getSimpleExtentDims(model_score_bins_shape);
    const size_t model_score_width = model_score_bins_dataset.getStrType().getSize();
    vector<char> model_score_names(model_score_bins_shape[0]*model_score_width, '\0');
    model_score_bins_dataset.read(model_score_names.data(), model_score_bins_dataset.getStrType());

    int model_heating_score = -1;
    for (hsize_t score = 0; score < model_score_bins_shape[0]; score++){
        const char *name = model_score_names.data() + score*model_score_width;
        if (string(name, strnlen(name, model_score_width)) == "heating"){
            model_heating_score = static_cast<int>(score);
        }
    }
    MFEM_VERIFY(model_heating_score >= 0, "Tally 4 does not contain a heating score.");

    H5::DataSet model_realizations_dataset = statepoint.openDataSet("/tallies/tally 4/n_realizations");
    int model_num_realizations = 0;
    model_realizations_dataset.read(&model_num_realizations, H5::PredType::NATIVE_INT);
    MFEM_VERIFY(model_num_realizations > 0, "The model-total tally has no realizations.");

    H5::DataSet model_results_dataset = statepoint.openDataSet("/tallies/tally 4/results");
    H5::DataSpace model_results_space = model_results_dataset.getSpace();
    hsize_t model_results_shape[3];
    MFEM_VERIFY(model_results_space.getSimpleExtentNdims() == 3, "The model-total results must be three-dimensional.");
    model_results_space.getSimpleExtentDims(model_results_shape);
    MFEM_VERIFY(model_results_shape[0] == 1 && model_results_shape[1] == model_score_bins_shape[0] && model_results_shape[2] == 2, "The model-total result shape is invalid.");
    vector<double> model_results(model_results_shape[0]*model_results_shape[1]*model_results_shape[2]);
    model_results_dataset.read(model_results.data(), H5::PredType::NATIVE_DOUBLE);
    const size_t model_heating_index = model_heating_score*model_results_shape[2];
    const double total_heating_ev =
        model_results[model_heating_index]/model_num_realizations; // eV/source
    const double total_heating_j =
        total_heating_ev*ev_to_joules; // J/source
    MFEM_VERIFY(total_heating_j > 0.0,
                "The statepoint model-total heating must be positive.");
    const double normalization = target_power/total_heating_j; // source/s

    // Assign a uniform volumetric source to each material.
    vector<int> material_element_count(max_material_id + 1, 0);
    vector<double> material_volume(max_material_id + 1, 0.0);
    for (int el = 0; el < mesh.GetNE(); el++){
        const int material_id = mesh.GetElement(el)->GetAttribute();
        MFEM_VERIFY(material_id > 0 && material_id <= max_material_id, "A mesh element has an invalid material attribute.");
        material_element_count[material_id]++;
        material_volume[material_id] += mesh.GetElementVolume(el);
    }

    vector<double> material_power(max_material_id + 1, 0.0);
    vector<double> raw_volumetric_heating(max_material_id + 1, 0.0);
    vector<double> volumetric_heat_source(max_material_id + 1, 0.0);
    for (int material_id = 1; material_id <= max_material_id; material_id++){
        MFEM_VERIFY(material_in_statepoint[material_id], "A mesh material is absent from the statepoint tally.");
        MFEM_VERIFY(material_element_count[material_id] > 0 && material_volume[material_id] > 0.0, "A mesh material has no positive-volume elements.");
        raw_volumetric_heating[material_id] =
            material_heating_j[material_id]/material_volume[material_id]; // J/(source*m^3)
        material_power[material_id] =
            material_heating_j[material_id]*normalization; // W
        volumetric_heat_source[material_id] =
            raw_volumetric_heating[material_id]*normalization; // W/m^3
    }

    vector<real_t> raw_flux(mesh.GetNE());
    vector<real_t> heat_source(mesh.GetNE());
    vector<double> integrated_power(max_material_id + 1, 0.0);
    for (int el = 0; el < mesh.GetNE(); el++){
        const int material_id = mesh.GetElement(el)->GetAttribute();
        raw_flux[el] =
            static_cast<real_t>(raw_volumetric_heating[material_id]);
        heat_source[el] =
            static_cast<real_t>(volumetric_heat_source[material_id]);
        integrated_power[material_id] +=
            static_cast<double>(heat_source[el])*mesh.GetElementVolume(el);
    }

    cout << "OpenMC model heating: " << total_heating_j << " J/source\n"
         << "Normalization: " << normalization << " source/s\n"
         << "Material heating assignment:" << endl;
    for (int material_id = 1; material_id <= max_material_id; material_id++){
        const double relative_error = std::abs(integrated_power[material_id] - material_power[material_id])/material_power[material_id];
        MFEM_VERIFY(relative_error < 1.0e-10, "A material heating integral does not match its target power.");
        cout << "  material " << material_id << ": elements = " << material_element_count[material_id] << ", volume = " << material_volume[material_id] << " m^3, power = " << integrated_power[material_id] << " W, source = " << volumetric_heat_source[material_id] << " W/m^3" << endl;
    }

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
    lhs.FormLinearSystem(essential_true_dofs, temperature, rhs, system_matrix, system_solution, system_rhs);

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

    // Save the same native MFEM representation used by calc_HT so all three
    // methods pass through the shared-topology VTU converter.
    lhs.RecoverFEMSolution(system_solution, rhs, temperature);
    DataCollection output(output_name, &mesh);

    output.SetPrecision(17);
    output.RegisterField("temperature_C", &temperature);
    output.RegisterField("input_flux_raw", &raw_flux_gf);
    output.RegisterField("heat_source_W_m3", &heat_source_gf);
    output.Save();

    MFEM_VERIFY(output.Error() == DataCollection::No_Error,
                "Failed to save native MFEM output: " << output_name);
    cout << "Native MFEM output: " << output_name << endl;
}
