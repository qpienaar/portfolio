#include <vtkCellData.h>
#include <vtkDataArray.h>
#include <vtkDataArraySelection.h>
#include <vtkNew.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridReader.h>

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;

struct CellData {
    std::vector<double> heating;
    std::vector<double> volume;
};

struct FieldStatistics
{
    long double mean;
    long double standard_deviation;
};

CellData extract_data(const fs::path &path)
{
    vtkNew<vtkXMLUnstructuredGridReader> reader;
    reader->SetFileName(path.string().c_str());
    reader->UpdateInformation();
    reader->GetPointDataArraySelection()->DisableAllArrays();
    reader->GetCellDataArraySelection()->DisableAllArrays();
    reader->GetCellDataArraySelection()->EnableArray("flux");
    reader->GetCellDataArraySelection()->EnableArray("volume");
    reader->Update();

    vtkUnstructuredGrid *grid = reader->GetOutput();
    vtkDataArray *heating_array = grid->GetCellData()->GetArray("flux");
    vtkDataArray *volume_array = grid->GetCellData()->GetArray("volume");
    const vtkIdType cells = grid->GetNumberOfCells();

    CellData data;
    data.heating.resize(static_cast<std::size_t>(cells));
    data.volume.resize(static_cast<std::size_t>(cells));

    for (vtkIdType cell = 0; cell < cells; ++cell)
    {
        const double heating = heating_array->GetComponent(cell, 0);
        const double volume = volume_array->GetComponent(cell, 0);

        const auto index = static_cast<std::size_t>(cell);
        data.heating[index] = heating;
        data.volume[index] = volume;
    }
    return data;
}

FieldStatistics calculate_statistics(const std::vector<double> &field, const std::vector<double> &volume) {

    long double total_volume = 0.0L;
    long double mean = 0.0L;
    long double m2 = 0.0L;

    // Volume-weighted Welford algorithm
    for (std::size_t cell = 0; cell < field.size(); ++cell)
    {
        const long double value = field[cell];
        const long double weight = volume[cell];


        const long double new_total_volume = total_volume + weight;
        const long double delta = value - mean;

        mean += weight * delta / new_total_volume;
        m2 += weight * delta * (value - mean);

        total_volume = new_total_volume;
    }

    return {
        mean,
        std::sqrt(m2 / total_volume)
    };
}

void calculate_and_report(const fs::path &path, const std::string &mesh_name)
{
    CellData data = extract_data(path);

    std::vector<double> heat_0(data.heating.size());
    std::vector<double> heat_1(data.heating.size());
    std::vector<double> heat_2(data.heating.size());
    double total_heat_0 = 0.0L; // eV/source cm^3
    double total_heat_1 = 0.0L; // eV/source
    double total_heat_2 = 0.0L; // joules/source

    for (std::size_t i = 0; i < data.heating.size(); i++){
        heat_0[i] = data.heating[i];
        total_heat_0 += data.heating[i];
        heat_1[i] = data.heating[i]*data.volume[i];
        total_heat_1 += data.heating[i]*data.volume[i];
        heat_2[i] = data.heating[i]*data.volume[i]*1.602176634e-19;
        total_heat_2 += data.heating[i]*data.volume[i]*1.602176634e-19;
    }

    // assume steady state: 1 source/second

    double target = 0.25e6;
    double gamma0 = target/total_heat_0; // theoretically slightly incorrect
    double gamma1 = target/total_heat_1; // theoretically encapsulates both unit conversion and normalization
    double gamma2 = target/total_heat_2; // should just capture normalization

    for (std::size_t i = 0; i < data.heating.size(); i++){
        heat_0[i] = heat_0[i]*gamma0/(data.volume[i]*1.0e-6); // volumetric heating W/m^3
        heat_1[i] = heat_1[i]*gamma1/(data.volume[i]*1.0e-6);
        heat_2[i] = heat_2[i]*gamma2/(data.volume[i]*1.0e-6);
    }

    const FieldStatistics stats_0 = calculate_statistics(heat_0, data.volume);

    const FieldStatistics stats_1 = calculate_statistics(heat_1, data.volume);

    const FieldStatistics stats_2 = calculate_statistics(heat_2, data.volume);

    std::cout << "=== " << mesh_name << " ===\n"
              << "input = " << path << '\n'
              << "cells = " << data.heating.size() << '\n'
              << std::scientific << std::setprecision(10);

    std::cout << "gamma0 (unweighted raw-value sum) = " << gamma0 << '\n'
              << "gamma1 (volume-weighted eV normalization) = " << gamma1 << '\n'
              << "gamma2 (volume-weighted joule normalization, 1/s) = " << gamma2
              << "\n\n";

    std::cout << "heat_0: mean = " << stats_0.mean
            << ", standard deviation = "
            << stats_0.standard_deviation << '\n';

    std::cout << "heat_1: mean = " << stats_1.mean
            << ", standard deviation = "
            << stats_1.standard_deviation << '\n';

    std::cout << "heat_2: mean = " << stats_2.mean
            << ", standard deviation = "
            << stats_2.standard_deviation << "\n\n";
}

int main()
{
    const fs::path source_dir(ENERGY_COMPARISON_SOURCE_DIR);
    const fs::path input_root =
        source_dir
        / "results/runs/2026-10-10_regenerated-v1/source-data/pumitally";

    const std::vector<std::string> meshes = {"mesh-06", "mesh-08", "mesh-10"};
    for (const std::string &mesh_name : meshes)
    {
        const fs::path path =
            input_root / mesh_name / "particles_10000"
            / "fluxresult.vtk/pieces/piece_0.vtu";

        if (!fs::is_regular_file(path))
        {
            std::cerr << "Input file not found: " << path << '\n';
            return EXIT_FAILURE;
        }

        calculate_and_report(path, mesh_name);
    }

    return EXIT_SUCCESS;
}
