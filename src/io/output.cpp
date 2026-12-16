#include "io/io.hpp"
#include "Dynamics.hpp"
#include <cstdio>
#include <iomanip>
#include <stdexcept>

using namespace std;

namespace
{
void write_matrix3(std::ostream &out, const Matrix &matrix)
{
    out << matrix(0, 0) << ' ' << matrix(1, 0) << ' ' << matrix(2, 0);
}

bool read_matrix3(std::istream &in, Matrix &matrix)
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    if (!(in >> x >> y >> z))
    {
        return false;
    }
    matrix.set(0, 0, x);
    matrix.set(1, 0, y);
    matrix.set(2, 0, z);
    return true;
}

void write_energy_terms(std::ostream &out, const Energy &energy)
{
    out << energy.energyCurvature << ' '
        << energy.energyArea << ' '
        << energy.energyVolume << ' '
        << energy.energyThickness << ' '
        << energy.energyTilt << ' '
        << energy.energyRegularization << ' '
        << energy.energyHarmonicBond << ' '
        << energy.energyGagScaffolding << ' '
        << energy.energyIdealizedProteinLattice << ' '
        << energy.energyTotal;
}

bool read_energy_terms(std::istream &in, Energy &energy)
{
    return static_cast<bool>(in >> energy.energyCurvature
                                >> energy.energyArea
                                >> energy.energyVolume
                                >> energy.energyThickness
                                >> energy.energyTilt
                                >> energy.energyRegularization
                                >> energy.energyHarmonicBond
                                >> energy.energyGagScaffolding
                                >> energy.energyIdealizedProteinLattice
                                >> energy.energyTotal);
}
}

/**
 * @brief Writes the vertex data for the mesh to a CSV file.
 *
 * This function writes the coordinates of each vertex in the mesh to a CSV file named "vertex[nFile].csv", where nFile is
 * equal to iteration/100. The output is formatted as follows:
 *
 *     x1,y1,z1
 *     x2,y2,z2
 *     ...
 *
 * where xi, yi, and zi are the coordinates of the ith vertex in the mesh.
 *
 * @note Step size and file name are left in definition in case customization is needed.
 *
 * @param mesh The mesh whose vertex data should be written to a CSV file.
 * @param iteration The current iteration number of the optimization algorithm.
 */
void write_vertex_data_to_csv(const Mesh &mesh, const int iteration)
{
    const int STEP_SIZE = 100;
    const std::string VERTEX_FILENAME_PREFIX = "vertex";
    const std::string VERTEX_FILENAME_SUFFIX = ".csv";
    const int nFile = iteration / STEP_SIZE;
    const std::string filename = VERTEX_FILENAME_PREFIX + std::to_string(nFile) + VERTEX_FILENAME_SUFFIX;

    std::ofstream outfile(filename);
    for (const auto &vertex : mesh.vertices)
    {
        outfile << vertex.coord(0, 0) << ',' << vertex.coord(1, 0) << ',' << vertex.coord(2, 0) << '\n';
    }
    outfile.close();
}

std::string energy_force_csv_header(bool regularizationInTotals)
{
    // No comma inside the label: the readers of this file split the header
    // the same way they split the rows.
    const char *const regularizationLabel =
        regularizationInTotals ? "E_Regularization"
                               : "E_Regularization (diagnostic; not in E_Total or Mean Force)";
    return std::string("E_Curvature, E_Area, ") + regularizationLabel +
           ", E_HarmonicBond, E_GagScaffolding, E_IdealizedProteinLattice, E_Total ((pN.nm)), Mean Force (pN)";
}

/**
 * @brief Writes the energy force data to a CSV file.
 *
 * This function writes the energy and force data for each iteration in the following format:
 *
 * "E_Curvature, E_Area, E_Regularization, E_Total ((pN.nm)), Mean Force (pN)"
 *
 * When the run did not sample the regularization (Mesh::regularizationInTotals
 * is false: a Brownian run with the edge spring off) the third column is a
 * diagnostic that E_Total and Mean Force leave out, and its header says so.
 * The columns keep their number and order either way.
 *
 * @note File name is left in definition in case customization is needed.
 *
 * @param model The model that cotains a mesh whose vertex data should be written to a CSV file.
 */
void write_energy_force_rows(std::ostream &out, const Model &model, std::size_t first, std::size_t last,
                             bool withHeader)
{
    if (withHeader)
    {
        out << energy_force_csv_header(model.mesh.regularizationInTotals) << '\n';
    }
    for (std::size_t j = first; j < last; j++)
    {
        out << model.record.energyVec[j].energyCurvature << ", "
            << model.record.energyVec[j].energyArea << ", "
            << model.record.energyVec[j].energyRegularization << ", "
            << model.record.energyVec[j].energyHarmonicBond << ", "
            << model.record.energyVec[j].energyGagScaffolding << ", "
            << model.record.energyVec[j].energyIdealizedProteinLattice << ", "
            << model.record.energyVec[j].energyTotal << ", "
            << model.record.meanForce[j] << '\n';
    }
}

void write_energy_force_data_to_csv(const Model &model)
{
    // Output Energy and meanforce
    std::string ENERGY_FORCE_FILENAME = "EnergyForce.csv";
    ofstream outfileEF(ENERGY_FORCE_FILENAME);
    if (model.iteration >= 0)
    {
        write_energy_force_rows(outfileEF, model, 0, static_cast<std::size_t>(model.iteration) + 1, true);
    }
    outfileEF.close();
}

bool write_model_restart_checkpoint(const Model &model,
                                    const std::string &filepath,
                                    const int nextIteration)
{
    if (filepath.empty())
    {
        return false;
    }

    const std::string tempFilepath = filepath + ".tmp";
    std::ofstream outfile(tempFilepath);
    if (!outfile.is_open())
    {
        std::cerr << "[write_model_restart_checkpoint] Could not open "
                  << tempFilepath << " for writing." << std::endl;
        return false;
    }

    outfile << std::setprecision(17);
    // V2 adds the faces block below. The reader still accepts V1, which had no
    // connectivity in it because nothing could change it.
    outfile << "SLIMED_RESTART_V2\n";
    outfile << "nextIteration " << nextIteration << "\n";
    outfile << "stepSize " << model.stepSize << "\n";
    // The third field was OptimizationAlgorithm::usingRpi, a flag nothing ever
    // read. The slot stays, holding the value every minimizer checkpoint had
    // in it, so the layout of the line does not change under V1 or V2.
    const int reservedFormerUsingRpi = 1;
    outfile << "oa "
            << model.oa.usingNCG << ' '
            << model.oa.isNCGstuck << ' '
            << reservedFormerUsingRpi << ' '
            << model.oa.isCriteriaSatisfied << ' '
            << model.oa.trialStepSize << ' '
            << model.oa.trialIterationInterval << ' '
            << model.oa.c1 << ' '
            << model.oa.c2 << ' '
            << model.oa.stepThreshold << ' '
            << model.oa.nConsecutiveNcgStuck << ' '
            << model.oa.nConsecutiveNcgStuckThreshold << ' '
            << model.oa.energyDiffThreshold << ' '
            << model.oa.forceDiffThreshold << "\n";
    outfile << "thermal "
            << model.isHeating << ' '
            << model.currentCoolingStep << ' '
            << model.coolingStep << ' '
            << model.currentHeatingStep << ' '
            << model.heatingStep << ' '
            << model.highTemperature << ' '
            << model.thermalFluctuationAttemptCount << "\n";
    outfile << "thermalRng " << model.thermalRng << "\n";
    outfile << "springConst " << model.mesh.param.springConst << "\n";
    outfile << "scaffoldingMovement ";
    write_matrix3(outfile, model.mesh.scaffoldingMovementVector);
    outfile << "\n";

    outfile << "vertices " << model.mesh.vertices.size() << "\n";
    for (const Vertex &vertex : model.mesh.vertices)
    {
        outfile << vertex.index << ' ';
        write_matrix3(outfile, vertex.coord);
        outfile << ' ';
        write_matrix3(outfile, vertex.coordPrev);
        outfile << ' ';
        write_matrix3(outfile, vertex.coordRef);
        outfile << ' ';
        write_matrix3(outfile, vertex.force.forceTotal);
        outfile << ' ';
        write_matrix3(outfile, vertex.forcePrev.forceTotal);
        outfile << ' ';
        write_matrix3(outfile, model.ncgDirection0[vertex.index].forceTotal);
        outfile << "\n";
    }

    // The connectivity, which an edge flip changes and which nothing else in
    // the checkpoint records. Restoring the coordinates of a fluid run onto
    // the triangulation setup_flat() builds would give a mesh whose every
    // energy is wrong with nothing to indicate it.
    outfile << "faces " << model.mesh.faces.size() << ' ' << model.mesh.topologyVersion << "\n";
    for (const Face &face : model.mesh.faces)
    {
        outfile << face.index << ' ' << face.adjacentVertices[0] << ' '
                << face.adjacentVertices[1] << ' ' << face.adjacentVertices[2] << "\n";
    }

    outfile << "scaffoldingPoints " << model.mesh.param.scaffoldingPoints.size() << "\n";
    for (int i = 0; i < static_cast<int>(model.mesh.param.scaffoldingPoints.size()); ++i)
    {
        outfile << i << ' ';
        write_matrix3(outfile, model.mesh.param.scaffoldingPoints[i]);
        outfile << "\n";
    }

    outfile << "gagRotations " << model.mesh.gagSubunits.size() << "\n";
    for (int i = 0; i < static_cast<int>(model.mesh.gagSubunits.size()); ++i)
    {
        outfile << i;
        for (int row = 0; row < 3; ++row)
        {
            for (int col = 0; col < 3; ++col)
            {
                outfile << ' ' << model.mesh.gagSubunits[i].rotation(row, col);
            }
        }
        outfile << "\n";
    }

    outfile << "records " << model.record.energyVec.size() << "\n";
    for (int i = 0; i < static_cast<int>(model.record.energyVec.size()); ++i)
    {
        outfile << i << ' ' << model.record.areaTotal[i] << ' ';
        write_energy_terms(outfile, model.record.energyVec[i]);
        outfile << ' ' << model.record.meanForce[i] << "\n";
    }
    outfile << "END\n";
    outfile.close();

    if (!outfile)
    {
        std::cerr << "[write_model_restart_checkpoint] Failed while writing "
                  << tempFilepath << "." << std::endl;
        return false;
    }

    if (std::rename(tempFilepath.c_str(), filepath.c_str()) != 0)
    {
        std::cerr << "[write_model_restart_checkpoint] Could not replace "
                  << filepath << "." << std::endl;
        return false;
    }

    std::cout << "[write_model_restart_checkpoint] Wrote checkpoint for next iteration "
              << nextIteration << " to " << filepath << std::endl;
    return true;
}

bool load_model_restart_checkpoint(Model &model, const std::string &filepath)
{
    std::ifstream infile(filepath);
    if (!infile.is_open())
    {
        std::cerr << "[load_model_restart_checkpoint] Could not open "
                  << filepath << " for reading." << std::endl;
        return false;
    }

    std::string tag;
    infile >> tag;
    // V1 predates edge flips and carries no connectivity; V2 carries a faces
    // block. Both are read, so an existing checkpoint still restarts.
    const bool hasFacesBlock = (tag == "SLIMED_RESTART_V2");
    if (tag != "SLIMED_RESTART_V1" && !hasFacesBlock)
    {
        std::cerr << "[load_model_restart_checkpoint] Unsupported checkpoint format in "
                  << filepath << "." << std::endl;
        return false;
    }

    infile >> tag >> model.iteration;
    if (tag != "nextIteration")
    {
        return false;
    }
    infile >> tag >> model.stepSize;
    if (tag != "stepSize")
    {
        return false;
    }

    infile >> tag;
    if (tag != "oa")
    {
        return false;
    }
    // The third field is reserved (see the writer) and is not applied: the
    // regularization's R-pi mode is Param::usingRpi, which a restart takes
    // from its parameter file like every other setting of the energy.
    bool reservedFormerUsingRpi = false;
    infile >> model.oa.usingNCG
           >> model.oa.isNCGstuck
           >> reservedFormerUsingRpi
           >> model.oa.isCriteriaSatisfied
           >> model.oa.trialStepSize
           >> model.oa.trialIterationInterval
           >> model.oa.c1
           >> model.oa.c2
           >> model.oa.stepThreshold
           >> model.oa.nConsecutiveNcgStuck
           >> model.oa.nConsecutiveNcgStuckThreshold
           >> model.oa.energyDiffThreshold
           >> model.oa.forceDiffThreshold;

    infile >> tag;
    if (tag != "thermal")
    {
        return false;
    }
    infile >> model.isHeating
           >> model.currentCoolingStep
           >> model.coolingStep
           >> model.currentHeatingStep
           >> model.heatingStep
           >> model.highTemperature
           >> model.thermalFluctuationAttemptCount;

    infile >> tag;
    if (tag != "thermalRng")
    {
        return false;
    }
    infile >> model.thermalRng;

    infile >> tag >> model.mesh.param.springConst;
    if (tag != "springConst")
    {
        return false;
    }

    infile >> tag;
    if (tag != "scaffoldingMovement" ||
        !read_matrix3(infile, model.mesh.scaffoldingMovementVector))
    {
        return false;
    }

    int count = 0;
    infile >> tag >> count;
    if (tag != "vertices" || count != static_cast<int>(model.mesh.vertices.size()))
    {
        std::cerr << "[load_model_restart_checkpoint] Vertex count mismatch." << std::endl;
        return false;
    }
    for (int row = 0; row < count; ++row)
    {
        int index = -1;
        infile >> index;
        if (index < 0 || index >= static_cast<int>(model.mesh.vertices.size()))
        {
            return false;
        }
        Vertex &vertex = model.mesh.vertices[index];
        if (!read_matrix3(infile, vertex.coord) ||
            !read_matrix3(infile, vertex.coordPrev) ||
            !read_matrix3(infile, vertex.coordRef) ||
            !read_matrix3(infile, vertex.force.forceTotal) ||
            !read_matrix3(infile, vertex.forcePrev.forceTotal) ||
            !read_matrix3(infile, model.ncgDirection0[index].forceTotal))
        {
            return false;
        }
    }

    if (hasFacesBlock)
    {
        long long storedTopologyVersion = 0;
        infile >> tag >> count >> storedTopologyVersion;
        if (tag != "faces")
        {
            return false;
        }
        if (count != static_cast<int>(model.mesh.faces.size()))
        {
            std::cerr << "[load_model_restart_checkpoint] Face count mismatch: the checkpoint has "
                      << count << ", the mesh has " << model.mesh.faces.size() << "." << std::endl;
            return false;
        }
        std::vector<std::array<int, 3>> faceCorners(count);
        for (int row = 0; row < count; ++row)
        {
            int index = -1;
            infile >> index;
            if (index < 0 || index >= count)
            {
                return false;
            }
            for (int k = 0; k < 3; ++k)
            {
                if (!(infile >> faceCorners[index][k]))
                {
                    return false;
                }
            }
        }
        std::string why;
        if (!model.mesh.restore_face_connectivity(faceCorners, &why))
        {
            std::cerr << "[load_model_restart_checkpoint] Could not restore the checkpoint's "
                         "connectivity: "
                      << why << std::endl;
            return false;
        }
        // restore_face_connectivity() counts its own change, so the restored
        // mesh is one version past whatever it started at rather than at the
        // one the run had reached. Adopt the checkpoint's number so the
        // restarted run continues its own numbering. Nothing is cached against
        // the intermediate value -- no cache is consulted between the restore
        // and here -- and every consumer tests the version for inequality, so
        // a version that moves backwards still invalidates correctly.
        model.mesh.topologyVersion = storedTopologyVersion;
    }

    infile >> tag >> count;
    if (tag != "scaffoldingPoints" ||
        count != static_cast<int>(model.mesh.param.scaffoldingPoints.size()))
    {
        std::cerr << "[load_model_restart_checkpoint] Scaffolding point count mismatch." << std::endl;
        return false;
    }
    for (int row = 0; row < count; ++row)
    {
        int index = -1;
        infile >> index;
        if (index < 0 || index >= static_cast<int>(model.mesh.param.scaffoldingPoints.size()) ||
            !read_matrix3(infile, model.mesh.param.scaffoldingPoints[index]))
        {
            return false;
        }
    }

    infile >> tag >> count;
    if (tag != "gagRotations" || count != static_cast<int>(model.mesh.gagSubunits.size()))
    {
        std::cerr << "[load_model_restart_checkpoint] Gag rotation count mismatch." << std::endl;
        return false;
    }
    for (int row = 0; row < count; ++row)
    {
        int index = -1;
        infile >> index;
        if (index < 0 || index >= static_cast<int>(model.mesh.gagSubunits.size()))
        {
            return false;
        }
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                double value = 0.0;
                infile >> value;
                model.mesh.gagSubunits[index].rotation.set(i, j, value);
            }
        }
    }

    infile >> tag >> count;
    if (tag != "records" || count < 0)
    {
        return false;
    }
    model.record.areaTotal.clear();
    model.record.energyVec.clear();
    model.record.meanForce.clear();
    model.record.areaTotal.reserve(count);
    model.record.energyVec.reserve(count);
    model.record.meanForce.reserve(count);
    for (int row = 0; row < count; ++row)
    {
        int index = -1;
        double area = 0.0;
        Energy energy;
        double meanForce = 0.0;
        infile >> index >> area;
        if (index != row || !read_energy_terms(infile, energy) || !(infile >> meanForce))
        {
            return false;
        }
        model.record.add(area, energy, meanForce);
    }

    infile >> tag;
    if (tag != "END")
    {
        return false;
    }

    std::cout << "[load_model_restart_checkpoint] Restarted from " << filepath
              << " at iteration " << model.iteration << std::endl;
    return true;
}

/**
 * @brief Writes the current iteration element face energy data to a CSV file.
 *
 * This function writes the energy data for each element face of
 *  the current iteration in the following format:
 *
 * "E_Curvature, E_Area, E_Regularization, E_Total"
 *
 * @note @note File name is left in definition in case customization is needed.
 *
 * @param model The model that cotains a mesh whose vertex data should be written to a CSV file.
 *
 * 
 */
void write_element_face_energy_to_csv(const Model &model)
{
    // Output face index and then its corresponding element face energies
    std::string ELEMENT_FACE_ENERGY_FILENAME = "ElementFaceEnergy.csv";
    ofstream outfileEFE(ELEMENT_FACE_ENERGY_FILENAME);
    
    // Add header
    outfileEFE << "Face_index, E_Curvature, E_Area, E_Regularization, E_Total" << "\n";

    // iterate thru face and append to the output file
    for (Face& face: model.mesh.faces)
    {
        outfileEFE << face.index << ","
                << face.energy.energyCurvature << ","
                << face.energy.energyArea << ","
                << face.energy.energyRegularization << ","
                << face.energy.energyTotal << "\n";
    }
    outfileEFE.close();
}

/**
 * @brief Writes the last vertex data for the mesh to a CSV file.
 *
 * This function writes the coordinates of each vertex in the last step
 * in the mesh to a CSV file named "vertexfinal.csv". The output is formatted as follows:
 *
 *     x1,y1,z1
 *     x2,y2,z2
 *     ...
 *
 * where xi, yi, and zi are the coordinates of the ith vertex in the mesh.
 *
 * @note file name are left in definition in case customization is needed.
 *
 * @param mesh The mesh whose vertex data should be written to a CSV file.
 */
void write_final_vertex_data_to_csv(const Mesh &mesh)
{
    const std::string FINAL_VERTEX_FILENANME = "vertexfinal.csv";

    ofstream outfile_final(FINAL_VERTEX_FILENANME);
    for (int j = 0; j < mesh.vertices.size(); j++)
    {
        outfile_final << setprecision(16) << mesh.vertices[j].coordPrev(0, 0) << ',' << mesh.vertices[j].coordPrev(1, 0) << ',' << mesh.vertices[j].coordPrev(2, 0) << '\n';
    }
    outfile_final.close();
}

namespace
{
/// The two trajectory files stay open for the whole run.
///
/// They used to be opened in append mode, written to, and closed again on
/// every single iteration.  At the million-iteration counts a fluctuation
/// spectrum needs, those four filesystem calls per step cost more than the
/// force evaluation they were recording.
std::ofstream trajectorySurfacePointCsv;
std::ofstream trajectoryMeshPointCsv;

/// Connectivity of the last face frame written, so an unchanged one is skipped.
long long lastFaceFrameTopologyVersion = -1;

/// Append one frame: every vertex as "x,y,z," on a single line.
void write_trajectory_frame(std::ostream &out, const Matrix &coords, int nVertices)
{
    for (int i = 0; i < nVertices; i++)
    {
        out << setprecision(8) << coords(i, 0) << ',' << coords(i, 1) << ',' << coords(i, 2) << ',';
    }
    out << '\n';
}
} // namespace

void dynamics_create_trajectory_files(DynamicMesh &mesh, const std::string &filename)
{
    trajectorySurfacePointCsv.close();
    trajectoryMeshPointCsv.close();
    trajectorySurfacePointCsv.clear();
    trajectoryMeshPointCsv.clear();
    trajectorySurfacePointCsv.open("surfacepoint" + filename + ".csv");
    trajectoryMeshPointCsv.open("meshpoint" + filename + ".csv");
    // -1 rather than the mesh's current version, so the first face frame of a
    // fluid run is always written and every later frame has a baseline to be
    // compared against.
    lastFaceFrameTopologyVersion = -1;

    const int nVertices = static_cast<int>(mesh.vertices.size());
    write_trajectory_frame(trajectoryMeshPointCsv, mesh.matMesh, nVertices);
    write_trajectory_frame(trajectorySurfacePointCsv, mesh.matSurface, nVertices);
}

void output_trajectory_files(Mesh &mesh, const std::string &input_filename)
{
    ofstream meshpoint_csv_temp;
    meshpoint_csv_temp.open("meshpoint" + input_filename + ".csv", std::ios::app);

    for (int i = 0; i < mesh.vertices.size(); i++) {
        meshpoint_csv_temp << setprecision(8) << mesh.vertices[i].coord(0, 0) << ","
        << mesh.vertices[i].coord(1, 0) << ","
        << mesh.vertices[i].coord(2, 0) << ",";
    }
    meshpoint_csv_temp << '\n';
    meshpoint_csv_temp.close();
}

namespace
{
std::ofstream localFaceEnergyCsv;
std::ofstream localVertexForceCsv;

void write_local_frame(DynamicMesh &mesh, const DynamicModel &model)
{
    // One line per frame, four numbers per face, in face order: bending
    // energy, mesh-term energy, mean curvature, patch area.
    localFaceEnergyCsv << setprecision(7);
    for (const Face &face : mesh.faces)
    {
        localFaceEnergyCsv << face.energy.energyCurvature << ',' << face.energy.energyRegularization
                           << ',' << face.meanCurvature << ',' << face.elementArea << ',';
    }
    localFaceEnergyCsv << '\n';
    // One line per frame, twelve numbers per vertex, in vertex order: the
    // bending, area-constraint, mesh-term and bead forces.
    localVertexForceCsv << setprecision(7);
    const bool bead = mesh.param.beadEnabled;
    for (std::size_t v = 0; v < mesh.vertices.size(); v++)
    {
        const Force &force = mesh.vertices[v].force;
        for (int axis = 0; axis < 3; axis++)
        {
            localVertexForceCsv << force.forceCurvature(axis, 0) << ',';
        }
        for (int axis = 0; axis < 3; axis++)
        {
            localVertexForceCsv << force.forceArea(axis, 0) << ',';
        }
        for (int axis = 0; axis < 3; axis++)
        {
            localVertexForceCsv << force.forceRegularization(axis, 0) << ',';
        }
        for (int axis = 0; axis < 3; axis++)
        {
            localVertexForceCsv << (bead ? model.beadForce(static_cast<int>(v), axis) : 0.0) << ',';
        }
    }
    localVertexForceCsv << '\n';
    // Flushed per frame, so a run in progress can be read up to its last
    // complete frame; at a frame every hundred steps the cost is nothing.
    localFaceEnergyCsv.flush();
    localVertexForceCsv.flush();
}
} // namespace

void dynamics_create_local_files(DynamicMesh &mesh, const DynamicModel &model,
                                 const std::string &filename)
{
    localFaceEnergyCsv.close();
    localVertexForceCsv.close();
    localFaceEnergyCsv.clear();
    localVertexForceCsv.clear();
    localFaceEnergyCsv.open("faceenergy" + filename + ".csv");
    localVertexForceCsv.open("vertexforce" + filename + ".csv");
    write_local_frame(mesh, model);
}

void dynamics_output_local_frame(DynamicMesh &mesh, const DynamicModel &model,
                                 const std::string &filename)
{
    if (!localFaceEnergyCsv.is_open() || !localVertexForceCsv.is_open())
    {
        dynamics_create_local_files(mesh, model, filename);
        return;
    }
    write_local_frame(mesh, model);
}

std::vector<std::pair<std::string, std::string>> dynamics_trajectory_metadata(const DynamicMesh &mesh)
{
    auto number = [](double value) {
        std::ostringstream text;
        text << setprecision(17) << value;
        return text.str();
    };
    const Param &param = mesh.param;
    return {{"vertices", std::to_string(mesh.vertices.size())},
            {"faces", std::to_string(mesh.faces.size())},
            {"timeStep", number(param.timeStep)},
            {"meshpointOutputInterval", std::to_string(param.meshpointOutputInterval)},
            {"trajectoryPrecision", param.trajectoryPrecision},
            {"edgeFlipEnabled", param.edgeFlipEnabled ? "true" : "false"},
            {"energy_columns", energy_force_csv_header(mesh.regularizationInTotals)}};
}

void dynamics_add_mesh_arrays(slimed::TrajectoryArrays &frame, const DynamicMesh &mesh, bool withFaces)
{
    const std::size_t nVertices = mesh.vertices.size();
    auto coordinates = [&](const char *name, const Matrix &coords) {
        std::vector<double> values;
        values.reserve(3 * nVertices);
        for (std::size_t v = 0; v < nVertices; v++)
        {
            for (int axis = 0; axis < 3; axis++)
            {
                values.push_back(coords(static_cast<int>(v), axis));
            }
        }
        frame.reals(name, nVertices, 3, values);
    };
    coordinates("mesh", mesh.matMesh);
    if (mesh.param.trajectorySurfaceOutput)
    {
        coordinates("surface", mesh.matSurface);
    }
    if (withFaces)
    {
        std::vector<int> corners;
        corners.reserve(3 * mesh.faces.size());
        for (const Face &face : mesh.faces)
        {
            for (int c = 0; c < 3; c++)
            {
                corners.push_back(face.adjacentVertices[c]);
            }
        }
        frame.integers("faces", mesh.faces.size(), 3, corners);
    }
}

void dynamics_add_local_arrays(slimed::TrajectoryArrays &frame, const DynamicMesh &mesh, const DynamicModel &model)
{
    std::vector<double> energies;
    energies.reserve(4 * mesh.faces.size());
    for (const Face &face : mesh.faces)
    {
        energies.push_back(face.energy.energyCurvature);
        energies.push_back(face.energy.energyRegularization);
        energies.push_back(face.meanCurvature);
        energies.push_back(face.elementArea);
    }
    frame.reals("face_energy", mesh.faces.size(), 4, energies);

    const bool bead = mesh.param.beadEnabled;
    std::vector<double> forces;
    forces.reserve(12 * mesh.vertices.size());
    for (std::size_t v = 0; v < mesh.vertices.size(); v++)
    {
        const Force &force = mesh.vertices[v].force;
        for (const Matrix *term : {&force.forceCurvature, &force.forceArea, &force.forceRegularization})
        {
            for (int axis = 0; axis < 3; axis++)
            {
                forces.push_back((*term)(axis, 0));
            }
        }
        for (int axis = 0; axis < 3; axis++)
        {
            forces.push_back(bead ? model.beadForce(static_cast<int>(v), axis) : 0.0);
        }
    }
    frame.reals("vertex_force", mesh.vertices.size(), 12, forces);
}

void dynamics_add_energy_rows(slimed::TrajectoryArrays &chunk, const Model &model, std::size_t first,
                              std::size_t last)
{
    std::vector<double> values;
    values.reserve(8 * (last - first));
    for (std::size_t j = first; j < last; j++)
    {
        const Energy &energy = model.record.energyVec[j];
        values.insert(values.end(),
                      {energy.energyCurvature, energy.energyArea, energy.energyRegularization,
                       energy.energyHarmonicBond, energy.energyGagScaffolding, energy.energyIdealizedProteinLattice,
                       energy.energyTotal, model.record.meanForce[j]});
    }
    chunk.reals("energy", last - first, 8, values);
}

void dynamics_flush_output_files()
{
    if (trajectoryMeshPointCsv.is_open())
    {
        trajectoryMeshPointCsv.flush();
    }
    if (trajectorySurfacePointCsv.is_open())
    {
        trajectorySurfacePointCsv.flush();
    }
    if (localFaceEnergyCsv.is_open())
    {
        localFaceEnergyCsv.flush();
    }
    if (localVertexForceCsv.is_open())
    {
        localVertexForceCsv.flush();
    }
}

void dynamics_resume_output_files(const std::string &filename, bool localOutput)
{
    auto reopen = [](std::ofstream &stream, const std::string &path) {
        stream.close();
        stream.clear();
        stream.open(path, std::ios::app);
        if (!stream.is_open())
        {
            throw std::runtime_error("[dynamics_resume_output_files] could not open " + path + " for appending.");
        }
    };
    reopen(trajectorySurfacePointCsv, "surfacepoint" + filename + ".csv");
    reopen(trajectoryMeshPointCsv, "meshpoint" + filename + ".csv");
    if (localOutput)
    {
        reopen(localFaceEnergyCsv, "faceenergy" + filename + ".csv");
        reopen(localVertexForceCsv, "vertexforce" + filename + ".csv");
    }
}

long long dynamics_last_face_frame_topology_version()
{
    return lastFaceFrameTopologyVersion;
}

void dynamics_set_last_face_frame_topology_version(long long version)
{
    lastFaceFrameTopologyVersion = version;
}

void dynamics_output_trajectory_files(DynamicMesh &mesh, const std::string &filename)
{
    if (mesh.param.meshpointOutput)
    {
        if (!trajectoryMeshPointCsv.is_open())
        {
            // Reached without dynamics_create_trajectory_files() having run.
            dynamics_create_trajectory_files(mesh, filename);
            return;
        }
        const int nVertices = static_cast<int>(mesh.vertices.size());
        write_trajectory_frame(trajectoryMeshPointCsv, mesh.matMesh, nVertices);
        write_trajectory_frame(trajectorySurfacePointCsv, mesh.matSurface, nVertices);
    }
}

bool dynamics_output_face_frame(DynamicMesh &mesh, const std::string &filename,
                                long long iteration)
{
    if (mesh.topologyVersion == lastFaceFrameTopologyVersion)
    {
        return false;
    }

    const std::string path = filename + "face_" + std::to_string(iteration) + ".csv";
    std::ofstream outfile(path);
    if (!outfile.is_open())
    {
        std::cerr << "[dynamics_output_face_frame] Could not open " << path << " for writing."
                  << std::endl;
        return false;
    }
    // Same three-column layout as Mesh::write_faces_csv(), so the analysis
    // reads a face frame with whatever it already reads face.csv with. Written
    // here rather than through that function because it logs a line per call,
    // and this one is called every frame.
    for (const Face &face : mesh.faces)
    {
        outfile << face.adjacentVertices[0] << ',' << face.adjacentVertices[1] << ','
                << face.adjacentVertices[2] << '\n';
    }
    outfile.close();
    if (!outfile)
    {
        std::cerr << "[dynamics_output_face_frame] Failed while writing " << path << "."
                  << std::endl;
        return false;
    }

    lastFaceFrameTopologyVersion = mesh.topologyVersion;
    return true;
}

/*
std::string format_spaces_decimals(double number) {
    // Limit the values if they exceed the maximum/minimum possible value.
    if (number > 9999) {
        number = 9999.99999;
    }
    if (number < -9999) {
        number = -9999.99999;
    }

    // Format the number to 5 decimal places and 13 characters long.
    std::stringstream ss;
    ss.precision(5);
    ss << std::fixed << std::setw(13) << number;
    return ss.str();
}

// Function to convert a DataFrame to an XYZ string.
std::string to_xyz_string(const std::vector<std::vector<double>>& df) {
    std::stringstream xyz_string;

    // Loop over each row in the DataFrame.
    for (size_t row = 0; row < df.size(); row++) {
        // Calculate the number of vertices per iteration.
        size_t num_vertices = df[row].size() / 3;
        xyz_string << num_vertices << "\n";

        // Write the iteration number.
        xyz_string << "iteration: " << row << "\n";

        // Write the coordinates for each vertex.
        for (size_t i = 0; i < num_vertices; i++) {
            xyz_string << "  do";
            for (size_t j = 0; j < 3; j++) {
                double coord = df[row][i * 3 + j];
                xyz_string << format_spaces_decimals(coord);
            }
            xyz_string << "\n";
        }

        std::cout << "complete:" << row << " out of " << df.size() << std::endl;
    }

    return xyz_string.str();
}

// Main function.
int main() {
    // Read the input DataFrame from a CSV file.
    std::ifstream infile("meshpoint.csv");
    std::vector<std::vector<double>> df;
    std::string line;
    while (std::getline(infile, line)) {
        std::vector<double> row;
        std::istringstream iss(line);
        double val;
        while (iss >> val) {
            row.push_back(val);
            if (iss.peek() == ',')
                iss.ignore();
        }
        df.push_back(row);
    }

    // Convert the DataFrame to an XYZ string.
    std::string xyz_str = to_xyz_string(df);

    // Write the XYZ string to an output file.
    std::ofstream outfile("out_trajectory.xyz");
    outfile << xyz_str;
    outfile.close();

    return 0;
}
*/

void export_mesh_to_vertices_faces(const Mesh &mesh, const std::string &verticesFilepath,
                                   const std::string &facesFilepath)
{
    std::ofstream vertexFile(verticesFilepath);
    if (!vertexFile.is_open())
    {
        throw std::runtime_error("[export_mesh_to_vertices_faces] Could not open " +
                                 verticesFilepath + " for writing.");
    }
    // Full precision, so that an image's offset from its source -- read off
    // the coordinates on import -- comes back bit for bit.
    vertexFile << "# SLIMED mesh vertices: x, y, z, type, mirror\n";
    vertexFile << std::setprecision(17);
    for (const Vertex &vertex : mesh.vertices)
    {
        vertexFile << vertex.coord(0, 0) << ',' << vertex.coord(1, 0) << ',' << vertex.coord(2, 0)
                   << ',' << vertex_type_name(vertex.type) << ','
                   << (vertex.is_periodic_image() ? vertex.reflectiveVertexIndex : -1) << '\n';
    }
    vertexFile.close();
    if (!vertexFile)
    {
        throw std::runtime_error("[export_mesh_to_vertices_faces] Failed while writing " +
                                 verticesFilepath + ".");
    }

    std::ofstream faceFile(facesFilepath);
    if (!faceFile.is_open())
    {
        throw std::runtime_error("[export_mesh_to_vertices_faces] Could not open " +
                                 facesFilepath + " for writing.");
    }
    faceFile << "# SLIMED mesh faces: v0, v1, v2, copy\n";
    for (const Face &face : mesh.faces)
    {
        faceFile << face.adjacentVertices[0] << ',' << face.adjacentVertices[1] << ','
                 << face.adjacentVertices[2] << ',' << (face.isGhost ? 1 : 0) << '\n';
    }
    faceFile.close();
    if (!faceFile)
    {
        throw std::runtime_error("[export_mesh_to_vertices_faces] Failed while writing " +
                                 facesFilepath + ".");
    }

    std::cout << "[export_mesh_to_vertices_faces] Wrote " << mesh.vertices.size()
              << " vertices to " << verticesFilepath << " and " << mesh.faces.size()
              << " faces to " << facesFilepath << std::endl;
}
