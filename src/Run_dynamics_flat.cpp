#include "Run_simulation.hpp"
#include "dynamics/Divergence_guard.hpp"
#include "dynamics/Protein_assembly.hpp"
#include "io/Dynamics_checkpoint.hpp"
#include "io/Dynamics_seed.hpp"
#include "io/Trajectory_file.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <dirent.h>

namespace
{

/**
 * @brief EnergyForce.csv, appended to as the run goes.
 *
 * The driver used to write the whole file once, after its last step, so a
 * run stopped by a time limit left none. The rows are the same and in the
 * same layout (write_energy_force_rows()); they now reach the file at every
 * trajectory frame, at every checkpoint and at the end, and a restarted
 * run goes on from the row its checkpoint ended at.
 */
class EnergyForceLog
{
public:
    explicit EnergyForceLog(const std::string &path) : path_(path) {}

    /// A new run: an empty file, the header going in with the first rows.
    void start()
    {
        out_.open(path_);
        headerDue_ = true;
        written_ = 0;
    }

    /// A restarted run: the file as the checkpoint left it, appended to.
    /// The record then holds only this run's rows.
    void resume()
    {
        out_.open(path_, std::ios::app);
        headerDue_ = false;
        written_ = 0;
    }

    /// Write the rows of the record not written yet, and push them to disk.
    void flush(const Model &model)
    {
        const std::size_t rows = model.record.energyVec.size();
        if (rows > written_ || headerDue_)
        {
            write_energy_force_rows(out_, model, written_, rows, headerDue_ && rows > 0);
            headerDue_ = headerDue_ && rows == 0;
            written_ = rows;
        }
        out_.flush();
    }

    void close() { out_.close(); }

private:
    std::string path_;
    std::ofstream out_;
    bool headerDue_ = true;
    std::size_t written_ = 0;
};

/**
 * @brief trajectory<name>.sltrj, the binary trajectory of the run
 * (Param::trajectoryFormat = binary | both).
 *
 * A frame is one chunk with everything the text files spread over four or
 * more; the energies of every step are chunks of their own, written where
 * EnergyForce.csv is flushed. The connectivity goes in when it differs from
 * that of the last frame written, by the same version number the per-frame
 * face files go by, so a restart carries it in its checkpoint.
 */
class BinaryTrajectory
{
public:
    BinaryTrajectory(bool enabled, const std::string &path, DynamicMesh &mesh, const DynamicModel &model,
                     const ProteinAssembly &assembly)
        : enabled_(enabled), path_(path), mesh_(mesh), model_(model), assembly_(assembly)
    {
    }

    bool enabled() const { return enabled_; }
    const std::string &path() const { return path_; }

    void start()
    {
        if (!enabled_)
        {
            return;
        }
        writer_.create(path_, single(), dynamics_trajectory_metadata(mesh_));
        if (!slimed::trajectory_compression_available())
        {
            std::cout << "[run_dynamics_flat] This build has no zlib: " << path_
                      << " is written uncompressed." << std::endl;
        }
    }

    void resume()
    {
        if (enabled_)
        {
            writer_.resume(path_, single());
            energyRowsWritten_ = 0;
        }
    }

    /// @param withFaces Whether the connectivity is new since the last frame.
    void write_frame(long long iteration, bool withFaces)
    {
        if (!enabled_)
        {
            return;
        }
        slimed::TrajectoryArrays frame = writer_.arrays();
        dynamics_add_mesh_arrays(frame, mesh_, withFaces);
        if (mesh_.param.localOutput)
        {
            dynamics_add_local_arrays(frame, mesh_, model_);
        }
        if (mesh_.param.proteinAssemblyEnabled)
        {
            assembly_.add_frame_arrays(frame);
        }
        writer_.write(slimed::TrajectoryChunkKind::Frame, iteration, frame);
        dynamics_set_last_face_frame_topology_version(mesh_.topologyVersion);
    }

    /// The rows of the record not written yet.
    void write_energies(long long iteration)
    {
        const std::size_t rows = model_.record.energyVec.size();
        if (!enabled_ || rows <= energyRowsWritten_)
        {
            return;
        }
        slimed::TrajectoryArrays chunk = writer_.arrays();
        dynamics_add_energy_rows(chunk, model_, energyRowsWritten_, rows);
        writer_.write(slimed::TrajectoryChunkKind::Energy, iteration, chunk);
        energyRowsWritten_ = rows;
    }

private:
    bool single() const { return mesh_.param.trajectoryPrecision != "double"; }

    bool enabled_;
    std::string path_;
    DynamicMesh &mesh_;
    const DynamicModel &model_;
    const ProteinAssembly &assembly_;
    slimed::TrajectoryWriter writer_;
    std::size_t energyRowsWritten_ = 0;
};

/// Puts back the signal handlers a checkpointing run installed, however
/// the driver is left.
struct StopHandlerGuard
{
    bool installed = false;
    ~StopHandlerGuard()
    {
        if (installed)
        {
            slimed::restore_dynamics_stop_handlers();
        }
    }
};

/**
 * @brief Remove the per-frame face files `<name>face_<n>.csv` of frames
 * after @p lastIteration: frames the interrupted run wrote past its last
 * checkpoint, which the restarted run writes again where they belong.
 */
void remove_face_frames_after(const std::string &name, long long lastIteration)
{
    const std::size_t slash = name.find_last_of('/');
    const std::string directory = (slash == std::string::npos) ? "." : name.substr(0, slash);
    const std::string prefix = ((slash == std::string::npos) ? name : name.substr(slash + 1)) + "face_";
    const std::string suffix = ".csv";
    DIR *dir = opendir(directory.c_str());
    if (dir == NULL)
    {
        return;
    }
    std::vector<std::string> stale;
    while (const struct dirent *entry = readdir(dir))
    {
        const std::string file = entry->d_name;
        if (file.size() <= prefix.size() + suffix.size() || file.compare(0, prefix.size(), prefix) != 0 ||
            file.compare(file.size() - suffix.size(), suffix.size(), suffix) != 0)
        {
            continue;
        }
        const std::string number = file.substr(prefix.size(), file.size() - prefix.size() - suffix.size());
        if (number.find_first_not_of("0123456789") != std::string::npos)
        {
            continue;
        }
        if (std::atoll(number.c_str()) > lastIteration)
        {
            stale.push_back(directory + "/" + file);
        }
    }
    closedir(dir);
    for (const std::string &path : stale)
    {
        std::remove(path.c_str());
    }
}

} // namespace

void run_dynamics_flat(std::string param_filename) {

    Param inputParam;
    import_param_file(inputParam, param_filename + ".params");

    // Checkpoint and restart (io/Dynamics_checkpoint.hpp). The driver
    // checkpoints only when the parameter file asks it to, so every input
    // written before it could is run, and written, as it was.
    const bool restarting = !inputParam.restartInputFile.empty();
    const bool checkpointing = inputParam.checkpointKeysGiven && inputParam.checkpointOutputInterval > 0 &&
                               !inputParam.checkpointOutputFile.empty();
    // A seed (io/Dynamics_seed.hpp): one frame of an earlier run to start
    // from. A restart has the whole state in its checkpoint and reads none.
    const bool seeding = !restarting && !inputParam.seedStateFile.empty();
    // Neither restarted nor seeded: the run starts from the sheet the input
    // describes and writes its starting outputs as it sets up.
    const bool freshStart = !restarting && !seeding;
    if (restarting || checkpointing || seeding)
    {
        // State these carry is not in the checkpoint, and a restart that
        // silently dropped it would be a different run.
        if (inputParam.beadEnabled || inputParam.vertexMoveEnabled || inputParam.lipidFlowMode == "local" ||
            inputParam.lipidFlowMode == "global")
        {
            throw std::runtime_error(
                "[run_dynamics_flat] Checkpoint, restart and seeding of the dynamics do not cover beadEnabled, "
                "vertexMoveEnabled or lipidFlowMode = local | global. Remove restartInputFile, seedStateFile, "
                "checkpointOutputFile and checkpointOutputInterval, or set checkpointOutputInterval = 0.");
        }
    }
    if (restarting && slimed::output_file_length(inputParam.restartInputFile) < 0)
    {
        // Before anything is set up or written.
        throw std::runtime_error("[run_dynamics_flat] restartInputFile = " + inputParam.restartInputFile +
                                 " does not exist.");
    }
    slimed::DynamicsSeed seed;
    if (seeding)
    {
        // Read before anything is set up or written, so that a file that
        // cannot be used stops the run with nothing touched.
        seed = slimed::read_dynamics_seed(inputParam.seedStateFile);
        if (seed.iteration >= inputParam.maxIterations)
        {
            throw std::runtime_error("[run_dynamics_flat] seedStateFile = " + inputParam.seedStateFile +
                                     " is of iteration " + std::to_string(seed.iteration) +
                                     ", and maxIterations = " + std::to_string(inputParam.maxIterations) +
                                     " leaves the seeded run no step to take.");
        }
    }
    StopHandlerGuard stopHandlers;
    if (checkpointing)
    {
        slimed::install_dynamics_stop_handlers();
        stopHandlers.installed = true;
    }

    DynamicMesh mesh(inputParam);
    // The generated flat sheet, or the mesh files when the parameters name them.
    setup_mesh_from_parameters(mesh);
    if (mesh_is_generated_sheet(mesh.param))
    {
        // The generated sheet is lifted off z = 0. An imported mesh keeps the
        // geometry its file gave it, and the generated sphere stays centred
        // on the origin.
        for (Vertex& vertex: mesh.vertices){
            vertex.coord.set(2, 0, 10.0);
        }
    }

    //
    /*
    int n = round(inputParam.sideX/inputParam.lFace); double dx = inputParam.sideX/n; // x axis division
    double a = dx;
    double dy = sqrt(3.0)/2.0 * a; 
    int m = round(inputParam.sideY/dy);      // y axis division

    int nFaceX = n;
    int nFaceY = m;

    for (int i = 0; i <= nFaceX; i++){
        for (int j = 0; j <= nFaceY; j++){
            if (!(mesh.vertices[(nFaceX+1)*j + i].isGhost)){
                
                double zOrig = mesh.vertices[(nFaceX+1)*j + i].coord(2, 0);
                double shift = 80.0 * (i - 8) * (j - 8) * (nFaceX - i - 8) * (nFaceY - j - 8) / 20000.0;
                if (i < 8 || i > nFaceX - 8 || j < 8 || j > nFaceY - 8){
                    shift = 0.0;
                }
                mesh.vertices[(nFaceX+1)*j + i].coord.set(2, 0 , zOrig + shift);
            }
        }
    }
    */
    
    // Insertion mode
    if (mesh.param.isInsertionIncluded)
    {   
        vector<vector<int>> insertionPatch; //{{1418, 1419, 1420, 1421, 1422, 1423, 1424, 1425, 1426,
                                        // 1484, 1485, 1486, 1487, 1488, 1489, 1490, 1491, 1492,
                                        //  1550, 1551, 1552, 1553, 1554, 1555, 1556, 1557, 1558}};
        mesh.set_insertion_patch(insertionPatch);
    }

    // The protein assembly: the scaffolding lattice grows one monomer at a
    // time during the run. It places the seed monomer itself, so the
    // scaffolding setup below is for the static scaffold only. See
    // docs/protein_assembly.md.
    ProteinAssembly assembly(mesh);
    if (mesh.param.proteinAssemblyEnabled)
    {
        assembly.setup();
    }
    // Scaffolding mode
    else if (mesh.param.isEnergyHarmonicBondIncluded)
    { 
        // read scaffolding file
        mesh.param.scaffoldingPoints = import_scaffolding_mesh(mesh.param.scaffoldingFileName);
        if (mesh.param.isGagScaffoldingEnergyIncluded ||
            mesh.param.isIdealizedProteinLatticeEnergyIncluded)
        {
            mesh.orient_scaffolding_plane_to_membrane();
            mesh.pre_relax_gag_scaffolding();
        }
        // move spline points upwards until the lower boundary is approximately z=0
        mesh.move_vertices_based_on_scaffolding();
        // find closest vertex point and save in vector
        mesh.set_scaffolding_vertices_correspondence();
    }

    // Whatever the initialization above moved, the periodic images follow
    // their sources. A no-op on a mesh without images.
    mesh.sync_periodic_images();

    // Output the vertices and faces matrix. A restarted run leaves the
    // files of the run it continues alone, here and below: it has set up
    // the same starting mesh only to load the checkpoint over it. A seeded
    // run writes them further down, of the seed it starts from.
    if (freshStart)
    {
    mesh.write_faces_csv(param_filename + "face.csv");
    mesh.write_vertices_csv(param_filename + "vertex_begin.csv");
    mesh.write_vertices_csv_with_type(param_filename + "vertex_type_begin.csv");
    }
    if (freshStart && mesh.param.boundaryCondition == BoundaryType::Mixed)
    {
        // The mesh with its boundary types, in the form meshVerticesFile and
        // meshFacesFile read back.
        export_mesh_to_vertices_faces(mesh, param_filename + "mesh_vertices.csv",
                                      param_filename + "mesh_faces.csv");
    }
    
    // Initialize all value before minimum energy search 
    mesh.calculate_element_area_volume(); // Calculate the elemental area and volume per triangles (faces)
    mesh.sum_membrane_area_and_volume(mesh.param.area0, mesh.param.vol0); // Calculate initial area and volume
    if (mesh.lipid_flow_on())
    {
        // Every face's relaxed area, from the areas just computed: the
        // uniform strain the global constraint would start from.
        mesh.initialize_lipid_flow();
    }
    mesh.report_volume_rebaseline(); // TEMPORARY -- see docs/volume_functional_split.md step 4
    mesh.update_previous_coord_for_vertex(); // Update previous coordinate...
    mesh.update_reference_coord_from_previous_coord(); // ...and reference coord
    mesh.Compute_Energy_And_Force();// Calculate energy on faces and force on vertices
    mesh.update_previous_coord_for_vertex(); // Update previous coordinate
    mesh.update_previous_force_for_vertex(); // Update forces

    // Create a "Record" object to bookkeep the energies and forces
    Record record(mesh.param.maxIterations); ///< Bookkeeping for iterations
    record.add(mesh.param.area, mesh.param.energy, mesh.calculate_mean_force()); ///< Record the data before search (N=0)

    // Create a "Model" container object that packs mesh and record
    DynamicModel model(mesh, record);
    if (mesh.param.externalForceEnabled && !restarting)
    {
        // The pushed region, so an analysis can tell it from the rest.
        model.write_external_force_vertices_csv(param_filename + "external_force_vertices.csv");
    }
    // The trajectory as text files, as one binary file, or as both
    // (Param::trajectoryFormat). The small logs are text in every case.
    const bool writesCsv = (mesh.param.trajectoryFormat != "binary");
    BinaryTrajectory binaryTrajectory(mesh.param.trajectoryFormat != "csv",
                                      "trajectory" + param_filename + ".sltrj", mesh, model, assembly);
    // The frame of a run's starting state, in whichever form: the same for
    // a fresh run and for a seeded one.
    auto write_first_frame = [&](int iteration) {
        binaryTrajectory.start();
        if (!mesh.param.meshpointOutput) {
            return;
        }
        if (writesCsv) {
            dynamics_create_trajectory_files(mesh, param_filename);
            if (mesh.param.localOutput) {
                // The local quantities of the same frames: per-face energies
                // and per-vertex forces, as the model stores them.
                dynamics_create_local_files(mesh, model, param_filename);
            }
            if (mesh.param.edgeFlipEnabled) {
                // The baseline a later frame is compared against. Only for a
                // run whose connectivity can move: with flips off this file
                // would be a byte-for-byte copy of the face.csv written
                // above, and a run that was reproducing an earlier one would
                // find an output it did not have before.
                dynamics_output_face_frame(mesh, param_filename, iteration);
            }
        }
        binaryTrajectory.write_frame(iteration, true);
    };

    // The bead log: one row per trajectory frame, the first for the
    // configuration before any step.
    const std::string beadLogPath = param_filename + "bead.csv";
    if (mesh.param.beadEnabled)
    {
        std::remove(beadLogPath.c_str());
        model.update_bead(0);
        model.append_bead_log(beadLogPath, 0);
    }
    // The box log: one row per trajectory frame, the first for the
    // configuration before any step, each carrying the tension the step
    // just taken was driven by.
    const std::string boxLogPath = param_filename + "box.csv";
    if (mesh.param.elasticBoxEnabled && freshStart)
    {
        std::remove(boxLogPath.c_str());
        model.refresh_box_tension();
        model.append_box_log(boxLogPath, 0);
    }
    // The lipid log: totals and tension statistics per trajectory frame, and
    // with localOutput the relaxed and actual area of every face.
    const std::string lipidLogPath = param_filename + "lipid.csv";
    const std::string lipidFacePath = "lipidface" + param_filename + ".csv";
    if (mesh.lipid_flow_on())
    {
        std::remove(lipidLogPath.c_str());
        std::remove(lipidFacePath.c_str());
        model.append_lipid_log(lipidLogPath, 0);
        if (mesh.param.localOutput)
        {
            model.append_lipid_face_frame(lipidFacePath);
        }
    }

    // The assembly logs: one row per trajectory frame in assembly.csv, and
    // the assembled monomers' positions per frame in proteins.csv, the first
    // rows for the seed before any step.
    const std::string assemblyLogPath = param_filename + "assembly.csv";
    const std::string proteinsPath = param_filename + "proteins.csv";
    if (mesh.param.proteinAssemblyEnabled && freshStart)
    {
        std::remove(assemblyLogPath.c_str());
        std::remove(proteinsPath.c_str());
        assembly.append_log(assemblyLogPath, 0);
        if (writesCsv) {
            assembly.append_frame(proteinsPath, 0);
        }
    }

    ///////////////////////////////////////
    mesh.update_vertices_mat_with_vector(); //Update matMesh
    mesh.apply_mesh_to_surface(); //Update matSurface -- dense or sparse, per surfaceSolver

    if (freshStart) {
        write_first_frame(0);
    }

    // One line per flip attempt, accepted or not. Held for the whole run and
    // appended in blocks rather than per sweep: a sweep writes a handful of
    // lines and the open/close would cost more than the sweep.
    std::vector<EdgeFlipRecord> edgeFlipLog;
    EdgeFlipSweepStats edgeFlipTotals;
    const std::string edgeFlipLogPath = param_filename + "EdgeFlips.csv";
    if (mesh.param.edgeFlipEnabled && !restarting) {
        // Appending, so a stale log from a previous run of the same name would
        // be read back as part of this one.
        std::remove(edgeFlipLogPath.c_str());
    }


    // The Monte Carlo vertex moves: totals for the run, and since the last
    // trajectory frame for the log beside it.
    VertexMoveSweepStats vertexMoveTotals;
    VertexMoveSweepStats vertexMoveSinceFrame;
    const std::string vertexMoveLogPath = param_filename + "VertexMoves.csv";
    if (mesh.param.vertexMoveEnabled) {
        std::remove(vertexMoveLogPath.c_str());
    }
    // Hard walls are an invariant the moves preserve, not one they establish:
    // a move is rejected when it leaves a wall broken, so a mesh that starts
    // outside the admissible set would have its offending neighbourhood
    // frozen for the whole run and report nothing but a low acceptance.
    if (mesh.walls_are_hard()) {
        const WallViolations broken = mesh.count_wall_violations();
        if (broken.total() > 0) {
            throw std::runtime_error(
                "[run_dynamics_flat] meshWallType = hard, but the starting mesh breaks " +
                std::to_string(broken.tether) + " tether, " + std::to_string(broken.altitude) +
                " altitude and " + std::to_string(broken.crease) +
                " crease walls. Start from a mesh inside the walls, or widen them "
                "(edgeTetherMinRatio/MaxRatio, triangleShapeMinAltitudeRatio, creaseWallAngle).");
        }
    }

    // The divergence bounds, from the mesh as the first step finds it.
    const DivergenceGuard divergenceGuard(mesh);

    // Every output the run appends to: what a checkpoint records the
    // lengths of, and a restart cuts back to them.
    const std::string energyForcePath = "EnergyForce.csv";
    std::vector<std::string> appendedOutputs;
    if (writesCsv) {
        appendedOutputs.push_back(energyForcePath);
    }
    if (binaryTrajectory.enabled()) {
        appendedOutputs.push_back(binaryTrajectory.path());
    }
    if (mesh.param.meshpointOutput && writesCsv) {
        appendedOutputs.push_back("meshpoint" + param_filename + ".csv");
        appendedOutputs.push_back("surfacepoint" + param_filename + ".csv");
        if (mesh.param.localOutput) {
            appendedOutputs.push_back("faceenergy" + param_filename + ".csv");
            appendedOutputs.push_back("vertexforce" + param_filename + ".csv");
        }
    }
    if (mesh.param.elasticBoxEnabled) {
        appendedOutputs.push_back(boxLogPath);
    }
    if (mesh.param.proteinAssemblyEnabled) {
        appendedOutputs.push_back(assemblyLogPath);
        if (writesCsv) {
            appendedOutputs.push_back(proteinsPath);
        }
    }
    if (mesh.param.edgeFlipEnabled) {
        appendedOutputs.push_back(edgeFlipLogPath);
    }

    EnergyForceLog energyForceLog(energyForcePath);
    auto flush_energies = [&](long long iteration) {
        if (writesCsv) {
            energyForceLog.flush(model);
        }
        binaryTrajectory.write_energies(iteration);
    };
    // Rows reach EnergyForce.csv at every trajectory frame; a run that
    // writes no frames, every thousand steps.
    const int energyForceFlushInterval =
        mesh.param.meshpointOutput ? std::max(1, mesh.param.meshpointOutputInterval) : 1000;

    slimed::DynamicsDriverState driverState;
    ProteinAssembly *const checkpointedAssembly = mesh.param.proteinAssemblyEnabled ? &assembly : nullptr;
    int startIteration = 0;
    long long lastCheckpointIteration = -1;
    if (restarting) {
        // The state first: a checkpoint that cannot be used is refused
        // before any output of the run it belongs to is touched.
        slimed::load_dynamics_checkpoint(mesh.param.restartInputFile, model, checkpointedAssembly, driverState);
        slimed::restore_output_lengths(driverState.outputLengths);
        remove_face_frames_after(param_filename, driverState.nextIteration);
        if (mesh.param.meshpointOutput && writesCsv) {
            dynamics_resume_output_files(param_filename, mesh.param.localOutput);
        }
        binaryTrajectory.resume();
        dynamics_set_last_face_frame_topology_version(driverState.lastFaceFrameTopologyVersion);
        edgeFlipTotals = driverState.edgeFlipTotals;
        // The rows up to the checkpoint are in the file; the record holds
        // this run's from here on.
        record.areaTotal.clear();
        record.energyVec.clear();
        record.meanForce.clear();
        if (writesCsv) {
            energyForceLog.resume();
        }
        startIteration = static_cast<int>(driverState.nextIteration);
        lastCheckpointIteration = driverState.nextIteration;
        std::cout << "[run_dynamics_flat] Restarted from " << mesh.param.restartInputFile << " at iteration "
                  << startIteration << " of " << mesh.param.maxIterations << "." << std::endl;
    } else if (seeding) {
        // The seed over the sheet just set up, then the starting outputs a
        // fresh run writes during its set-up, here of the seeded state and
        // under the seed's iteration.
        slimed::apply_dynamics_seed(seed, model, checkpointedAssembly);
        startIteration = static_cast<int>(seed.iteration);
        record.areaTotal.clear();
        record.energyVec.clear();
        record.meanForce.clear();
        record.add(mesh.param.area, mesh.param.energy, mesh.calculate_mean_force());

        mesh.write_faces_csv(param_filename + "face.csv");
        mesh.write_vertices_csv(param_filename + "vertex_begin.csv");
        mesh.write_vertices_csv_with_type(param_filename + "vertex_type_begin.csv");
        if (mesh.param.boundaryCondition == BoundaryType::Mixed) {
            export_mesh_to_vertices_faces(mesh, param_filename + "mesh_vertices.csv",
                                          param_filename + "mesh_faces.csv");
        }
        if (mesh.param.elasticBoxEnabled) {
            std::remove(boxLogPath.c_str());
            model.append_box_log(boxLogPath, startIteration);
        }
        if (mesh.param.proteinAssemblyEnabled) {
            std::remove(assemblyLogPath.c_str());
            std::remove(proteinsPath.c_str());
            assembly.append_log(assemblyLogPath, startIteration);
            if (writesCsv) {
                assembly.append_frame(proteinsPath, startIteration);
            }
        }
        write_first_frame(startIteration);
        if (writesCsv) {
            energyForceLog.start();
        }
        flush_energies(startIteration);
        std::cout << "[run_dynamics_flat] Seeded from " << mesh.param.seedStateFile << ": a new trajectory from iteration "
                  << startIteration << " of " << mesh.param.maxIterations << "." << std::endl;
    } else {
        if (writesCsv) {
            energyForceLog.start();
        }
        flush_energies(0);
    }

    // Flush what the run has appended, record how long each output is, and
    // write the checkpoint the run would restart from at `nextIteration`.
    auto write_checkpoint = [&](long long nextIteration) {
        if (mesh.param.edgeFlipEnabled) {
            write_edge_flip_log_csv(edgeFlipLog, edgeFlipLogPath);
            edgeFlipLog.clear();
        }
        dynamics_flush_output_files();
        flush_energies(nextIteration);
        driverState.nextIteration = nextIteration;
        driverState.edgeFlipTotals = edgeFlipTotals;
        driverState.lastFaceFrameTopologyVersion = dynamics_last_face_frame_topology_version();
        driverState.outputLengths = slimed::measure_output_lengths(appendedOutputs);
        const bool written = slimed::write_dynamics_checkpoint(mesh.param.checkpointOutputFile, model,
                                                               checkpointedAssembly, driverState);
        if (written) {
            lastCheckpointIteration = nextIteration;
            std::cout << "[run_dynamics_flat] Wrote checkpoint for next iteration " << nextIteration << " to "
                      << mesh.param.checkpointOutputFile << std::endl;
        }
        return written;
    };
    bool stoppedBySignal = false;
    bool diverged = false;

    // A frame is written in the middle of a pass of this loop: after the
    // step, before the evaluation, the flip sweep, the proteins' relaxation
    // and the addition that may be due. A seeded run has just been given
    // such a frame's state and evaluated it, so it enters the loop in the
    // pass that wrote the frame, where the frame left off: otherwise a
    // monomer due at the frame's own iteration would never be added.
    bool afterSeedFrame = seeding && startIteration > 0;
    for (model.iteration = startIteration - (afterSeedFrame ? 1 : 0); model.iteration < mesh.param.maxIterations;
         model.iteration ++) {

        if (!afterSeedFrame) {
        // A pure Monte Carlo run (brownianStepEnabled = false) skips the
        // step: the control net is moved by the sweeps at the bottom of the
        // loop and nothing else.
        if (mesh.param.brownianStepEnabled) {
        //1.control mesh to limit surface
        mesh.apply_mesh_to_surface();

        //2.next time step - calculate displacement on limit surface
        model.next_step();

        //3.limit surface to control mesh: verticesOnMesh = surface2mesh * verticesProjSurface
        mesh.apply_surface_to_mesh();

        //4. postprocessing based on boundary condition
        mesh.postprocess_boundary();

        //4a. the rest of the mesh-quality force's substeps, at
        // meshForceSubsteps > 1. Off, nothing runs.
        if (mesh.param.meshForceSubsteps > 1) {
            model.mesh_force_substeps();
        }

        //4b. the elastic box: one Brownian step of the periodic strain from
        // the same force evaluation the vertex step used, then the rescale
        // of the whole net, images and ghosts included. Off, nothing runs.
        if (mesh.param.elasticBoxEnabled) {
            model.update_elastic_box();
        }
        }

        // The relaxed areas take their step from the same force evaluation:
        // lateral flux down the tension gradient, the reservoir, the noise.
        if (mesh.lipid_flow_on()) {
            model.advance_lipid_flow();
        }

        mesh.update_vertices_vector_with_mat();
        //@todo move this to io.hpp
        //4.update values of vertex (vector of double) with verticesOnMesh (gsl matrix)
        if (mesh.param.meshpointOutput &&
            (model.iteration + 1) % mesh.param.meshpointOutputInterval == 0) {
            if (!mesh.param.brownianStepEnabled) {
                // The frame writes the limit surface beside the control net,
                // and with no Brownian step nothing else has refreshed it.
                mesh.apply_mesh_to_surface();
            }
            if (mesh.param.vertexMoveEnabled) {
                const WallViolations broken =
                    mesh.param.edgeSpringEnabled ? mesh.count_wall_violations() : WallViolations();
                write_vertex_move_log_csv(vertexMoveLogPath, model.iteration + 1,
                                          vertexMoveSinceFrame, broken);
                vertexMoveSinceFrame = VertexMoveSweepStats();
            }
            // A frame every step is only affordable for short runs: at the
            // 10^6-10^7 iterations an equilibrium spectrum needs, one line per
            // step per vertex runs to tens of gigabytes.
            const bool facesAreNew =
                (mesh.topologyVersion != dynamics_last_face_frame_topology_version());
            if (writesCsv) {
                dynamics_output_trajectory_files(mesh, param_filename);
                if (mesh.param.localOutput) {
                    dynamics_output_local_frame(mesh, model, param_filename);
                }
                if (mesh.param.edgeFlipEnabled) {
                    // Beside the frame, and only when the connectivity moved
                    // since the last one: a coordinate frame of a fluid run is
                    // meaningless without the triangles it belongs to.
                    dynamics_output_face_frame(mesh, param_filename, model.iteration + 1);
                }
            }
            // Here, with the text frames: the bead log below evaluates the
            // bead's force again, on the coordinates of after the step.
            binaryTrajectory.write_frame(model.iteration + 1, facesAreNew);
            if (mesh.param.beadEnabled) {
                // The wall re-evaluated on the frame just written, at the
                // centre the step used.
                model.refresh_bead_contact();
                model.append_bead_log(beadLogPath, model.iteration + 1);
            }
            if (mesh.param.elasticBoxEnabled) {
                model.append_box_log(boxLogPath, model.iteration + 1);
            }
            if (mesh.lipid_flow_on()) {
                model.append_lipid_log(lipidLogPath, model.iteration + 1);
                if (mesh.param.localOutput) {
                    model.append_lipid_face_frame(lipidFacePath);
                }
            }
            if (mesh.param.proteinAssemblyEnabled) {
                assembly.append_log(assemblyLogPath, model.iteration + 1);
                if (writesCsv) {
                    assembly.append_frame(proteinsPath, model.iteration + 1);
                }
            }
        }

        // Record the Energy and nodal Force
        record.add(mesh.param.area, mesh.param.energy, mesh.calculate_mean_force());
        if ((model.iteration + 1) % energyForceFlushInterval == 0) {
            flush_energies(model.iteration + 1);
        }

        mesh.Compute_Energy_And_Force();
        } // !afterSeedFrame
        afterSeedFrame = false;

        // The flip sweep runs between force evaluations, on a mesh whose
        // energies and forces are current, and at fixed coordinates. It needs
        // the current per-face energies because the trial energy is a local
        // difference against them, and it invalidates them by construction, so
        // an accepted flip is followed by a second evaluation before the next
        // Brownian step reads a force. That second evaluation touches only
        // the faces the flips changed when Param::edgeFlipIncrementalForces
        // allows it; a vertex-move sweep moves coordinates and so needs the
        // whole mesh again.
        bool flipsChangedMesh = false;
        bool movesChangedMesh = false;
        if (mesh.param.edgeFlipEnabled &&
            (model.iteration + 1) % std::max(1, mesh.param.edgeFlipInterval) == 0) {
            const EdgeFlipSweepStats stats = mesh.edge_flip_sweep(model.iteration, &edgeFlipLog);
            edgeFlipTotals.drawn += stats.drawn;
            edgeFlipTotals.attempted += stats.attempted;
            edgeFlipTotals.accepted += stats.accepted;
            edgeFlipTotals.deltaEnergy += stats.deltaEnergy;
            if (stats.accepted > 0) {
                // Every cache keyed on the connectivity -- the one-rings, the
                // device layout, the sparse limit mask -- notices the version
                // bump on its own. What does not is the stored energy and
                // force, which still describe the old triangulation.
                flipsChangedMesh = true;
            }
            if (edgeFlipLog.size() >= 4096) {
                write_edge_flip_log_csv(edgeFlipLog, edgeFlipLogPath);
                edgeFlipLog.clear();
            }
        }

        // The vertex-move sweep, after the flips and on the connectivity they
        // left. Each is a kernel that leaves exp(-E/kT) invariant, so the
        // order between them is a matter of bookkeeping: both keep
        // param.area and param.vol current, which is all the next trial's
        // constraint difference reads.
        if (mesh.param.vertexMoveEnabled &&
            (model.iteration + 1) % std::max(1, mesh.param.vertexMoveInterval) == 0) {
            const VertexMoveSweepStats stats = mesh.vertex_move_sweep(model.iteration);
            vertexMoveTotals += stats;
            vertexMoveSinceFrame += stats;
            if (stats.accepted > 0) {
                // The moves act on the vertices; the step and the trajectory
                // read the control net from matMesh.
                mesh.update_vertices_mat_with_vector();
                movesChangedMesh = true;
            }
        }

        if (movesChangedMesh) {
            mesh.Compute_Energy_And_Force();
        } else if (flipsChangedMesh) {
            // Falls back to the whole-mesh pass when the incremental one is
            // not available (parameter off, device backend, local lipid flow).
            mesh.Compute_Energy_And_Force_After_Flips();
        }

        // The proteins: relax down the force the evaluation just put on them,
        // then, if one is due, add a monomer. Both leave the bond forces on
        // the vertices current, so the next Brownian step pulls from where
        // the proteins now are; the lattice energy in the totals is that of
        // the evaluation above.
        if (mesh.param.proteinAssemblyEnabled) {
            assembly.relax(model.iteration + 1);
            if (assembly.addition_due(model.iteration + 1)) {
                assembly.attempt_addition(model.iteration + 1);
            }
        }

        // A run that has gone non-finite has nothing left to say, and it says
        // it for as long as it is given: the 3000-step fluid run that found
        // this wrote NaN into every row after step 1535 and took four minutes
        // doing it. Stop at the first one, keeping what was collected. Nor
        // does a blow-up always reach NaN: diag_fixedbox_dt0.005 stayed finite
        // at E ~ 1e206 for 80k steps, so the guard also stops a run whose
        // coordinates or energy have left any range a healthy run visits.
        const std::string divergence = divergenceGuard.check(mesh);
        if (!divergence.empty()) {
            std::cerr << "[run_dynamics_flat] " << divergence << " at iteration " << model.iteration
                      << "; the run has diverged and is stopping. Everything up to here has "
                         "been written. A membrane that blows up this way is usually held "
                         "together too weakly for the moves it is being asked to make -- check "
                         "edgeSpringConstant against the startup barrier report."
                      << std::endl;
            diverged = true;
            model.iteration++;
            break;
        }

        cout<<"=========ITERATION:" << model.iteration << "==========================" << endl;

        // The checkpoint: on its interval, and when the run has been told
        // to stop (SIGTERM, as `timeout -s TERM` and the queue send it). It
        // is the state the next iteration starts from, so the run that
        // restarts from it takes that iteration as this one would have.
        if (checkpointing) {
            const long long nextIteration = static_cast<long long>(model.iteration) + 1;
            // A request that arrives during the last step stops nothing:
            // the run is complete and ends as one.
            const bool stopNow = slimed::dynamics_stop_requested() && nextIteration < mesh.param.maxIterations;
            if (stopNow || nextIteration % mesh.param.checkpointOutputInterval == 0) {
                write_checkpoint(nextIteration);
            }
            if (stopNow) {
                std::cout << "[run_dynamics_flat] Stop requested (signal): stopped after iteration "
                          << model.iteration << " of " << mesh.param.maxIterations
                          << ". The run is not finished; continue it with restartInputFile = "
                          << mesh.param.checkpointOutputFile << "." << std::endl;
                stoppedBySignal = true;
                model.iteration++;
                break;
            }
        }

    }

    // A run that reached its last step leaves a checkpoint of it, so that it
    // can be extended by raising maxIterations.
    if (checkpointing && !stoppedBySignal && !diverged && lastCheckpointIteration != model.iteration) {
        write_checkpoint(model.iteration);
    }

    if (mesh.param.edgeFlipEnabled) {
        write_edge_flip_log_csv(edgeFlipLog, edgeFlipLogPath);
        edgeFlipLog.clear();
        std::cout << "[run_dynamics_flat] Edge flips: " << edgeFlipTotals.accepted
                  << " accepted of " << edgeFlipTotals.attempted << " admissible attempts ("
                  << edgeFlipTotals.drawn << " drawn), acceptance "
                  << edgeFlipTotals.acceptance() << ", total dE " << edgeFlipTotals.deltaEnergy
                  << " pN.nm." << std::endl;
    }

    if (mesh.param.vertexMoveEnabled) {
        std::cout << "[run_dynamics_flat] Vertex moves: " << vertexMoveTotals.accepted
                  << " accepted of " << vertexMoveTotals.attempted << " attempts, acceptance "
                  << vertexMoveTotals.acceptance() << "; " << vertexMoveTotals.wallRejected
                  << " refused by a hard wall; total dE " << vertexMoveTotals.deltaEnergy
                  << " pN.nm." << std::endl;
        if (mesh.param.edgeSpringEnabled) {
            const WallViolations broken = mesh.count_wall_violations();
            std::cout << "[run_dynamics_flat] Walls at the end of the run: " << broken.tether
                      << " tether, " << broken.altitude << " altitude, " << broken.crease
                      << " crease outside ("
                      << (mesh.walls_are_hard() ? "hard walls: all three must be zero"
                                                : "soft walls: these are leaned on, not broken")
                      << ")." << std::endl;
        }
    }

    if (mesh.lipid_flow_on()) {
        std::cout << "[run_dynamics_flat] Lipid flow: relaxed area "
                  << (mesh.lipid_flow_local() ? mesh.total_face_area0() : mesh.param.area0)
                  << " nm^2 against a membrane area of " << mesh.param.area << " nm^2; "
                  << model.lipidReservoirExchanged << " nm^2 taken from the reservoir; "
                  << model.lipidClampedUpdates << " updates hit the positivity floor." << std::endl;
    }
    if (mesh.param.elasticBoxEnabled) {
        const double meanTension =
            (model.boxSteps > 0) ? model.boxTensionRunningSum / model.boxSteps : 0.0;
        std::cout << "[run_dynamics_flat] Elastic box: strain (" << mesh.boxScale[0] << ", "
                  << mesh.boxScale[1] << "), box " << mesh.boxLength[0] << " x "
                  << mesh.boxLength[1] << " nm, projected area " << mesh.box_projected_area()
                  << " nm^2 against a membrane area of " << mesh.param.area
                  << " nm^2; mean tension over " << model.boxSteps << " box steps "
                  << meanTension << " pN/nm (target " << mesh.param.elasticBoxTension
                  << "); " << model.boxClippedSteps
                  << " steps clipped at elasticBoxMaxStrainPerStep." << std::endl;
    }

    if (mesh.param.proteinAssemblyEnabled) {
        std::cout << "[run_dynamics_flat] Protein assembly: " << assembly.active_count() << " of "
                  << assembly.monomer_count() << " monomers assembled (" << assembly.accepted
                  << " accepted of " << assembly.attempts << " trials, " << assembly.rejected
                  << " refused)"
                  << (assembly.complete() ? "; the lattice is complete." : "; the lattice is not complete.")
                  << std::endl;
        if (mesh.param.proteinAssemblyImplicitMaxStep > 0.0 && assembly.implicitSteps > 0) {
            std::cout << "[run_dynamics_flat] Implicit lattice step: " << assembly.cappedSteps << " of "
                      << assembly.implicitSteps << " steps stopped at proteinAssemblyImplicitMaxStep = "
                      << mesh.param.proteinAssemblyImplicitMaxStep << " nm." << std::endl;
        }
        if (assembly.implicitSteps > 0) {
            std::cout << "[run_dynamics_flat] Implicit lattice solve: preconditioner "
                      << mesh.param.proteinAssemblyImplicitPreconditioner << ", built " << assembly.factorBuilds
                      << " times, " << assembly.negativeCurvatureStops << " solves stopped on negative curvature; "
                      << assembly.solverCeilingHits << " solves stopped at "
                      << "proteinAssemblyImplicitMaxIterations = " << mesh.param.proteinAssemblyImplicitMaxIterations
                      << " without converging." << std::endl;
        }
    }

    // Output Energy and meanforce: the rows not yet in EnergyForce.csv.
    flush_energies(model.iteration);
    if (writesCsv) {
        energyForceLog.close();
    }

    // write final vertices csv. Not for a run stopped by a signal: it is not
    // at its last step, and before it could checkpoint such a run was killed
    // and wrote none.
    if (!stoppedBySignal) {
    mesh.write_vertices_csv(param_filename + "vertex_final.csv");
    mesh.write_vertices_csv_with_type(param_filename + "vertex_type_final.csv");
    }

    //currently running python3 code to convert to xyz file
    /*if (mesh.param.xyzOutput) {
        //@TODO add functionality
    }*/
}
