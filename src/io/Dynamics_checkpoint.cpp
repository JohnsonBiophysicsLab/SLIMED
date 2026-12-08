/**
 * @file Dynamics_checkpoint.cpp
 * @brief Checkpoint and restart of the dynamics driver. See
 * include/io/Dynamics_checkpoint.hpp.
 */
#include "io/Dynamics_checkpoint.hpp"

#include <csignal>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include <sys/stat.h>
#include <unistd.h>

#include "dynamics/Protein_assembly.hpp"
#include "io/Binary_stream.hpp"

namespace
{

/// First line of the file. The number is the layout's version: raise it
/// when a section changes, so an old file is refused instead of misread.
const char *const kMagic = "SLIMED_DYNAMICS_CHECKPOINT_V1\n";

std::uint64_t fnv1a(const char *data, std::size_t size)
{
    std::uint64_t hash = 0xCBF29CE484222325ULL;
    for (std::size_t i = 0; i < size; i++)
    {
        hash ^= static_cast<unsigned char>(data[i]);
        hash *= 0x100000001B3ULL;
    }
    return hash;
}

void write_energy(slimed::BinaryWriter &out, const Energy &energy)
{
    out.f64(energy.energyCurvature);
    out.f64(energy.energyArea);
    out.f64(energy.energyVolume);
    out.f64(energy.energyThickness);
    out.f64(energy.energyTilt);
    out.f64(energy.energyRegularization);
    out.f64(energy.energyHarmonicBond);
    out.f64(energy.energyGagScaffolding);
    out.f64(energy.energyIdealizedProteinLattice);
    out.f64(energy.energyTotal);
}

void read_energy(slimed::BinaryReader &in, Energy &energy)
{
    energy.energyCurvature = in.f64();
    energy.energyArea = in.f64();
    energy.energyVolume = in.f64();
    energy.energyThickness = in.f64();
    energy.energyTilt = in.f64();
    energy.energyRegularization = in.f64();
    energy.energyHarmonicBond = in.f64();
    energy.energyGagScaffolding = in.f64();
    energy.energyIdealizedProteinLattice = in.f64();
    energy.energyTotal = in.f64();
}

void write_force(slimed::BinaryWriter &out, const Force &force)
{
    out.matrix(force.forceCurvature);
    out.matrix(force.forceArea);
    out.matrix(force.forceVolume);
    out.matrix(force.forceThickness);
    out.matrix(force.forceTilt);
    out.matrix(force.forceRegularization);
    out.matrix(force.forceHarmonicBond);
    out.matrix(force.forceTotal);
}

void read_force(slimed::BinaryReader &in, Force &force)
{
    in.matrix(force.forceCurvature);
    in.matrix(force.forceArea);
    in.matrix(force.forceVolume);
    in.matrix(force.forceThickness);
    in.matrix(force.forceTilt);
    in.matrix(force.forceRegularization);
    in.matrix(force.forceHarmonicBond);
    in.matrix(force.forceTotal);
}

void write_matrices(slimed::BinaryWriter &out, const std::vector<Matrix> &values)
{
    out.i64(static_cast<long long>(values.size()));
    for (const Matrix &value : values)
    {
        out.matrix(value);
    }
}

void read_matrices(slimed::BinaryReader &in, std::vector<Matrix> &values, long long expected,
                   const std::string &what)
{
    const long long count = in.i64();
    if (expected >= 0 && count != expected)
    {
        throw std::runtime_error("the checkpoint holds " + std::to_string(count) + " " + what +
                                 "; this run has " + std::to_string(expected));
    }
    if (count < 0)
    {
        throw std::runtime_error("the checkpoint holds a negative number of " + what);
    }
    if (values.size() != static_cast<std::size_t>(count))
    {
        values.assign(static_cast<std::size_t>(count), Matrix());
    }
    for (Matrix &value : values)
    {
        in.matrix(value);
    }
}

template <std::size_t N>
void write_array(slimed::BinaryWriter &out, const std::array<double, N> &values)
{
    for (const double value : values)
    {
        out.f64(value);
    }
}

template <std::size_t N>
void read_array(slimed::BinaryReader &in, std::array<double, N> &values)
{
    for (double &value : values)
    {
        value = in.f64();
    }
}

/// The state of a std random engine, in the text form the standard defines.
template <class Engine>
std::string engine_state(const Engine &engine)
{
    std::ostringstream state;
    state << engine;
    return state.str();
}

} // namespace

namespace slimed
{

// ---------------------------------------------------------------------------
// Writing
// ---------------------------------------------------------------------------

bool write_dynamics_checkpoint(const std::string &path, const DynamicModel &model,
                               const ProteinAssembly *assembly, const DynamicsDriverState &driver)
{
    if (path.empty())
    {
        return false;
    }
    const DynamicMesh &mesh = model.mesh;
    const Param &param = mesh.param;

    BinaryWriter out;

    // What the file belongs to. Checked on load before anything is applied.
    out.tag("sizes");
    out.i64(static_cast<long long>(mesh.vertices.size()));
    out.i64(static_cast<long long>(mesh.faces.size()));
    out.i64(static_cast<long long>(param.scaffoldingPoints.size()));
    out.i64(static_cast<long long>(mesh.gagSubunits.size()));
    out.i64(static_cast<long long>(sizeof(ScaffoldSurfaceBinding)));
    out.i64(static_cast<long long>(sizeof(MeshEdge)));
    out.flag(assembly != nullptr);

    out.tag("run");
    out.i64(driver.nextIteration);
    out.f64(param.timeStep);
    out.i64(static_cast<long long>(param.randomSeed));

    // The control net and what the last force evaluation left on it. The
    // next step is driven by these forces as they stand: the bond slot is
    // that of the lattice after its relaxation, the others those of the
    // evaluation before it, and evaluating again would not give that mix.
    out.tag("vertices");
    for (const Vertex &vertex : mesh.vertices)
    {
        out.matrix(vertex.coord);
        out.matrix(vertex.coordPrev);
        out.matrix(vertex.coordRef);
        out.matrix(vertex.normVector);
        write_force(out, vertex.force);
        write_force(out, vertex.forcePrev);
        // In the order they are held: the surface solver sums them in it.
        out.vec(vertex.adjacentVertices);
        out.vec(vertex.adjacentFaces);
        // An image's offset stretches with the elastic box.
        write_array(out, vertex.mirrorOffset);
    }

    out.tag("faces");
    for (const Face &face : mesh.faces)
    {
        out.vec(face.adjacentVertices);
        out.vec(face.oneRingVertices);
        out.i32(static_cast<int>(face.patchKind));
        out.i32(face.patchValence[0]);
        out.i32(face.patchValence[1]);
        out.i32(face.patchValence[2]);
        out.vec(face.adjacentFaces);
        out.f64(face.spontCurvature);
        out.f64(face.meanCurvature);
        out.matrix(face.normVector);
        out.f64(face.elementArea);
        out.f64(face.elementVolume);
        write_energy(out, face.energy);
        write_energy(out, face.energyPrev);
    }

    // The edge table as it stands. An accepted flip rewrites its record in
    // place; a table rebuilt from the faces numbers the edges differently,
    // and the flip sweep draws them by number.
    out.tag("edges");
    out.vec(mesh.edges);
    out.i64(mesh.topologyVersion);

    out.tag("totals");
    out.f64(param.area);
    out.f64(param.vol);
    out.f64(param.area0);
    out.f64(param.vol0);
    write_energy(out, param.energy);
    write_energy(out, param.energyPrev);
    write_array(out, mesh.virialCurvature);
    write_array(out, mesh.virialArea);
    write_array(out, mesh.virialRegularization);

    // The scaffolding points: positions, frames, activity, the reactions
    // of the last bond evaluation, and where on the membrane each is bound.
    out.tag("scaffolding");
    write_matrices(out, param.scaffoldingPoints);
    out.vec(param.scaffoldingPoints_correspondingVertexIndex);
    out.vec(mesh.scaffoldingPointActive);
    out.matrix(mesh.forceTotalOnScaffolding);
    out.matrix(mesh.scaffoldingMovementVector);
    write_matrices(out, mesh.forceOnScaffoldingPoints);
    out.i64(static_cast<long long>(mesh.gagSubunits.size()));
    for (const Mesh::GagSubunit &subunit : mesh.gagSubunits)
    {
        out.matrix(subunit.rotation);
    }
    out.vec(mesh.scaffoldingSurfaceBindings);
    out.i32(mesh.scaffoldingSheetOrientation);
    {
        // The remembered lattice energy, when it is that of the lattice as
        // it stands. With proteinAssemblyLatticeEnergy = kernel the number
        // came from the assembly's kernel, and the Mesh's own routine
        // differs from it in the last digits; the next force evaluation
        // logs whichever one is remembered.
        std::vector<double> key;
        const Mesh::LatticeEnergyMemo &memo = mesh.latticeEnergyMemo;
        const bool current = memo.known && mesh.gag_scaffolding_energy_key(key) &&
                             key.size() == memo.key.size() &&
                             std::memcmp(key.data(), memo.key.data(), key.size() * sizeof(double)) == 0;
        out.flag(current);
        out.f64(memo.energy);
    }

    out.tag("dynamic-mesh");
    out.matrix(mesh.matMesh);
    out.matrix(mesh.matSurface);
    write_array(out, mesh.boxLength);
    write_array(out, mesh.boxScale);
    out.f64(mesh.boxWidth);
    // The sparse limit-surface solver as it stands (SurfaceSolver::save_state()
    // says why it is not rebuilt). Empty under surfaceSolver = dense.
    out.flag(!mesh.surfaceSolver.empty());
    if (!mesh.surfaceSolver.empty())
    {
        mesh.surfaceSolver.save_state(out);
    }

    out.tag("model");
    out.f64(model.boxMobility);
    write_array(out, model.boxVirial);
    write_array(out, model.boxTension);
    out.f64(model.boxTensionMean);
    write_array(out, model.boxTensionByTerm);
    out.i32(model.boxInPlaneVertexCount);
    out.f64(model.boxTensionVertexGas);
    out.f64(model.boxTensionRunningSum);
    out.i64(model.boxSteps);
    out.i64(model.boxClippedSteps);
    out.str(engine_state(model.gen));

    out.tag("driver");
    out.i32(driver.edgeFlipTotals.drawn);
    out.i32(driver.edgeFlipTotals.attempted);
    out.i32(driver.edgeFlipTotals.accepted);
    out.f64(driver.edgeFlipTotals.deltaEnergy);
    out.i64(driver.lastFaceFrameTopologyVersion);
    out.i64(static_cast<long long>(driver.outputLengths.size()));
    for (const std::pair<std::string, long long> &output : driver.outputLengths)
    {
        out.str(output.first);
        out.i64(output.second);
    }

    if (assembly != nullptr)
    {
        assembly->save_state(out);
    }
    out.tag("end");

    // The file: the magic line, the payload's length, the payload, its
    // checksum. Written beside the target and renamed over it.
    const std::string &payload = out.bytes();
    const std::uint64_t length = static_cast<std::uint64_t>(payload.size());
    const std::uint64_t checksum = fnv1a(payload.data(), payload.size());
    const std::string temporary = path + ".tmp";
    std::FILE *file = std::fopen(temporary.c_str(), "wb");
    if (file == NULL)
    {
        std::cerr << "[write_dynamics_checkpoint] Could not open " << temporary << " for writing." << std::endl;
        return false;
    }
    bool ok = std::fwrite(kMagic, 1, std::strlen(kMagic), file) == std::strlen(kMagic);
    ok = ok && std::fwrite(&length, sizeof(length), 1, file) == 1;
    ok = ok && (payload.empty() || std::fwrite(payload.data(), 1, payload.size(), file) == payload.size());
    ok = ok && std::fwrite(&checksum, sizeof(checksum), 1, file) == 1;
    ok = ok && std::fflush(file) == 0;
    // On disk before the rename, so that the name never points at a file
    // whose contents are still in a cache a crash would lose.
    ok = ok && ::fsync(fileno(file)) == 0;
    ok = (std::fclose(file) == 0) && ok;
    if (!ok)
    {
        std::cerr << "[write_dynamics_checkpoint] Failed while writing " << temporary << "." << std::endl;
        std::remove(temporary.c_str());
        return false;
    }
    if (std::rename(temporary.c_str(), path.c_str()) != 0)
    {
        std::cerr << "[write_dynamics_checkpoint] Could not replace " << path << "." << std::endl;
        return false;
    }
    return true;
}

// ---------------------------------------------------------------------------
// Loading
// ---------------------------------------------------------------------------

void load_dynamics_checkpoint(const std::string &path, DynamicModel &model, ProteinAssembly *assembly,
                              DynamicsDriverState &driver)
{
    const std::string where = "[load_dynamics_checkpoint] " + path + ": ";
    std::string contents;
    {
        std::ifstream file(path, std::ios::binary);
        if (!file.is_open())
        {
            throw std::runtime_error(where + "could not be opened.");
        }
        std::ostringstream buffer;
        buffer << file.rdbuf();
        contents = buffer.str();
    }
    const std::size_t magicLength = std::strlen(kMagic);
    if (contents.size() < magicLength + 2 * sizeof(std::uint64_t) ||
        contents.compare(0, magicLength, kMagic) != 0)
    {
        if (contents.compare(0, 14, "SLIMED_RESTART") == 0)
        {
            throw std::runtime_error(where + "this is a checkpoint of the energy minimization; the dynamics "
                                             "writes its own (see docs/protein_assembly.md).");
        }
        throw std::runtime_error(where + "not a dynamics checkpoint of this version of the code.");
    }
    std::uint64_t length = 0;
    std::memcpy(&length, contents.data() + magicLength, sizeof(length));
    const std::size_t payloadStart = magicLength + sizeof(length);
    if (contents.size() != payloadStart + length + sizeof(std::uint64_t))
    {
        throw std::runtime_error(where + "the file is not the length it says it is; it is incomplete.");
    }
    std::uint64_t checksum = 0;
    std::memcpy(&checksum, contents.data() + payloadStart + length, sizeof(checksum));
    if (checksum != fnv1a(contents.data() + payloadStart, static_cast<std::size_t>(length)))
    {
        throw std::runtime_error(where + "the checksum does not match; the file is damaged.");
    }

    DynamicMesh &mesh = model.mesh;
    Param &param = mesh.param;
    BinaryReader in(contents.data() + payloadStart, static_cast<std::size_t>(length));
    try
    {
        in.tag("sizes");
        const long long nVertices = in.i64();
        const long long nFaces = in.i64();
        const long long nPoints = in.i64();
        const long long nSubunits = in.i64();
        const long long bindingSize = in.i64();
        const long long edgeSize = in.i64();
        const bool hasAssembly = in.flag();
        if (nVertices != static_cast<long long>(mesh.vertices.size()) ||
            nFaces != static_cast<long long>(mesh.faces.size()))
        {
            throw std::runtime_error("it is of a mesh of " + std::to_string(nVertices) + " vertices and " +
                                     std::to_string(nFaces) + " faces; this run's has " +
                                     std::to_string(mesh.vertices.size()) + " and " +
                                     std::to_string(mesh.faces.size()));
        }
        if (nPoints != static_cast<long long>(param.scaffoldingPoints.size()) ||
            nSubunits != static_cast<long long>(mesh.gagSubunits.size()))
        {
            throw std::runtime_error("it is of a lattice of " + std::to_string(nPoints) + " points; this run's has " +
                                     std::to_string(param.scaffoldingPoints.size()));
        }
        if (bindingSize != static_cast<long long>(sizeof(ScaffoldSurfaceBinding)) ||
            edgeSize != static_cast<long long>(sizeof(MeshEdge)))
        {
            throw std::runtime_error("it was written by a build whose records are laid out differently");
        }
        if (hasAssembly != (assembly != nullptr))
        {
            throw std::runtime_error(hasAssembly ? "it holds a protein assembly and this run has none"
                                                 : "it holds no protein assembly and this run has one");
        }

        in.tag("run");
        driver.nextIteration = in.i64();
        const double timeStep = in.f64();
        const long long randomSeed = in.i64();
        if (timeStep != param.timeStep || randomSeed != static_cast<long long>(param.randomSeed))
        {
            // Allowed: a run may be continued with another step or seed. It
            // is then a new trajectory from the checkpoint's state.
            std::cout << "[load_dynamics_checkpoint] NOTE: the checkpoint was written with timeStep = " << timeStep
                      << " and randomSeed = " << randomSeed << "; this run has " << param.timeStep << " and "
                      << param.randomSeed << ". It continues from the checkpoint's state but not along the "
                                             "trajectory the interrupted run would have taken."
                      << std::endl;
        }

        in.tag("vertices");
        for (Vertex &vertex : mesh.vertices)
        {
            in.matrix(vertex.coord);
            in.matrix(vertex.coordPrev);
            in.matrix(vertex.coordRef);
            in.matrix(vertex.normVector);
            read_force(in, vertex.force);
            read_force(in, vertex.forcePrev);
            in.vec(vertex.adjacentVertices);
            in.vec(vertex.adjacentFaces);
            read_array(in, vertex.mirrorOffset);
        }

        in.tag("faces");
        for (Face &face : mesh.faces)
        {
            in.vec(face.adjacentVertices);
            in.vec(face.oneRingVertices);
            face.patchKind = static_cast<PatchKind>(in.i32());
            face.patchValence[0] = in.i32();
            face.patchValence[1] = in.i32();
            face.patchValence[2] = in.i32();
            in.vec(face.adjacentFaces);
            face.spontCurvature = in.f64();
            face.meanCurvature = in.f64();
            in.matrix(face.normVector);
            face.elementArea = in.f64();
            face.elementVolume = in.f64();
            read_energy(in, face.energy);
            read_energy(in, face.energyPrev);
            // An index into a table this process fills in its own order.
            face.patchEntry = -1;
        }

        in.tag("edges");
        in.vec(mesh.edges);
        mesh.topologyVersion = in.i64();
        mesh.edgeIndex.clear();
        mesh.edgeIndex.reserve(mesh.edges.size() * 2);
        for (const MeshEdge &edge : mesh.edges)
        {
            mesh.edgeIndex.emplace(undirected_edge_key(edge.v[0], edge.v[1]), edge.index);
        }

        in.tag("totals");
        param.area = in.f64();
        param.vol = in.f64();
        param.area0 = in.f64();
        param.vol0 = in.f64();
        read_energy(in, param.energy);
        read_energy(in, param.energyPrev);
        read_array(in, mesh.virialCurvature);
        read_array(in, mesh.virialArea);
        read_array(in, mesh.virialRegularization);

        in.tag("scaffolding");
        read_matrices(in, param.scaffoldingPoints, nPoints, "scaffolding points");
        in.vec(param.scaffoldingPoints_correspondingVertexIndex);
        in.vec(mesh.scaffoldingPointActive);
        in.matrix(mesh.forceTotalOnScaffolding);
        in.matrix(mesh.scaffoldingMovementVector);
        read_matrices(in, mesh.forceOnScaffoldingPoints, -1, "scaffolding forces");
        if (in.i64() != nSubunits)
        {
            throw std::runtime_error("its lattice frames do not match its lattice");
        }
        for (Mesh::GagSubunit &subunit : mesh.gagSubunits)
        {
            in.matrix(subunit.rotation);
        }
        in.vec(mesh.scaffoldingSurfaceBindings);
        mesh.scaffoldingSheetOrientation = in.i32();
        const bool latticeEnergyKnown = in.flag();
        const double latticeEnergy = in.f64();

        in.tag("dynamic-mesh");
        in.matrix(mesh.matMesh);
        in.matrix(mesh.matSurface);
        read_array(in, mesh.boxLength);
        read_array(in, mesh.boxScale);
        mesh.boxWidth = in.f64();
        if (in.flag())
        {
            mesh.surfaceSolver.load_state(in, static_cast<int>(mesh.vertices.size()));
        }
        else
        {
            mesh.surfaceSolver.topologyVersion = -1;
        }

        in.tag("model");
        model.boxMobility = in.f64();
        read_array(in, model.boxVirial);
        read_array(in, model.boxTension);
        model.boxTensionMean = in.f64();
        read_array(in, model.boxTensionByTerm);
        model.boxInPlaneVertexCount = in.i32();
        model.boxTensionVertexGas = in.f64();
        model.boxTensionRunningSum = in.f64();
        model.boxSteps = in.i64();
        model.boxClippedSteps = in.i64();
        {
            std::istringstream state(in.str());
            state >> model.gen;
            if (!state)
            {
                throw std::runtime_error("the model's random stream could not be read");
            }
        }

        in.tag("driver");
        driver.edgeFlipTotals.drawn = in.i32();
        driver.edgeFlipTotals.attempted = in.i32();
        driver.edgeFlipTotals.accepted = in.i32();
        driver.edgeFlipTotals.deltaEnergy = in.f64();
        driver.lastFaceFrameTopologyVersion = in.i64();
        const long long nOutputs = in.i64();
        driver.outputLengths.clear();
        for (long long i = 0; i < nOutputs; i++)
        {
            const std::string output = in.str();
            const long long outputLength = in.i64();
            driver.outputLengths.emplace_back(output, outputLength);
        }

        // Everything derived from the connectivity that is not in the
        // file. The multi-extraordinary prolongations are a function of a
        // face's valence triple, so resolving them again gives the same
        // matrices under whatever index this process's table puts them.
        mesh.ensure_multi_patch_entries();
        mesh.clear_flip_touched_faces();
        mesh.deviceLayoutTopologyVersion = -1;
        if (latticeEnergyKnown)
        {
            mesh.set_gag_scaffolding_internal_energy(latticeEnergy);
        }
        else
        {
            mesh.latticeEnergyMemo.known = false;
        }
        // The logs this run appends to already have their headers.
        model.mark_logs_continued();

        if (assembly != nullptr)
        {
            assembly->load_state(in);
        }
        in.tag("end");
    }
    catch (const std::exception &error)
    {
        throw std::runtime_error(where + error.what() +
                                 ". The run cannot continue from it; nothing it had written was changed.");
    }
    model.iteration = static_cast<int>(driver.nextIteration);
}

// ---------------------------------------------------------------------------
// The outputs a restarted run appends to
// ---------------------------------------------------------------------------

long long output_file_length(const std::string &path)
{
    struct stat info;
    if (::stat(path.c_str(), &info) != 0)
    {
        return -1;
    }
    return static_cast<long long>(info.st_size);
}

std::vector<std::pair<std::string, long long>> measure_output_lengths(const std::vector<std::string> &paths)
{
    std::vector<std::pair<std::string, long long>> lengths;
    lengths.reserve(paths.size());
    for (const std::string &path : paths)
    {
        lengths.emplace_back(path, output_file_length(path));
    }
    return lengths;
}

void restore_output_lengths(const std::vector<std::pair<std::string, long long>> &outputLengths)
{
    // All of them checked before any is cut.
    for (const std::pair<std::string, long long> &output : outputLengths)
    {
        if (output.second < 0)
        {
            continue;
        }
        const long long now = output_file_length(output.first);
        if (now < output.second)
        {
            throw std::runtime_error(
                "[restore_output_lengths] " + output.first + " is " +
                (now < 0 ? std::string("missing") : std::to_string(now) + " bytes long") +
                "; it was " + std::to_string(output.second) +
                " bytes long when the checkpoint was written. A restart appends to the outputs of the run "
                "it continues: start it in that run's directory, with its outputs as the run left them.");
        }
    }
    for (const std::pair<std::string, long long> &output : outputLengths)
    {
        if (output.second < 0)
        {
            // Not there at the checkpoint: whatever is there now was
            // written after it.
            std::remove(output.first.c_str());
            continue;
        }
        if (output_file_length(output.first) != output.second &&
            ::truncate(output.first.c_str(), static_cast<off_t>(output.second)) != 0)
        {
            throw std::runtime_error("[restore_output_lengths] could not cut " + output.first + " back to " +
                                     std::to_string(output.second) + " bytes.");
        }
    }
}

// ---------------------------------------------------------------------------
// The stop request
// ---------------------------------------------------------------------------

namespace
{
volatile std::sig_atomic_t stopRequested = 0;
bool handlersInstalled = false;
void (*previousTermHandler)(int) = SIG_DFL;
#ifdef SIGUSR1
void (*previousUsr1Handler)(int) = SIG_DFL;
#endif

extern "C" void on_stop_signal(int)
{
    stopRequested = 1;
}
} // namespace

void install_dynamics_stop_handlers()
{
    stopRequested = 0;
    if (handlersInstalled)
    {
        return;
    }
    previousTermHandler = std::signal(SIGTERM, on_stop_signal);
#ifdef SIGUSR1
    previousUsr1Handler = std::signal(SIGUSR1, on_stop_signal);
#endif
    handlersInstalled = true;
}

void restore_dynamics_stop_handlers()
{
    if (handlersInstalled)
    {
        std::signal(SIGTERM, previousTermHandler);
#ifdef SIGUSR1
        std::signal(SIGUSR1, previousUsr1Handler);
#endif
        handlersInstalled = false;
    }
    stopRequested = 0;
}

bool dynamics_stop_requested()
{
    return stopRequested != 0;
}

void request_dynamics_stop()
{
    stopRequested = 1;
}

} // namespace slimed
