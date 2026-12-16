#include "test_dynamics_checkpoint.hpp"
#include "test_one_thread.hpp"

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <thread>

#include <dirent.h>
#include <ftw.h>
#include <limits.h>
#include <sys/stat.h>
#include <unistd.h>

/**
 * Checkpoint and restart of run_dynamics_flat(). What can go wrong, and the
 * test for each:
 *
 * - the file might not hold what the next step reads: a fresh set-up loaded
 *   from a checkpoint must write the same checkpoint, byte for byte, and a
 *   run stopped and restarted must write the outputs of the run that was not
 *   stopped, byte for byte -- on the periodic fluid sheet (flips, elastic
 *   box, mean-height pin, substepped walls, bonded assembly on the surface
 *   bond with the implicit lattice step and re-binding) and on the clamped
 *   one, with the stops between and on the iterations that add a subunit,
 *   re-bind and write a frame;
 * - a file that is damaged, cut short, written for another mesh or by the
 *   minimizer might be applied: each is refused, before anything is changed;
 * - a run killed after its last checkpoint has written past it: the restart
 *   must cut every output back, and refuse outputs that are shorter than the
 *   checkpoint says;
 * - the stop request must end the run with a checkpoint, and a run that does
 *   not checkpoint must leave the signal alone and write no checkpoint.
 *
 * The identity tests run at one thread: several threads sum the energy and
 * the virial in an order that changes from run to run, restart or not.
 */

namespace
{

int remove_entry(const char *path, const struct stat *, int, struct FTW *)
{
    return std::remove(path);
}

std::string current_directory()
{
    char cwd[PATH_MAX];
    if (getcwd(cwd, sizeof(cwd)) == nullptr)
    {
        throw std::runtime_error("getcwd failed");
    }
    return cwd;
}

/// A fresh temporary directory, removed with everything in it.
class TempDirectory
{
public:
    TempDirectory()
    {
        const char *tmpdir = std::getenv("TMPDIR");
        std::string base = (tmpdir != nullptr && tmpdir[0] != '\0') ? tmpdir : "/tmp";
        if (base.back() != '/')
        {
            base += '/';
        }
        const std::string pattern = base + "slimed_checkpoint_XXXXXX";
        std::vector<char> buffer(pattern.begin(), pattern.end());
        buffer.push_back('\0');
        if (mkdtemp(buffer.data()) == nullptr)
        {
            throw std::runtime_error(std::string("mkdtemp failed: ") + std::strerror(errno));
        }
        path_ = buffer.data();
    }
    ~TempDirectory() { nftw(path_.c_str(), remove_entry, 16, FTW_DEPTH | FTW_PHYS); }
    TempDirectory(const TempDirectory &) = delete;
    TempDirectory &operator=(const TempDirectory &) = delete;
    const std::string &path() const { return path_; }

private:
    std::string path_;
};

/// The working directory for the lifetime of the object.
class WorkingDirectory
{
public:
    explicit WorkingDirectory(const std::string &path) : original_(current_directory())
    {
        if (chdir(path.c_str()) != 0)
        {
            throw std::runtime_error("chdir into " + path + " failed");
        }
    }
    ~WorkingDirectory()
    {
        if (chdir(original_.c_str()) != 0)
        {
            ADD_FAILURE() << "could not restore the working directory " << original_;
        }
    }
    WorkingDirectory(const WorkingDirectory &) = delete;
    WorkingDirectory &operator=(const WorkingDirectory &) = delete;

private:
    std::string original_;
};

/// One thread while it lives, so that two runs sum in the same order.
using slimed_test::OneThread;

std::string read_bytes(const std::string &path)
{
    std::ifstream in(path, std::ios::binary);
    std::ostringstream buffer;
    buffer << in.rdbuf();
    return buffer.str();
}

void write_bytes(const std::string &path, const std::string &bytes)
{
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

bool file_exists(const std::string &path)
{
    struct stat info;
    return stat(path.c_str(), &info) == 0;
}

int count_lines(const std::string &path)
{
    std::ifstream in(path);
    int n = 0;
    std::string line;
    while (std::getline(in, line))
    {
        n++;
    }
    return n;
}

/// The regular files of a directory, sorted.
std::vector<std::string> files_in(const std::string &directory)
{
    std::vector<std::string> names;
    DIR *dir = opendir(directory.c_str());
    if (dir == nullptr)
    {
        return names;
    }
    while (const dirent *entry = readdir(dir))
    {
        const std::string name = entry->d_name;
        struct stat info;
        if (stat((directory + "/" + name).c_str(), &info) == 0 && S_ISREG(info.st_mode))
        {
            names.push_back(name);
        }
    }
    closedir(dir);
    std::sort(names.begin(), names.end());
    return names;
}

bool is_checkpoint_or_input(const std::string &name)
{
    return name == "input.params" || name.find(".ckpt") != std::string::npos;
}

/// Every output of the reference run is in the other directory with the
/// same bytes, and the other directory has no output the reference lacks.
void expect_same_outputs(const std::string &reference, const std::string &other)
{
    std::vector<std::string> expected;
    for (const std::string &name : files_in(reference))
    {
        if (!is_checkpoint_or_input(name))
        {
            expected.push_back(name);
        }
    }
    std::vector<std::string> found;
    for (const std::string &name : files_in(other))
    {
        if (!is_checkpoint_or_input(name))
        {
            found.push_back(name);
        }
    }
    ASSERT_FALSE(expected.empty());
    EXPECT_EQ(expected, found);
    for (const std::string &name : expected)
    {
        const std::string a = read_bytes(reference + "/" + name);
        const std::string b = read_bytes(other + "/" + name);
        if (a == b)
        {
            continue;
        }
        std::size_t at = 0;
        while (at < a.size() && at < b.size() && a[at] == b[at])
        {
            at++;
        }
        const long line = 1 + std::count(a.begin(), a.begin() + static_cast<std::ptrdiff_t>(at), '\n');
        ADD_FAILURE() << name << " differs: " << a.size() << " and " << b.size()
                      << " bytes, first at byte " << at << " (line " << line << ")";
    }
}

using Lines = std::vector<std::string>;

Lines with(Lines base, const Lines &extra)
{
    base.insert(base.end(), extra.begin(), extra.end());
    return base;
}

void write_params(const Lines &lines)
{
    std::ofstream out("input.params");
    for (const std::string &line : lines)
    {
        out << line << '\n';
    }
}

/// What the two sheets share: the membrane, the thermal step, the frames
/// and a bonded 25-subunit cap that grows by one subunit every third step.
Lines assembly_run(const std::string &repo)
{
    return {"VERBOSE_MODE = false",
            "surfaceSolver = iterative",
            "lFace = 5.0",
            "isFlat = true",
            "kcMembraneBending = 83.4",
            "usMembraneStretching = 250.0",
            "uvVolumeConstraint = 0.0",
            "isGlobalConstraint = true",
            "setRelaxAreaToDefault = true",
            "KBT = 4.17",
            "timeStep = 0.004",
            "diffConst = 1.0",
            "fdtConsistentSurfaceUpdate = true",
            "meshpointOutput = true",
            "meshpointOutputInterval = 7",
            "usingRpi = false",
            "randomSeed = 20261207",
            "scaffoldingFileName = " + repo + "/data/sample_csv/GagR50S_25.csv",
            "scaffoldingBindingSite = surface",
            "scaffoldingBondSigned = true",
            "scaffoldingBondSignedBy = normal",
            "proteinAssemblyEnabled = true",
            "proteinAssemblyMode = bonded",
            "proteinAssemblyFirstMonomer = 12",
            "proteinAssemblyAddInterval = 3",
            "proteinAssemblySelection = nearest",
            "proteinAssemblyRebindInterval = 5",
            "proteinAssemblyLatticeIntegrator = implicit",
            "proteinAssemblyImplicitPreconditioner = factor",
            "proteinAssemblyLatticeEnergy = kernel",
            "gagKsigma = 100",
            "gagKtheta = 100",
            "gagKphi = 100",
            "gagKomega = 100"};
}

/// The production layout in small: a periodic tile on the elastic box with
/// the mean height pinned, a fluid mesh with substepped walls.
Lines periodic_fluid_run(const std::string &repo)
{
    return with(assembly_run(repo),
                {"boundaryType = Mixed",
                 "boundaryTypeX = Periodic",
                 "boundaryTypeY = Periodic",
                 "meanHeightPinned = true",
                 "sideX = 80.0",
                 "sideY = 77.94228634",
                 "inPlaneDynamicsEnabled = true",
                 "edgeSpringEnabled = true",
                 "edgeTetherShape = flat",
                 "edgeTetherMinRatio = 0.7",
                 "edgeTetherMaxRatio = 1.75",
                 "edgeSpringConstant = 83.4",
                 "triangleShapeEnabled = true",
                 "triangleShapeMinAltitudeRatio = 0.4",
                 "triangleShapeConstant = 83.4",
                 "creaseWallEnabled = true",
                 "creaseWallAngle = 60.0",
                 "creaseWallConstant = 500.0",
                 "edgeFlipEnabled = true",
                 "edgeFlipAttemptRate = 20.0",
                 "edgeFlipInterval = 1",
                 "edgeFlipMinValence = 4",
                 "edgeFlipMaxValence = 8",
                 "meshForceSubsteps = 3",
                 "meshForceSubstepNoise = split",
                 "elasticBoxEnabled = true",
                 "elasticBoxTension = 0",
                 "elasticBoxThermal = true",
                 "elasticBoxCoupling = isotropic",
                 "elasticBoxVertexGasTerm = true"});
}

/// The clamped sheet: no flips, no box.
Lines clamped_run(const std::string &repo)
{
    return with(assembly_run(repo),
                {"boundaryType = Mixed",
                 "boundaryTypeX = Fixed",
                 "boundaryTypeY = Fixed",
                 "fixedBoundaryRings = 2",
                 "sideX = 60.0",
                 "sideY = 60.0"});
}

const Lines kCheckpointKeys = {"checkpointOutputFile = run.ckpt", "checkpointOutputInterval = 1000000"};

/// The run in one piece, without any checkpoint key.
void run_whole(const std::string &directory, const Lines &run, int iterations)
{
    WorkingDirectory in(directory);
    write_params(with(run, {"maxIterations = " + std::to_string(iterations)}));
    run_dynamics_flat("input");
}

/// The run in pieces: each stop is the end of a run of that many
/// iterations, which leaves its checkpoint, and the next piece restarts
/// from it.
void run_in_pieces(const std::string &directory, const Lines &run, const std::vector<int> &stops)
{
    WorkingDirectory in(directory);
    for (std::size_t piece = 0; piece < stops.size(); piece++)
    {
        Lines lines = with(with(run, kCheckpointKeys), {"maxIterations = " + std::to_string(stops[piece])});
        if (piece > 0)
        {
            lines.push_back("restartInputFile = run.ckpt");
        }
        write_params(lines);
        run_dynamics_flat("input");
    }
}

/// A mesh, an assembly and a model set up from a parameter file the way the
/// driver sets them up before its first step.
struct Built
{
    Param param;
    std::unique_ptr<DynamicMesh> mesh;
    std::unique_ptr<ProteinAssembly> assembly;
    Record record{16};
    std::unique_ptr<DynamicModel> model;

    explicit Built(const Lines &lines)
    {
        TempDirectory scratch;
        {
            WorkingDirectory in(scratch.path());
            write_params(lines);
            import_param_file(param, "input.params");
        }
        mesh.reset(new DynamicMesh(param));
        setup_mesh_from_parameters(*mesh);
        for (Vertex &vertex : mesh->vertices)
        {
            vertex.coord.set(2, 0, 10.0);
        }
        assembly.reset(new ProteinAssembly(*mesh));
        assembly->setup();
        mesh->sync_periodic_images();
        mesh->calculate_element_area_volume();
        mesh->sum_membrane_area_and_volume(mesh->param.area0, mesh->param.vol0);
        mesh->update_previous_coord_for_vertex();
        mesh->update_reference_coord_from_previous_coord();
        mesh->Compute_Energy_And_Force();
        mesh->update_previous_coord_for_vertex();
        mesh->update_previous_force_for_vertex();
        record.add(mesh->param.area, mesh->param.energy, mesh->calculate_mean_force());
        model.reset(new DynamicModel(*mesh, record));
    }
};

/// Take the set-up somewhere a checkpoint has something to carry: subunits
/// added, edges flipped, the box and its counters off their starting values.
void advance(Built &built)
{
    int added = 0;
    for (int iteration = 1; iteration < 40 && added < 6; iteration++)
    {
        if (built.assembly->addition_due(iteration) && built.assembly->attempt_addition(iteration))
        {
            added++;
        }
    }
    ASSERT_EQ(added, 6);
    // The surface solver is built at the first step; the flip trials after
    // it reorder the neighbour lists it was built from.
    built.mesh->apply_mesh_to_surface();
    int accepted = 0;
    for (long long iteration = 0; iteration < 200 && accepted < 3; iteration++)
    {
        accepted += built.mesh->edge_flip_sweep(iteration).accepted;
    }
    ASSERT_GE(accepted, 3) << "no flip to carry";
    built.mesh->update_vertices_mat_with_vector();
    built.mesh->Compute_Energy_And_Force();
    built.model->boxTension = {{0.25, -0.5, 0.0}};
    built.model->boxTensionRunningSum = 3.5;
    built.model->boxSteps = 11;
    built.model->iteration = 17;
}

slimed::DynamicsDriverState driver_state()
{
    slimed::DynamicsDriverState state;
    state.nextIteration = 17;
    state.edgeFlipTotals.drawn = 9;
    state.edgeFlipTotals.attempted = 7;
    state.edgeFlipTotals.accepted = 3;
    state.edgeFlipTotals.deltaEnergy = -1.5;
    state.lastFaceFrameTopologyVersion = 2;
    state.outputLengths = {{"EnergyForce.csv", 120}, {"inputbox.csv", -1}};
    return state;
}

} // namespace

// ---------------------------------------------------------------------------
// The byte stream
// ---------------------------------------------------------------------------

TEST(DynamicsCheckpoint, TheByteStreamReturnsWhatItWasGiven)
{
    slimed::BinaryWriter out;
    out.tag("first");
    out.i32(-7);
    out.i64(1LL << 40);
    out.f64(0.1);
    out.flag(true);
    out.str("membrane");
    out.vec(std::vector<int>{3, 1, 4, 1, 5});
    out.vec(std::vector<double>{});
    Matrix m(2, 3, true);
    m.set(1, 2, -0.3);
    out.matrix(m);
    out.matrix(Matrix());
    out.tag("last");

    slimed::BinaryReader in(out.bytes().data(), out.bytes().size());
    in.tag("first");
    EXPECT_EQ(in.i32(), -7);
    EXPECT_EQ(in.i64(), 1LL << 40);
    EXPECT_EQ(in.f64(), 0.1);
    EXPECT_TRUE(in.flag());
    EXPECT_EQ(in.str(), "membrane");
    std::vector<int> ints;
    in.vec(ints);
    EXPECT_EQ(ints, (std::vector<int>{3, 1, 4, 1, 5}));
    std::vector<double> none{1.0};
    in.vec(none);
    EXPECT_TRUE(none.empty());
    Matrix back;
    in.matrix(back);
    ASSERT_NE(back.mat, nullptr);
    EXPECT_EQ(back(1, 2), -0.3);
    EXPECT_EQ(back(0, 0), 0.0);
    Matrix unallocated(1, 1, true);
    in.matrix(unallocated);
    EXPECT_EQ(unallocated.mat, nullptr);
    in.tag("last");
    EXPECT_EQ(in.remaining(), 0u);
}

TEST(DynamicsCheckpoint, TheByteStreamRefusesAShortOrMislabelledInput)
{
    slimed::BinaryWriter out;
    out.tag("section");
    out.vec(std::vector<double>{1.0, 2.0, 3.0});
    const std::string bytes = out.bytes();

    slimed::BinaryReader wrongTag(bytes.data(), bytes.size());
    EXPECT_THROW(wrongTag.tag("another"), std::runtime_error);

    slimed::BinaryReader cut(bytes.data(), bytes.size() - 4);
    cut.tag("section");
    std::vector<double> values;
    EXPECT_THROW(cut.vec(values), std::runtime_error);

    slimed::BinaryReader empty(bytes.data(), 0);
    EXPECT_THROW(empty.i32(), std::runtime_error);
}

// ---------------------------------------------------------------------------
// The file
// ---------------------------------------------------------------------------

TEST(DynamicsCheckpoint, AFreshSetUpLoadedFromACheckpointWritesTheSameCheckpoint)
{
    const Lines run = with(periodic_fluid_run(current_directory()), {"maxIterations = 20"});
    TempDirectory scratch;
    const std::string first = scratch.path() + "/first.ckpt";
    const std::string second = scratch.path() + "/second.ckpt";

    Built source(run);
    ASSERT_NO_FATAL_FAILURE(advance(source));
    ASSERT_TRUE(slimed::write_dynamics_checkpoint(first, *source.model, source.assembly.get(), driver_state()));
    EXPECT_FALSE(file_exists(first + ".tmp")) << "the temporary file was left behind";

    // A set-up that has seen none of it: the starting triangulation, the
    // seed alone.
    Built fresh(run);
    ASSERT_NE(fresh.mesh->topologyVersion, source.mesh->topologyVersion);
    ASSERT_EQ(fresh.assembly->active_count(), 1);
    slimed::DynamicsDriverState loaded;
    ASSERT_NO_THROW(slimed::load_dynamics_checkpoint(first, *fresh.model, fresh.assembly.get(), loaded));

    EXPECT_EQ(loaded.nextIteration, 17);
    EXPECT_EQ(fresh.model->iteration, 17);
    EXPECT_EQ(loaded.edgeFlipTotals.accepted, 3);
    EXPECT_EQ(loaded.edgeFlipTotals.deltaEnergy, -1.5);
    EXPECT_EQ(loaded.lastFaceFrameTopologyVersion, 2);
    EXPECT_EQ(loaded.outputLengths, driver_state().outputLengths);

    // The connectivity as it stood, in the order it stood in.
    EXPECT_EQ(fresh.mesh->topologyVersion, source.mesh->topologyVersion);
    ASSERT_EQ(fresh.mesh->edges.size(), source.mesh->edges.size());
    for (std::size_t e = 0; e < source.mesh->edges.size(); e++)
    {
        ASSERT_EQ(std::memcmp(&fresh.mesh->edges[e], &source.mesh->edges[e], sizeof(MeshEdge)), 0) << "edge " << e;
    }
    EXPECT_EQ(fresh.mesh->edgeIndex, source.mesh->edgeIndex);
    for (std::size_t v = 0; v < source.mesh->vertices.size(); v++)
    {
        ASSERT_EQ(fresh.mesh->vertices[v].adjacentVertices, source.mesh->vertices[v].adjacentVertices) << v;
        ASSERT_EQ(fresh.mesh->vertices[v].adjacentFaces, source.mesh->vertices[v].adjacentFaces) << v;
        for (int d = 0; d < 3; d++)
        {
            ASSERT_EQ(fresh.mesh->vertices[v].coord(d, 0), source.mesh->vertices[v].coord(d, 0)) << v;
            ASSERT_EQ(fresh.mesh->vertices[v].force.forceTotal(d, 0), source.mesh->vertices[v].force.forceTotal(d, 0)) << v;
        }
    }
    for (std::size_t f = 0; f < source.mesh->faces.size(); f++)
    {
        ASSERT_EQ(fresh.mesh->faces[f].adjacentVertices, source.mesh->faces[f].adjacentVertices) << f;
        ASSERT_EQ(fresh.mesh->faces[f].oneRingVertices, source.mesh->faces[f].oneRingVertices) << f;
    }
    // The assembly and the box.
    EXPECT_EQ(fresh.assembly->active_count(), 7);
    EXPECT_EQ(fresh.assembly->addOrder, source.assembly->addOrder);
    EXPECT_EQ(fresh.assembly->accepted, source.assembly->accepted);
    for (int monomer = 0; monomer < source.assembly->monomer_count(); monomer++)
    {
        EXPECT_EQ(fresh.assembly->is_active(monomer), source.assembly->is_active(monomer)) << monomer;
        for (int d = 0; d < 3; d++)
        {
            EXPECT_EQ(fresh.assembly->position(monomer)(d, 0), source.assembly->position(monomer)(d, 0)) << monomer;
        }
    }
    EXPECT_EQ(fresh.model->boxTension, source.model->boxTension);
    EXPECT_EQ(fresh.model->boxSteps, 11);
    EXPECT_EQ(fresh.mesh->param.energy.energyTotal, source.mesh->param.energy.energyTotal);

    // And all of it at once.
    ASSERT_TRUE(slimed::write_dynamics_checkpoint(second, *fresh.model, fresh.assembly.get(), loaded));
    EXPECT_TRUE(read_bytes(first) == read_bytes(second)) << "the reloaded state writes a different checkpoint";
}

TEST(DynamicsCheckpoint, AFileThatIsNotThisRunsCheckpointIsRefusedAndNothingIsChanged)
{
    const std::string repo = current_directory();
    const Lines run = with(clamped_run(repo), {"maxIterations = 20"});
    TempDirectory scratch;
    const std::string good = scratch.path() + "/good.ckpt";
    const std::string bad = scratch.path() + "/bad.ckpt";

    Built built(run);
    ASSERT_TRUE(slimed::write_dynamics_checkpoint(good, *built.model, built.assembly.get(), driver_state()));
    const std::string bytes = read_bytes(good);
    ASSERT_GT(bytes.size(), 1000u);
    const std::string before = good + ".reference";
    ASSERT_TRUE(slimed::write_dynamics_checkpoint(before, *built.model, built.assembly.get(), driver_state()));

    slimed::DynamicsDriverState state;
    const auto refused = [&](const std::string &contents, const char *what) {
        write_bytes(bad, contents);
        EXPECT_THROW(slimed::load_dynamics_checkpoint(bad, *built.model, built.assembly.get(), state),
                     std::runtime_error)
            << what;
    };

    std::string flipped = bytes;
    flipped[bytes.size() / 2] = static_cast<char>(flipped[bytes.size() / 2] ^ 0x10);
    refused(flipped, "one bit changed");
    refused(bytes.substr(0, bytes.size() - 9), "cut short");
    refused(bytes.substr(0, 20), "header only");
    refused(bytes + "x", "bytes after the end");
    refused("SLIMED_RESTART_V2\n1 2 3\n", "the minimizer's checkpoint");
    refused("", "empty");
    EXPECT_THROW(slimed::load_dynamics_checkpoint(scratch.path() + "/absent.ckpt", *built.model,
                                                  built.assembly.get(), state),
                 std::runtime_error);

    // Another mesh: the same sheet at a different size.
    {
        Lines other = run;
        for (std::string &line : other)
        {
            if (line == "sideX = 60.0")
            {
                line = "sideX = 70.0";
            }
        }
        Built larger(other);
        EXPECT_THROW(slimed::load_dynamics_checkpoint(good, *larger.model, larger.assembly.get(), state),
                     std::runtime_error);
    }
    // A run without the assembly the checkpoint carries.
    EXPECT_THROW(slimed::load_dynamics_checkpoint(good, *built.model, nullptr, state), std::runtime_error);

    // None of the refusals touched the state.
    const std::string after = good + ".after";
    ASSERT_TRUE(slimed::write_dynamics_checkpoint(after, *built.model, built.assembly.get(), driver_state()));
    EXPECT_TRUE(read_bytes(before) == read_bytes(after));
}

TEST(DynamicsCheckpoint, AnUnwritableCheckpointLeavesThePreviousOneWhole)
{
    const Lines run = with(clamped_run(current_directory()), {"maxIterations = 20"});
    TempDirectory scratch;
    Built built(run);
    const std::string path = scratch.path() + "/run.ckpt";
    ASSERT_TRUE(slimed::write_dynamics_checkpoint(path, *built.model, built.assembly.get(), driver_state()));
    const std::string bytes = read_bytes(path);
    EXPECT_FALSE(slimed::write_dynamics_checkpoint(scratch.path() + "/no/such/directory/run.ckpt", *built.model,
                                                   built.assembly.get(), driver_state()));
    EXPECT_TRUE(read_bytes(path) == bytes);
}

// ---------------------------------------------------------------------------
// The outputs a restart appends to
// ---------------------------------------------------------------------------

TEST(DynamicsCheckpoint, OutputsAreCutBackToTheirRecordedLengths)
{
    TempDirectory scratch;
    const std::string grown = scratch.path() + "/grown.csv";
    const std::string exact = scratch.path() + "/exact.csv";
    const std::string later = scratch.path() + "/later.csv";
    const std::string absent = scratch.path() + "/absent.csv";
    write_bytes(grown, "row 1\nrow 2\nrow 3\nhalf a r");
    write_bytes(exact, "row 1\n");
    write_bytes(later, "written after the checkpoint\n");

    EXPECT_EQ(slimed::output_file_length(grown), 26);
    EXPECT_EQ(slimed::output_file_length(absent), -1);
    const auto measured = slimed::measure_output_lengths({grown, absent});
    ASSERT_EQ(measured.size(), 2u);
    EXPECT_EQ(measured[0].second, 26);
    EXPECT_EQ(measured[1].second, -1);

    slimed::restore_output_lengths({{grown, 12}, {exact, 6}, {later, -1}, {absent, -1}});
    EXPECT_EQ(read_bytes(grown), "row 1\nrow 2\n");
    EXPECT_EQ(read_bytes(exact), "row 1\n");
    EXPECT_FALSE(file_exists(later)) << "a file the checkpoint had not seen was kept";
    EXPECT_FALSE(file_exists(absent));
}

TEST(DynamicsCheckpoint, OutputsShorterThanTheCheckpointSaysAreRefusedBeforeAnyIsTouched)
{
    TempDirectory scratch;
    const std::string grown = scratch.path() + "/grown.csv";
    const std::string shorter = scratch.path() + "/shorter.csv";
    const std::string missing = scratch.path() + "/missing.csv";
    write_bytes(grown, "row 1\nrow 2\nrow 3\n");
    write_bytes(shorter, "row 1\n");

    EXPECT_THROW(slimed::restore_output_lengths({{grown, 6}, {shorter, 40}}), std::runtime_error);
    EXPECT_EQ(read_bytes(grown), "row 1\nrow 2\nrow 3\n");
    EXPECT_THROW(slimed::restore_output_lengths({{grown, 6}, {missing, 40}}), std::runtime_error);
    EXPECT_EQ(read_bytes(grown), "row 1\nrow 2\nrow 3\n");
}

// ---------------------------------------------------------------------------
// The stop request
// ---------------------------------------------------------------------------

TEST(DynamicsCheckpoint, TheStopSignalSetsTheFlagAndTheHandlersAreRestored)
{
    using Handler = void (*)(int);
    const Handler ignore = SIG_IGN;
    const Handler previous = std::signal(SIGTERM, ignore);

    slimed::install_dynamics_stop_handlers();
    EXPECT_FALSE(slimed::dynamics_stop_requested());
    ASSERT_EQ(std::raise(SIGTERM), 0);
    EXPECT_TRUE(slimed::dynamics_stop_requested());

    slimed::install_dynamics_stop_handlers();
    EXPECT_FALSE(slimed::dynamics_stop_requested()) << "a new run starts with the old request";
    ASSERT_EQ(std::raise(SIGUSR1), 0);
    EXPECT_TRUE(slimed::dynamics_stop_requested());

    slimed::restore_dynamics_stop_handlers();
    EXPECT_FALSE(slimed::dynamics_stop_requested());
    // What was installed before is installed again.
    EXPECT_EQ(std::signal(SIGTERM, previous), ignore);
}

// ---------------------------------------------------------------------------
// The driver
// ---------------------------------------------------------------------------

TEST(DynamicsRestart, APeriodicFluidAssemblyRunStoppedAndRestartedWritesTheSameOutputs)
{
    const OneThread one;
    const Lines run = periodic_fluid_run(current_directory());
    TempDirectory whole;
    TempDirectory pieces;
    ASSERT_NO_THROW(run_whole(whole.path(), run, 45));
    // Additions on every third iteration, re-bindings on every fifth,
    // frames on every seventh, flips on every one: stops on an addition
    // (9), right after one (10), on a frame (14 = next iteration 14), on a
    // re-binding and an addition at once (30), and between all of them (37).
    ASSERT_NO_THROW(run_in_pieces(pieces.path(), run, {9, 10, 14, 30, 37, 45}));
    expect_same_outputs(whole.path(), pieces.path());

    // The run did what the test is about.
    EXPECT_GT(count_lines(whole.path() + "/inputEdgeFlips.csv"), 10);
    EXPECT_EQ(count_lines(whole.path() + "/EnergyForce.csv"), 1 + 46);
    EXPECT_EQ(count_lines(whole.path() + "/inputbox.csv"), 1 + 1 + 6);
    EXPECT_TRUE(file_exists(pieces.path() + "/run.ckpt"));
    EXPECT_FALSE(file_exists(pieces.path() + "/run.ckpt.tmp"));
    EXPECT_FALSE(file_exists(whole.path() + "/run.ckpt"));
}

TEST(DynamicsRestart, ARestartAfterAnIterationWhoseFlipsWereAllRefusedWritesTheSameOutputs)
{
    // A refused flip trial flips the edge and flips it back: the same
    // triangulation, the same topology version, the two vertices' neighbour
    // lists in another order. The surface solver is not rebuilt for it and
    // keeps the order it was built from; a restart that built the solver
    // from the lists as they stand would round differently from the first
    // step on. Only an iteration with trials and no accepted flip shows it.
    const OneThread one;
    const Lines run = periodic_fluid_run(current_directory());
    TempDirectory whole;
    ASSERT_NO_THROW(run_whole(whole.path(), run, 45));
    std::vector<int> trials(45, 0);
    std::vector<int> accepted(45, 0);
    {
        std::ifstream log(whole.path() + "/inputEdgeFlips.csv");
        std::string line;
        std::getline(log, line); // header: iteration,...,accepted
        while (std::getline(log, line))
        {
            const int iteration = std::atoi(line.c_str());
            ASSERT_GE(iteration, 0);
            ASSERT_LT(iteration, 45);
            trials[iteration]++;
            accepted[iteration] += std::atoi(line.substr(line.rfind(',') + 1).c_str());
        }
    }
    int refusedOnly = -1;
    for (int iteration = 1; iteration < 44 && refusedOnly < 0; iteration++)
    {
        if (trials[iteration] > 0 && accepted[iteration] == 0)
        {
            refusedOnly = iteration;
        }
    }
    ASSERT_GE(refusedOnly, 0) << "no iteration of this run has flip trials and no accepted flip; "
                                 "change randomSeed until one does";
    TempDirectory pieces;
    ASSERT_NO_THROW(run_in_pieces(pieces.path(), run, {refusedOnly + 1, 45}));
    expect_same_outputs(whole.path(), pieces.path());
}

TEST(DynamicsRestart, AClampedAssemblyRunStoppedAndRestartedWritesTheSameOutputs)
{
    const OneThread one;
    const Lines run = clamped_run(current_directory());
    TempDirectory whole;
    TempDirectory pieces;
    ASSERT_NO_THROW(run_whole(whole.path(), run, 45));
    ASSERT_NO_THROW(run_in_pieces(pieces.path(), run, {9, 10, 14, 30, 37, 45}));
    expect_same_outputs(whole.path(), pieces.path());
    EXPECT_FALSE(file_exists(whole.path() + "/inputEdgeFlips.csv"));
    EXPECT_FALSE(file_exists(whole.path() + "/inputbox.csv"));
}

namespace
{

/// The frames of two binary trajectories are the same chunks with the same
/// numbers, and so are the energies of every step -- not how those are
/// divided into chunks: a checkpoint writes the rows there are.
void expect_same_trajectory(const std::string &reference, const std::string &other)
{
    const std::vector<slimed::TrajectoryChunk> a = slimed::read_trajectory_file(reference);
    const std::vector<slimed::TrajectoryChunk> b = slimed::read_trajectory_file(other);
    auto frames = [](const std::vector<slimed::TrajectoryChunk> &chunks) {
        std::vector<const slimed::TrajectoryChunk *> out;
        for (const slimed::TrajectoryChunk &chunk : chunks)
        {
            if (chunk.kind == slimed::TrajectoryChunkKind::Frame)
            {
                out.push_back(&chunk);
            }
        }
        return out;
    };
    auto energies = [](const std::vector<slimed::TrajectoryChunk> &chunks) {
        std::vector<double> out;
        for (const slimed::TrajectoryChunk &chunk : chunks)
        {
            if (chunk.kind == slimed::TrajectoryChunkKind::Energy)
            {
                const std::vector<double> &rows = chunk.find("energy")->values;
                out.insert(out.end(), rows.begin(), rows.end());
            }
        }
        return out;
    };
    const auto framesA = frames(a);
    const auto framesB = frames(b);
    ASSERT_GT(framesA.size(), 2u);
    ASSERT_EQ(framesA.size(), framesB.size());
    for (std::size_t k = 0; k < framesA.size(); k++)
    {
        EXPECT_EQ(framesA[k]->iteration, framesB[k]->iteration);
        ASSERT_EQ(framesA[k]->arrays.size(), framesB[k]->arrays.size()) << "frame " << k;
        for (std::size_t i = 0; i < framesA[k]->arrays.size(); i++)
        {
            EXPECT_EQ(framesA[k]->arrays[i].name, framesB[k]->arrays[i].name) << "frame " << k;
            EXPECT_EQ(framesA[k]->arrays[i].values, framesB[k]->arrays[i].values)
                << "frame " << k << ", " << framesA[k]->arrays[i].name;
        }
    }
    EXPECT_EQ(energies(a), energies(b));
}

} // namespace

TEST(DynamicsRestart, TheBinaryTrajectoryOfARestartedRunIsThatOfTheWholeRun)
{
    const OneThread one;
    const Lines binary = {"trajectoryFormat = binary", "trajectoryPrecision = double"};
    const std::string file = "/trajectoryinput.sltrj";
    for (const bool fluid : {true, false})
    {
        const Lines run =
            with(fluid ? periodic_fluid_run(current_directory()) : clamped_run(current_directory()), binary);
        TempDirectory whole;
        TempDirectory pieces;
        ASSERT_NO_THROW(run_whole(whole.path(), run, 45));
        ASSERT_NO_THROW(run_in_pieces(pieces.path(), run, {9, 10, 14, 30, 37, 45}));
        expect_same_trajectory(whole.path() + file, pieces.path() + file);
        EXPECT_FALSE(file_exists(pieces.path() + "/meshpointinput.csv"));
        EXPECT_FALSE(file_exists(pieces.path() + "/inputproteins.csv"));

        // A run killed past its checkpoint, inside a frame.
        TempDirectory killed;
        {
            WorkingDirectory in(killed.path());
            write_params(with(with(run, kCheckpointKeys), {"maxIterations = 16"}));
            run_dynamics_flat("input");
            const std::string atCheckpoint = read_bytes("trajectoryinput.sltrj");
            write_bytes("trajectoryinput.sltrj", atCheckpoint + atCheckpoint.substr(16, 500));
            write_params(with(with(run, kCheckpointKeys), {"restartInputFile = run.ckpt", "maxIterations = 45"}));
            run_dynamics_flat("input");
        }
        expect_same_trajectory(whole.path() + file, killed.path() + file);
    }
}

TEST(DynamicsRestart, ARestartThatChangesTheTrajectoryFormatIsRefused)
{
    const OneThread one;
    const Lines run = with(clamped_run(current_directory()), kCheckpointKeys);
    TempDirectory directory;
    WorkingDirectory in(directory.path());
    write_params(with(run, {"maxIterations = 9"}));
    run_dynamics_flat("input");
    write_params(with(run, {"maxIterations = 20", "restartInputFile = run.ckpt", "trajectoryFormat = binary"}));
    EXPECT_THROW(run_dynamics_flat("input"), std::runtime_error);
}

TEST(DynamicsRestart, ARunThatWentOnPastItsCheckpointIsCutBackToIt)
{
    const OneThread one;
    const Lines run = periodic_fluid_run(current_directory());
    TempDirectory whole;
    TempDirectory killed;
    ASSERT_NO_THROW(run_whole(whole.path(), run, 45));
    {
        // To iteration 16 with its checkpoint, then on to 33 with the
        // checkpoint written elsewhere: the outputs now hold 17 iterations
        // (two frames, a face file or more) the first checkpoint knows
        // nothing of, as after a kill.
        WorkingDirectory in(killed.path());
        write_params(with(with(run, kCheckpointKeys), {"maxIterations = 16"}));
        run_dynamics_flat("input");
        write_params(with(run, {"checkpointOutputFile = later.ckpt", "checkpointOutputInterval = 1000000",
                                "restartInputFile = run.ckpt", "maxIterations = 33"}));
        run_dynamics_flat("input");
        ASSERT_GT(count_lines("EnergyForce.csv"), 1 + 17);
        std::remove("later.ckpt");
        write_params(with(with(run, kCheckpointKeys), {"restartInputFile = run.ckpt", "maxIterations = 45"}));
        run_dynamics_flat("input");
    }
    expect_same_outputs(whole.path(), killed.path());
}

TEST(DynamicsRestart, IntervalCheckpointsDoNotChangeTheRunAndTheLastOneRestartsIt)
{
    const OneThread one;
    const Lines run = clamped_run(current_directory());
    TempDirectory whole;
    TempDirectory checkpointed;
    ASSERT_NO_THROW(run_whole(whole.path(), run, 30));
    {
        WorkingDirectory in(checkpointed.path());
        write_params(with(run, {"checkpointFile = run.ckpt", "checkpointOutputInterval = 4", "maxIterations = 30"}));
        run_dynamics_flat("input");
    }
    expect_same_outputs(whole.path(), checkpointed.path());
    EXPECT_TRUE(file_exists(checkpointed.path() + "/run.ckpt"));

    // The checkpoint of the finished run extends it.
    TempDirectory longer;
    ASSERT_NO_THROW(run_whole(longer.path(), run, 41));
    {
        WorkingDirectory in(checkpointed.path());
        write_params(with(run, {"checkpointFile = run.ckpt", "checkpointOutputInterval = 4", "restartFrom = run.ckpt",
                                "maxIterations = 41"}));
        run_dynamics_flat("input");
    }
    expect_same_outputs(longer.path(), checkpointed.path());
}

TEST(DynamicsRestart, AStopRequestEndsTheRunWithACheckpointItContinuesFrom)
{
    const OneThread one;
    const Lines run = periodic_fluid_run(current_directory());
    const int iterations = 70;
    TempDirectory whole;
    TempDirectory stopped;
    ASSERT_NO_THROW(run_whole(whole.path(), run, iterations));

    const std::string energyLog = stopped.path() + "/EnergyForce.csv";
    {
        WorkingDirectory in(stopped.path());
        write_params(with(with(run, kCheckpointKeys), {"maxIterations = " + std::to_string(iterations)}));
        // Ask the run to stop once it is under way: its first frame's rows
        // have reached EnergyForce.csv. request_dynamics_stop() sets the
        // flag the signal sets, without a signal this process would die of
        // if the run had already ended.
        std::atomic<bool> finished(false);
        std::thread stopper([&] {
            while (!finished.load())
            {
                if (count_lines(energyLog) > 2)
                {
                    slimed::request_dynamics_stop();
                    return;
                }
                std::this_thread::sleep_for(std::chrono::microseconds(100));
            }
        });
        run_dynamics_flat("input");
        finished.store(true);
        stopper.join();

        // Stopped before its end: a checkpoint, the rows so far, no final
        // files, and the signal handlers gone again.
        ASSERT_TRUE(file_exists("run.ckpt"));
        const int rows = count_lines("EnergyForce.csv") - 1;
        ASSERT_GT(rows, 1);
        ASSERT_LT(rows, iterations + 1) << "the run ended before the request reached it";
        EXPECT_FALSE(file_exists("inputvertex_final.csv"));
        EXPECT_FALSE(slimed::dynamics_stop_requested());

        write_params(with(with(run, kCheckpointKeys),
                          {"maxIterations = " + std::to_string(iterations), "restartInputFile = run.ckpt"}));
        run_dynamics_flat("input");
    }
    expect_same_outputs(whole.path(), stopped.path());
}

TEST(DynamicsRestart, ARunThatNamesNoCheckpointKeyWritesNoneAndLeavesTheSignalAlone)
{
    // Two runs are compared byte for byte at the end.
    const OneThread one;
    const Lines run = clamped_run(current_directory());
    TempDirectory scratch;
    using Handler = void (*)(int);
    const Handler ignore = SIG_IGN;
    const Handler previous = std::signal(SIGTERM, ignore);
    ASSERT_NO_THROW(run_whole(scratch.path(), run, 5));
    EXPECT_EQ(std::signal(SIGTERM, previous), ignore);
    for (const std::string &name : files_in(scratch.path()))
    {
        EXPECT_EQ(name.find("checkpoint"), std::string::npos) << name;
        EXPECT_EQ(name.find(".ckpt"), std::string::npos) << name;
    }
    EXPECT_EQ(count_lines(scratch.path() + "/EnergyForce.csv"), 1 + 6);

    // The interval set to zero turns it off as well.
    TempDirectory off;
    {
        WorkingDirectory in(off.path());
        write_params(with(run, {"checkpointOutputFile = run.ckpt", "checkpointOutputInterval = 0", "maxIterations = 5"}));
        run_dynamics_flat("input");
        EXPECT_FALSE(file_exists("run.ckpt"));
    }
    // A run that does not checkpoint leaves its last frames in the stream's
    // buffer until the next run or the end of the process, as it always has.
    dynamics_flush_output_files();
    expect_same_outputs(scratch.path(), off.path());
}

TEST(DynamicsRestart, AMissingOrForeignCheckpointStopsTheRestartBeforeAnyOutputIsTouched)
{
    const OneThread one;
    const Lines run = clamped_run(current_directory());
    TempDirectory scratch;
    WorkingDirectory in(scratch.path());

    write_params(with(run, {"maxIterations = 5", "restartInputFile = absent.ckpt"}));
    EXPECT_THROW(run_dynamics_flat("input"), std::runtime_error);
    EXPECT_EQ(files_in(scratch.path()), (std::vector<std::string>{"input.params"}));

    // A run and its checkpoint, then a restart handed a damaged copy.
    write_params(with(with(run, kCheckpointKeys), {"maxIterations = 8"}));
    run_dynamics_flat("input");
    std::string bytes = read_bytes("run.ckpt");
    ASSERT_GT(bytes.size(), 1000u);
    bytes[bytes.size() / 3] = static_cast<char>(bytes[bytes.size() / 3] ^ 0x01);
    write_bytes("damaged.ckpt", bytes);
    const std::string energyBefore = read_bytes("EnergyForce.csv");
    const std::string proteinsBefore = read_bytes("inputproteins.csv");
    write_params(with(run, {"maxIterations = 12", "restartInputFile = damaged.ckpt"}));
    EXPECT_THROW(run_dynamics_flat("input"), std::runtime_error);
    EXPECT_TRUE(read_bytes("EnergyForce.csv") == energyBefore);
    EXPECT_TRUE(read_bytes("inputproteins.csv") == proteinsBefore);

    // The outputs of the run are gone: the checkpoint has nothing to append to.
    std::remove("meshpointinput.csv");
    write_params(with(run, {"maxIterations = 12", "restartInputFile = run.ckpt"}));
    EXPECT_THROW(run_dynamics_flat("input"), std::runtime_error);
    EXPECT_TRUE(read_bytes("EnergyForce.csv") == energyBefore);
}

TEST(DynamicsRestart, FeaturesTheCheckpointDoesNotCarryAreRefused)
{
    const Lines sheet = {"VERBOSE_MODE = false", "boundaryType = Periodic", "lFace = 5.0",     "sideX = 40.0",
                         "sideY = 40.0",         "setRelaxAreaToDefault = true", "timeStep = 0.001", "maxIterations = 3"};
    TempDirectory scratch;
    WorkingDirectory in(scratch.path());
    for (const std::string &feature : {"beadEnabled = true", "vertexMoveEnabled = true", "lipidFlowMode = global"})
    {
        write_params(with(with(sheet, kCheckpointKeys), {feature}));
        EXPECT_THROW(run_dynamics_flat("input"), std::runtime_error) << feature;
        EXPECT_EQ(files_in(scratch.path()), (std::vector<std::string>{"input.params"})) << feature;
    }
    // A plain sheet without any of them checkpoints and restarts.
    write_params(with(sheet, kCheckpointKeys));
    ASSERT_NO_THROW(run_dynamics_flat("input"));
    EXPECT_TRUE(file_exists("run.ckpt"));
    Lines longer = with(sheet, kCheckpointKeys);
    for (std::string &line : longer)
    {
        if (line == "maxIterations = 3")
        {
            line = "maxIterations = 6";
        }
    }
    write_params(with(longer, {"restartInputFile = run.ckpt"}));
    ASSERT_NO_THROW(run_dynamics_flat("input"));
    EXPECT_EQ(count_lines("EnergyForce.csv"), 1 + 7);
}

// ---------------------------------------------------------------------------
// Starting from a frame (Param::seedStateFile, io/Dynamics_seed.hpp)
// ---------------------------------------------------------------------------

/**
 * A seed is one trajectory frame of an earlier run, and the run started from
 * it is a new trajectory. What can go wrong, and the test for each:
 *
 * - the seeded state might not be the frame's: a set-up seeded from another
 *   set-up's state mid-run must have its connectivity, control points, box,
 *   subunits and foot points, and keep the relaxed area of the flat sheet;
 * - the frames the seed does not hold are fitted: the fit is a minimum over
 *   angles that include the true ones, so its lattice energy must not exceed
 *   the true state's, and the fitted frames must be close to the true ones;
 * - the driver must write the seeded run's outputs from the seed's iteration
 *   on, add subunits on the schedule of the run it came from, and checkpoint
 *   and restart like any other run;
 * - a file that is not a seed, or the seed of another mesh or lattice, must
 *   be refused before the run writes anything.
 */

namespace
{

std::vector<std::string> split(const std::string &line, char separator)
{
    std::vector<std::string> fields;
    std::string field;
    std::istringstream in(line);
    while (std::getline(in, field, separator))
    {
        fields.push_back(field);
    }
    return fields;
}

std::vector<std::string> lines_of(const std::string &path)
{
    std::vector<std::string> lines;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line))
    {
        lines.push_back(line);
    }
    return lines;
}

/// The row of a log whose first column is the iteration.
std::vector<std::string> row_of(const std::string &path, long long iteration)
{
    for (const std::string &line : lines_of(path))
    {
        const std::vector<std::string> fields = split(line, ',');
        if (!fields.empty() && fields[0] == std::to_string(iteration))
        {
            return fields;
        }
    }
    return {};
}

/// What analysis/nerdss_lattice/make_seed.py does: one frame out of the
/// outputs of a run made with the name "input" and frames every
/// @p frameInterval iterations.
slimed::DynamicsSeed seed_from_outputs(const std::string &directory, int iteration, int frameInterval)
{
    slimed::DynamicsSeed seed;
    seed.iteration = iteration;
    const std::vector<std::string> frames = lines_of(directory + "/meshpointinput.csv");
    const std::vector<std::string> coordinates = split(frames.at(iteration / frameInterval), ',');
    for (std::size_t v = 0; v + 2 < coordinates.size(); v += 3)
    {
        seed.vertices.push_back({{std::stod(coordinates[v]), std::stod(coordinates[v + 1]), std::stod(coordinates[v + 2])}});
    }
    std::string faceFile = directory + "/inputface.csv";
    for (int n = iteration; n >= 0; n--)
    {
        const std::string candidate = directory + "/inputface_" + std::to_string(n) + ".csv";
        if (file_exists(candidate))
        {
            faceFile = candidate;
            break;
        }
    }
    for (const std::string &line : lines_of(faceFile))
    {
        const std::vector<std::string> corners = split(line, ',');
        seed.faces.push_back({{std::stoi(corners.at(0)), std::stoi(corners.at(1)), std::stoi(corners.at(2))}});
    }
    if (file_exists(directory + "/inputbox.csv"))
    {
        const std::vector<std::string> box = row_of(directory + "/inputbox.csv", iteration);
        seed.boxScale = {{std::stod(box.at(2)), std::stod(box.at(3)), std::stod(box.at(4))}};
    }
    for (const std::string &line : lines_of(directory + "/inputproteins.csv"))
    {
        const std::vector<std::string> f = split(line, ',');
        if (f.size() < 17 || f[0] != std::to_string(iteration))
        {
            continue;
        }
        // iteration,monomer,x,y,z,nx,ny,nz,vertex,added_at,face,v0,v1,v2,b0,b1,b2,bound_x,bound_y,bound_z
        slimed::DynamicsSeedSubunit subunit;
        subunit.monomer = std::stoi(f[1]);
        subunit.addedAt = std::stoll(f[9]);
        subunit.face = std::stoi(f[10]);
        for (int d = 0; d < 3; d++)
        {
            subunit.position[d] = std::stod(f[2 + d]);
            subunit.normal[d] = std::stod(f[5 + d]);
            subunit.corner[d] = std::stoi(f[11 + d]);
            subunit.bary[d] = std::stod(f[14 + d]);
        }
        seed.subunits.push_back(subunit);
    }
    const std::vector<std::string> log = row_of(directory + "/inputassembly.csv", iteration);
    seed.attempts = std::stoll(log.at(2));
    seed.accepted = std::stoll(log.at(3));
    seed.rejected = std::stoll(log.at(4));
    return seed;
}

/// The driver's loop in two halves, so that a set-up can be stopped where
/// the driver writes a frame: after the step, before the evaluation.
void begin_run(Built &built)
{
    built.mesh->update_vertices_mat_with_vector();
    built.mesh->apply_mesh_to_surface();
}

void take_step(Built &built, int iteration)
{
    DynamicMesh &mesh = *built.mesh;
    DynamicModel &model = *built.model;
    model.iteration = iteration;
    mesh.apply_mesh_to_surface();
    model.next_step();
    mesh.apply_surface_to_mesh();
    mesh.postprocess_boundary();
    if (mesh.param.meshForceSubsteps > 1)
    {
        model.mesh_force_substeps();
    }
    if (mesh.param.elasticBoxEnabled)
    {
        model.update_elastic_box();
    }
    mesh.update_vertices_vector_with_mat();
}

void finish_pass(Built &built, int iteration)
{
    DynamicMesh &mesh = *built.mesh;
    mesh.Compute_Energy_And_Force();
    if (mesh.param.edgeFlipEnabled && mesh.edge_flip_sweep(iteration).accepted > 0)
    {
        mesh.Compute_Energy_And_Force_After_Flips();
    }
    built.assembly->relax(iteration + 1);
    if (built.assembly->addition_due(iteration + 1))
    {
        built.assembly->attempt_addition(iteration + 1);
    }
}

/// Run a set-up to where the driver would write the frame of @p frame.
void run_to_frame(Built &built, int frame)
{
    begin_run(built);
    for (int iteration = 0; iteration < frame; iteration++)
    {
        take_step(built, iteration);
        if (iteration + 1 < frame)
        {
            finish_pass(built, iteration);
        }
    }
}

/// The frame a set-up is at, with everything the outputs would hold of it,
/// at full precision.
slimed::DynamicsSeed seed_of(const Built &built, long long iteration)
{
    const DynamicMesh &mesh = *built.mesh;
    const ProteinAssembly &assembly = *built.assembly;
    slimed::DynamicsSeed seed;
    seed.iteration = iteration;
    seed.boxScale = mesh.boxScale;
    for (const Vertex &vertex : mesh.vertices)
    {
        seed.vertices.push_back({{vertex.coord(0, 0), vertex.coord(1, 0), vertex.coord(2, 0)}});
    }
    for (const Face &face : mesh.faces)
    {
        seed.faces.push_back({{face.adjacentVertices[0], face.adjacentVertices[1], face.adjacentVertices[2]}});
    }
    for (std::size_t k = 0; k < assembly.addOrder.size(); k++)
    {
        const int i = assembly.addOrder[k];
        slimed::DynamicsSeedSubunit subunit;
        subunit.monomer = i;
        subunit.addedAt = assembly.addIteration[k];
        const Matrix normal = assembly.normal(i);
        for (int d = 0; d < 3; d++)
        {
            subunit.position[d] = assembly.position(i)(d, 0);
            subunit.normal[d] = normal(d, 0);
        }
        if (mesh.scaffolding_binds_surface())
        {
            const ScaffoldSurfaceBinding &binding = mesh.scaffoldingSurfaceBindings[i];
            subunit.face = binding.face;
            for (int d = 0; d < 3; d++)
            {
                subunit.corner[d] = binding.corner[d];
                subunit.bary[d] = binding.bary[d];
            }
        }
        seed.subunits.push_back(subunit);
    }
    seed.attempts = assembly.attempts;
    seed.accepted = assembly.accepted;
    seed.rejected = assembly.rejected;
    return seed;
}

/// The angle of the rotation that takes one frame to the other.
double angle_between(const Matrix &a, const Matrix &b)
{
    double trace = 0.0;
    for (int r = 0; r < 3; r++)
    {
        for (int c = 0; c < 3; c++)
        {
            trace += a(r, c) * b(r, c);
        }
    }
    return std::acos(std::max(-1.0, std::min(1.0, 0.5 * (trace - 1.0))));
}

/// A set-up run to a frame, a second one seeded from it, and what must agree.
void expect_seeded_state_is_the_frame(const Lines &lines, int frame, bool expectFlips)
{
    Built source(lines);
    run_to_frame(source, frame);
    ASSERT_GE(source.assembly->active_count(), 6);
    const slimed::DynamicsSeed seed = seed_of(source, frame);
    // What the driver's next evaluation, and its logs, would say of it.
    source.mesh->Compute_Energy_And_Force();
    const double trueLatticeEnergy = source.assembly->lattice_energy();

    Built seeded(lines);
    const double flatArea0 = seeded.mesh->param.area0;
    const double boxMobility = seeded.model->boxMobility;
    bool flipped = false;
    for (std::size_t f = 0; f < seeded.mesh->faces.size(); f++)
    {
        flipped = flipped || seeded.mesh->faces[f].adjacentVertices != source.mesh->faces[f].adjacentVertices;
    }
    EXPECT_EQ(flipped, expectFlips);
    ASSERT_NO_THROW(slimed::apply_dynamics_seed(seed, *seeded.model, seeded.assembly.get()));

    // The membrane.
    for (std::size_t f = 0; f < seeded.mesh->faces.size(); f++)
    {
        ASSERT_EQ(seeded.mesh->faces[f].adjacentVertices, source.mesh->faces[f].adjacentVertices) << "face " << f;
    }
    for (std::size_t v = 0; v < seeded.mesh->vertices.size(); v++)
    {
        for (int d = 0; d < 3; d++)
        {
            ASSERT_NEAR(seeded.mesh->vertices[v].coord(d, 0), source.mesh->vertices[v].coord(d, 0), 1.0e-9)
                << "vertex " << v;
            ASSERT_NEAR(seeded.mesh->vertices[v].mirrorOffset[d], source.mesh->vertices[v].mirrorOffset[d], 1.0e-9)
                << "vertex " << v;
            // The reference stretches with the box and with nothing else.
            ASSERT_NEAR(seeded.mesh->vertices[v].coordRef(d, 0), source.mesh->vertices[v].coordRef(d, 0), 1.0e-9)
                << "vertex " << v;
        }
    }
    for (int axis = 0; axis < 3; axis++)
    {
        EXPECT_EQ(seeded.mesh->boxScale[axis], source.mesh->boxScale[axis]);
        EXPECT_NEAR(seeded.mesh->boxLength[axis], source.mesh->boxLength[axis], 1.0e-9);
    }
    // What the set-up fixed is the flat sheet's, not the seeded one's.
    EXPECT_EQ(seeded.mesh->param.area0, flatArea0);
    EXPECT_EQ(seeded.mesh->param.area0, source.mesh->param.area0);
    EXPECT_EQ(seeded.model->boxMobility, boxMobility);
    EXPECT_NE(seeded.mesh->param.area, seeded.mesh->param.area0);
    EXPECT_NEAR(seeded.mesh->param.area, source.mesh->param.area, 1.0e-9 * source.mesh->param.area);

    // The cluster.
    EXPECT_EQ(seeded.assembly->addOrder, source.assembly->addOrder);
    EXPECT_EQ(seeded.assembly->addIteration, source.assembly->addIteration);
    EXPECT_EQ(seeded.assembly->attempts, source.assembly->attempts);
    EXPECT_EQ(seeded.mesh->scaffoldingPointActive, source.mesh->scaffoldingPointActive);
    double largestAngle = 0.0;
    for (const int i : source.assembly->addOrder)
    {
        for (int d = 0; d < 3; d++)
        {
            ASSERT_EQ(seeded.assembly->position(i)(d, 0), source.assembly->position(i)(d, 0)) << "monomer " << i;
            ASSERT_NEAR(seeded.assembly->normal(i)(d, 0), source.assembly->normal(i)(d, 0), 1.0e-10) << "monomer " << i;
        }
        largestAngle = std::max(largestAngle, angle_between(seeded.mesh->gagSubunits[i].rotation,
                                                            source.mesh->gagSubunits[i].rotation));
        if (source.mesh->scaffolding_binds_surface())
        {
            const ScaffoldSurfaceBinding &a = source.mesh->scaffoldingSurfaceBindings[i];
            const ScaffoldSurfaceBinding &b = seeded.mesh->scaffoldingSurfaceBindings[i];
            ASSERT_EQ(a.face, b.face) << "monomer " << i;
            double pa[3];
            double pb[3];
            source.mesh->surface_binding_position(a, pa);
            seeded.mesh->surface_binding_position(b, pb);
            for (int d = 0; d < 3; d++)
            {
                ASSERT_NEAR(pa[d], pb[d], 1.0e-9) << "monomer " << i;
            }
        }
    }
    EXPECT_EQ(seeded.assembly->seedFit.loggedFootPoints, source.assembly->active_count());
    EXPECT_EQ(seeded.assembly->seedFit.closestFootPoints, 0);
    // The fit minimizes over the angles about the normals, and the true
    // frames are one choice of them.
    const ProteinAssembly::SeedFit &fit = seeded.assembly->seedFit;
    EXPECT_LE(fit.energyAfterFit, fit.energyAfterGuess * (1.0 + 1.0e-12) + 1.0e-12);
    EXPECT_LE(fit.energyAfterFit, trueLatticeEnergy * (1.0 + 1.0e-9) + 1.0e-9);
    EXPECT_NEAR(seeded.assembly->lattice_energy(), fit.energyAfterFit, 1.0e-9 * (1.0 + fit.energyAfterFit));
    // The run's own frames lag the minimum by what one step relaxes.
    EXPECT_LT(largestAngle, 0.05);
    EXPECT_NEAR(seeded.mesh->param.energy.energyHarmonicBond, source.mesh->param.energy.energyHarmonicBond,
                1.0e-9 * (1.0 + source.mesh->param.energy.energyHarmonicBond));
    EXPECT_NEAR(seeded.mesh->param.energy.energyCurvature, source.mesh->param.energy.energyCurvature,
                1.0e-9 * (1.0 + source.mesh->param.energy.energyCurvature));

    // And it runs on, from where the frame was written: the rest of that
    // pass, then whole ones.
    finish_pass(seeded, frame - 1);
    for (int iteration = frame; iteration < frame + 6; iteration++)
    {
        take_step(seeded, iteration);
        finish_pass(seeded, iteration);
    }
    EXPECT_GT(seeded.assembly->active_count(), source.assembly->active_count());
    EXPECT_TRUE(std::isfinite(seeded.mesh->param.energy.energyTotal));
}

} // namespace

TEST(DynamicsSeed, TheSeedFileReturnsWhatItWasGiven)
{
    slimed::DynamicsSeed seed;
    seed.iteration = 1740087;
    seed.boxScale = {{0.957604107285, 0.957604107285, 1.0}};
    seed.vertices = {{{0.1, -2.5e-7, 3.0}}, {{1.0 / 3.0, 2.0, -1.0e3}}, {{0.0, 0.0, 0.0}}};
    seed.faces = {{{0, 1, 2}}, {{2, 1, 0}}};
    slimed::DynamicsSeedSubunit subunit;
    subunit.monomer = 626;
    subunit.addedAt = 1233;
    subunit.position[0] = 0.3827840079;
    subunit.normal[2] = 0.9972621607;
    subunit.face = 1;
    subunit.corner[0] = 2;
    subunit.corner[1] = 1;
    subunit.corner[2] = 0;
    subunit.bary[1] = 1.0 / 7.0;
    seed.subunits = {subunit, slimed::DynamicsSeedSubunit()};
    seed.attempts = 5;
    seed.accepted = 4;
    seed.rejected = 1;

    TempDirectory scratch;
    const std::string path = scratch.path() + "/seed.dat";
    ASSERT_TRUE(slimed::write_dynamics_seed(path, seed));
    slimed::DynamicsSeed back;
    ASSERT_NO_THROW(back = slimed::read_dynamics_seed(path));
    EXPECT_EQ(back.iteration, seed.iteration);
    EXPECT_EQ(back.boxScale, seed.boxScale);
    EXPECT_EQ(back.vertices, seed.vertices);
    EXPECT_EQ(back.faces, seed.faces);
    ASSERT_EQ(back.subunits.size(), 2u);
    EXPECT_EQ(back.subunits[0].monomer, 626);
    EXPECT_EQ(back.subunits[0].addedAt, 1233);
    EXPECT_EQ(back.subunits[0].position[0], subunit.position[0]);
    EXPECT_EQ(back.subunits[0].normal[2], subunit.normal[2]);
    EXPECT_EQ(back.subunits[0].face, 1);
    EXPECT_EQ(back.subunits[0].corner[0], 2);
    EXPECT_EQ(back.subunits[0].bary[1], subunit.bary[1]);
    EXPECT_EQ(back.subunits[1].face, -1);
    EXPECT_EQ(back.attempts, 5);
    EXPECT_EQ(back.accepted, 4);
    EXPECT_EQ(back.rejected, 1);

    // Comment and blank lines are skipped wherever they stand.
    const std::string bytes = read_bytes(path);
    const std::size_t afterFirstLine = bytes.find('\n') + 1;
    write_bytes(path, bytes.substr(0, afterFirstLine) + "# a note\n\n" + bytes.substr(afterFirstLine));
    ASSERT_NO_THROW(back = slimed::read_dynamics_seed(path));
    EXPECT_EQ(back.vertices, seed.vertices);

    EXPECT_FALSE(slimed::write_dynamics_seed(scratch.path() + "/no/such/folder/seed.dat", seed));
}

TEST(DynamicsSeed, AFileThatIsNotASeedIsRefused)
{
    slimed::DynamicsSeed seed;
    seed.vertices = {{{0.0, 0.0, 0.0}}, {{1.0, 0.0, 0.0}}, {{0.0, 1.0, 0.0}}};
    seed.faces = {{{0, 1, 2}}};
    TempDirectory scratch;
    const std::string path = scratch.path() + "/seed.dat";
    ASSERT_TRUE(slimed::write_dynamics_seed(path, seed));
    const std::string bytes = read_bytes(path);

    EXPECT_THROW(slimed::read_dynamics_seed(scratch.path() + "/absent.dat"), std::runtime_error);
    write_bytes(path, "SLIMED_DYNAMICS_SEED_V0\n" + bytes.substr(bytes.find('\n') + 1));
    EXPECT_THROW(slimed::read_dynamics_seed(path), std::runtime_error);
    // Cut short: in the vertices, and before the closing word.
    write_bytes(path, bytes.substr(0, bytes.find("faces") - 4));
    EXPECT_THROW(slimed::read_dynamics_seed(path), std::runtime_error);
    write_bytes(path, bytes.substr(0, bytes.rfind("end")));
    EXPECT_THROW(slimed::read_dynamics_seed(path), std::runtime_error);
    // A word where a number belongs.
    std::string wrong = bytes;
    wrong.replace(wrong.find("box ") + 4, 1, "x");
    write_bytes(path, wrong);
    EXPECT_THROW(slimed::read_dynamics_seed(path), std::runtime_error);
    write_bytes(path, bytes);
    EXPECT_NO_THROW(slimed::read_dynamics_seed(path));
}

TEST(DynamicsSeed, APeriodicFluidStateSeededFromItselfIsThatState)
{
    const OneThread one;
    expect_seeded_state_is_the_frame(with(periodic_fluid_run(current_directory()), {"maxIterations = 100"}), 30, true);
}

TEST(DynamicsSeed, AClampedStateSeededFromItselfIsThatState)
{
    const OneThread one;
    expect_seeded_state_is_the_frame(with(clamped_run(current_directory()), {"maxIterations = 100"}), 30, false);
}

TEST(DynamicsSeed, ARigidLatticeIsSeededByItsTranslation)
{
    const OneThread one;
    const Lines lines = with(clamped_run(current_directory()), {"proteinAssemblyMode = rigid", "maxIterations = 100"});
    Built source(lines);
    run_to_frame(source, 20);
    ASSERT_GE(source.assembly->active_count(), 4);
    const slimed::DynamicsSeed seed = seed_of(source, 20);
    Built seeded(lines);
    ASSERT_NO_THROW(slimed::apply_dynamics_seed(seed, *seeded.model, seeded.assembly.get()));
    EXPECT_EQ(seeded.assembly->addOrder, source.assembly->addOrder);
    EXPECT_GT(source.assembly->rigidTranslation.calculate_norm(), 0.0);
    for (int d = 0; d < 3; d++)
    {
        EXPECT_NEAR(seeded.assembly->rigidTranslation(d, 0), source.assembly->rigidTranslation(d, 0), 1.0e-9);
    }
    // Every point of the lattice moved with it, assembled or not.
    for (int i = 0; i < source.assembly->monomer_count(); i++)
    {
        for (int d = 0; d < 3; d++)
        {
            ASSERT_NEAR(seeded.assembly->position(i)(d, 0), source.assembly->position(i)(d, 0), 1.0e-9) << "monomer " << i;
        }
    }
    EXPECT_LT(seeded.assembly->seedFit.rigidMismatch, 1.0e-9);
}

TEST(DynamicsSeed, ASeedOfAnotherMeshOrLatticeIsRefused)
{
    const OneThread one;
    const Lines lines = with(periodic_fluid_run(current_directory()), {"maxIterations = 100"});
    Built source(lines);
    run_to_frame(source, 14);
    const slimed::DynamicsSeed seed = seed_of(source, 14);
    ASSERT_GE(seed.subunits.size(), 3u);
    {
        Built seeded(lines);
        slimed::DynamicsSeed other = seed;
        other.vertices.pop_back();
        EXPECT_THROW(slimed::apply_dynamics_seed(other, *seeded.model, seeded.assembly.get()), std::runtime_error);
        other = seed;
        other.faces[0] = {{0, 0, 1}};
        EXPECT_THROW(slimed::apply_dynamics_seed(other, *seeded.model, seeded.assembly.get()), std::runtime_error);
        other = seed;
        other.subunits.clear();
        EXPECT_THROW(slimed::apply_dynamics_seed(other, *seeded.model, seeded.assembly.get()), std::runtime_error);
        EXPECT_THROW(slimed::apply_dynamics_seed(seed, *seeded.model, nullptr), std::runtime_error);
        // Refused with the mesh as it was: the seed itself still goes on.
        EXPECT_NO_THROW(slimed::apply_dynamics_seed(seed, *seeded.model, seeded.assembly.get()));
    }
    {
        // A box strained along an axis that does not wrap.
        Built clamped(with(clamped_run(current_directory()), {"maxIterations = 100"}));
        run_to_frame(clamped, 14);
        slimed::DynamicsSeed strained = seed_of(clamped, 14);
        strained.boxScale[0] = 0.97;
        Built seeded(with(clamped_run(current_directory()), {"maxIterations = 100"}));
        EXPECT_THROW(slimed::apply_dynamics_seed(strained, *seeded.model, seeded.assembly.get()), std::runtime_error);
    }
    {
        // Subunits that are not a cluster grown on this lattice.
        Built seeded(lines);
        slimed::DynamicsSeed other = seed;
        other.subunits[1].monomer = other.subunits[0].monomer;
        EXPECT_THROW(seeded.assembly->load_seed(other), std::runtime_error);
        other = seed;
        other.subunits[2].monomer = seeded.assembly->monomer_count();
        EXPECT_THROW(seeded.assembly->load_seed(other), std::runtime_error);
        other = seed;
        // The cluster's first two monomers the other way round still grow
        // from one another; a monomer far from all the others does not.
        int far = -1;
        for (int i = 0; i < seeded.assembly->monomer_count() && far < 0; i++)
        {
            bool touches = false;
            for (const slimed::DynamicsSeedSubunit &subunit : seed.subunits)
            {
                touches = touches || subunit.monomer == i;
                for (const int j : seeded.assembly->bonds[i])
                {
                    touches = touches || j == subunit.monomer;
                }
            }
            if (!touches)
            {
                far = i;
            }
        }
        ASSERT_GE(far, 0);
        other.subunits.back().monomer = far;
        EXPECT_THROW(seeded.assembly->load_seed(other), std::runtime_error);
    }
}

TEST(DynamicsSeed, ARunSeededFromAFrameOfAnotherStartsThereAndGrowsAsItDid)
{
    const OneThread one;
    const Lines run = periodic_fluid_run(current_directory());
    TempDirectory whole;
    ASSERT_NO_THROW(run_whole(whole.path(), run, 42));
    dynamics_flush_output_files();

    // The frame of iteration 21 (frames every 7), out of the run's files.
    slimed::DynamicsSeed seed;
    ASSERT_NO_THROW(seed = seed_from_outputs(whole.path(), 21, 7));
    ASSERT_GE(seed.subunits.size(), 6u);
    EXPECT_NE(seed.boxScale[0], 1.0);
    TempDirectory seededRun;
    ASSERT_TRUE(slimed::write_dynamics_seed(seededRun.path() + "/seed.dat", seed));
    {
        WorkingDirectory in(seededRun.path());
        write_params(with(run, {"seedStateFile = seed.dat", "maxIterations = 42"}));
        ASSERT_NO_THROW(run_dynamics_flat("input"));
        dynamics_flush_output_files();
    }

    // Its logs start at the seed's iteration, with the frame's state...
    const std::vector<std::string> first = split(lines_of(seededRun.path() + "/inputassembly.csv").at(1), ',');
    const std::vector<std::string> then = row_of(whole.path() + "/inputassembly.csv", 21);
    ASSERT_FALSE(then.empty());
    EXPECT_EQ(first.at(0), "21");
    EXPECT_EQ(first.at(1), then.at(1)); // active
    EXPECT_EQ(first.at(2), then.at(2)); // attempts
    // E_bond, from positions written with 8 and 10 digits; E_lattice, from
    // fitted frames: not above the run's own, and close to it.
    EXPECT_NEAR(std::stod(first.at(5)), std::stod(then.at(5)), 1.0e-4 * (1.0 + std::stod(then.at(5))));
    EXPECT_LE(std::stod(first.at(6)), std::stod(then.at(6)) * (1.0 + 1.0e-6) + 1.0e-9);
    EXPECT_NEAR(std::stod(first.at(6)), std::stod(then.at(6)), 0.02 * (1.0 + std::stod(then.at(6))));
    const std::vector<std::string> firstBox = split(lines_of(seededRun.path() + "/inputbox.csv").at(1), ',');
    const std::vector<std::string> thenBox = row_of(whole.path() + "/inputbox.csv", 21);
    EXPECT_EQ(firstBox.at(0), "21");
    EXPECT_EQ(firstBox.at(2), thenBox.at(2)); // scaleX, digit for digit
    // The frame area is recomputed from scales read back at their printed
    // digits, so its own last digit can round either way.
    EXPECT_NEAR(std::stod(firstBox.at(8)), std::stod(thenBox.at(8)), 1.0e-10 * std::stod(thenBox.at(8)));
    // ... the control points of that frame, to the digits it was written with...
    const std::vector<std::string> firstFrame = split(lines_of(seededRun.path() + "/meshpointinput.csv").at(0), ',');
    const std::vector<std::string> thenFrame = split(lines_of(whole.path() + "/meshpointinput.csv").at(3), ',');
    ASSERT_EQ(firstFrame.size(), thenFrame.size());
    for (std::size_t k = 0; k < firstFrame.size(); k++)
    {
        ASSERT_NEAR(std::stod(firstFrame[k]), std::stod(thenFrame[k]), 1.0e-6 * (1.0 + std::fabs(std::stod(thenFrame[k]))))
            << "coordinate " << k;
    }
    // ... and its connectivity.
    ASSERT_TRUE(file_exists(seededRun.path() + "/inputface_21.csv"));
    std::vector<std::array<int, 3>> written;
    for (const std::string &line : lines_of(seededRun.path() + "/inputface_21.csv"))
    {
        const std::vector<std::string> corners = split(line, ',');
        written.push_back({{std::stoi(corners.at(0)), std::stoi(corners.at(1)), std::stoi(corners.at(2))}});
    }
    EXPECT_EQ(written, seed.faces);
    EXPECT_EQ(read_bytes(seededRun.path() + "/inputface.csv"), read_bytes(seededRun.path() + "/inputface_21.csv"));

    // Frames at 21, 28, 35 and 42, a row of EnergyForce.csv for the seed and
    // one per step, and the subunits the other run had at each frame: the
    // schedule and the choice of the next monomer do not depend on the noise.
    EXPECT_EQ(count_lines(seededRun.path() + "/meshpointinput.csv"), 4);
    EXPECT_EQ(count_lines(seededRun.path() + "/inputbox.csv"), 1 + 4);
    EXPECT_EQ(count_lines(seededRun.path() + "/EnergyForce.csv"), 1 + 1 + 21);
    for (const int iteration : {28, 35, 42})
    {
        const std::vector<std::string> a = row_of(whole.path() + "/inputassembly.csv", iteration);
        const std::vector<std::string> b = row_of(seededRun.path() + "/inputassembly.csv", iteration);
        ASSERT_FALSE(a.empty());
        ASSERT_FALSE(b.empty()) << "no row at " << iteration;
        EXPECT_EQ(a.at(1), b.at(1)) << "active at " << iteration;
        EXPECT_EQ(a.at(14), b.at(14)) << "last monomer added at " << iteration;
        EXPECT_TRUE(std::isfinite(std::stod(b.at(5))));
    }
    EXPECT_FALSE(file_exists(seededRun.path() + "/run.ckpt"));
}

TEST(DynamicsSeed, ASeededRunCheckpointsAndRestartsLikeAnyOther)
{
    const OneThread one;
    const Lines run = periodic_fluid_run(current_directory());
    TempDirectory source;
    ASSERT_NO_THROW(run_whole(source.path(), run, 21));
    dynamics_flush_output_files();
    slimed::DynamicsSeed seed;
    ASSERT_NO_THROW(seed = seed_from_outputs(source.path(), 14, 7));

    const Lines seededLines = with(run, {"seedStateFile = seed.dat"});
    TempDirectory whole;
    TempDirectory pieces;
    ASSERT_TRUE(slimed::write_dynamics_seed(whole.path() + "/seed.dat", seed));
    ASSERT_TRUE(slimed::write_dynamics_seed(pieces.path() + "/seed.dat", seed));
    ASSERT_NO_THROW(run_whole(whole.path(), seededLines, 50));
    // The restarts read the checkpoint and not the seed, which the input
    // still names: stops right after the seed (15), on a frame (28), between.
    ASSERT_NO_THROW(run_in_pieces(pieces.path(), seededLines, {15, 28, 37, 50}));
    expect_same_outputs(whole.path(), pieces.path());
    EXPECT_EQ(count_lines(whole.path() + "/EnergyForce.csv"), 1 + 1 + 36);
}

TEST(DynamicsSeed, ASeedThatCannotBeUsedStopsTheRunBeforeItWritesAnything)
{
    const OneThread one;
    const Lines run = periodic_fluid_run(current_directory());
    TempDirectory source;
    ASSERT_NO_THROW(run_whole(source.path(), run, 14));
    dynamics_flush_output_files();
    slimed::DynamicsSeed seed;
    ASSERT_NO_THROW(seed = seed_from_outputs(source.path(), 14, 7));

    TempDirectory scratch;
    WorkingDirectory in(scratch.path());
    // No such file.
    write_params(with(run, {"seedStateFile = seed.dat", "maxIterations = 30"}));
    EXPECT_THROW(run_dynamics_flat("input"), std::runtime_error);
    // Not a seed.
    write_bytes("seed.dat", "x,y,z\n0,0,0\n");
    EXPECT_THROW(run_dynamics_flat("input"), std::runtime_error);
    // A seed at or past the run's last iteration.
    ASSERT_TRUE(slimed::write_dynamics_seed("seed.dat", seed));
    write_params(with(run, {"seedStateFile = seed.dat", "maxIterations = 14"}));
    EXPECT_THROW(run_dynamics_flat("input"), std::runtime_error);
    // With a feature the seed does not carry.
    write_params(with(run, {"seedStateFile = seed.dat", "maxIterations = 30", "vertexMoveEnabled = true"}));
    EXPECT_THROW(run_dynamics_flat("input"), std::runtime_error);
    EXPECT_EQ(files_in("."), (std::vector<std::string>{"input.params", "seed.dat"}));

    // The seed of another mesh is found out after the set-up, and before
    // any output of the seeded run.
    slimed::DynamicsSeed other = seed;
    other.vertices.pop_back();
    ASSERT_TRUE(slimed::write_dynamics_seed("seed.dat", other));
    write_params(with(run, {"seedStateFile = seed.dat", "maxIterations = 30"}));
    EXPECT_THROW(run_dynamics_flat("input"), std::runtime_error);
    for (const std::string &name : files_in("."))
    {
        EXPECT_TRUE(name == "input.params" || name == "seed.dat" || name == "inputEdgeFlips.csv" ||
                    name.find("external") != std::string::npos)
            << name;
    }
}
