#include "test_sphere_mesh.hpp"

/**
 * The sphere is the second mesh SLIMED builds for itself. These tests check
 * the generator on its own (counts, valences, closure, orientation, edge
 * uniformity, radius), the mesh it gives the energy (area, volume and the
 * bending energy of a sphere, 8 pi kappa), the two parameters that ask for
 * it, and that the volume constraint -- which only a closed mesh can carry --
 * reaches the Brownian step.
 */

namespace
{
const double kPi = 3.14159265358979323846;

void configure_vesicle(Param &param, double radius, double lFace)
{
    param.VERBOSE_MODE = false;
    param.boundaryCondition = BoundaryType::Mixed;
    param.surfaceSolver = "iterative";
    param.isSphere = true;
    param.radius = radius;
    param.lFace = lFace;
    param.kCurv = 83.4;
    param.KBT = 4.17;
    param.uSurf = 250.0;
    param.uVol = 0.0;
    param.isGlobalConstraint = true;
    param.usingRpi = false;
    param.isEnergyHarmonicBondIncluded = false;
    param.inPlaneDynamicsEnabled = true;
}

/// A vesicle set up and evaluated the way run_dynamics_flat() does.
struct Vesicle
{
    Param param;
    std::unique_ptr<DynamicMesh> mesh;

    Vesicle(double radius, double lFace, double uVol)
    {
        configure_vesicle(param, radius, lFace);
        param.uVol = uVol;
        mesh.reset(new DynamicMesh(param));
        setup_mesh_from_parameters(*mesh);
        mesh->calculate_element_area_volume();
        mesh->sum_membrane_area_and_volume(mesh->param.area0, mesh->param.vol0);
        mesh->update_previous_coord_for_vertex();
        mesh->update_reference_coord_from_previous_coord();
        mesh->Compute_Energy_And_Force();
    }
};

class SphereScratchDirectory
{
public:
    SphereScratchDirectory()
    {
        char cwd[4096];
        if (getcwd(cwd, sizeof cwd) == nullptr)
        {
            throw std::runtime_error("getcwd failed");
        }
        previous_ = cwd;
        const char *tmp = std::getenv("TMPDIR");
        std::string pattern = std::string(tmp ? tmp : "/tmp") + "/slimed_sphere_XXXXXX";
        std::vector<char> buffer(pattern.begin(), pattern.end());
        buffer.push_back('\0');
        if (mkdtemp(buffer.data()) == nullptr)
        {
            throw std::runtime_error("mkdtemp failed");
        }
        path_ = buffer.data();
        if (chdir(path_.c_str()) != 0)
        {
            throw std::runtime_error("chdir failed");
        }
    }

    ~SphereScratchDirectory()
    {
        if (chdir(previous_.c_str()) == 0)
        {
            std::system(("rm -rf '" + path_ + "'").c_str());
        }
    }

private:
    std::string previous_;
    std::string path_;
};

double norm3(const std::vector<double> &p)
{
    return std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
}
} // namespace

TEST(SphereMeshTest, FrequencyPutsOneVertexOnEveryLatticeCell)
{
    // 4 pi R^2 / ((sqrt(3)/2) lFace^2) vertices wanted, 10 n^2 + 2 available.
    EXPECT_EQ(slimed::sphere_mesh_frequency(30.0, 5.0), 7);
    EXPECT_EQ(slimed::sphere_mesh_frequency(50.0, 5.0), 12);
    EXPECT_EQ(slimed::sphere_mesh_frequency(50.0, 10.0), 6);
    // Never below the icosahedron itself.
    EXPECT_EQ(slimed::sphere_mesh_frequency(1.0, 100.0), 1);
    EXPECT_THROW(slimed::sphere_mesh_frequency(0.0, 5.0), std::invalid_argument);
    EXPECT_THROW(slimed::sphere_mesh_frequency(30.0, -1.0), std::invalid_argument);
    EXPECT_THROW(slimed::build_sphere_mesh(std::nan(""), 5.0), std::invalid_argument);
}

TEST(SphereMeshTest, IsAClosedOutwardIcosphereOfUniformEdges)
{
    for (const double lFace : {10.0, 5.0, 3.0})
    {
        const double radius = 30.0;
        const slimed::SphereMeshData sphere = slimed::build_sphere_mesh(radius, lFace);
        const int n = sphere.frequency;
        ASSERT_EQ(n, slimed::sphere_mesh_frequency(radius, lFace));
        ASSERT_EQ(static_cast<int>(sphere.vertices.size()), 10 * n * n + 2) << lFace;
        ASSERT_EQ(static_cast<int>(sphere.faces.size()), 20 * n * n) << lFace;

        // Every directed edge once, and its reverse once: closed, manifold,
        // consistently wound.
        std::map<std::pair<int, int>, int> directed;
        std::vector<int> valence(sphere.vertices.size(), 0);
        for (const std::vector<int> &face : sphere.faces)
        {
            for (int k = 0; k < 3; k++)
            {
                directed[std::make_pair(face[k], face[(k + 1) % 3])]++;
                valence[face[k]]++;
            }
        }
        EXPECT_EQ(static_cast<int>(directed.size()), 60 * n * n) << lFace;
        double shortest = 1.0e300;
        double longest = 0.0;
        for (const auto &edge : directed)
        {
            EXPECT_EQ(edge.second, 1);
            EXPECT_EQ(directed.count(std::make_pair(edge.first.second, edge.first.first)), 1u);
            const std::vector<double> &a = sphere.vertices[edge.first.first];
            const std::vector<double> &b = sphere.vertices[edge.first.second];
            const double length = norm3({a[0] - b[0], a[1] - b[1], a[2] - b[2]});
            shortest = std::min(shortest, length);
            longest = std::max(longest, length);
        }

        // Twelve corners at valence 5, the rest at 6.
        int fives = 0;
        for (const int v : valence)
        {
            EXPECT_TRUE(v == 5 || v == 6) << v;
            fives += (v == 5);
        }
        EXPECT_EQ(fives, 12) << lFace;

        // The relaxed net: the shortest edges, the five at each valence-5
        // corner, are 0.85 of the mean and the longest 1.1, where the plain
        // projection spreads them by 1.26. The mean is the target to within
        // the rounding of the frequency.
        EXPECT_GT(shortest, 0.82 * sphere.meanEdgeLength) << lFace;
        EXPECT_LT(longest, 1.15 * sphere.meanEdgeLength) << lFace;
        EXPECT_LT(longest / shortest, 1.26) << lFace;
        EXPECT_NEAR(sphere.meanEdgeLength, lFace, 0.5 * lFace / n + 0.02 * lFace) << lFace;

        // Outward: the signed volume of the control polyhedron is positive.
        double volume = 0.0;
        for (const std::vector<int> &face : sphere.faces)
        {
            const std::vector<double> &a = sphere.vertices[face[0]];
            const std::vector<double> &b = sphere.vertices[face[1]];
            const std::vector<double> &c = sphere.vertices[face[2]];
            volume += (a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) +
                       a[2] * (b[0] * c[1] - b[1] * c[0])) /
                      6.0;
        }
        EXPECT_GT(volume, 0.9 * 4.0 / 3.0 * kPi * radius * radius * radius) << lFace;

        // Control vertices all on one sphere, a little outside the radius
        // asked for: the limit surface lies inside its control net.
        for (const std::vector<double> &vertex : sphere.vertices)
        {
            EXPECT_NEAR(norm3(vertex), sphere.controlRadius, 1.0e-9);
        }
        EXPECT_GT(sphere.controlRadius, radius);
        // Half the vertex and half its ring, which sits lower by
        // R (1 - cos(edge / R)): the limit surface is edge^2 / (4 R) inside.
        EXPECT_NEAR(sphere.controlRadius - radius,
                    sphere.meanEdgeLength * sphere.meanEdgeLength / (4.0 * radius),
                    0.1 * sphere.meanEdgeLength * sphere.meanEdgeLength / (4.0 * radius));
    }
}

TEST(SphereMeshTest, IsTheSameMeshEveryTime)
{
    const slimed::SphereMeshData first = slimed::build_sphere_mesh(25.0, 5.0);
    const slimed::SphereMeshData second = slimed::build_sphere_mesh(25.0, 5.0);
    ASSERT_EQ(first.vertices.size(), second.vertices.size());
    for (std::size_t v = 0; v < first.vertices.size(); v++)
    {
        for (int axis = 0; axis < 3; axis++)
        {
            EXPECT_EQ(first.vertices[v][axis], second.vertices[v][axis]);
        }
    }
    EXPECT_EQ(first.faces, second.faces);
}

TEST(SphereMeshTest, LimitSurfaceHasTheSpheresAreaVolumeAndBendingEnergy)
{
    const double radius = 30.0;
    Vesicle vesicle(radius, 5.0, 0.0);
    const Param &param = vesicle.mesh->param;

    // No vertex is a ghost, an image or clamped.
    for (const Vertex &vertex : vesicle.mesh->vertices)
    {
        EXPECT_FALSE(vertex.isGhost);
        EXPECT_FALSE(vertex.is_fixed());
        EXPECT_FALSE(vertex.is_periodic_image());
    }
    for (const Face &face : vesicle.mesh->faces)
    {
        EXPECT_FALSE(face.isGhost);
    }

    EXPECT_NEAR(param.area0, 4.0 * kPi * radius * radius, 0.01 * 4.0 * kPi * radius * radius);
    EXPECT_NEAR(param.vol0, 4.0 / 3.0 * kPi * radius * radius * radius,
                0.015 * 4.0 / 3.0 * kPi * radius * radius * radius);
    // (kappa / 2) (2 H)^2 over the sphere is 8 pi kappa whatever the radius.
    EXPECT_NEAR(param.energy.energyCurvature, 8.0 * kPi * param.kCurv, 0.03 * 8.0 * kPi * param.kCurv);
}

TEST(SphereMeshTest, ParametersAskForIt)
{
    SphereScratchDirectory scratch;
    {
        std::ofstream params("input.params");
        params << "boundaryType = Mixed\n"
                  "isSphere = true\n"
                  "rSphere = 42.5\n"
                  "lFace = 5.0\n";
    }
    Param param;
    EXPECT_FALSE(param.isSphere);
    testing::internal::CaptureStdout();
    import_param_file(param, "input.params");
    testing::internal::GetCapturedStdout();
    EXPECT_TRUE(param.isSphere);
    EXPECT_DOUBLE_EQ(param.radius, 42.5);

    Param bad;
    testing::internal::CaptureStdout();
    EXPECT_THROW(import_kv_string("rSphere", "-3", bad), std::runtime_error);
    EXPECT_THROW(import_kv_string("rSphere", "abc", bad), std::runtime_error);
    EXPECT_THROW(import_kv_string("isSphere", "yes", bad), std::runtime_error);
    testing::internal::GetCapturedStdout();
}

TEST(SphereMeshTest, IsRefusedWithoutThePerVertexBoundaryOrWithMeshFiles)
{
    {
        Param param;
        configure_vesicle(param, 20.0, 5.0);
        param.boundaryCondition = BoundaryType::Periodic;
        Mesh mesh(param);
        EXPECT_THROW(setup_mesh_from_parameters(mesh), std::runtime_error);
    }
    {
        Param param;
        configure_vesicle(param, 20.0, 5.0);
        param.meshVerticesFile = "vertices.csv";
        param.meshFacesFile = "faces.csv";
        Mesh mesh(param);
        EXPECT_THROW(setup_mesh_from_parameters(mesh), std::runtime_error);
    }
    {
        // And with both right, the plain Mesh the minimizer uses sets up too.
        Param param;
        configure_vesicle(param, 20.0, 5.0);
        Mesh mesh(param);
        testing::internal::CaptureStdout();
        EXPECT_NO_THROW(setup_mesh_from_parameters(mesh));
        testing::internal::GetCapturedStdout();
        EXPECT_EQ(static_cast<int>(mesh.vertices.size()),
                  10 * slimed::sphere_mesh_frequency(20.0, 5.0) * slimed::sphere_mesh_frequency(20.0, 5.0) + 2);
    }
}

/**
 * The volume constraint in the step. A vesicle whose target volume is a
 * tenth above its own is pushed outward by the constraint and by nothing
 * else: with the noise off, one step raises the volume when the constraint
 * is on and leaves it when it is off -- the sphere is the bending minimum
 * and sits at its area target.
 *
 * The step sums its forces in two places, one for each setting of
 * fdtConsistentSurfaceUpdate, so both are run. A uniform push is the same on
 * the control points as on the limit surface, and the bounds hold for both.
 */
TEST(SphereMeshTest, VolumeConstraintForceReachesTheBrownianStep)
{
    const auto volume_after_one_step = [](double uVol, bool fdtConsistent) {
        testing::internal::CaptureStdout();
        Vesicle vesicle(20.0, 5.0, uVol);
        DynamicMesh &mesh = *vesicle.mesh;
        mesh.param.timeStep = 0.001;
        mesh.param.diffConst = 1.0;
        mesh.param.fdtConsistentSurfaceUpdate = fdtConsistent;
        const double before = mesh.param.vol0;
        mesh.param.vol0 = 1.1 * before;
        mesh.Compute_Energy_And_Force();

        Record record(4);
        DynamicModel model(mesh, record);
        model.randScaleConst = 0.0;
        mesh.update_vertices_mat_with_vector();
        mesh.apply_mesh_to_surface();
        model.next_step();
        mesh.apply_surface_to_mesh();
        mesh.postprocess_boundary();
        mesh.update_vertices_vector_with_mat();

        mesh.calculate_element_area_volume();
        double area = 0.0;
        double volume = 0.0;
        mesh.sum_membrane_area_and_volume(area, volume);
        testing::internal::GetCapturedStdout();
        return volume / before;
    };

    for (const bool fdtConsistent : {true, false})
    {
        SCOPED_TRACE(fdtConsistent ? "fdtConsistentSurfaceUpdate = true" : "fdtConsistentSurfaceUpdate = false");
        const double off = volume_after_one_step(0.0, fdtConsistent);
        const double on = volume_after_one_step(10.0, fdtConsistent);
        // Off, what moves the volume is the discrete sphere's own residual
        // bending force, fifty times smaller.
        EXPECT_NEAR(off, 1.0, 2.0e-5);
        // p = uVol (V0 - V) / V0 = 0.91 pN/nm^2 on every vertex's 21 nm^2,
        // times D dt / kT: 5e-3 nm outward on a 20 nm sphere, 7e-4 of its
        // volume.
        EXPECT_GT(on, 1.0 + 3.0e-4);
        EXPECT_LT(on, 1.0 + 2.0e-3);
    }
}

/// The driver end to end: a short thermal run of a vesicle with the volume
/// held, which stays a vesicle and stays where it was built.
TEST(SphereMeshTest, AShortVesicleRunStaysCentredAndKeepsItsVolume)
{
    SphereScratchDirectory scratch;
    {
        std::ofstream params("input.params");
        params << "boundaryType = Mixed\n"
                  "surfaceSolver = iterative\n"
                  "isSphere = true\n"
                  "rSphere = 20.0\n"
                  "lFace = 5.0\n"
                  "c0Membrane = 0.0\n"
                  "kcMembraneBending = 83.4\n"
                  "usMembraneStretching = 250.0\n"
                  "setRelaxAreaToDefault = true\n"
                  "uvVolumeConstraint = 50.0\n"
                  "isGlobalConstraint = true\n"
                  "KBT = 4.17\n"
                  "maxIterations = 200\n"
                  "timeStep = 0.001\n"
                  "diffConst = 1.0\n"
                  "randomSeed = 20261214\n"
                  "meshpointOutput = true\n"
                  "meshpointOutputInterval = 100\n"
                  "inPlaneDynamicsEnabled = true\n"
                  "edgeSpringEnabled = true\n"
                  "edgeTetherShape = flat\n"
                  "edgeTetherMinRatio = 0.7\n"
                  "edgeTetherMaxRatio = 1.75\n"
                  "edgeSpringConstant = 83.4\n"
                  "triangleShapeEnabled = true\n"
                  "triangleShapeMinAltitudeRatio = 0.4\n"
                  "triangleShapeConstant = 83.4\n"
                  "creaseWallEnabled = true\n"
                  "creaseWallAngle = 60.0\n"
                  "creaseWallConstant = 500.0\n"
                  "edgeFlipEnabled = true\n"
                  "edgeFlipAttemptRate = 0.5\n"
                  "edgeFlipMinValence = 4\n"
                  "edgeFlipMaxValence = 8\n"
                  "isEnergyHarmonicBondIncluded = false\n"
                  "VERBOSE_MODE = false\n";
    }
    testing::internal::CaptureStdout();
    testing::internal::CaptureStderr();
    ASSERT_NO_THROW(run_dynamics_flat("./input"));
    testing::internal::GetCapturedStdout();
    const std::string err = testing::internal::GetCapturedStderr();
    EXPECT_EQ(err.find("diverged"), std::string::npos) << err;

    // The final control net: still centred on the origin, still 20 nm.
    std::ifstream in("./inputvertex_final.csv");
    ASSERT_TRUE(in.good());
    std::string line;
    double centre[3] = {0.0, 0.0, 0.0};
    double meanRadius = 0.0;
    int count = 0;
    while (std::getline(in, line))
    {
        if (line.empty())
        {
            continue;
        }
        std::stringstream row(line);
        std::string cell;
        double p[3] = {0.0, 0.0, 0.0};
        for (int axis = 0; axis < 3 && std::getline(row, cell, ','); axis++)
        {
            p[axis] = std::stod(cell);
        }
        for (int axis = 0; axis < 3; axis++)
        {
            centre[axis] += p[axis];
        }
        meanRadius += std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        count++;
    }
    const int frequency = slimed::sphere_mesh_frequency(20.0, 5.0);
    ASSERT_EQ(count, 10 * frequency * frequency + 2);
    for (int axis = 0; axis < 3; axis++)
    {
        EXPECT_NEAR(centre[axis] / count, 0.0, 0.5);
    }
    EXPECT_NEAR(meanRadius / count, 20.0, 1.0);
}
