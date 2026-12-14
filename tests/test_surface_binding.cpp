#include "test_surface_binding.hpp"

#include <cerrno>
#include <cstring>
#include <ftw.h>
#include <unistd.h>

/**
 * The scaffolding bond to a point of the limit surface. What can go wrong,
 * and the gate for each:
 *
 *  - the surface evaluated at an arbitrary barycentric point might not be the
 *    surface the energy is integrated over: the child layout of Stam's
 *    recursion or of the multi-extraordinary split might be read wrongly.
 *    Valence 6 pushed through the recursion must be the box spline; the
 *    surface must be continuous across every edge and corner of a flipped
 *    mesh, whichever face it is evaluated from; a corner must land on the
 *    limit mask.
 *  - the closest-point search might return something that is not the foot of
 *    the perpendicular, or stop in the wrong face.
 *  - the force might not be the gradient of the energy, or not sum to the
 *    reaction on the lattice.
 *  - a flip might leave a point bound to a triangle that no longer exists,
 *    or with the weights of a control net that has changed; a rejected trial
 *    might not put the bindings back; the trial's energy might leave the
 *    bond out.
 *  - and the thing it is for: on a mesh coarser than the lattice, monomers
 *    must stop sharing a vertex.
 */

namespace
{

struct MeshFixture
{
    std::vector<std::vector<double>> vertices;
    std::vector<std::vector<int>> faces;
};

/// A closed icosphere: twelve valence-5 vertices from the start, curved, and
/// closed so every face carries a patch.
MeshFixture build_icosphere(int level, double radius)
{
    const double phi = (1.0 + std::sqrt(5.0)) / 2.0;
    std::vector<std::array<double, 3>> points = {
        {{-1, phi, 0}}, {{1, phi, 0}},  {{-1, -phi, 0}}, {{1, -phi, 0}},
        {{0, -1, phi}}, {{0, 1, phi}},  {{0, -1, -phi}}, {{0, 1, -phi}},
        {{phi, 0, -1}}, {{phi, 0, 1}},  {{-phi, 0, -1}}, {{-phi, 0, 1}}};
    std::vector<std::array<int, 3>> triangles = {
        {{0, 11, 5}}, {{0, 5, 1}},  {{0, 1, 7}},   {{0, 7, 10}}, {{0, 10, 11}},
        {{1, 5, 9}},  {{5, 11, 4}}, {{11, 10, 2}}, {{10, 7, 6}}, {{7, 1, 8}},
        {{3, 9, 4}},  {{3, 4, 2}},  {{3, 2, 6}},   {{3, 6, 8}},  {{3, 8, 9}},
        {{4, 9, 5}},  {{2, 4, 11}}, {{6, 2, 10}},  {{8, 6, 7}},  {{9, 8, 1}}};
    const auto onSphere = [](std::array<double, 3> p) {
        const double n = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        return std::array<double, 3>{{p[0] / n, p[1] / n, p[2] / n}};
    };
    for (auto &p : points)
    {
        p = onSphere(p);
    }
    for (int step = 0; step < level; step++)
    {
        std::map<std::pair<int, int>, int> midpoint;
        const auto edgePoint = [&](int a, int b) {
            const std::pair<int, int> key = (a < b) ? std::make_pair(a, b) : std::make_pair(b, a);
            const auto found = midpoint.find(key);
            if (found != midpoint.end())
            {
                return found->second;
            }
            const int index = static_cast<int>(points.size());
            points.push_back(onSphere({{0.5 * (points[a][0] + points[b][0]),
                                        0.5 * (points[a][1] + points[b][1]),
                                        0.5 * (points[a][2] + points[b][2])}}));
            midpoint.emplace(key, index);
            return index;
        };
        std::vector<std::array<int, 3>> refined;
        for (const std::array<int, 3> &t : triangles)
        {
            const int ab = edgePoint(t[0], t[1]);
            const int bc = edgePoint(t[1], t[2]);
            const int ca = edgePoint(t[2], t[0]);
            refined.push_back({{t[0], ab, ca}});
            refined.push_back({{ab, t[1], bc}});
            refined.push_back({{ca, bc, t[2]}});
            refined.push_back({{ab, bc, ca}});
        }
        triangles = refined;
    }
    MeshFixture fixture;
    for (const std::array<double, 3> &p : points)
    {
        fixture.vertices.push_back({radius * p[0], radius * p[1], radius * p[2]});
    }
    for (const std::array<int, 3> &t : triangles)
    {
        fixture.faces.push_back({t[0], t[1], t[2]});
    }
    return fixture;
}

const double kRadius = 30.0;

void configure_sphere(Param &param)
{
    param.VERBOSE_MODE = false;
    param.boundaryCondition = BoundaryType::Fixed;
    param.kCurv = 83.4;
    param.KBT = 4.17;
    param.usingRpi = false;
    param.isGlobalConstraint = true;
    param.uSurf = 250.0;
    param.uVol = 0.0;
    param.area0 = 1.0;
    param.vol0 = 0.0;
    param.randomSeed = 20261130u;
    param.timeStep = 1.0;
    param.edgeFlipEnabled = true;
    param.edgeFlipMinValence = 4;
    param.edgeFlipMaxValence = 8;
    param.edgeFlipInterval = 1;
    param.edgeFlipAttemptRate = 0.05;
    param.scaffoldingBindingSite = "surface";
    param.scaffoldingBondSigned = false;
    param.lbond = 4.0;
    param.springConst = 4.5;
}

void build_sphere(Mesh &mesh, Param &param, int level)
{
    const MeshFixture fixture = build_icosphere(level, kRadius);
    mesh.setup_from_vertices_faces(fixture.vertices, fixture.faces);
    mesh.update_previous_coord_for_vertex();
    mesh.update_reference_coord_from_previous_coord();
    mesh.calculate_element_area_volume();
    double area = 0.0;
    double volume = 0.0;
    mesh.sum_membrane_area_and_volume(area, volume);
    param.area0 = area;
    mesh.Compute_Energy_And_Force();
}

/// Flip every admissible edge a fixed pseudo-random pass offers, so the mesh
/// carries valences 4 to 8 and faces with two and three extraordinary corners.
int scramble(Mesh &mesh, int attempts, std::uint64_t seed)
{
    std::mt19937_64 rng(seed);
    int flipped = 0;
    for (int n = 0; n < attempts; n++)
    {
        const int iEdge = static_cast<int>(rng() % mesh.edges.size());
        if (mesh.edges[iEdge].flippable && mesh.edge_flip_is_admissible(iEdge))
        {
            mesh.flip_edge(iEdge);
            flipped++;
        }
    }
    return flipped;
}

std::array<double, 3> surface_point(const Mesh &mesh, int iFace, const double bary[3])
{
    ScaffoldSurfaceBinding binding;
    mesh.place_surface_binding(binding, iFace, bary);
    EXPECT_TRUE(mesh.fill_surface_binding(binding)) << "face " << iFace;
    std::array<double, 3> x{{0.0, 0.0, 0.0}};
    mesh.surface_binding_position(binding, x.data());
    return x;
}

double distance(const std::array<double, 3> &a, const std::array<double, 3> &b)
{
    return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) +
                     (a[2] - b[2]) * (a[2] - b[2]));
}

/// Scaffolding points hovering outside the sphere, one over each of the
/// listed faces' centroids, all active (the mask is left empty).
void hover_points_over_faces(Mesh &mesh, Param &param, const std::vector<int> &faceList, double height)
{
    param.isEnergyHarmonicBondIncluded = true;
    param.scaffoldingPoints.clear();
    for (const int iFace : faceList)
    {
        const double centre[3] = {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};
        const std::array<double, 3> x = surface_point(mesh, iFace, centre);
        const double r = std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
        Matrix point(3, 1);
        for (int axis = 0; axis < 3; axis++)
        {
            point.set(axis, 0, x[axis] * (r + height) / r);
        }
        param.scaffoldingPoints.push_back(point);
    }
    mesh.set_scaffolding_vertices_correspondence();
}

} // namespace

// ---- the evaluator ---------------------------------------------------------

TEST(LimitSurfacePoint, ValenceSixThroughTheRecursionIsTheBoxSpline)
{
    const slimed::LimitSurfaceEvaluator &evaluator = slimed::LimitSurfaceEvaluator::instance();
    std::mt19937_64 rng(11);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    const double dir1[3] = {-1.0, 1.0, 0.0};
    const double dir2[3] = {-1.0, 0.0, 1.0};
    for (int trial = 0; trial < 400; trial++)
    {
        // Half of the samples crowd d4, where the recursion runs deep.
        double a = uniform(rng);
        double b = uniform(rng);
        if (a + b > 1.0)
        {
            a = 1.0 - a;
            b = 1.0 - b;
        }
        const double shrink = (trial % 2 == 0) ? 1.0 : std::pow(0.5, trial % 15);
        const double lambda[3] = {1.0 - shrink * (a + b), shrink * a, shrink * b};
        slimed::LimitPointWeights direct;
        slimed::LimitPointWeights recursed;
        evaluator.evaluate_single(6, lambda, dir1, dir2, direct);
        evaluator.evaluate_single(6, lambda, dir1, dir2, recursed, true);
        ASSERT_EQ(direct.nControl, 12);
        ASSERT_EQ(recursed.nControl, 12);
        for (int k = 0; k < 12; k++)
        {
            EXPECT_NEAR(recursed.value[k], direct.value[k], 1e-12) << "trial " << trial << " column " << k;
            EXPECT_NEAR(recursed.dB1[k], direct.dB1[k], 1e-9) << "trial " << trial << " column " << k;
            EXPECT_NEAR(recursed.dB2[k], direct.dB2[k], 1e-9) << "trial " << trial << " column " << k;
        }
    }
}

TEST(LimitSurfacePoint, WeightsSumToOneAndDerivativesAreTheirDifferences)
{
    const slimed::LimitSurfaceEvaluator &evaluator = slimed::LimitSurfaceEvaluator::instance();
    std::mt19937_64 rng(12);
    std::uniform_real_distribution<double> uniform(0.05, 0.9);
    const double dir1[3] = {-1.0, 1.0, 0.0};
    const double dir2[3] = {-1.0, 0.0, 1.0};
    for (int valence = kMinIrregularValence; valence <= kMaxIrregularValence; valence++)
    {
        for (int trial = 0; trial < 60; trial++)
        {
            double a = uniform(rng);
            double b = uniform(rng);
            if (a + b > 0.95)
            {
                a *= 0.5;
                b *= 0.5;
            }
            const double lambda[3] = {1.0 - a - b, a, b};
            slimed::LimitPointWeights at;
            evaluator.evaluate_single(valence, lambda, dir1, dir2, at);
            ASSERT_EQ(at.nControl, valence + 6);
            double sum = 0.0;
            double sum1 = 0.0;
            double sum2 = 0.0;
            for (int k = 0; k < at.nControl; k++)
            {
                sum += at.value[k];
                sum1 += at.dB1[k];
                sum2 += at.dB2[k];
            }
            EXPECT_NEAR(sum, 1.0, 1e-12) << "valence " << valence;
            EXPECT_NEAR(sum1, 0.0, 1e-10) << "valence " << valence;
            EXPECT_NEAR(sum2, 0.0, 1e-10) << "valence " << valence;

            const double h = 1.0e-6;
            const double plus1[3] = {lambda[0] - h, lambda[1] + h, lambda[2]};
            const double minus1[3] = {lambda[0] + h, lambda[1] - h, lambda[2]};
            const double plus2[3] = {lambda[0] - h, lambda[1], lambda[2] + h};
            const double minus2[3] = {lambda[0] + h, lambda[1], lambda[2] - h};
            slimed::LimitPointWeights p1, m1, p2, m2;
            evaluator.evaluate_single(valence, plus1, dir1, dir2, p1);
            evaluator.evaluate_single(valence, minus1, dir1, dir2, m1);
            evaluator.evaluate_single(valence, plus2, dir1, dir2, p2);
            evaluator.evaluate_single(valence, minus2, dir1, dir2, m2);
            for (int k = 0; k < at.nControl; k++)
            {
                EXPECT_NEAR(at.dB1[k], (p1.value[k] - m1.value[k]) / (2.0 * h), 2e-6)
                    << "valence " << valence << " column " << k;
                EXPECT_NEAR(at.dB2[k], (p2.value[k] - m2.value[k]) / (2.0 * h), 2e-6)
                    << "valence " << valence << " column " << k;
            }
        }
    }
}

// ---- the surface on a mesh -------------------------------------------------

TEST(LimitSurfacePoint, TheSurfaceIsContinuousAcrossEveryEdgeAndCornerOfAFlippedMesh)
{
    Param param;
    configure_sphere(param);
    Mesh mesh(param);
    build_sphere(mesh, param, 2);
    ASSERT_GT(scramble(mesh, 400, 5), 50);

    int nRegular = 0;
    int nSingle = 0;
    int nMulti = 0;
    for (int iFace = 0; iFace < static_cast<int>(mesh.faces.size()); iFace++)
    {
        ASSERT_TRUE(mesh.face_carries_limit_surface(iFace)) << "face " << iFace;
        nRegular += mesh.faces[iFace].patchKind == PatchKind::Regular;
        nSingle += mesh.faces[iFace].patchKind == PatchKind::SingleExtraordinary;
        nMulti += mesh.faces[iFace].patchKind == PatchKind::MultiExtraordinary;
    }
    ASSERT_GT(nRegular, 0);
    ASSERT_GT(nSingle, 0);
    ASSERT_GT(nMulti, 0);

    // Corners: every face around a vertex puts it on the limit mask,
    // x/2 + sum(neighbours) / (2 N).
    for (int v = 0; v < static_cast<int>(mesh.vertices.size()); v++)
    {
        const Vertex &vertex = mesh.vertices[v];
        const int valence = static_cast<int>(vertex.adjacentVertices.size());
        std::array<double, 3> mask{{0.0, 0.0, 0.0}};
        for (int axis = 0; axis < 3; axis++)
        {
            mask[axis] = 0.5 * vertex.coord(axis, 0);
            for (const int neighbour : vertex.adjacentVertices)
            {
                mask[axis] += 0.5 / valence * mesh.vertices[neighbour].coord(axis, 0);
            }
        }
        for (const int iFace : vertex.adjacentFaces)
        {
            double bary[3] = {0.0, 0.0, 0.0};
            for (int k = 0; k < 3; k++)
            {
                if (mesh.faces[iFace].adjacentVertices[k] == v)
                {
                    bary[k] = 1.0;
                }
            }
            EXPECT_LT(distance(surface_point(mesh, iFace, bary), mask), 1e-10)
                << "vertex " << v << " (valence " << valence << ") from face " << iFace;
        }
    }

    // Edges: the two faces on an edge agree along all of it, close to the
    // corners included.
    for (const MeshEdge &edge : mesh.edges)
    {
        if (edge.is_boundary())
        {
            continue;
        }
        for (const double t : {1.0e-7, 0.003, 0.2, 0.5, 0.61, 0.97, 1.0 - 1.0e-5})
        {
            std::array<double, 3> seen[2];
            for (int side = 0; side < 2; side++)
            {
                double bary[3] = {0.0, 0.0, 0.0};
                for (int k = 0; k < 3; k++)
                {
                    const int corner = mesh.faces[edge.face[side]].adjacentVertices[k];
                    if (corner == edge.v[0])
                    {
                        bary[k] = 1.0 - t;
                    }
                    else if (corner == edge.v[1])
                    {
                        bary[k] = t;
                    }
                }
                seen[side] = surface_point(mesh, edge.face[side], bary);
            }
            EXPECT_LT(distance(seen[0], seen[1]), 1e-9)
                << "edge " << edge.v[0] << "-" << edge.v[1] << " at " << t;
        }
    }
}

TEST(LimitSurfacePoint, TheClosestPointIsTheFootOfThePerpendicular)
{
    Param param;
    configure_sphere(param);
    Mesh mesh(param);
    build_sphere(mesh, param, 2);
    // A few dozen flips: extraordinary vertices of every kind, on a surface
    // that is still a (dented) sphere. Flipping half the edges of a mesh
    // whose vertices stay on a sphere creases it until "the closest point"
    // has several answers.
    ASSERT_GT(scramble(mesh, 60, 6), 10);

    std::mt19937_64 rng(21);
    std::normal_distribution<double> normal(0.0, 1.0);
    for (int trial = 0; trial < 200; trial++)
    {
        double n[3] = {normal(rng), normal(rng), normal(rng)};
        const double norm = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        const double target[3] = {(kRadius + 5.0) * n[0] / norm, (kRadius + 5.0) * n[1] / norm,
                                  (kRadius + 5.0) * n[2] / norm};
        ScaffoldSurfaceBinding binding;
        ASSERT_TRUE(mesh.closest_surface_binding(target, binding));
        double x[3];
        mesh.surface_binding_position(binding, x);
        const double r[3] = {target[0] - x[0], target[1] - x[1], target[2] - x[2]};
        const double gap = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
        // The surface is a slightly shrunken sphere: the foot is a little
        // more than 5 nm below, and close to radially below.
        EXPECT_GT(gap, 4.5);
        EXPECT_LT(gap, 9.0);

        // Nothing nearby on the surface is closer: sample the bound face and
        // its neighbours.
        for (const int corner : mesh.faces[binding.face].adjacentVertices)
        {
            for (const int iFace : mesh.vertices[corner].adjacentFaces)
            {
                for (const std::array<double, 3> &sample :
                     {std::array<double, 3>{{1.0 / 3, 1.0 / 3, 1.0 / 3}}, std::array<double, 3>{{0.6, 0.2, 0.2}},
                      std::array<double, 3>{{0.2, 0.6, 0.2}}, std::array<double, 3>{{0.2, 0.2, 0.6}},
                      std::array<double, 3>{{0.5, 0.5, 0.0}}, std::array<double, 3>{{0.0, 0.5, 0.5}},
                      std::array<double, 3>{{1.0, 0.0, 0.0}}})
                {
                    const std::array<double, 3> y = surface_point(mesh, iFace, sample.data());
                    const double other = std::sqrt((target[0] - y[0]) * (target[0] - y[0]) +
                                                   (target[1] - y[1]) * (target[1] - y[1]) +
                                                   (target[2] - y[2]) * (target[2] - y[2]));
                    EXPECT_GE(other, gap - 1e-7) << "trial " << trial << " face " << iFace;
                }
            }
        }

        // Interior foot points are stationary: the residual is normal to
        // both tangents.
        if (binding.bary[0] > 1e-3 && binding.bary[1] > 1e-3 && binding.bary[2] > 1e-3)
        {
            slimed::LimitPointWeights weights;
            ASSERT_TRUE(mesh.limit_surface_weights(binding.face, binding.bary, weights));
            double t1[3] = {0.0, 0.0, 0.0};
            double t2[3] = {0.0, 0.0, 0.0};
            for (int k = 0; k < weights.nControl; k++)
            {
                const Matrix &coord = mesh.vertices[mesh.faces[binding.face].oneRingVertices[k]].coord;
                for (int axis = 0; axis < 3; axis++)
                {
                    t1[axis] += weights.dB1[k] * coord(axis, 0);
                    t2[axis] += weights.dB2[k] * coord(axis, 0);
                }
            }
            const double len1 = std::sqrt(t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
            const double len2 = std::sqrt(t2[0] * t2[0] + t2[1] * t2[1] + t2[2] * t2[2]);
            EXPECT_LT(std::fabs(r[0] * t1[0] + r[1] * t1[1] + r[2] * t1[2]) / (gap * len1), 1e-6);
            EXPECT_LT(std::fabs(r[0] * t2[0] + r[1] * t2[1] + r[2] * t2[2]) / (gap * len2), 1e-6);
        }
    }
}

TEST(LimitSurfacePoint, TangentsOnAFlippedMeshMatchFiniteDifferences)
{
    Param param;
    configure_sphere(param);
    Mesh mesh(param);
    build_sphere(mesh, param, 2);
    ASSERT_GT(scramble(mesh, 400, 5), 50);
    std::mt19937_64 rng(31);
    std::uniform_real_distribution<double> uniform(0.02, 0.96);
    const double h = 1.0e-6;
    for (int iFace = 0; iFace < static_cast<int>(mesh.faces.size()); iFace++)
    {
        for (int trial = 0; trial < 6; trial++)
        {
            double a = uniform(rng);
            double b = uniform(rng);
            if (a + b > 0.97)
            {
                a *= 0.5;
                b *= 0.5;
            }
            const double bary[3] = {1.0 - a - b, a, b};
            slimed::LimitPointWeights weights;
            ASSERT_TRUE(mesh.limit_surface_weights(iFace, bary, weights));
            double t1[3] = {0.0, 0.0, 0.0};
            double t2[3] = {0.0, 0.0, 0.0};
            for (int k = 0; k < weights.nControl; k++)
            {
                const Matrix &coord = mesh.vertices[mesh.faces[iFace].oneRingVertices[k]].coord;
                for (int axis = 0; axis < 3; axis++)
                {
                    t1[axis] += weights.dB1[k] * coord(axis, 0);
                    t2[axis] += weights.dB2[k] * coord(axis, 0);
                }
            }
            const double p1[3] = {bary[0] - h, bary[1] + h, bary[2]};
            const double m1[3] = {bary[0] + h, bary[1] - h, bary[2]};
            const double p2[3] = {bary[0] - h, bary[1], bary[2] + h};
            const double m2[3] = {bary[0] + h, bary[1], bary[2] - h};
            const std::array<double, 3> xp1 = surface_point(mesh, iFace, p1);
            const std::array<double, 3> xm1 = surface_point(mesh, iFace, m1);
            const std::array<double, 3> xp2 = surface_point(mesh, iFace, p2);
            const std::array<double, 3> xm2 = surface_point(mesh, iFace, m2);
            for (int axis = 0; axis < 3; axis++)
            {
                EXPECT_NEAR(t1[axis], (xp1[axis] - xm1[axis]) / (2.0 * h), 2e-4)
                    << "face " << iFace << " kind " << static_cast<int>(mesh.faces[iFace].patchKind)
                    << " valences " << mesh.faces[iFace].patchValence[0] << mesh.faces[iFace].patchValence[1]
                    << mesh.faces[iFace].patchValence[2] << " at " << bary[0] << "," << bary[1];
                EXPECT_NEAR(t2[axis], (xp2[axis] - xm2[axis]) / (2.0 * h), 2e-4)
                    << "face " << iFace << " kind " << static_cast<int>(mesh.faces[iFace].patchKind);
            }
        }
    }
}

// ---- the bond --------------------------------------------------------------

TEST(SurfaceBinding, TheKeysParse)
{
    Param param;
    EXPECT_EQ(param.scaffoldingBindingSite, "surface");
    EXPECT_TRUE(import_kv_string("scaffoldingBindingSite", "vertex", param));
    EXPECT_EQ(param.scaffoldingBindingSite, "vertex");
    EXPECT_EQ(param.scaffoldingBindingResolution, 0);
    EXPECT_TRUE(import_kv_string("scaffoldingBindingSite", "surface", param));
    EXPECT_EQ(param.scaffoldingBindingSite, "surface");
    EXPECT_TRUE(import_kv_string("scaffoldingBindingResolution", "4", param));
    EXPECT_EQ(param.scaffoldingBindingResolution, 4);
    EXPECT_THROW(import_kv_string("scaffoldingBindingSite", "edge", param), std::runtime_error);
    EXPECT_THROW(import_kv_string("scaffoldingBindingResolution", "-1", param), std::runtime_error);
}

TEST(SurfaceBinding, TheForceIsTheGradientAndBalancesTheReaction)
{
    Param param;
    configure_sphere(param);
    Mesh mesh(param);
    build_sphere(mesh, param, 2);
    ASSERT_GT(scramble(mesh, 300, 7), 50);

    std::vector<int> faceList;
    for (int iFace = 0; iFace < static_cast<int>(mesh.faces.size()); iFace += 7)
    {
        faceList.push_back(iFace);
    }
    hover_points_over_faces(mesh, param, faceList, 5.5); // stretched: rest length 4
    // Tilt the points so the bonds are not all radial.
    for (std::size_t i = 0; i < param.scaffoldingPoints.size(); i++)
    {
        param.scaffoldingPoints[i].set(0, 0, param.scaffoldingPoints[i](0, 0) + 0.7 * std::sin(1.0 + i));
        param.scaffoldingPoints[i].set(1, 0, param.scaffoldingPoints[i](1, 0) + 0.7 * std::cos(2.0 * i));
    }
    mesh.set_scaffolding_vertices_correspondence();
    for (const ScaffoldSurfaceBinding &binding : mesh.scaffoldingSurfaceBindings)
    {
        ASSERT_GE(binding.face, 0);
    }

    const double energy = mesh.refresh_scaffolding_bond_forces();
    EXPECT_GT(energy, 1.0);

    // Action and reaction, force and torque.
    double force[3] = {0.0, 0.0, 0.0};
    double torque[3] = {0.0, 0.0, 0.0};
    for (const Vertex &vertex : mesh.vertices)
    {
        const double f[3] = {vertex.force.forceHarmonicBond(0, 0), vertex.force.forceHarmonicBond(1, 0),
                             vertex.force.forceHarmonicBond(2, 0)};
        const double x[3] = {vertex.coord(0, 0), vertex.coord(1, 0), vertex.coord(2, 0)};
        for (int axis = 0; axis < 3; axis++)
        {
            force[axis] += f[axis];
        }
        torque[0] += x[1] * f[2] - x[2] * f[1];
        torque[1] += x[2] * f[0] - x[0] * f[2];
        torque[2] += x[0] * f[1] - x[1] * f[0];
    }
    for (std::size_t i = 0; i < param.scaffoldingPoints.size(); i++)
    {
        const Matrix &f = mesh.forceOnScaffoldingPoints[i];
        const Matrix &x = param.scaffoldingPoints[i];
        for (int axis = 0; axis < 3; axis++)
        {
            force[axis] += f(axis, 0);
        }
        torque[0] += x(1, 0) * f(2, 0) - x(2, 0) * f(1, 0);
        torque[1] += x(2, 0) * f(0, 0) - x(0, 0) * f(2, 0);
        torque[2] += x(0, 0) * f(1, 0) - x(1, 0) * f(0, 0);
    }
    for (int axis = 0; axis < 3; axis++)
    {
        EXPECT_NEAR(force[axis], 0.0, 1e-9) << "axis " << axis;
        EXPECT_NEAR(torque[axis], 0.0, 1e-7) << "axis " << axis;
    }

    // The nodal force is minus the gradient: at the bindings as they stand,
    // and -- the envelope theorem -- with the foot points re-found.
    std::vector<std::array<double, 3>> nodal(mesh.vertices.size());
    for (std::size_t v = 0; v < mesh.vertices.size(); v++)
    {
        for (int axis = 0; axis < 3; axis++)
        {
            nodal[v][axis] = mesh.vertices[v].force.forceHarmonicBond(axis, 0);
        }
    }
    std::vector<int> all(param.scaffoldingPoints.size());
    for (std::size_t i = 0; i < all.size(); i++)
    {
        all[i] = static_cast<int>(i);
    }
    const std::vector<ScaffoldSurfaceBinding> bindings = mesh.scaffoldingSurfaceBindings;
    const double h = 1.0e-5;
    int checked = 0;
    for (const int v : {bindings[0].control[0], bindings[1].control[2], bindings[3].control[5],
                        bindings[4].control[1]})
    {
        for (int axis = 0; axis < 3; axis++)
        {
            const double original = mesh.vertices[v].coord(axis, 0);
            double held[2];
            double refound[2];
            for (int side = 0; side < 2; side++)
            {
                mesh.vertices[v].coord.set(axis, 0, original + (side == 0 ? h : -h));
                mesh.scaffoldingSurfaceBindings = bindings;
                held[side] = mesh.scaffolding_bond_energy_of_points(all);
                mesh.set_scaffolding_vertices_correspondence();
                refound[side] = mesh.scaffolding_bond_energy_of_points(all);
            }
            mesh.vertices[v].coord.set(axis, 0, original);
            EXPECT_NEAR(-(held[0] - held[1]) / (2.0 * h), nodal[v][axis], 1e-6)
                << "vertex " << v << " axis " << axis;
            EXPECT_NEAR(-(refound[0] - refound[1]) / (2.0 * h), nodal[v][axis], 1e-4)
                << "vertex " << v << " axis " << axis << " (foot points re-found)";
            checked++;
        }
    }
    EXPECT_EQ(checked, 12);
}

TEST(SurfaceBinding, TheResolutionSnapsToTheBarycentricLattice)
{
    Param param;
    configure_sphere(param);
    param.scaffoldingBindingResolution = 4;
    Mesh mesh(param);
    build_sphere(mesh, param, 2);
    std::vector<int> faceList;
    for (int iFace = 0; iFace < static_cast<int>(mesh.faces.size()); iFace += 5)
    {
        faceList.push_back(iFace);
    }
    hover_points_over_faces(mesh, param, faceList, 4.0);
    for (std::size_t i = 0; i < param.scaffoldingPoints.size(); i++)
    {
        param.scaffoldingPoints[i].set(0, 0, param.scaffoldingPoints[i](0, 0) + 1.3 * std::sin(1.0 + i));
    }
    mesh.set_scaffolding_vertices_correspondence();
    for (const ScaffoldSurfaceBinding &binding : mesh.scaffoldingSurfaceBindings)
    {
        ASSERT_GE(binding.face, 0);
        double sum = 0.0;
        for (int k = 0; k < 3; k++)
        {
            const double scaled = 4.0 * binding.bary[k];
            EXPECT_NEAR(scaled, std::round(scaled), 1e-12);
            sum += binding.bary[k];
        }
        EXPECT_NEAR(sum, 1.0, 1e-12);
    }
}

// ---- edge flips ------------------------------------------------------------

namespace
{
/// Every bound point's weights must be those of its face's control net as
/// the mesh has it now: a stale binding names a control net that is gone.
void expect_bindings_current(const Mesh &mesh)
{
    for (std::size_t i = 0; i < mesh.scaffoldingSurfaceBindings.size(); i++)
    {
        const ScaffoldSurfaceBinding &binding = mesh.scaffoldingSurfaceBindings[i];
        ASSERT_GE(binding.face, 0) << "point " << i;
        ASSERT_TRUE(mesh.face_carries_limit_surface(binding.face)) << "point " << i;
        ScaffoldSurfaceBinding fresh = binding;
        ASSERT_TRUE(mesh.fill_surface_binding(fresh));
        ASSERT_EQ(fresh.nControl, binding.nControl) << "point " << i;
        // Vertex by vertex: the same control net may be listed from another
        // corner after a flip was tried and undone.
        std::map<int, double> expected;
        for (int k = 0; k < fresh.nControl; k++)
        {
            expected[fresh.control[k]] += fresh.weight[k];
        }
        double sum = 0.0;
        std::map<int, double> held;
        for (int k = 0; k < binding.nControl; k++)
        {
            held[binding.control[k]] += binding.weight[k];
            sum += binding.weight[k];
        }
        ASSERT_EQ(held.size(), expected.size()) << "point " << i;
        for (const auto &entry : expected)
        {
            ASSERT_TRUE(held.count(entry.first)) << "point " << i << " lost control " << entry.first;
            EXPECT_NEAR(held[entry.first], entry.second, 1e-12) << "point " << i << " control " << entry.first;
        }
        EXPECT_NEAR(sum, 1.0, 1e-12);
        EXPECT_GE(std::min(binding.bary[0], std::min(binding.bary[1], binding.bary[2])), -1e-12);
    }
}
} // namespace

TEST(SurfaceBinding, ATrialFlipPricesTheBondAndPutsTheBindingsBack)
{
    Param param;
    configure_sphere(param);
    Mesh mesh(param);
    build_sphere(mesh, param, 2);
    std::vector<int> faceList(mesh.faces.size());
    for (std::size_t i = 0; i < faceList.size(); i++)
    {
        faceList[i] = static_cast<int>(i);
    }
    hover_points_over_faces(mesh, param, faceList, 5.0);
    mesh.Compute_Energy_And_Force();

    int priced = 0;
    for (int iEdge = 0; iEdge < static_cast<int>(mesh.edges.size()) && priced < 40; iEdge += 3)
    {
        if (!mesh.edges[iEdge].flippable)
        {
            continue;
        }
        const std::vector<ScaffoldSurfaceBinding> before = mesh.scaffoldingSurfaceBindings;
        const std::vector<int> verticesBefore = param.scaffoldingPoints_correspondingVertexIndex;
        EdgeFlipDelta delta;
        if (!mesh.evaluate_edge_flip(iEdge, delta))
        {
            continue;
        }
        // Put back, to the bit.
        ASSERT_EQ(before.size(), mesh.scaffoldingSurfaceBindings.size());
        for (std::size_t i = 0; i < before.size(); i++)
        {
            const ScaffoldSurfaceBinding &now = mesh.scaffoldingSurfaceBindings[i];
            ASSERT_EQ(now.face, before[i].face);
            ASSERT_EQ(now.nControl, before[i].nControl);
            for (int k = 0; k < 3; k++)
            {
                ASSERT_EQ(now.bary[k], before[i].bary[k]);
            }
            for (int k = 0; k < now.nControl; k++)
            {
                ASSERT_EQ(now.control[k], before[i].control[k]);
                ASSERT_EQ(now.weight[k], before[i].weight[k]);
            }
        }
        EXPECT_EQ(verticesBefore, param.scaffoldingPoints_correspondingVertexIndex);

        // The bond term of the trial is the bond energy of the whole
        // lattice after the flip minus before.
        std::vector<int> all(param.scaffoldingPoints.size());
        for (std::size_t i = 0; i < all.size(); i++)
        {
            all[i] = static_cast<int>(i);
        }
        const double energyBefore = mesh.scaffolding_bond_energy_of_points(all);
        const std::vector<int> patch = mesh.flip_patch_faces(iEdge);
        const ScaffoldFlipCarry carry = mesh.scaffolding_prepare_flip(patch);
        ASSERT_GE(carry.points.size(), patch.size()); // one point hovers over every face
        const long long version = mesh.topologyVersion;
        mesh.flip_edge(iEdge);
        mesh.scaffolding_carry_after_flip(carry, mesh.edges[iEdge].face[0], mesh.edges[iEdge].face[1]);
        expect_bindings_current(mesh);
        const double energyAfter = mesh.scaffolding_bond_energy_of_points(all);
        EXPECT_NEAR(delta.scaffolding, energyAfter - energyBefore, 1e-9) << "edge " << iEdge;
        EXPECT_NEAR(delta.energy,
                    delta.bending + delta.regularization + delta.areaConstraint + delta.volumeConstraint +
                        delta.scaffolding,
                    1e-9);
        // The carried points stay where they were, as far as a changed
        // surface lets them: well inside a fraction of an edge.
        for (std::size_t n = 0; n < carry.points.size(); n++)
        {
            double now[3];
            mesh.surface_binding_position(mesh.scaffoldingSurfaceBindings[carry.points[n]], now);
            const double moved = std::sqrt(std::pow(now[0] - carry.position[n][0], 2) +
                                           std::pow(now[1] - carry.position[n][1], 2) +
                                           std::pow(now[2] - carry.position[n][2], 2));
            EXPECT_LT(moved, 3.0) << "point " << carry.points[n] << " at edge " << iEdge;
        }
        mesh.flip_edge(iEdge);
        mesh.scaffolding_restore_after_flip(carry);
        mesh.topologyVersion = version;
        priced++;
    }
    EXPECT_GE(priced, 20);
}

TEST(SurfaceBinding, ASweepLeavesEveryBindingOnTheTriangulationItMade)
{
    Param param;
    configure_sphere(param);
    param.edgeFlipAttemptRate = 0.3;
    Mesh mesh(param);
    build_sphere(mesh, param, 2);
    std::vector<int> faceList(mesh.faces.size());
    for (std::size_t i = 0; i < faceList.size(); i++)
    {
        faceList[i] = static_cast<int>(i);
    }
    hover_points_over_faces(mesh, param, faceList, 4.0);
    mesh.Compute_Energy_And_Force();

    // A material bond (bound once) as well as the closest-point one.
    for (const int rebind : {1, 0})
    {
        param.proteinAssemblyRebindInterval = rebind;
        long long accepted = 0;
        for (long long iteration = 0; iteration < 12; iteration++)
        {
            std::vector<std::array<double, 3>> was(mesh.scaffoldingSurfaceBindings.size());
            for (std::size_t i = 0; i < was.size(); i++)
            {
                mesh.surface_binding_position(mesh.scaffoldingSurfaceBindings[i], was[i].data());
            }
            const EdgeFlipSweepStats stats = mesh.edge_flip_sweep(iteration + 100 * rebind, nullptr);
            accepted += stats.accepted;
            ASSERT_NO_FATAL_FAILURE(expect_bindings_current(mesh));
            for (std::size_t i = 0; i < was.size(); i++)
            {
                std::array<double, 3> now;
                mesh.surface_binding_position(mesh.scaffoldingSurfaceBindings[i], now.data());
                EXPECT_LT(distance(now, was[i]), 4.0) << "point " << i << " jumped in a sweep";
            }
            mesh.Compute_Energy_And_Force_After_Flips();
        }
        EXPECT_GT(accepted, 5) << "no flips landed with rebind interval " << rebind;
    }
}

// ---- what it is for --------------------------------------------------------

namespace
{
const char *const kSample25 = "data/sample_csv/GagR50S_25.csv";

/// A clamped sheet much coarser than the 4 nm lattice.
void configure_coarse_sheet(Param &param, const std::string &site)
{
    param.VERBOSE_MODE = false;
    param.sideX = 200.0;
    param.sideY = 200.0;
    param.lFace = 20.0;
    param.kCurv = 83.4;
    param.KBT = 4.17;
    param.uSurf = 250.0;
    param.uVol = 0.0;
    param.isGlobalConstraint = true;
    param.usingRpi = false;
    param.randomSeed = 20261130u;
    param.timeStep = 1.0e-2;
    param.diffConst = 1.0 / 16.0;
    param.surfaceSolver = "iterative";
    param.boundaryCondition = BoundaryType::Mixed;
    param.boundaryConditionX = BoundaryType::Fixed;
    param.boundaryConditionY = BoundaryType::Fixed;
    param.fixedBoundaryRings = 2;
    param.scaffoldingFileName = kSample25;
    param.scaffoldingBondSigned = false;
    param.scaffoldingBindingSite = site;
    param.proteinAssemblyEnabled = true;
    param.proteinAssemblyMode = "rigid";
    param.proteinAssemblyFirstMonomer = 12;
    param.proteinAssemblyAddInterval = 1;
    param.proteinAssemblySelection = "nearest";
}

struct CoarseFixture
{
    Param param;
    std::unique_ptr<DynamicMesh> mesh;
    std::unique_ptr<ProteinAssembly> assembly;

    explicit CoarseFixture(const std::string &site, int resolution = 0)
    {
        configure_coarse_sheet(param, site);
        param.scaffoldingBindingResolution = resolution;
        mesh.reset(new DynamicMesh(param));
        setup_mesh_from_parameters(*mesh);
        for (Vertex &vertex : mesh->vertices)
        {
            vertex.coord.set(2, 0, 10.0);
        }
        assembly.reset(new ProteinAssembly(*mesh));
        assembly->setup();
        mesh->calculate_element_area_volume();
        mesh->sum_membrane_area_and_volume(mesh->param.area0, mesh->param.vol0);
        mesh->param.vol0 = 0.0;
        mesh->update_previous_coord_for_vertex();
        mesh->update_reference_coord_from_previous_coord();
        mesh->Compute_Energy_And_Force();
        mesh->update_previous_force_for_vertex();
        mesh->update_vertices_mat_with_vector();
        mesh->apply_mesh_to_surface();
        int iteration = 1;
        while (!assembly->complete() && iteration < 1000)
        {
            if (assembly->addition_due(iteration))
            {
                assembly->attempt_addition(iteration);
            }
            iteration++;
        }
    }
};
} // namespace

TEST(SurfaceBinding, OnACoarseMeshEveryMonomerGetsItsOwnFootPoint)
{
    // The 25-mer is 16 nm across; the mesh has 20 nm between control points.
    // Bonded to vertices the whole lattice hangs from one or two of them.
    CoarseFixture vertexBound("vertex");
    ASSERT_TRUE(vertexBound.assembly->complete());
    std::map<int, int> sharing;
    for (const int v : vertexBound.param.scaffoldingPoints_correspondingVertexIndex)
    {
        ASSERT_GE(v, 0);
        sharing[v]++;
    }
    EXPECT_LE(sharing.size(), 4u) << "the fixture is meant to make monomers share vertices";

    // Bonded to the surface every monomer is tied to the point of the
    // membrane above it.
    CoarseFixture surfaceBound("surface");
    ASSERT_TRUE(surfaceBound.assembly->complete());
    const Mesh &mesh = *surfaceBound.mesh;
    ASSERT_EQ(mesh.scaffoldingSurfaceBindings.size(), surfaceBound.param.scaffoldingPoints.size());
    for (std::size_t i = 0; i < mesh.scaffoldingSurfaceBindings.size(); i++)
    {
        const ScaffoldSurfaceBinding &binding = mesh.scaffoldingSurfaceBindings[i];
        ASSERT_GE(binding.face, 0);
        double foot[3];
        mesh.surface_binding_position(binding, foot);
        const Matrix &p = surfaceBound.param.scaffoldingPoints[i];
        // The sheet is flat at z = 10, and so is its limit surface. The
        // foot is found by comparing squared distances, so it is good to
        // about the square root of the rounding of a 9 nm gap.
        EXPECT_NEAR(foot[0], p(0, 0), 1e-6) << "monomer " << i;
        EXPECT_NEAR(foot[1], p(1, 0), 1e-6) << "monomer " << i;
        EXPECT_NEAR(foot[2], 10.0, 1e-9) << "monomer " << i;
    }
    for (std::size_t i = 0; i < mesh.scaffoldingSurfaceBindings.size(); i++)
    {
        for (std::size_t j = 0; j < i; j++)
        {
            double a[3];
            double b[3];
            mesh.surface_binding_position(mesh.scaffoldingSurfaceBindings[i], a);
            mesh.surface_binding_position(mesh.scaffoldingSurfaceBindings[j], b);
            EXPECT_GT(std::hypot(a[0] - b[0], a[1] - b[1]), 3.0) << "monomers " << i << " and " << j;
        }
    }

    // And the lattice no longer feels a force that is the mesh's doing: the
    // in-plane pull of a bond to a far-off vertex is gone.
    double inPlaneVertex = 0.0;
    double inPlaneSurface = 0.0;
    vertexBound.mesh->refresh_scaffolding_bond_forces();
    surfaceBound.mesh->refresh_scaffolding_bond_forces();
    for (std::size_t i = 0; i < surfaceBound.param.scaffoldingPoints.size(); i++)
    {
        inPlaneVertex += std::hypot(vertexBound.mesh->forceOnScaffoldingPoints[i](0, 0),
                                    vertexBound.mesh->forceOnScaffoldingPoints[i](1, 0));
        inPlaneSurface += std::hypot(surfaceBound.mesh->forceOnScaffoldingPoints[i](0, 0),
                                     surfaceBound.mesh->forceOnScaffoldingPoints[i](1, 0));
    }
    EXPECT_GT(inPlaneVertex, 1.0);
    EXPECT_LT(inPlaneSurface, 1e-4);
}

TEST(SurfaceBinding, TheBondReachesTheBrownianStepThroughItsControlPoints)
{
    CoarseFixture f("surface");
    // Stretch every bond.
    for (Matrix &point : f.param.scaffoldingPoints)
    {
        point.set(2, 0, point(2, 0) - 2.0);
    }
    f.mesh->set_scaffolding_vertices_correspondence();
    f.mesh->Compute_Energy_And_Force();
    double pull = 0.0;
    double reaction = 0.0;
    for (const Vertex &vertex : f.mesh->vertices)
    {
        pull += vertex.force.forceHarmonicBond(2, 0);
    }
    for (const Matrix &force : f.mesh->forceOnScaffoldingPoints)
    {
        reaction += force(2, 0);
    }
    EXPECT_LT(pull, -10.0);
    EXPECT_NEAR(pull + reaction, 0.0, 1e-9);

    Record record(10);
    DynamicModel model(*f.mesh, record);
    model.iteration = 0;
    f.mesh->apply_mesh_to_surface();
    model.next_step();
    const ScaffoldSurfaceBinding &binding = f.mesh->scaffoldingSurfaceBindings[12];
    ASSERT_GE(binding.face, 0);
    for (int k = 0; k < binding.nControl; k++)
    {
        const Vertex &v = f.mesh->vertices[binding.control[k]];
        const double expected =
            v.force.forceCurvature(2, 0) + v.force.forceArea(2, 0) + v.force.forceHarmonicBond(2, 0);
        EXPECT_NEAR(model.nodalForce(binding.control[k], 2), expected, 1e-12);
    }
}

namespace
{
int count_file_lines(const std::string &path)
{
    std::ifstream in(path);
    std::string line;
    int n = 0;
    while (std::getline(in, line))
    {
        n++;
    }
    return n;
}

int remove_entry(const char *path, const struct stat *, int, struct FTW *)
{
    return std::remove(path);
}

class Scratch
{
public:
    Scratch()
    {
        char buffer[64];
        std::strcpy(buffer, "/tmp/slimed_surface_XXXXXX");
        if (mkdtemp(buffer) == nullptr)
        {
            throw std::runtime_error(std::string("mkdtemp failed: ") + std::strerror(errno));
        }
        path_ = buffer;
        char cwd[4096];
        if (getcwd(cwd, sizeof(cwd)) == nullptr)
        {
            throw std::runtime_error("getcwd failed");
        }
        original_ = cwd;
        if (chdir(path_.c_str()) != 0)
        {
            throw std::runtime_error("chdir failed");
        }
    }
    ~Scratch()
    {
        if (chdir(original_.c_str()) != 0)
        {
            return;
        }
        nftw(path_.c_str(), remove_entry, 16, FTW_DEPTH | FTW_PHYS);
    }
    const std::string &original() const { return original_; }

private:
    std::string path_;
    std::string original_;
};
} // namespace

TEST(SurfaceBinding, TheDriverRunsAFluidSheetWithSurfaceBoundMonomers)
{
    Scratch scratch;
    const std::string repo = scratch.original();
    std::ofstream params("input.params");
    params << "boundaryType = Mixed\n"
              "boundaryTypeX = Fixed\n"
              "boundaryTypeY = Fixed\n"
              "fixedBoundaryRings = 2\n"
              "surfaceSolver = iterative\n"
              "lFace = 10.0\n"
              "isFlat = true\n"
              "sideX = 120.0\n"
              "sideY = 120.0\n"
              "kcMembraneBending = 83.4\n"
              "usMembraneStretching = 250.0\n"
              "uvVolumeConstraint = 0.0\n"
              "isGlobalConstraint = true\n"
              "setRelaxAreaToDefault = true\n"
              "KBT = 4.17\n"
              "maxIterations = 60\n"
              "timeStep = 0.005\n"
              "diffConst = 0.25\n"
              "meshpointOutput = true\n"
              "meshpointOutputInterval = 20\n"
              "usingRpi = false\n"
              "scaffoldingFileName = " << repo << "/data/sample_csv/GagR50S_25.csv\n"
              "scaffoldingBondSigned = false\n"
              "scaffoldingBindingSite = surface\n"
              "proteinAssemblyEnabled = true\n"
              "proteinAssemblyMode = rigid\n"
              "proteinAssemblyFirstMonomer = 12\n"
              "proteinAssemblyAddInterval = 1\n"
              "proteinAssemblySelection = nearest\n"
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
              "edgeFlipAttemptRate = 20.0\n"
              "edgeFlipMinValence = 5\n"
              "edgeFlipMaxValence = 7\n"
              "VERBOSE_MODE = false\n";
    params.close();
    ASSERT_NO_THROW(run_dynamics_flat("input"));
    // header, the seed's frame, then 20, 40 (25, complete since 24) and 60.
    EXPECT_EQ(count_file_lines("inputproteins.csv"), 1 + 1 + 20 + 25 + 25);
    std::ifstream proteins("inputproteins.csv");
    std::string header;
    std::getline(proteins, header);
    EXPECT_NE(header.find(",face,v0,v1,v2,b0,b1,b2,bound_x,bound_y,bound_z"), std::string::npos);
    // Every row of the last frame is bound to a face, and its bond is finite.
    std::string line;
    std::string last;
    while (std::getline(proteins, line))
    {
        last = line;
    }
    std::vector<std::string> fields;
    std::stringstream stream(last);
    std::string field;
    while (std::getline(stream, field, ','))
    {
        fields.push_back(field);
    }
    ASSERT_EQ(fields.size(), 20u);
    EXPECT_GE(std::stoi(fields[10]), 0);
    EXPECT_TRUE(std::isfinite(std::stod(fields[19])));
}

// ---- the signed bond on the membrane's own normal ---------------------------
//
// The plain bond has a minimum on either side of the membrane, and a strained
// lattice takes the other one (analysis/nerdss_lattice, 2026-12-03). The
// minimizer's signed rule has one minimum, but tells the sides apart by the
// lab z axis, which is the wrong test wherever the membrane has turned over.
// scaffoldingBondSignedBy = normal asks the limit surface's normal instead.

namespace
{
/// Turn the sheet and the lattice together about the x axis through the origin.
void rotate_about_x(CoarseFixture &f, double degrees)
{
    const double pi = std::acos(-1.0);
    const double c = std::cos(degrees * pi / 180.0);
    const double s = std::sin(degrees * pi / 180.0);
    const auto turn = [&](Matrix &m) {
        const double y = m(1, 0);
        const double z = m(2, 0);
        m.set(1, 0, c * y - s * z);
        m.set(2, 0, s * y + c * z);
    };
    for (Vertex &vertex : f.mesh->vertices)
    {
        turn(vertex.coord);
    }
    for (Matrix &point : f.param.scaffoldingPoints)
    {
        turn(point);
    }
}

std::vector<int> all_points(const CoarseFixture &f)
{
    std::vector<int> points;
    for (int i = 0; i < static_cast<int>(f.param.scaffoldingPoints.size()); i++)
    {
        points.push_back(i);
    }
    return points;
}
} // namespace

TEST(SurfaceBinding, TheSignedByKeyParsesAndNeedsASurface)
{
    Param param;
    EXPECT_EQ(param.scaffoldingBondSignedBy, "z");
    EXPECT_TRUE(import_kv_string("scaffoldingBondSignedBy", "normal", param));
    EXPECT_EQ(param.scaffoldingBondSignedBy, "normal");
    EXPECT_TRUE(import_kv_string("scaffoldingBondSignedBy", "z", param));
    EXPECT_THROW(import_kv_string("scaffoldingBondSignedBy", "radial", param), std::runtime_error);

    // A control point has no normal: the vertex bond refuses the rule.
    Param vertexParam;
    configure_coarse_sheet(vertexParam, "vertex");
    vertexParam.scaffoldingBondSigned = true;
    vertexParam.scaffoldingBondSignedBy = "normal";
    DynamicMesh mesh(vertexParam);
    setup_mesh_from_parameters(mesh);
    ProteinAssembly assembly(mesh);
    EXPECT_THROW(assembly.setup(), std::runtime_error);

    // And a closed mesh has no side that faces z.
    Param sphereParam;
    configure_sphere(sphereParam);
    Mesh sphere(sphereParam);
    build_sphere(sphere, sphereParam, 2);
    EXPECT_THROW(sphere.scaffolding_sheet_orientation(), std::runtime_error);
}

TEST(SurfaceBinding, OnASheetTheNormalRuleIsTheZRule)
{
    CoarseFixture f("surface");
    ASSERT_TRUE(f.assembly->complete());
    f.param.scaffoldingBondSigned = true;
    // Every other monomer through the sheet (z = 10) to its far side.
    for (std::size_t i = 0; i < f.param.scaffoldingPoints.size(); i += 2)
    {
        f.param.scaffoldingPoints[i].set(2, 0, 20.0 - f.param.scaffoldingPoints[i](2, 0));
    }
    f.mesh->set_scaffolding_vertices_correspondence();

    double energyNormal = 0.0;
    // The signed distance (harmonicBondSideWidth = 0) takes only a sign from
    // the normal, so there the two rules agree to the bit. The continuous
    // bond takes the normal itself, which is z to rounding on this sheet.
    for (const double sideWidth : {0.0, 1.0})
    {
        f.param.harmonicBondSideWidth = sideWidth;
        f.param.scaffoldingBondSignedBy = "z";
        const double energyZ = f.mesh->refresh_scaffolding_bond_forces();
        const std::vector<Matrix> forceZ = f.mesh->forceOnScaffoldingPoints;
        f.param.scaffoldingBondSignedBy = "normal";
        energyNormal = f.mesh->refresh_scaffolding_bond_forces();
        EXPECT_EQ(f.mesh->scaffolding_sheet_orientation() * f.mesh->scaffolding_sheet_orientation(), 1);
        EXPECT_DOUBLE_EQ(energyNormal, energyZ);
        ASSERT_EQ(f.mesh->forceOnScaffoldingPoints.size(), forceZ.size());
        for (std::size_t i = 0; i < forceZ.size(); i++)
        {
            for (int axis = 0; axis < 3; axis++)
            {
                if (sideWidth == 0.0)
                {
                    EXPECT_DOUBLE_EQ(f.mesh->forceOnScaffoldingPoints[i](axis, 0), forceZ[i](axis, 0))
                        << "monomer " << i;
                }
                else
                {
                    EXPECT_NEAR(f.mesh->forceOnScaffoldingPoints[i](axis, 0), forceZ[i](axis, 0), 1e-9)
                        << "monomer " << i;
                }
            }
        }
    }
    // The far side costs (k/2)(d + l)^2 where the near side costs (k/2)(d - l)^2:
    // more than the plain bond's, which cannot tell them apart.
    f.param.scaffoldingBondSigned = false;
    const double energyPlain = f.mesh->refresh_scaffolding_bond_forces();
    EXPECT_GT(energyNormal, energyPlain + 100.0);
}

TEST(SurfaceBinding, PastTheEquatorTheNormalRuleStillKnowsItsSide)
{
    CoarseFixture f("surface");
    ASSERT_TRUE(f.assembly->complete());
    f.param.scaffoldingBondSigned = true;
    f.param.scaffoldingBondSignedBy = "normal";
    const std::vector<int> points = all_points(f);
    const double before = f.mesh->scaffolding_bond_energy_of_points(points); // also fixes the winding
    f.param.scaffoldingBondSigned = false;
    const double plain = f.mesh->scaffolding_bond_energy_of_points(points);
    EXPECT_NEAR(before, plain, 1e-9) << "every monomer starts on the lattice's side";

    // Turn the membrane and the lattice over together, as the far side of a
    // bud is: the membrane is now below every monomer along z.
    rotate_about_x(f, 150.0);
    f.param.scaffoldingBondSigned = true;
    f.param.scaffoldingBondSignedBy = "normal";
    EXPECT_NEAR(f.mesh->scaffolding_bond_energy_of_points(points), before, 1e-9)
        << "a rigid rotation is not a crossing";
    f.param.scaffoldingBondSignedBy = "z";
    const double k = f.param.springConst;
    const double l = f.param.lbond;
    EXPECT_GT(f.mesh->scaffolding_bond_energy_of_points(points), before + points.size() * 0.5 * k * l * l)
        << "the lab-z rule takes every bond of the turned sheet for a crossed one";
    f.param.scaffoldingBondSignedBy = "normal";

    // One monomer through the membrane: mirrored in its own foot point.
    const int crossed = 12;
    double foot[3];
    ASSERT_TRUE(f.mesh->scaffolding_bound_position(crossed, foot));
    Matrix &p = f.param.scaffoldingPoints[crossed];
    const double gap[3] = {foot[0] - p(0, 0), foot[1] - p(1, 0), foot[2] - p(2, 0)};
    const double d = std::sqrt(gap[0] * gap[0] + gap[1] * gap[1] + gap[2] * gap[2]);
    const double here = f.mesh->scaffolding_bond_energy_of_points({crossed});
    EXPECT_NEAR(here, 0.5 * k * (d - l) * (d - l), 1e-9);
    for (int axis = 0; axis < 3; axis++)
    {
        p.set(axis, 0, foot[axis] + gap[axis]);
    }
    // The plain bond cannot tell: this is its second minimum.
    f.param.scaffoldingBondSigned = false;
    EXPECT_NEAR(f.mesh->scaffolding_bond_energy_of_points({crossed}), here, 1e-9);
    // The signed bond can, and its force takes the monomer back through.
    f.param.scaffoldingBondSigned = true;
    EXPECT_NEAR(f.mesh->scaffolding_bond_energy_of_points({crossed}), 0.5 * k * (d + l) * (d + l), 1e-9);
    f.mesh->refresh_scaffolding_bond_forces();
    const Matrix force = f.mesh->forceOnScaffoldingPoints[crossed];
    const double towardsMembrane =
        -(force(0, 0) * gap[0] + force(1, 0) * gap[1] + force(2, 0) * gap[2]) / d; // the membrane is at -gap now
    EXPECT_NEAR(towardsMembrane, k * (d + l), 1e-9);
    // It is the gradient of that energy (the binding held).
    const double h = 1e-5;
    for (int axis = 0; axis < 3; axis++)
    {
        const double at = p(axis, 0);
        p.set(axis, 0, at + h);
        const double up = f.mesh->scaffolding_bond_energy_of_points({crossed});
        p.set(axis, 0, at - h);
        const double down = f.mesh->scaffolding_bond_energy_of_points({crossed});
        p.set(axis, 0, at);
        EXPECT_NEAR(force(axis, 0), -(up - down) / (2.0 * h), 1e-5) << "axis " << axis;
    }
}

// ----- The signed surface bond, made continuous ----------------------------
//
// The signed distance jumps by 2 k l |d| where an oblique bond (a binding
// held between two searches) changes side. With harmonicBondSideWidth > 0
// the far side's charge is turned on with the square of the cosine of the
// angle to the far direction instead: the same energy on the near side and
// straight behind, nothing to jump in between.

namespace
{
/// Relief on the sheet, the foot points found on it, then the monomers moved
/// with the bindings held: every other one through the sheet, all of them
/// aside, so that the bonds are oblique on both sides.
void make_oblique_bonds(CoarseFixture &f)
{
    for (Vertex &vertex : f.mesh->vertices)
    {
        const double x = vertex.coord(0, 0);
        const double y = vertex.coord(1, 0);
        vertex.coord.set(2, 0, 10.0 + 1.5 * std::sin(0.05 * x) * std::cos(0.04 * y));
    }
    f.mesh->set_scaffolding_vertices_correspondence();
    for (std::size_t i = 0; i < f.param.scaffoldingPoints.size(); i++)
    {
        Matrix &p = f.param.scaffoldingPoints[i];
        if (i % 2 == 0)
        {
            p.set(2, 0, 20.0 - p(2, 0) + 0.3 * static_cast<double>(i % 5));
        }
        p.set(0, 0, p(0, 0) + 1.3);
        p.set(1, 0, p(1, 0) - 0.7);
    }
}

/// A unit vector across @p n.
void any_tangent(const double n[3], double t[3])
{
    const double seed[3] = {std::fabs(n[0]) < 0.9 ? 1.0 : 0.0, std::fabs(n[0]) < 0.9 ? 0.0 : 1.0, 0.0};
    const double along = seed[0] * n[0] + seed[1] * n[1] + seed[2] * n[2];
    double length = 0.0;
    for (int axis = 0; axis < 3; axis++)
    {
        t[axis] = seed[axis] - along * n[axis];
        length += t[axis] * t[axis];
    }
    length = std::sqrt(length);
    for (int axis = 0; axis < 3; axis++)
    {
        t[axis] /= length;
    }
}
} // namespace

TEST(SurfaceBinding, TheContinuousBondHasNoJumpWhereABondChangesSide)
{
    CoarseFixture f("surface");
    ASSERT_TRUE(f.assembly->complete());
    make_oblique_bonds(f);
    f.param.scaffoldingBondSigned = true;
    const double k = f.param.springConst;
    const double l = f.param.lbond;
    const int i = 7;
    const ScaffoldSurfaceBinding &binding = f.mesh->scaffoldingSurfaceBindings[i];
    ASSERT_GE(binding.face, 0);
    double foot[3];
    f.mesh->surface_binding_position(binding, foot);
    const double across = 5.0; // the bond's length where it lies in the surface's tangent plane

    for (const std::string rule : {"z", "normal"})
    {
        f.param.scaffoldingBondSignedBy = rule;
        double e[3] = {0.0, 0.0, 1.0};
        if (rule == "normal")
        {
            f.mesh->surface_binding_normal(binding, e);
        }
        double t[3];
        any_tangent(e, t);
        // The monomer just on the near side and just on the far side of the
        // plane through the foot point across e, 5 nm from the foot point.
        const auto energy_at = [&](double depth) {
            Matrix p(3, 1);
            for (int axis = 0; axis < 3; axis++)
            {
                p.set(axis, 0, foot[axis] - across * t[axis] + depth * e[axis]);
            }
            return f.mesh->scaffolding_bond_energy(p, foot, &binding);
        };
        f.param.harmonicBondSideWidth = 0.0;
        EXPECT_NEAR(energy_at(1e-9) - energy_at(-1e-9), 2.0 * k * l * across, 1e-5) << rule;
        f.param.harmonicBondSideWidth = 1.0;
        EXPECT_NEAR(energy_at(1e-9) - energy_at(-1e-9), 0.0, 1e-6) << rule;
        // ... and no kink: the slope across the plane is the same from both sides.
        const double h = 1e-4;
        const double slopeNear = (energy_at(0.0) - energy_at(-h)) / h;
        const double slopeFar = (energy_at(h) - energy_at(0.0)) / h;
        EXPECT_NEAR(slopeFar, slopeNear, 1e-2 * (1.0 + std::fabs(slopeNear))) << rule;
    }
}

TEST(SurfaceBinding, AlongItsDirectionTheContinuousBondIsTheSignedDistances)
{
    CoarseFixture f("surface");
    ASSERT_TRUE(f.assembly->complete());
    make_oblique_bonds(f);
    f.param.scaffoldingBondSigned = true;
    const double k = f.param.springConst;
    const double l = f.param.lbond;
    const int i = 7;
    const ScaffoldSurfaceBinding &binding = f.mesh->scaffoldingSurfaceBindings[i];
    ASSERT_GE(binding.face, 0);
    double foot[3];
    f.mesh->surface_binding_position(binding, foot);
    for (const std::string rule : {"z", "normal"})
    {
        f.param.scaffoldingBondSignedBy = rule;
        double e[3] = {0.0, 0.0, 1.0};
        if (rule == "normal")
        {
            f.mesh->surface_binding_normal(binding, e);
        }
        // phi: the signed distance of the membrane from the monomer along e;
        // negative with the monomer through the membrane.
        for (const double phi : {12.0, 4.0, 0.3, -0.3, -4.0, -12.0})
        {
            Matrix p(3, 1);
            for (int axis = 0; axis < 3; axis++)
            {
                p.set(axis, 0, foot[axis] - phi * e[axis]);
            }
            f.param.harmonicBondSideWidth = 1.0;
            const double continuous = f.mesh->scaffolding_bond_energy(p, foot, &binding);
            f.param.harmonicBondSideWidth = 0.0;
            const double signedDistance = f.mesh->scaffolding_bond_energy(p, foot, &binding);
            // One parabola through the membrane, with its one minimum at phi = l.
            EXPECT_NEAR(continuous, 0.5 * k * (phi - l) * (phi - l), 1e-9 * (1.0 + continuous)) << rule << " " << phi;
            EXPECT_NEAR(continuous, signedDistance, 1e-9 * (1.0 + continuous)) << rule << " " << phi;
        }
    }
}

TEST(SurfaceBinding, OnTheNearSideTheContinuousBondIsTheSignedDistancesToTheBit)
{
    CoarseFixture f("surface");
    ASSERT_TRUE(f.assembly->complete());
    // Relief and oblique bonds, but no monomer through the sheet.
    for (Vertex &vertex : f.mesh->vertices)
    {
        vertex.coord.set(2, 0, 10.0 + 1.5 * std::sin(0.05 * vertex.coord(0, 0)) * std::cos(0.04 * vertex.coord(1, 0)));
    }
    f.mesh->set_scaffolding_vertices_correspondence();
    for (Matrix &p : f.param.scaffoldingPoints)
    {
        p.set(0, 0, p(0, 0) + 1.3);
        p.set(1, 0, p(1, 0) - 0.7);
    }
    f.param.scaffoldingBondSigned = true;
    for (const std::string rule : {"z", "normal"})
    {
        f.param.scaffoldingBondSignedBy = rule;
        f.param.harmonicBondSideWidth = 0.0;
        const double energySigned = f.mesh->refresh_scaffolding_bond_forces();
        const std::vector<Matrix> onPoints = f.mesh->forceOnScaffoldingPoints;
        std::vector<Matrix> onVertices;
        for (const Vertex &vertex : f.mesh->vertices)
        {
            onVertices.push_back(vertex.force.forceHarmonicBond);
        }
        f.param.harmonicBondSideWidth = 1.0;
        EXPECT_EQ(f.mesh->refresh_scaffolding_bond_forces(), energySigned) << rule;
        for (std::size_t i = 0; i < onPoints.size(); i++)
        {
            for (int axis = 0; axis < 3; axis++)
            {
                EXPECT_EQ(f.mesh->forceOnScaffoldingPoints[i](axis, 0), onPoints[i](axis, 0)) << rule << " monomer " << i;
            }
        }
        for (std::size_t v = 0; v < onVertices.size(); v++)
        {
            for (int axis = 0; axis < 3; axis++)
            {
                EXPECT_EQ(f.mesh->vertices[v].force.forceHarmonicBond(axis, 0), onVertices[v](axis, 0))
                    << rule << " vertex " << v;
            }
        }
    }
}

TEST(SurfaceBinding, TheContinuousBondsForceIsMinusItsGradient)
{
    for (const std::string rule : {"z", "normal"})
    {
        CoarseFixture f("surface");
        ASSERT_TRUE(f.assembly->complete());
        make_oblique_bonds(f);
        f.param.scaffoldingBondSigned = true;
        f.param.scaffoldingBondSignedBy = rule;
        ASSERT_TRUE(f.mesh->scaffolding_surface_bond_is_continuous());
        const std::vector<int> points = all_points(f);
        f.mesh->refresh_scaffolding_bond_forces();
        const std::vector<Matrix> onPoints = f.mesh->forceOnScaffoldingPoints;
        std::vector<Matrix> onVertices;
        for (const Vertex &vertex : f.mesh->vertices)
        {
            onVertices.push_back(vertex.force.forceHarmonicBond);
        }
        const double h = 1e-5;
        const auto slope = [&](Matrix &coord, int axis) {
            const double at = coord(axis, 0);
            coord.set(axis, 0, at + h);
            const double up = f.mesh->scaffolding_bond_energy_of_points(points);
            coord.set(axis, 0, at - h);
            const double down = f.mesh->scaffolding_bond_energy_of_points(points);
            coord.set(axis, 0, at);
            return (up - down) / (2.0 * h);
        };
        // The monomers, far side and near side...
        double largest = 0.0;
        for (std::size_t i = 0; i < points.size(); i++)
        {
            for (int axis = 0; axis < 3; axis++)
            {
                EXPECT_NEAR(onPoints[i](axis, 0), -slope(f.param.scaffoldingPoints[i], axis),
                            1e-5 * (1.0 + std::fabs(onPoints[i](axis, 0))))
                    << rule << " monomer " << i << " axis " << axis;
                largest = std::max(largest, std::fabs(onPoints[i](axis, 0)));
            }
        }
        EXPECT_GT(largest, 1.0);
        // ... and every control point a bond pulls on, the normal's share included.
        int tested = 0;
        double total[3] = {0.0, 0.0, 0.0};
        for (std::size_t v = 0; v < onVertices.size(); v++)
        {
            const double size = std::fabs(onVertices[v](0, 0)) + std::fabs(onVertices[v](1, 0)) +
                                std::fabs(onVertices[v](2, 0));
            if (size == 0.0)
            {
                continue;
            }
            tested++;
            for (int axis = 0; axis < 3; axis++)
            {
                total[axis] += onVertices[v](axis, 0);
                EXPECT_NEAR(onVertices[v](axis, 0), -slope(f.mesh->vertices[v].coord, axis),
                            1e-5 * (1.0 + std::fabs(onVertices[v](axis, 0))))
                    << rule << " vertex " << v << " axis " << axis;
            }
        }
        EXPECT_GT(tested, 6);
        // Action and reaction: the membrane's share against the lattice's.
        for (int axis = 0; axis < 3; axis++)
        {
            double onLattice = 0.0;
            for (const Matrix &force : onPoints)
            {
                onLattice += force(axis, 0);
            }
            EXPECT_NEAR(total[axis] + onLattice, 0.0, 1e-8 * (1.0 + std::fabs(onLattice))) << rule << " axis " << axis;
        }
    }
}
