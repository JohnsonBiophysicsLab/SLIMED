/**
 * @file Protein_assembly.cpp
 * @brief The growing protein lattice of the dynamics. See
 * include/dynamics/Protein_assembly.hpp and docs/protein_assembly.md.
 */
#include "dynamics/Protein_assembly.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

#include <gsl/gsl_eigen.h>

#include "Counter_rng.hpp"
#include "io/io.hpp"

namespace
{

// The same conventions as Scaffolding_points.cpp's file-local helpers, so
// that the reference angles this file computes for an in-memory lattice are
// the ones Mesh::gag_accumulate_interaction_energy() measures.
double clamp_unit(double value)
{
    if (!std::isfinite(value))
    {
        return 0.0;
    }
    return std::max(-1.0, std::min(1.0, value));
}

double safe_angle_from_vectors(const Matrix &v1, const Matrix &v2)
{
    const double norm1 = v1.calculate_norm();
    const double norm2 = v2.calculate_norm();
    if (norm1 == 0.0 || norm2 == 0.0 || !std::isfinite(norm1) || !std::isfinite(norm2))
    {
        return 0.0;
    }
    return std::acos(clamp_unit(dot_col(v1, v2) / (norm1 * norm2)));
}

Matrix safe_cross(const Matrix &v1, const Matrix &v2)
{
    Matrix out(3, 1);
    cross(v1, v2, out);
    return out;
}

double safe_dihedral(const Matrix &p1, const Matrix &p2, const Matrix &p3, const Matrix &p4)
{
    const Matrix b1 = p2 - p1;
    const Matrix b2 = p3 - p2;
    const Matrix b3 = p4 - p3;
    const Matrix n1 = safe_cross(b1, b2);
    const Matrix n2 = safe_cross(b2, b3);
    const double n1norm = n1.calculate_norm();
    const double n2norm = n2.calculate_norm();
    const double b2norm = b2.calculate_norm();
    if (n1norm == 0.0 || n2norm == 0.0 || b2norm == 0.0 || !std::isfinite(n1norm) ||
        !std::isfinite(n2norm) || !std::isfinite(b2norm))
    {
        return 0.0;
    }
    Matrix m1(3, 1);
    cross(n1, b2, m1);
    const double y = dot_col(m1, n2) / b2norm;
    const double x = dot_col(n1, n2);
    if (!std::isfinite(x) || !std::isfinite(y))
    {
        return 0.0;
    }
    return std::atan2(y, x);
}

Matrix identity3()
{
    Matrix id(3, 3, true);
    id.set_identity();
    return id;
}

Matrix transpose3(const Matrix &m)
{
    Matrix t(3, 3, true);
    for (int r = 0; r < 3; r++)
    {
        for (int c = 0; c < 3; c++)
        {
            t.set(r, c, m(c, r));
        }
    }
    return t;
}

Matrix rotation_from_axis_angle(const Matrix &axis, double angle)
{
    Matrix axisUnit(axis);
    const double norm = axisUnit.calculate_norm();
    if (norm == 0.0 || !std::isfinite(norm) || !std::isfinite(angle) || std::abs(angle) < 1.0e-16)
    {
        return identity3();
    }
    axisUnit /= norm;
    const double x = axisUnit(0, 0);
    const double y = axisUnit(1, 0);
    const double z = axisUnit(2, 0);
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    const double oneMinusC = 1.0 - c;
    Matrix rot(3, 3, true);
    rot.set(0, 0, c + x * x * oneMinusC);
    rot.set(0, 1, x * y * oneMinusC - z * s);
    rot.set(0, 2, x * z * oneMinusC + y * s);
    rot.set(1, 0, y * x * oneMinusC + z * s);
    rot.set(1, 1, c + y * y * oneMinusC);
    rot.set(1, 2, y * z * oneMinusC - x * s);
    rot.set(2, 0, z * x * oneMinusC - y * s);
    rot.set(2, 1, z * y * oneMinusC + x * s);
    rot.set(2, 2, c + z * z * oneMinusC);
    return rot;
}

Matrix rotation_aligning(const Matrix &fromVec, const Matrix &toVec)
{
    Matrix fromUnit(fromVec);
    Matrix toUnit(toVec);
    const double fromNorm = fromUnit.calculate_norm();
    const double toNorm = toUnit.calculate_norm();
    if (fromNorm == 0.0 || toNorm == 0.0)
    {
        return identity3();
    }
    fromUnit /= fromNorm;
    toUnit /= toNorm;
    const double c = clamp_unit(dot_col(fromUnit, toUnit));
    if (c > 1.0 - 1.0e-12)
    {
        return identity3();
    }
    if (c < -1.0 + 1.0e-12)
    {
        Matrix trialAxis(3, 1, true);
        trialAxis.set(0, 0, 1.0);
        Matrix axis = safe_cross(fromUnit, trialAxis);
        if (axis.calculate_norm() < 1.0e-8)
        {
            trialAxis.set(0, 0, 0.0);
            trialAxis.set(1, 0, 1.0);
            axis = safe_cross(fromUnit, trialAxis);
        }
        return rotation_from_axis_angle(axis, M_PI);
    }
    return rotation_from_axis_angle(safe_cross(fromUnit, toUnit), std::acos(c));
}

Matrix column3(double x, double y, double z)
{
    Matrix v(3, 1, true);
    v.set(0, 0, x);
    v.set(1, 0, y);
    v.set(2, 0, z);
    return v;
}

/// Solve the 4x4 system a x = b in place by Gaussian elimination with
/// partial pivoting. Returns false when the matrix is singular.
bool solve4(double a[4][4], double b[4], double x[4])
{
    for (int col = 0; col < 4; col++)
    {
        int pivot = col;
        for (int row = col + 1; row < 4; row++)
        {
            if (std::fabs(a[row][col]) > std::fabs(a[pivot][col]))
            {
                pivot = row;
            }
        }
        if (std::fabs(a[pivot][col]) < 1.0e-12)
        {
            return false;
        }
        if (pivot != col)
        {
            for (int k = 0; k < 4; k++)
            {
                std::swap(a[col][k], a[pivot][k]);
            }
            std::swap(b[col], b[pivot]);
        }
        for (int row = col + 1; row < 4; row++)
        {
            const double f = a[row][col] / a[col][col];
            for (int k = col; k < 4; k++)
            {
                a[row][k] -= f * a[col][k];
            }
            b[row] -= f * b[col];
        }
    }
    for (int row = 3; row >= 0; row--)
    {
        double sum = b[row];
        for (int k = row + 1; k < 4; k++)
        {
            sum -= a[row][k] * x[k];
        }
        x[row] = sum / a[row][row];
    }
    return true;
}

/// Mesh::getDistance()'s convention: the distance from the point to the
/// vertex, negative when the vertex lies below the point (the membrane is
/// meant to sit above the lattice, lbond away).
double signed_bond_distance(const Matrix &point, const Vertex &vertex)
{
    const Matrix diff = vertex.coord - point;
    const double distance = diff.calculate_norm();
    return (diff(2, 0) < 0.0) ? -distance : distance;
}

} // namespace

ProteinAssembly::ProteinAssembly(DynamicMesh &mesh_) : mesh(mesh_)
{
    rng.seed(slimed::splitmix64(static_cast<std::uint64_t>(mesh.param.randomSeed) ^
                                0x5A17F00DA55E3B1EULL));
}

void ProteinAssembly::setup()
{
    Param &param = mesh.param;
    const std::string where = "[ProteinAssembly::setup] ";
    if (!param.proteinAssemblyEnabled)
    {
        return;
    }
    if (param.proteinAssemblyMode != "rigid" && param.proteinAssemblyMode != "bonded")
    {
        throw std::runtime_error(where + "proteinAssemblyMode must be \"rigid\" or \"bonded\"; got \"" +
                                 param.proteinAssemblyMode + "\"");
    }
    if (param.proteinAssemblySelection != "random" && param.proteinAssemblySelection != "nearest" &&
        param.proteinAssemblySelection != "ordered")
    {
        throw std::runtime_error(where + "proteinAssemblySelection must be \"random\", \"nearest\" or "
                                         "\"ordered\"; got \"" +
                                 param.proteinAssemblySelection + "\"");
    }
    if (param.proteinAssemblyAcceptance != "always" && param.proteinAssemblyAcceptance != "metropolis")
    {
        throw std::runtime_error(where + "proteinAssemblyAcceptance must be \"always\" or \"metropolis\"; got \"" +
                                 param.proteinAssemblyAcceptance + "\"");
    }
    if (param.scaffoldingBindingSite != "vertex" && param.scaffoldingBindingSite != "surface")
    {
        throw std::runtime_error(where + "scaffoldingBindingSite must be \"vertex\" or \"surface\"; got \"" +
                                 param.scaffoldingBindingSite + "\"");
    }
    if (param.scaffoldingBindingResolution < 0)
    {
        throw std::runtime_error(where + "scaffoldingBindingResolution must not be negative.");
    }
    if (param.scaffoldingBondSignedBy != "z" && param.scaffoldingBondSignedBy != "normal")
    {
        throw std::runtime_error(where + "scaffoldingBondSignedBy must be \"z\" or \"normal\"; got \"" +
                                 param.scaffoldingBondSignedBy + "\"");
    }
    if (param.scaffoldingBondSigned && param.scaffoldingBondSignedBy == "normal" &&
        param.scaffoldingBindingSite != "surface")
    {
        throw std::runtime_error(where + "scaffoldingBondSignedBy = normal needs scaffoldingBindingSite = surface: "
                                         "a control point has no normal to test.");
    }
    if (param.proteinAssemblyAddInterval <= 0 || param.proteinAssemblyPropagateInterval <= 0 ||
        param.proteinAssemblyPropagateSubsteps <= 0)
    {
        throw std::runtime_error(where + "proteinAssemblyAddInterval, proteinAssemblyPropagateInterval and "
                                         "proteinAssemblyPropagateSubsteps must be positive.");
    }
    if (param.proteinAssemblyMobility < 0.0 || param.proteinAssemblyRotationalMobility < 0.0)
    {
        throw std::runtime_error(where + "the mobilities must not be negative.");
    }
    if (param.proteinAssemblyInterfaceDistance <= 0.0)
    {
        throw std::runtime_error(where + "proteinAssemblyInterfaceDistance must be positive.");
    }
    if (param.scaffoldingPoints.empty())
    {
        if (param.scaffoldingFileName.empty())
        {
            throw std::runtime_error(where + "the lattice needs scaffoldingFileName (one x,y,z per line).");
        }
        param.scaffoldingPoints = import_scaffolding_mesh(param.scaffoldingFileName);
    }
    const int n = monomer_count();
    if (n == 0)
    {
        throw std::runtime_error(where + "the scaffolding file holds no point.");
    }
    if (param.proteinAssemblyFirstMonomer >= n)
    {
        throw std::runtime_error(where + "proteinAssemblyFirstMonomer = " +
                                 std::to_string(param.proteinAssemblyFirstMonomer) + " but the lattice has " +
                                 std::to_string(n) + " monomers.");
    }
    // The bond to the membrane is what the assembly is about.
    param.isEnergyHarmonicBondIncluded = true;

    fit_sphere();
    build_bonds();

    if (!rigid())
    {
        if (param.isGagScaffoldingEnergyIncluded || param.isIdealizedProteinLatticeEnergyIncluded)
        {
            // The NERDSS reference: molecules, interfaces, bound states, and
            // the reaction targets in the Gag mode. Mapped onto the points in
            // the file's frame, before the lattice is moved.
            mesh.initialize_gag_scaffolding_topology();
            bondedTopologyFromFiles = true;
            // The lattice bonds are then the reference's bound states.
            bonds.assign(n, std::vector<int>());
            for (const Mesh::GagInteraction &interaction : mesh.gagInteractions)
            {
                const int i = mesh.gagSubunits[interaction.subunit1].pointIndex;
                const int j = mesh.gagSubunits[interaction.subunit2].pointIndex;
                if (std::find(bonds[i].begin(), bonds[i].end(), j) == bonds[i].end())
                {
                    bonds[i].push_back(j);
                    bonds[j].push_back(i);
                }
            }
        }
        else
        {
            param.isIdealizedProteinLatticeEnergyIncluded = true;
            build_in_memory_lattice();
        }
        for (int i = 0; i < n; i++)
        {
            if (mesh.gagSubunits[i].pointIndex != i)
            {
                throw std::runtime_error(where + "the lattice subunits are not indexed like the points.");
            }
        }
        build_lattice_terms();
    }

    // Connectivity: a monomer no bond reaches could never be added.
    {
        std::vector<char> seen(n, 0);
        std::vector<int> stack(1, 0);
        seen[0] = 1;
        int reached = 1;
        while (!stack.empty())
        {
            const int i = stack.back();
            stack.pop_back();
            for (const int j : bonds[i])
            {
                if (!seen[j])
                {
                    seen[j] = 1;
                    reached++;
                    stack.push_back(j);
                }
            }
        }
        if (reached != n)
        {
            throw std::runtime_error(where + "the lattice is not connected: " + std::to_string(n - reached) +
                                     " of " + std::to_string(n) + " monomers cannot be reached by bonds of " +
                                     std::to_string(bondCutoff) +
                                     " nm or less. Raise proteinAssemblyBondCutoff.");
        }
    }

    if (param.proteinAssemblyFirstMonomer >= 0)
    {
        seedMonomer = param.proteinAssemblyFirstMonomer;
    }
    else
    {
        seedMonomer = std::uniform_int_distribution<int>(0, n - 1)(rng);
    }

    orient_lattice();

    relaxationSubsteps = std::max(param.proteinAssemblyPropagateSubsteps, relaxation_substeps());

    mesh.scaffoldingPointActive.assign(n, 0);
    addOrder.clear();
    addIteration.clear();
    activate(seedMonomer, 0, referencePoints[seedMonomer], referenceRotations[seedMonomer]);

    int nBonds = 0;
    for (const std::vector<int> &adjacency : bonds)
    {
        nBonds += static_cast<int>(adjacency.size());
    }
    nBonds /= 2;
    std::cout << "[ProteinAssembly] " << n << " monomers from " << param.scaffoldingFileName << ", "
              << nBonds << " lattice bonds within " << bondCutoff << " nm";
    if (sphereRadius > 0.0)
    {
        std::cout << ", on a sphere of radius " << sphereRadius << " nm";
    }
    else
    {
        std::cout << ", flat (no sphere fit)";
    }
    std::cout << "; mode " << param.proteinAssemblyMode << ", seed monomer " << seedMonomer << " at ("
              << position(seedMonomer)(0, 0) << ", " << position(seedMonomer)(1, 0) << ", "
              << position(seedMonomer)(2, 0) << ") nm, " << param.lbond
              << " nm below the membrane; one addition (" << param.proteinAssemblySelection << ", "
              << param.proteinAssemblyAcceptance << ") every " << param.proteinAssemblyAddInterval
              << " iterations from " << param.proteinAssemblyStartIteration << "; relaxation every "
              << param.proteinAssemblyPropagateInterval << " iterations in "
              << relaxationSubsteps << " substeps"
              << (relaxationSubsteps > param.proteinAssemblyPropagateSubsteps
                      ? " (raised from proteinAssemblyPropagateSubsteps for the lattice's stiffness)"
                      : "")
              << ", mobility "
              << param.proteinAssemblyMobility << " nm/(pN us)";
    if (!rigid())
    {
        std::cout << ", rotational " << param.proteinAssemblyRotationalMobility << " 1/(pN nm us), "
                  << mesh.gagInteractions.size() << " lattice interactions"
                  << (bondedTopologyFromFiles ? " from the reference files" : " built from the point cloud");
    }
    std::cout << "." << std::endl;
}

void ProteinAssembly::fit_sphere()
{
    // Algebraic least squares: |p|^2 + a.p + d = 0, so centre -a/2 and
    // radius^2 = |a|^2/4 - d.
    const std::vector<Matrix> &points = mesh.param.scaffoldingPoints;
    double ata[4][4] = {{0.0}};
    double atb[4] = {0.0, 0.0, 0.0, 0.0};
    for (const Matrix &p : points)
    {
        const double row[4] = {p(0, 0), p(1, 0), p(2, 0), 1.0};
        const double rhs = -(p(0, 0) * p(0, 0) + p(1, 0) * p(1, 0) + p(2, 0) * p(2, 0));
        for (int r = 0; r < 4; r++)
        {
            for (int c = 0; c < 4; c++)
            {
                ata[r][c] += row[r] * row[c];
            }
            atb[r] += row[r] * rhs;
        }
    }
    double x[4] = {0.0, 0.0, 0.0, 0.0};
    sphereRadius = 0.0;
    if (points.size() >= 4 && solve4(ata, atb, x))
    {
        const double cx = -0.5 * x[0];
        const double cy = -0.5 * x[1];
        const double cz = -0.5 * x[2];
        const double r2 = cx * cx + cy * cy + cz * cz - x[3];
        // A coplanar cloud gives a huge or non-positive radius; it is then
        // treated as flat.
        if (std::isfinite(r2) && r2 > 0.0 && std::sqrt(r2) < 1.0e4)
        {
            sphereCenter = {{cx, cy, cz}};
            sphereRadius = std::sqrt(r2);
        }
    }
}

Matrix ProteinAssembly::normal(int monomer) const
{
    if (rigid() || mesh.gagSubunits.empty())
    {
        return bodyNormals[monomer];
    }
    return mesh.gagSubunits[monomer].rotation * bodyNormals[monomer];
}

void ProteinAssembly::build_bonds()
{
    const std::vector<Matrix> &points = mesh.param.scaffoldingPoints;
    const int n = static_cast<int>(points.size());
    double shortest = std::numeric_limits<double>::infinity();
    for (int i = 0; i < n; i++)
    {
        for (int j = i + 1; j < n; j++)
        {
            shortest = std::min(shortest, (points[j] - points[i]).calculate_norm());
        }
    }
    bondCutoff = (mesh.param.proteinAssemblyBondCutoff > 0.0) ? mesh.param.proteinAssemblyBondCutoff
                                                              : 1.5 * shortest;
    bonds.assign(n, std::vector<int>());
    for (int i = 0; i < n; i++)
    {
        for (int j = i + 1; j < n; j++)
        {
            if ((points[j] - points[i]).calculate_norm() <= bondCutoff)
            {
                bonds[i].push_back(j);
                bonds[j].push_back(i);
            }
        }
    }
}

void ProteinAssembly::build_in_memory_lattice()
{
    // What analysis/cap_mesh_to_binding_json.py writes, built here from the
    // point cloud: a rigid subunit per monomer whose interfaces lie
    // proteinAssemblyInterfaceDistance from the COM along every lattice
    // bond, and whose reference vector is the sphere's outward normal. The
    // expected sigma and angles are those of the cloud as read, so the
    // lattice as read has zero energy.
    const Param &param = mesh.param;
    const std::vector<Matrix> &points = param.scaffoldingPoints;
    const int n = static_cast<int>(points.size());
    const double d = param.proteinAssemblyInterfaceDistance;
    std::vector<Matrix> normals(n, column3(0.0, 0.0, 1.0));
    if (sphereRadius > 0.0)
    {
        const Matrix centre = column3(sphereCenter[0], sphereCenter[1], sphereCenter[2]);
        for (int i = 0; i < n; i++)
        {
            Matrix outward = points[i] - centre;
            const double norm = outward.calculate_norm();
            if (norm > 0.0)
            {
                outward /= norm;
                normals[i] = outward;
            }
        }
    }

    // The two interfaces of a bond sit d from either COM along it. Where
    // 2 d reaches the bond's length they meet or cross: sigma, the distance
    // between them, has rest length zero or points backwards, and the
    // angles measured against it are undefined. On the 2.3 to 2.8 nm
    // lattice of data/csv/GagR50_392.csv the default d = 1.5 nm does that,
    // and the lattice blows up within a few hundred steps (2026-12-01).
    {
        double shortest = std::numeric_limits<double>::infinity();
        for (int i = 0; i < n; i++)
        {
            for (const int j : bonds[i])
            {
                shortest = std::min(shortest, (points[j] - points[i]).calculate_norm());
            }
        }
        if (2.0 * d >= shortest)
        {
            throw std::runtime_error(
                "[ProteinAssembly] proteinAssemblyInterfaceDistance = " + std::to_string(d) +
                " nm puts the two interfaces of the shortest lattice bond (" + std::to_string(shortest) +
                " nm) at or past each other; it must be below half of that. The 109-mer runs used 0.36 of "
                "the mean spacing (1.5 of 4.2 nm).");
        }
    }

    mesh.invalidate_gag_scaffolding_internal_energy();
    mesh.gagBonds.clear();
    mesh.gagAngles.clear();
    mesh.gagTorsions.clear();
    mesh.gagInteractions.clear();
    mesh.gagSubunits.assign(n, Mesh::GagSubunit());
    for (int i = 0; i < n; i++)
    {
        Mesh::GagSubunit &subunit = mesh.gagSubunits[i];
        subunit.pointIndex = i;
        subunit.moleculeId = i;
        subunit.rotation = identity3();
        for (const int j : bonds[i])
        {
            Matrix direction = points[j] - points[i];
            const double norm = direction.calculate_norm();
            if (norm == 0.0)
            {
                throw std::runtime_error("[ProteinAssembly] monomers " + std::to_string(i) + " and " +
                                         std::to_string(j) + " coincide.");
            }
            direction /= norm;
            subunit.localInterfaces["to_" + std::to_string(j)] = d * direction;
        }
        subunit.localReferenceVector = normals[i];
        subunit.hasReferenceVector = true;
    }
    for (int i = 0; i < n; i++)
    {
        for (const int j : bonds[i])
        {
            if (j < i)
            {
                continue;
            }
            Mesh::GagInteraction interaction;
            interaction.subunit1 = i;
            interaction.subunit2 = j;
            interaction.interface1 = "to_" + std::to_string(j);
            interaction.interface2 = "to_" + std::to_string(i);
            const Matrix interface1 = points[i] + mesh.gagSubunits[i].localInterfaces.at(interaction.interface1);
            const Matrix interface2 = points[j] + mesh.gagSubunits[j].localInterfaces.at(interaction.interface2);
            interaction.expectedSigma = (interface2 - interface1).calculate_norm();
            interaction.assocAngles[0] = safe_angle_from_vectors(points[i] - interface1, interface2 - interface1);
            interaction.assocAngles[1] = safe_angle_from_vectors(points[j] - interface2, interface1 - interface2);
            interaction.assocAngles[2] = 0.0;
            interaction.assocAngles[3] = 0.0;
            interaction.assocAngles[4] =
                safe_dihedral(points[i] + normals[i], points[i], points[j], points[j] + normals[j]);
            mesh.gagInteractions.push_back(interaction);
        }
    }
    mesh.gagScaffoldingTopologyInitialized = true;
}

void ProteinAssembly::orient_lattice()
{
    Param &param = mesh.param;
    std::vector<Matrix> &points = param.scaffoldingPoints;
    const int n = static_cast<int>(points.size());

    // The outward normals in the file's frame.
    std::vector<Matrix> normals(n, column3(0.0, 0.0, 1.0));
    if (sphereRadius > 0.0)
    {
        const Matrix centre = column3(sphereCenter[0], sphereCenter[1], sphereCenter[2]);
        for (int i = 0; i < n; i++)
        {
            Matrix outward = points[i] - centre;
            const double norm = outward.calculate_norm();
            if (norm > 0.0)
            {
                normals[i] = outward / norm;
            }
        }
    }

    // The membrane's height where the seed goes: its nearest free vertex in
    // the plane.
    const Matrix target2d = column3(param.proteinAssemblyCenterX, param.proteinAssemblyCenterY, 0.0);
    double membraneZ = 0.0;
    double best = std::numeric_limits<double>::infinity();
    bool found = false;
    for (int v = 0; v < static_cast<int>(mesh.vertices.size()); v++)
    {
        if (!mesh.is_independent_vertex(v))
        {
            continue;
        }
        const double dx = mesh.vertices[v].coord(0, 0) - target2d(0, 0);
        const double dy = mesh.vertices[v].coord(1, 0) - target2d(1, 0);
        const double d2 = dx * dx + dy * dy;
        if (d2 < best)
        {
            best = d2;
            membraneZ = mesh.vertices[v].coord(2, 0);
            found = true;
        }
    }
    if (!found)
    {
        throw std::runtime_error("[ProteinAssembly::orient_lattice] the mesh has no free vertex to bind to.");
    }
    const Matrix target = column3(param.proteinAssemblyCenterX, param.proteinAssemblyCenterY,
                                  membraneZ - param.lbond);

    // Seed normal to +z, seed to the target; everything else follows.
    const Matrix rotation = rotation_aligning(normals[seedMonomer], column3(0.0, 0.0, 1.0));
    const Matrix seedPoint = points[seedMonomer];
    for (int i = 0; i < n; i++)
    {
        points[i] = rotation * (points[i] - seedPoint) + target;
        normals[i] = rotation * normals[i];
    }
    if (!rigid())
    {
        for (Mesh::GagSubunit &subunit : mesh.gagSubunits)
        {
            subunit.rotation = rotation * subunit.rotation;
        }
    }
    mesh.gagInitialAlignmentRotation = rotation;
    if (sphereRadius > 0.0)
    {
        const Matrix centre = rotation * (column3(sphereCenter[0], sphereCenter[1], sphereCenter[2]) - seedPoint) + target;
        mesh.centerScaffoldingSphere = centre;
    }

    referencePoints = points;
    referenceRotations.assign(n, identity3());
    bodyNormals = normals;
    if (!rigid())
    {
        for (int i = 0; i < n; i++)
        {
            referenceRotations[i] = mesh.gagSubunits[i].rotation;
            bodyNormals[i] = transpose3(referenceRotations[i]) * normals[i];
        }
    }
    rigidTranslation = Matrix(3, 1, true);
}

void ProteinAssembly::activate(int monomer, int iteration, const Matrix &point, const Matrix &rotation)
{
    mesh.param.scaffoldingPoints[monomer] = point;
    if (!rigid())
    {
        mesh.gagSubunits[monomer].rotation = rotation;
    }
    mesh.scaffoldingPointActive[monomer] = 1;
    addOrder.push_back(monomer);
    addIteration.push_back(iteration);
    mesh.set_scaffolding_vertices_correspondence();
    refresh_bond_forces();
}

void ProteinAssembly::refresh_bond_forces()
{
    if (!rigid() && mesh.param.proteinAssemblyLatticeEnergy == "kernel" && !latticeTerms.empty())
    {
        // The lattice has just been left in a new state. Its energy, which
        // the Mesh is about to be asked for here and again in the next full
        // evaluation, from one pass of the kernel instead of the Mesh's own
        // routine (Param::proteinAssemblyLatticeEnergy).
        energyScratch.resize(6 * static_cast<std::size_t>(monomer_count()));
        mesh.set_gag_scaffolding_internal_energy(lattice_forces_at(poses(), energyScratch));
    }
    mesh.refresh_scaffolding_bond_forces();
    // Copied where it is when the shapes agree: assigning the vector frees
    // and allocates every Matrix.
    const std::vector<Matrix> &source = mesh.forceOnScaffoldingPoints;
    bool inPlace = membraneForceOnPoints.size() == source.size();
    for (std::size_t i = 0; inPlace && i < source.size(); i++)
    {
        const gsl_matrix *from = source[i].mat;
        const gsl_matrix *to = membraneForceOnPoints[i].mat;
        inPlace = from != NULL && to != NULL && from->size1 == to->size1 && from->size2 == to->size2;
    }
    if (inPlace)
    {
        for (std::size_t i = 0; i < source.size(); i++)
        {
            gsl_matrix_memcpy(membraneForceOnPoints[i].mat, source[i].mat);
        }
    }
    else
    {
        membraneForceOnPoints = source;
    }
}

bool ProteinAssembly::addition_due(int iteration) const
{
    const Param &param = mesh.param;
    if (!param.proteinAssemblyEnabled || complete())
    {
        return false;
    }
    if (iteration < param.proteinAssemblyStartIteration)
    {
        return false;
    }
    return (iteration - param.proteinAssemblyStartIteration) % param.proteinAssemblyAddInterval == 0;
}

std::vector<int> ProteinAssembly::frontier() const
{
    std::vector<int> candidates;
    for (int i = 0; i < monomer_count(); i++)
    {
        if (is_active(i))
        {
            continue;
        }
        for (const int j : bonds[i])
        {
            if (is_active(j))
            {
                candidates.push_back(i);
                break;
            }
        }
    }
    return candidates;
}

Matrix ProteinAssembly::cluster_centroid() const
{
    Matrix centroid(3, 1, true);
    if (addOrder.empty())
    {
        return centroid;
    }
    for (const int i : addOrder)
    {
        centroid += position(i);
    }
    centroid /= static_cast<double>(addOrder.size());
    return centroid;
}

int ProteinAssembly::choose_candidate(const std::vector<int> &candidates)
{
    const std::string &rule = mesh.param.proteinAssemblySelection;
    if (rule == "random")
    {
        return candidates[std::uniform_int_distribution<int>(0, static_cast<int>(candidates.size()) - 1)(rng)];
    }
    if (rule == "nearest")
    {
        // Closest to the cluster's centroid in the lattice as read, so the
        // cluster grows compactly whatever the lattice has done since.
        Matrix centroid(3, 1, true);
        for (const int i : addOrder)
        {
            centroid += referencePoints[i];
        }
        centroid /= static_cast<double>(addOrder.size());
        int best = candidates.front();
        double bestDistance = std::numeric_limits<double>::infinity();
        for (const int i : candidates)
        {
            const double distance = (referencePoints[i] - centroid).calculate_norm();
            if (distance < bestDistance)
            {
                bestDistance = distance;
                best = i;
            }
        }
        return best;
    }
    return *std::min_element(candidates.begin(), candidates.end());
}

void ProteinAssembly::placement_of(int monomer, Matrix &point, Matrix &rotation) const
{
    if (rigid())
    {
        point = referencePoints[monomer] + rigidTranslation;
        rotation = identity3();
        return;
    }
    // Where each assembled neighbour's frame puts it, averaged; the frame of
    // the nearest one.
    Matrix sum(3, 1, true);
    int count = 0;
    int nearest = -1;
    double nearestDistance = std::numeric_limits<double>::infinity();
    for (const int j : bonds[monomer])
    {
        if (!is_active(j))
        {
            continue;
        }
        const Matrix frameChange = mesh.gagSubunits[j].rotation * transpose3(referenceRotations[j]);
        sum += position(j) + frameChange * (referencePoints[monomer] - referencePoints[j]);
        count++;
        const double distance = (referencePoints[monomer] - referencePoints[j]).calculate_norm();
        if (distance < nearestDistance)
        {
            nearestDistance = distance;
            nearest = j;
        }
    }
    if (count == 0)
    {
        point = referencePoints[monomer];
        rotation = referenceRotations[monomer];
        return;
    }
    point = sum / static_cast<double>(count);
    rotation = mesh.gagSubunits[nearest].rotation * transpose3(referenceRotations[nearest]) *
               referenceRotations[monomer];
}

int ProteinAssembly::nearest_vertex(const Matrix &point) const
{
    int best = -1;
    double bestDistance = std::numeric_limits<double>::infinity();
    for (int v = 0; v < static_cast<int>(mesh.vertices.size()); v++)
    {
        const Matrix diff = mesh.vertices[v].coord - point;
        const double d2 = diff(0, 0) * diff(0, 0) + diff(1, 0) * diff(1, 0) + diff(2, 0) * diff(2, 0);
        if (d2 < bestDistance)
        {
            bestDistance = d2;
            best = v;
        }
    }
    return best;
}

double ProteinAssembly::membrane_bond_energy(const Matrix &point) const
{
    if (mesh.scaffolding_binds_surface())
    {
        // Bound to the closest point of the limit surface.
        return mesh.scaffolding_bond_energy_at(point);
    }
    const int v = nearest_vertex(point);
    if (v < 0)
    {
        return 0.0;
    }
    if (mesh.scaffolding_vertex_bond_is_continuous())
    {
        // The bond the force evaluation charges, wall included.
        return mesh.scaffolding_vertex_bond(point, mesh.vertices[v].coord);
    }
    double distance = signed_bond_distance(point, mesh.vertices[v]);
    if (!mesh.param.scaffoldingBondSigned)
    {
        distance = std::fabs(distance);
    }
    const double stretch = distance - mesh.param.lbond;
    return 0.5 * mesh.param.springConst * stretch * stretch;
}

double ProteinAssembly::trial_energy(int monomer, const Matrix &point, const Matrix &rotation) const
{
    double energy = membrane_bond_energy(point);
    if (rigid())
    {
        return energy;
    }
    Mesh::GagSubunit trial = mesh.gagSubunits[monomer];
    trial.rotation = rotation;
    for (const Mesh::GagInteraction &interaction : mesh.gagInteractions)
    {
        const int i = mesh.gagSubunits[interaction.subunit1].pointIndex;
        const int j = mesh.gagSubunits[interaction.subunit2].pointIndex;
        if (i == monomer && is_active(j))
        {
            energy += mesh.gag_interaction_energy(interaction, point, position(j), trial, mesh.gagSubunits[j]);
        }
        else if (j == monomer && is_active(i))
        {
            energy += mesh.gag_interaction_energy(interaction, position(i), point, mesh.gagSubunits[i], trial);
        }
    }
    return energy;
}

bool ProteinAssembly::attempt_addition(int iteration)
{
    if (complete())
    {
        return false;
    }
    const std::vector<int> candidates = frontier();
    if (candidates.empty())
    {
        return false;
    }
    attempts++;
    const int monomer = choose_candidate(candidates);
    Matrix point(3, 1, true);
    Matrix rotation = identity3();
    placement_of(monomer, point, rotation);

    double energy = 0.0;
    double probability = 1.0;
    bool accept = true;
    if (mesh.param.proteinAssemblyAcceptance == "metropolis")
    {
        energy = trial_energy(monomer, point, rotation);
        const double cost = (energy + mesh.param.proteinAssemblyBindingEnergy) / mesh.param.KBT;
        probability = (cost <= 0.0) ? 1.0 : std::exp(-cost);
        accept = std::uniform_real_distribution<double>(0.0, 1.0)(rng) < probability;
    }
    lastTrialMonomer = monomer;
    lastTrialEnergy = energy;
    lastTrialProbability = probability;
    lastTrialAccepted = accept;
    if (!accept)
    {
        rejected++;
        return false;
    }
    activate(monomer, iteration, point, rotation);
    accepted++;
    std::cout << "[ProteinAssembly] iteration " << iteration << ": monomer " << monomer << " added at ("
              << point(0, 0) << ", " << point(1, 0) << ", " << point(2, 0) << "), " << active_count() << " of "
              << monomer_count();
    if (mesh.param.proteinAssemblyAcceptance == "metropolis")
    {
        std::cout << ", strain " << energy << " pN.nm, p = " << probability;
    }
    std::cout << std::endl;
    return true;
}

double ProteinAssembly::lattice_energy() const
{
    if (rigid())
    {
        return 0.0;
    }
    return mesh.calculate_gag_scaffolding_internal_energy();
}

void ProteinAssembly::lattice_forces_fd(std::vector<Matrix> &forces, std::vector<Matrix> &torques) const
{
    const int n = monomer_count();
    forces.assign(n, Matrix(3, 1, true));
    torques.assign(n, Matrix(3, 1, true));
    if (rigid())
    {
        return;
    }
    const double h = mesh.param.gagFiniteDifferenceStep;
    const std::vector<Mesh::GagInteraction> &interactions = mesh.gagInteractions;
    // The energy of the interactions touching subunit i, with i's COM and
    // frame replaced.
    auto local_energy = [&](int i, const Matrix &com, const Mesh::GagSubunit &subunit) {
        double energy = 0.0;
        for (const Mesh::GagInteraction &interaction : interactions)
        {
            const int a = mesh.gagSubunits[interaction.subunit1].pointIndex;
            const int b = mesh.gagSubunits[interaction.subunit2].pointIndex;
            if (a == i && is_active(b))
            {
                energy += mesh.gag_interaction_energy(interaction, com, position(b), subunit, mesh.gagSubunits[b]);
            }
            else if (b == i && is_active(a))
            {
                energy += mesh.gag_interaction_energy(interaction, position(a), com, mesh.gagSubunits[a], subunit);
            }
        }
        return energy;
    };
    // Independent per subunit: each reads the positions and frames of the
    // cluster and writes its own force and torque.
    const int nActive = static_cast<int>(addOrder.size());
#pragma omp parallel for schedule(dynamic, 4)
    for (int k = 0; k < nActive; k++)
    {
        const int i = addOrder[k];
        const Matrix &com = position(i);
        const Mesh::GagSubunit &subunit = mesh.gagSubunits[i];
        for (int axis = 0; axis < 3; axis++)
        {
            Matrix plus(com);
            Matrix minus(com);
            plus.set(axis, 0, com(axis, 0) + h);
            minus.set(axis, 0, com(axis, 0) - h);
            forces[i].set(axis, 0, -(local_energy(i, plus, subunit) - local_energy(i, minus, subunit)) / (2.0 * h));

            Matrix axisVector(3, 1, true);
            axisVector.set(axis, 0, 1.0);
            Mesh::GagSubunit turned = subunit;
            turned.rotation = rotation_from_axis_angle(axisVector, h) * subunit.rotation;
            const double ePlus = local_energy(i, com, turned);
            turned.rotation = rotation_from_axis_angle(axisVector, -h) * subunit.rotation;
            const double eMinus = local_energy(i, com, turned);
            torques[i].set(axis, 0, -(ePlus - eMinus) / (2.0 * h));
        }
    }
}


void ProteinAssembly::build_lattice_terms()
{
    latticeTerms.clear();
    for (const Mesh::GagInteraction &interaction : mesh.gagInteractions)
    {
        const Mesh::GagSubunit &s1 = mesh.gagSubunits[interaction.subunit1];
        const Mesh::GagSubunit &s2 = mesh.gagSubunits[interaction.subunit2];
        lattice_kernel::Term term;
        term.subunit1 = s1.pointIndex;
        term.subunit2 = s2.pointIndex;
        const Matrix &l1 = s1.localInterfaces.at(interaction.interface1);
        const Matrix &l2 = s2.localInterfaces.at(interaction.interface2);
        for (int d = 0; d < 3; d++)
        {
            term.local1[d] = l1(d, 0);
            term.local2[d] = l2(d, 0);
            term.reference1[d] = s1.localReferenceVector(d, 0);
            term.reference2[d] = s2.localReferenceVector(d, 0);
        }
        term.hasReference = s1.hasReferenceVector && s2.hasReferenceVector;
        term.sigma0 = interaction.expectedSigma;
        term.theta10 = interaction.assocAngles[0];
        term.theta20 = interaction.assocAngles[1];
        term.phi10 = interaction.assocAngles[2];
        term.phi20 = interaction.assocAngles[3];
        term.omega0 = interaction.assocAngles[4];
        latticeTerms.push_back(term);
    }
}

std::vector<lattice_kernel::Pose> ProteinAssembly::poses() const
{
    const int n = monomer_count();
    std::vector<lattice_kernel::Pose> out(n);
    // Read from the matrices' storage: this runs for every subunit of the
    // lattice, assembled or not, more than once a step, and a checked
    // accessor call per entry was a tenth of a step at 550 subunits.
    for (int i = 0; i < n; i++)
    {
        const gsl_matrix *com = position(i).mat;
        for (int d = 0; d < 3; d++)
        {
            out[i].com[d] = com->data[d * com->tda];
        }
        if (i < static_cast<int>(mesh.gagSubunits.size()))
        {
            const gsl_matrix *R = mesh.gagSubunits[i].rotation.mat;
            for (int r = 0; r < 3; r++)
            {
                for (int c = 0; c < 3; c++)
                {
                    out[i].rotation[3 * r + c] = R->data[r * R->tda + c];
                }
            }
        }
    }
    return out;
}

namespace
{
lattice_kernel::Stiffness kernel_stiffness(const Param &param)
{
    lattice_kernel::Stiffness k;
    k.kSigma = param.gagKsigma;
    k.kTheta = param.gagKtheta;
    k.kPhi = param.gagKphi;
    k.kOmega = param.gagKomega;
    k.idealized = param.isIdealizedProteinLatticeEnergyIncluded;
    return k;
}
} // namespace

double ProteinAssembly::lattice_forces_at(const std::vector<lattice_kernel::Pose> &poseOf,
                                          std::vector<double> &generalized) const
{
    const Param &param = mesh.param;
    const lattice_kernel::Stiffness k = kernel_stiffness(param);
    for (const int i : addOrder)
    {
        for (int d = 0; d < 6; d++)
        {
            generalized[6 * i + d] = 0.0;
        }
    }
    double energy = 0.0;
    // Serial: 262 terms take about 35 us, and the implicit step calls this
    // a hundred times a step; a parallel region here cost more than it
    // saved (54.9 s against 31.5 s for the same 3000 steps on 8 threads).
    for (const lattice_kernel::Term &term : latticeTerms)
    {
        const int a = term.subunit1;
        const int b = term.subunit2;
        if (!is_active(a) || !is_active(b))
        {
            continue;
        }
        energy += lattice_kernel::evaluate(term, poseOf[a], poseOf[b], k, &generalized[6 * a], &generalized[6 * b],
                                           &generalized[6 * a + 3], &generalized[6 * b + 3]);
    }
    return energy;
}

void ProteinAssembly::lattice_forces_analytic(std::vector<Matrix> &forces, std::vector<Matrix> &torques) const
{
    const int n = monomer_count();
    forces.assign(n, Matrix(3, 1, true));
    torques.assign(n, Matrix(3, 1, true));
    if (rigid())
    {
        return;
    }
    std::vector<double> generalized(6 * static_cast<std::size_t>(n), 0.0);
    lattice_forces_at(poses(), generalized);
    for (const int i : addOrder)
    {
        for (int d = 0; d < 3; d++)
        {
            forces[i].set(d, 0, generalized[6 * i + d]);
            torques[i].set(d, 0, generalized[6 * i + 3 + d]);
        }
    }
}

void ProteinAssembly::lattice_forces(std::vector<Matrix> &forces, std::vector<Matrix> &torques) const
{
    if (mesh.param.proteinAssemblyLatticeForces == "finite-difference")
    {
        lattice_forces_fd(forces, torques);
    }
    else
    {
        lattice_forces_analytic(forces, torques);
    }
}

namespace
{
/// R <- Rot(theta) R0 for the rotation vector theta (axis-angle), row-major.
void rotate_pose(const double *R0, const double *theta, double *R)
{
    const double angle = std::sqrt(theta[0] * theta[0] + theta[1] * theta[1] + theta[2] * theta[2]);
    if (angle < 1.0e-16)
    {
        for (int d = 0; d < 9; d++)
        {
            R[d] = R0[d];
        }
        return;
    }
    const double x = theta[0] / angle;
    const double y = theta[1] / angle;
    const double z = theta[2] / angle;
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    const double t = 1.0 - c;
    const double Q[9] = {c + x * x * t,     x * y * t - z * s, x * z * t + y * s,
                         y * x * t + z * s, c + y * y * t,     y * z * t - x * s,
                         z * x * t - y * s, z * y * t + x * s, c + z * z * t};
    for (int r = 0; r < 3; r++)
    {
        for (int col = 0; col < 3; col++)
        {
            R[3 * r + col] = Q[3 * r] * R0[col] + Q[3 * r + 1] * R0[3 + col] + Q[3 * r + 2] * R0[6 + col];
        }
    }
}
} // namespace

bool ProteinAssembly::build_lattice_factor(double dt, const std::vector<lattice_kernel::Pose> &poseOf)
{
    const Param &param = mesh.param;
    const int nA = static_cast<int>(addOrder.size());
    std::vector<int> localOf(monomer_count(), -1);
    for (int k = 0; k < nA; k++)
    {
        localOf[addOrder[k]] = k;
    }
    std::vector<int> activeTerms;
    for (std::size_t t = 0; t < latticeTerms.size(); t++)
    {
        if (localOf[latticeTerms[t].subunit1] >= 0 && localOf[latticeTerms[t].subunit2] >= 0 &&
            latticeTerms[t].subunit1 != latticeTerms[t].subunit2)
        {
            activeTerms.push_back(static_cast<int>(t));
        }
    }
    if (!latticeFactor.analyzed() || nA != factorActiveCount)
    {
        std::vector<std::pair<int, int>> edges;
        edges.reserve(activeTerms.size());
        for (const int t : activeTerms)
        {
            edges.emplace_back(localOf[latticeTerms[t].subunit1], localOf[latticeTerms[t].subunit2]);
        }
        latticeFactor.analyze(nA, edges);
    }
    factorActiveCount = nA;
    factorTimeStep = dt;
    factorBuilds++;
    // Kept for a restart, which rebuilds this factor from the same poses.
    factorPoses = poseOf;
    latticeFactor.clear();
    latticeFactor.add_identity(1.0);

    const lattice_kernel::Stiffness stiffness = kernel_stiffness(param);
    // sqrt(mobility) of a bond's twelve coordinates: translation and
    // rotation of subunit 1, then of subunit 2.
    double scale[12];
    for (int q = 0; q < 12; q++)
    {
        scale[q] = std::sqrt((q % 6 < 3) ? param.proteinAssemblyMobility : param.proteinAssemblyRotationalMobility);
    }
    const double h = 1.0e-5; // nm and rad
    gsl_matrix *block = gsl_matrix_alloc(12, 12);
    gsl_matrix *vectors = gsl_matrix_alloc(12, 12);
    gsl_vector *values = gsl_vector_alloc(12);
    gsl_eigen_symmv_workspace *workspace = gsl_eigen_symmv_alloc(12);
    double H[144], positive[144], piece[BlockCholesky::BB];
    for (const int t : activeTerms)
    {
        const lattice_kernel::Term &term = latticeTerms[t];
        const lattice_kernel::Pose &pose1 = poseOf[term.subunit1];
        const lattice_kernel::Pose &pose2 = poseOf[term.subunit2];
        // Column j of H = -dG/dx_j, G the generalized force on the pair
        // (force 1, torque 1, force 2, torque 2), x the same twelve
        // coordinates: a shift of a COM or a rotation vector composed onto
        // the subunit's frame, as relax_implicit() moves them.
        for (int j = 0; j < 12; j++)
        {
            double G[2][12];
            for (int side = 0; side < 2; side++)
            {
                lattice_kernel::Pose moved1 = pose1;
                lattice_kernel::Pose moved2 = pose2;
                lattice_kernel::Pose &moved = (j < 6) ? moved1 : moved2;
                const lattice_kernel::Pose &from = (j < 6) ? pose1 : pose2;
                const double step = (side == 0) ? h : -h;
                if (j % 6 < 3)
                {
                    moved.com[j % 6] += step;
                }
                else
                {
                    double theta[3] = {0.0, 0.0, 0.0};
                    theta[j % 6 - 3] = step;
                    rotate_pose(from.rotation, theta, moved.rotation);
                }
                for (int q = 0; q < 12; q++)
                {
                    G[side][q] = 0.0;
                }
                lattice_kernel::evaluate(term, moved1, moved2, stiffness, &G[side][0], &G[side][6], &G[side][3],
                                         &G[side][9]);
            }
            for (int q = 0; q < 12; q++)
            {
                H[12 * q + j] = -(G[0][q] - G[1][q]) / (2.0 * h);
            }
        }
        // Symmetrize and keep the positive part.
        for (int r = 0; r < 12; r++)
        {
            for (int c = 0; c < 12; c++)
            {
                gsl_matrix_set(block, r, c, 0.5 * (H[12 * r + c] + H[12 * c + r]));
            }
        }
        gsl_eigen_symmv(block, values, vectors, workspace);
        for (int q = 0; q < 144; q++)
        {
            positive[q] = 0.0;
        }
        for (int m = 0; m < 12; m++)
        {
            const double lambda = gsl_vector_get(values, m);
            if (!(lambda > 0.0))
            {
                continue;
            }
            for (int r = 0; r < 12; r++)
            {
                const double vr = lambda * gsl_matrix_get(vectors, r, m);
                for (int c = 0; c < 12; c++)
                {
                    positive[12 * r + c] += vr * gsl_matrix_get(vectors, c, m);
                }
            }
        }
        // dt S H+ S, in its four 6 x 6 pieces.
        const int a = localOf[term.subunit1];
        const int b = localOf[term.subunit2];
        const int rowOf[3] = {0, 6, 0};
        const int colOf[3] = {0, 6, 6};
        const int nodeRow[3] = {a, b, a};
        const int nodeCol[3] = {a, b, b};
        for (int part = 0; part < 3; part++)
        {
            for (int r = 0; r < 6; r++)
            {
                for (int c = 0; c < 6; c++)
                {
                    const int R = rowOf[part] + r;
                    const int C = colOf[part] + c;
                    piece[6 * r + c] = dt * scale[R] * scale[C] * positive[12 * R + C];
                }
            }
            latticeFactor.add(nodeRow[part], nodeCol[part], piece);
        }
    }
    gsl_eigen_symmv_free(workspace);
    gsl_vector_free(values);
    gsl_matrix_free(vectors);
    gsl_matrix_free(block);
    factorStale = false;
    factorFresh = true;
    factorFreshIterations = 0;
    factorExcessIterations = 0;
    return latticeFactor.factorize();
}

void ProteinAssembly::relax_implicit(double dt, const std::vector<Matrix> &membraneForce)
{
    // Backward Euler for the active subunits, x1 = x0 + dt M G(x1), with
    // M = diag(mobility, rotationalMobility) per subunit and G the lattice
    // force and torque plus the membrane's force (held). Newton on
    // r(delta) = delta - dt M G(x0 + delta): J = I + dt M H, H = -dG/dx.
    // With S = sqrt(M) the system (I + dt S H S) y = -S^-1 r is solved by
    // conjugate gradients with H v from a directional difference of G, so
    // nothing is assembled. It is symmetric up to a term in the torque,
    // which the preconditioned solve removes (see below). delta is the
    // total displacement from x0 and the rotation vector composed onto R0.
    Param &param = mesh.param;
    const int n = monomer_count();
    const int nA = static_cast<int>(addOrder.size());
    const std::vector<lattice_kernel::Pose> base = poses();
    std::vector<lattice_kernel::Pose> work = base;
    const int dof = 6 * nA;
    std::vector<double> delta(dof, 0.0), sqrtM(dof), g0(6 * n, 0.0), g1(6 * n, 0.0);
    for (int k = 0; k < nA; k++)
    {
        for (int d = 0; d < 3; d++)
        {
            sqrtM[6 * k + d] = std::sqrt(param.proteinAssemblyMobility);
            sqrtM[6 * k + 3 + d] = std::sqrt(param.proteinAssemblyRotationalMobility);
        }
    }
    auto apply = [&](const std::vector<double> &d) {
        for (int k = 0; k < nA; k++)
        {
            const int i = addOrder[k];
            for (int c = 0; c < 3; c++)
            {
                work[i].com[c] = base[i].com[c] + d[6 * k + c];
            }
            rotate_pose(base[i].rotation, &d[6 * k + 3], work[i].rotation);
        }
    };
    // Generalized force at x0 + d, packed per active subunit.
    auto evaluate = [&](const std::vector<double> &d, std::vector<double> &scratch, std::vector<double> &packed) {
        apply(d);
        lattice_forces_at(work, scratch);
        for (int k = 0; k < nA; k++)
        {
            const int i = addOrder[k];
            for (int c = 0; c < 3; c++)
            {
                packed[6 * k + c] = scratch[6 * i + c] + membraneForce[i](c, 0);
                packed[6 * k + 3 + c] = scratch[6 * i + 3 + c];
            }
        }
    };
    std::vector<double> G(dof), Gp(dof), r(dof), rhs(dof), y(dof), res(dof), pdir(dof), Ap(dof), v(dof), dv(dof);
    const double tolerance = std::max(param.proteinAssemblyImplicitTolerance, 1.0e-14);
    const int maxNewton = param.proteinAssemblyImplicitNewtonIterations;
    const int maxCg = std::max(param.proteinAssemblyImplicitMaxIterations, 1);
    // The preconditioner (proteinAssemblyImplicitPreconditioner = factor):
    // a Cholesky factor of I + dt S H+ S from an earlier state of the
    // lattice, rebuilt when the lattice has grown, when dt has changed, or
    // when the stale factor has cost more iterations than a new one would.
    bool preconditioned = param.proteinAssemblyImplicitPreconditioner == "factor" && nA > 1;
    bool builtThisStep = false; // the factor is of the state this step starts from
    if (preconditioned)
    {
        if (factorStale || nA != factorActiveCount || dt != factorTimeStep || !latticeFactor.factorized())
        {
            preconditioned = build_lattice_factor(dt, base);
            builtThisStep = true;
        }
    }
    bool negativeCurvature = false;
    bool factorLost = false; // a rebuild inside a solve failed
    // z = P^-1 res; without a preconditioner z is res itself, and the
    // iteration below is then the plain conjugate gradients it was.
    std::vector<double> zStore(preconditioned ? dof : 0);
    // (preconditioned does not change after this point)
    const std::vector<double> &z = preconditioned ? zStore : res;
    int worstSolve = 0;
    // The cap on the step (proteinAssemblyImplicitMaxStep), per degree of
    // freedom: nm for a translation, cap / interface distance rad for a
    // rotation. The conjugate-gradient iterate is stopped where delta first
    // reaches it.
    const double cap = param.proteinAssemblyImplicitMaxStep;
    const double capRotation = cap / std::max(param.proteinAssemblyInterfaceDistance, 1.0e-6);
    // Largest t in [0, tMax] with |delta + S (y + t p)| within the cap.
    auto within_cap = [&](const std::vector<double> &yNow, const std::vector<double> &direction, double tMax) {
        double t = tMax;
        for (int q = 0; q < dof; q++)
        {
            const double slope = sqrtM[q] * direction[q];
            if (slope == 0.0)
            {
                continue;
            }
            const double bound = (q % 6 < 3) ? cap : capRotation;
            const double here = delta[q] + sqrtM[q] * yNow[q];
            const double room = (slope > 0.0) ? (bound - here) / slope : (-bound - here) / slope;
            t = std::min(t, std::max(room, 0.0));
        }
        return t;
    };
    lastNewtonIterations = 0;
    lastSolverIterations = 0;
    lastStepCapped = false;
    for (int newton = 0; newton < maxNewton; newton++)
    {
        evaluate(delta, g0, G);
        double rNorm = 0.0;
        double dNorm = 0.0;
        for (int q = 0; q < dof; q++)
        {
            r[q] = delta[q] - dt * sqrtM[q] * sqrtM[q] * G[q];
            rNorm = std::max(rNorm, std::abs(r[q]));
            dNorm = std::max(dNorm, std::abs(delta[q]));
        }
        if (rNorm <= tolerance * dNorm + 1.0e-12)
        {
            break;
        }
        lastNewtonIterations++;
        // A y = rhs, A = I + dt S H S, rhs = -S^-1 r.
        double rhsNorm = 0.0;
        for (int q = 0; q < dof; q++)
        {
            rhs[q] = -r[q] / sqrtM[q];
            rhsNorm += rhs[q] * rhs[q];
        }
        rhsNorm = std::sqrt(rhsNorm);
        if (rhsNorm == 0.0)
        {
            break;
        }
        // rz = res . z, which is |res|^2 without a preconditioner.
        double rz = 0.0;
        auto start_solve = [&]() {
            for (int q = 0; q < dof; q++)
            {
                y[q] = 0.0;
                res[q] = rhs[q];
            }
            rz = rhsNorm * rhsNorm;
            if (preconditioned)
            {
                latticeFactor.solve(res.data(), zStore.data());
                rz = 0.0;
                for (int q = 0; q < dof; q++)
                {
                    rz += res[q] * z[q];
                }
            }
            for (int q = 0; q < dof; q++)
            {
                pdir[q] = z[q];
            }
        };
        start_solve();
        int solveStart = lastSolverIterations;
        bool settled = false; // converged, or stopped at the cap or on negative curvature
        for (int cg = 0; cg < maxCg; cg++)
        {
            // Ap = p + dt S H (S p), H u = -(G(delta + eps u) - G(delta)) / eps.
            double pNorm = 0.0;
            for (int q = 0; q < dof; q++)
            {
                v[q] = sqrtM[q] * pdir[q];
                pNorm = std::max(pNorm, std::abs(v[q]));
            }
            const double eps = 1.0e-6 / std::max(pNorm, 1.0e-300);
            for (int q = 0; q < dof; q++)
            {
                dv[q] = delta[q] + eps * v[q];
            }
            evaluate(dv, g1, Gp);
            if (preconditioned)
            {
                // The torque is the derivative of the energy for a rotation
                // composed onto the current frame, not for the rotation
                // vector delta, and the two differ at first order in the
                // rotation: the difference above is H_c v + (1/2) T x v on a
                // subunit's rotation, H_c the symmetric Hessian in delta and
                // T the torque on it. Where the lattice is strained T is
                // not small, the operator is not symmetric, and conjugate
                // gradients stall on it (measured: the preconditioned
                // iteration stops gaining at a relative residual of 3e-5).
                // Take the antisymmetric part out: the system is then the
                // symmetric one the factor is built for. As a Jacobian of
                // the backward-Euler residual it is off by that part, of
                // relative size the lattice's strain, so one Newton
                // iteration gives a step that differs from the plain
                // solver's at the order of the linearization's own error,
                // and Newton iterated to convergence gives the same step.
                for (int k = 0; k < nA; k++)
                {
                    const double *T = &G[6 * k + 3];
                    const double *w = &v[6 * k + 3];
                    Gp[6 * k + 3] += 0.5 * eps * (T[1] * w[2] - T[2] * w[1]);
                    Gp[6 * k + 4] += 0.5 * eps * (T[2] * w[0] - T[0] * w[2]);
                    Gp[6 * k + 5] += 0.5 * eps * (T[0] * w[1] - T[1] * w[0]);
                }
            }
            double pAp = 0.0;
            for (int q = 0; q < dof; q++)
            {
                const double Hv = -(Gp[q] - G[q]) / eps;
                Ap[q] = pdir[q] + dt * sqrtM[q] * Hv;
                pAp += pdir[q] * Ap[q];
            }
            lastSolverIterations++;
            // A factor from an earlier state that has already cost this
            // one solve the whole refresh budget is not worth finishing
            // with: far from the state it was built at, a stale factor can
            // be worse than none. Build the one of this state and start the
            // solve again.
            if (preconditioned && !builtThisStep && !factorFresh &&
                (lastSolverIterations - solveStart) - factorFreshIterations > param.proteinAssemblyImplicitRefreshIterations)
            {
                builtThisStep = true;
                if (build_lattice_factor(dt, base))
                {
                    start_solve();
                    solveStart = lastSolverIterations;
                    cg = -1;
                    continue;
                }
                // The lattice is not finite and there is no factor left to
                // go on with: keep what was gained and end the step.
                factorStale = true;
                factorLost = true;
                break;
            }
            if (!(pAp > 0.0))
            {
                // Negative curvature: the quadratic model is unbounded
                // along p; keep what was gained. If nothing was, take
                // steepest descent, which with the preconditioner is the
                // step of its positive model, P y = rhs (p is z here).
                if (cg == 0)
                {
                    const double t = (cap > 0.0) ? within_cap(y, pdir, 1.0) : 1.0;
                    lastStepCapped = lastStepCapped || t < 1.0;
                    for (int q = 0; q < dof; q++)
                    {
                        y[q] = t * pdir[q];
                    }
                }
                negativeCurvature = true;
                negativeCurvatureStops++;
                settled = true;
                break;
            }
            double alpha = rz / pAp;
            if (cap > 0.0)
            {
                const double t = within_cap(y, pdir, alpha);
                if (t < alpha)
                {
                    // The model's minimizer along p lies outside the cap:
                    // go to the cap and stop (Steihaug).
                    for (int q = 0; q < dof; q++)
                    {
                        y[q] += t * pdir[q];
                    }
                    lastStepCapped = true;
                    settled = true;
                    break;
                }
            }
            double newResSq = 0.0;
            for (int q = 0; q < dof; q++)
            {
                y[q] += alpha * pdir[q];
                res[q] -= alpha * Ap[q];
                newResSq += res[q] * res[q];
            }
            if (std::sqrt(newResSq) <= tolerance * rhsNorm)
            {
                settled = true;
                break;
            }
            double newRz = newResSq;
            if (preconditioned)
            {
                latticeFactor.solve(res.data(), zStore.data());
                newRz = 0.0;
                for (int q = 0; q < dof; q++)
                {
                    newRz += res[q] * z[q];
                }
            }
            const double beta = newRz / rz;
            rz = newRz;
            for (int q = 0; q < dof; q++)
            {
                pdir[q] = z[q] + beta * pdir[q];
            }
        }
        if (!settled)
        {
            solverCeilingHits++;
        }
        worstSolve = std::max(worstSolve, lastSolverIterations - solveStart);
        for (int q = 0; q < dof; q++)
        {
            delta[q] += sqrtM[q] * y[q];
        }
        if (lastStepCapped || factorLost)
        {
            // At the cap: another Newton iteration has nowhere to go.
            break;
        }
    }
    if (preconditioned && worstSolve > 0 && !lastStepCapped && !negativeCurvature && !factorLost)
    {
        // What the factor's age has cost since it was built, against the
        // count of the first solve with it. A step stopped at the cap or on
        // negative curvature says nothing about the factor and is not
        // counted.
        if (factorFresh)
        {
            factorFresh = false;
            factorFreshIterations = worstSolve;
        }
        else
        {
            factorExcessIterations += std::max(worstSolve - factorFreshIterations, 0);
            if (factorExcessIterations > param.proteinAssemblyImplicitRefreshIterations)
            {
                factorStale = true;
            }
        }
    }
    cappedSteps += lastStepCapped ? 1 : 0;
    implicitSteps++;
    newtonIterationsSinceLog += lastNewtonIterations;
    solverIterationsSinceLog += lastSolverIterations;
    relaxationsSinceLog++;
    apply(delta);
    for (int k = 0; k < nA; k++)
    {
        const int i = addOrder[k];
        for (int c = 0; c < 3; c++)
        {
            param.scaffoldingPoints[i].set(c, 0, work[i].com[c]);
        }
        Matrix &R = mesh.gagSubunits[i].rotation;
        for (int rr = 0; rr < 3; rr++)
        {
            for (int cc = 0; cc < 3; cc++)
            {
                R.set(rr, cc, work[i].rotation[3 * rr + cc]);
            }
        }
    }
}

int ProteinAssembly::relaxation_substeps() const
{
    const Param &param = mesh.param;
    if (rigid() || param.proteinAssemblyLatticeIntegrator == "implicit")
    {
        return 1;
    }
    int maxDegree = 0;
    for (const std::vector<int> &adjacency : bonds)
    {
        maxDegree = std::max(maxDegree, static_cast<int>(adjacency.size()));
    }
    const double d = std::max(param.proteinAssemblyInterfaceDistance, 1.0e-6);
    const double kTranslation = maxDegree * (param.gagKsigma + 2.0 * param.gagKtheta / (d * d));
    const double kRotation = maxDegree * (2.0 * param.gagKtheta + param.gagKomega + param.gagKsigma * d * d);
    const double dt = param.proteinAssemblyPropagateInterval * param.timeStep;
    const double translation = param.proteinAssemblyMobility * kTranslation * dt;
    const double rotation = param.proteinAssemblyRotationalMobility * kRotation * dt;
    const double worst = std::max(translation, rotation);
    return std::max(1, static_cast<int>(std::ceil(2.0 * worst)));
}

void ProteinAssembly::relax(int iteration)
{
    Param &param = mesh.param;
    if (!param.proteinAssemblyEnabled || addOrder.empty())
    {
        return;
    }
    if (iteration % param.proteinAssemblyPropagateInterval != 0)
    {
        return;
    }
    const int substeps = std::max(relaxationSubsteps, 1);
    const double dt = param.proteinAssemblyPropagateInterval * param.timeStep / substeps;
    const double mobility = param.proteinAssemblyMobility;
    const double rotationalMobility = param.proteinAssemblyRotationalMobility;
    std::vector<Matrix> latticeForce;
    std::vector<Matrix> latticeTorque;
    // The membrane's force on the proteins for this step: the reactions of
    // the vertex forces the Brownian step just taken was driven by
    // (refresh_bond_forces()), held fixed over the substeps, which exist for
    // the lattice's own stiff forces.
    if (membraneForceOnPoints.size() != static_cast<std::size_t>(monomer_count()))
    {
        refresh_bond_forces();
    }
    const std::vector<Matrix> &membraneForce = membraneForceOnPoints;
    for (int k = 0; k < substeps; k++)
    {
        if (rigid())
        {
            Matrix total(3, 1, true);
            for (const int i : addOrder)
            {
                total += membraneForce[i];
            }
            const Matrix shift = (mobility * dt) * total;
            for (Matrix &point : param.scaffoldingPoints)
            {
                point += shift;
            }
            rigidTranslation += shift;
        }
        else if (param.proteinAssemblyLatticeIntegrator == "implicit")
        {
            relax_implicit(dt, membraneForce);
        }
        else
        {
            lattice_forces(latticeForce, latticeTorque);
            for (const int i : addOrder)
            {
                const Matrix force = membraneForce[i] + latticeForce[i];
                param.scaffoldingPoints[i] += (mobility * dt) * force;
                const Matrix turn = (rotationalMobility * dt) * latticeTorque[i];
                const double angle = turn.calculate_norm();
                if (angle > 0.0)
                {
                    mesh.gagSubunits[i].rotation = rotation_from_axis_angle(turn, angle) * mesh.gagSubunits[i].rotation;
                }
            }
        }
    }
    // Re-tie the monomers to their nearest vertices on the re-binding
    // interval (Param::proteinAssemblyRebindInterval; every step by default),
    // and leave the bond forces current for the next Brownian step.
    if (param.proteinAssemblyRebindInterval > 0 && iteration % param.proteinAssemblyRebindInterval == 0)
    {
        mesh.set_scaffolding_vertices_correspondence();
    }
    refresh_bond_forces();
}

void ProteinAssembly::append_log(const std::string &filepath, int iteration)
{
    std::ofstream out(filepath, std::ios::app);
    if (!out)
    {
        throw std::runtime_error("[ProteinAssembly::append_log] cannot open " + filepath);
    }
    if (!logHeaderWritten)
    {
        out << "iteration,active,attempts,accepted,rejected,E_bond,E_lattice,"
               "centroid_x,centroid_y,centroid_z,translation_x,translation_y,translation_z,"
               "max_bond_stretch,last_trial_monomer,last_trial_energy,last_trial_probability,last_trial_accepted,"
               "newton_iterations_mean,solver_iterations_mean\n";
        logHeaderWritten = true;
    }
    double bondEnergy = 0.0;
    double maxStretch = 0.0;
    const std::vector<int> &correspondence = mesh.param.scaffoldingPoints_correspondingVertexIndex;
    for (const int i : addOrder)
    {
        if (i >= static_cast<int>(correspondence.size()) || correspondence[i] < 0)
        {
            continue;
        }
        double distance = 0.0;
        if (mesh.scaffolding_binds_surface())
        {
            // The bond ends on the surface point, not on a vertex.
            double bound[3];
            if (!mesh.scaffolding_bound_position(i, bound))
            {
                continue;
            }
            const Matrix &p = position(i);
            const double dx = bound[0] - p(0, 0);
            const double dy = bound[1] - p(1, 0);
            const double dz = bound[2] - p(2, 0);
            distance = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double diff[3] = {dx, dy, dz};
            const ScaffoldSurfaceBinding *binding =
                (i < static_cast<int>(mesh.scaffoldingSurfaceBindings.size())) ? &mesh.scaffoldingSurfaceBindings[i]
                                                                               : nullptr;
            if (mesh.scaffolding_bond_is_behind(diff, binding))
            {
                distance = -distance;
            }
            if (mesh.scaffolding_surface_bond_is_continuous())
            {
                // The continuous surface bond: the energy the evaluation
                // charges, and the stretch of the signed distance.
                bondEnergy += mesh.scaffolding_bond_energy(p, bound, binding);
                maxStretch = std::max(maxStretch, std::fabs(distance - mesh.param.lbond));
                continue;
            }
        }
        else if (mesh.scaffolding_vertex_bond_is_continuous())
        {
            // The continuous vertex bond: the energy with its wall, and the
            // stretch of the distance itself, which carries no sign here.
            const Matrix &coord = mesh.vertices[correspondence[i]].coord;
            bondEnergy += mesh.scaffolding_vertex_bond(position(i), coord);
            const double stretch = std::fabs(signed_bond_distance(position(i), mesh.vertices[correspondence[i]])) -
                                   mesh.param.lbond;
            maxStretch = std::max(maxStretch, std::fabs(stretch));
            continue;
        }
        else
        {
            distance = signed_bond_distance(position(i), mesh.vertices[correspondence[i]]);
        }
        if (!mesh.param.scaffoldingBondSigned)
        {
            distance = std::fabs(distance);
        }
        const double stretch = distance - mesh.param.lbond;
        bondEnergy += 0.5 * mesh.param.springConst * stretch * stretch;
        maxStretch = std::max(maxStretch, std::fabs(stretch));
    }
    latticeEnergy = lattice_energy();
    const Matrix centroid = cluster_centroid();
    out.precision(10);
    out << iteration << ',' << active_count() << ',' << attempts << ',' << accepted << ',' << rejected << ','
        << bondEnergy << ',' << latticeEnergy << ',' << centroid(0, 0) << ',' << centroid(1, 0) << ','
        << centroid(2, 0) << ',' << rigidTranslation(0, 0) << ',' << rigidTranslation(1, 0) << ','
        << rigidTranslation(2, 0) << ',' << maxStretch << ',' << lastTrialMonomer << ',' << lastTrialEnergy
        << ',' << lastTrialProbability << ',' << (lastTrialAccepted ? 1 : 0) << ','
        << (relaxationsSinceLog > 0 ? static_cast<double>(newtonIterationsSinceLog) / relaxationsSinceLog : 0.0) << ','
        << (relaxationsSinceLog > 0 ? static_cast<double>(solverIterationsSinceLog) / relaxationsSinceLog : 0.0) << '\n';
    newtonIterationsSinceLog = 0;
    solverIterationsSinceLog = 0;
    relaxationsSinceLog = 0;
}

ScaffoldSurfaceBinding ProteinAssembly::binding_and_point(int i, double bound[3]) const
{
    ScaffoldSurfaceBinding binding;
    if (i < static_cast<int>(mesh.scaffoldingSurfaceBindings.size()))
    {
        binding = mesh.scaffoldingSurfaceBindings[i];
    }
    bound[0] = bound[1] = bound[2] = 0.0;
    if (binding.face >= 0)
    {
        mesh.surface_binding_position(binding, bound);
    }
    return binding;
}

void ProteinAssembly::add_frame_arrays(slimed::TrajectoryArrays &frame) const
{
    const std::vector<int> &correspondence = mesh.param.scaffoldingPoints_correspondingVertexIndex;
    const std::size_t rows = addOrder.size();
    const bool onSurface = mesh.scaffolding_binds_surface();
    std::vector<double> points;
    std::vector<double> normals;
    std::vector<int> boundVertices;
    std::vector<int> faces;
    std::vector<int> corners;
    std::vector<double> barycentric;
    std::vector<double> boundPoints;
    for (const int i : addOrder)
    {
        const Matrix &p = position(i);
        const Matrix nrm = normal(i);
        for (int axis = 0; axis < 3; axis++)
        {
            points.push_back(p(axis, 0));
            normals.push_back(nrm(axis, 0));
        }
        boundVertices.push_back((i < static_cast<int>(correspondence.size())) ? correspondence[i] : -1);
        if (onSurface)
        {
            double bound[3];
            const ScaffoldSurfaceBinding binding = binding_and_point(i, bound);
            faces.push_back(binding.face);
            corners.insert(corners.end(), binding.corner, binding.corner + 3);
            barycentric.insert(barycentric.end(), binding.bary, binding.bary + 3);
            boundPoints.insert(boundPoints.end(), bound, bound + 3);
        }
    }
    frame.integers("protein_monomer", rows, 1, addOrder);
    frame.integers("protein_added_at", rows, 1, addIteration);
    frame.reals("protein_position", rows, 3, points);
    frame.reals("protein_normal", rows, 3, normals);
    frame.integers("protein_vertex", rows, 1, boundVertices);
    if (onSurface)
    {
        frame.integers("protein_face", rows, 1, faces);
        frame.integers("protein_corners", rows, 3, corners);
        frame.reals("protein_barycentric", rows, 3, barycentric);
        frame.reals("protein_bound_point", rows, 3, boundPoints);
    }
}

void ProteinAssembly::append_frame(const std::string &filepath, int iteration)
{
    std::ofstream out(filepath, std::ios::app);
    if (!out)
    {
        throw std::runtime_error("[ProteinAssembly::append_frame] cannot open " + filepath);
    }
    if (!frameHeaderWritten)
    {
        out << "iteration,monomer,x,y,z,nx,ny,nz,vertex,added_at";
        if (mesh.scaffolding_binds_surface())
        {
            // Where on the membrane the monomer is bound: the face, its
            // three corner vertices, the barycentric coordinates on them,
            // and the surface point.
            out << ",face,v0,v1,v2,b0,b1,b2,bound_x,bound_y,bound_z";
        }
        out << '\n';
        frameHeaderWritten = true;
    }
    const std::vector<int> &correspondence = mesh.param.scaffoldingPoints_correspondingVertexIndex;
    out.precision(10);
    for (std::size_t k = 0; k < addOrder.size(); k++)
    {
        const int i = addOrder[k];
        const Matrix &p = position(i);
        const Matrix nrm = normal(i);
        const int vertex = (i < static_cast<int>(correspondence.size())) ? correspondence[i] : -1;
        out << iteration << ',' << i << ',' << p(0, 0) << ',' << p(1, 0) << ',' << p(2, 0) << ',' << nrm(0, 0)
            << ',' << nrm(1, 0) << ',' << nrm(2, 0) << ',' << vertex << ',' << addIteration[k];
        if (mesh.scaffolding_binds_surface())
        {
            double bound[3];
            const ScaffoldSurfaceBinding binding = binding_and_point(i, bound);
            out << ',' << binding.face << ',' << binding.corner[0] << ',' << binding.corner[1] << ','
                << binding.corner[2] << ',' << binding.bary[0] << ',' << binding.bary[1] << ','
                << binding.bary[2] << ',' << bound[0] << ',' << bound[1] << ',' << bound[2];
        }
        out << '\n';
    }
}

void ProteinAssembly::save_state(slimed::BinaryWriter &out) const
{
    out.tag("assembly");
    out.i32(monomer_count());
    out.vec(addOrder);
    out.vec(addIteration);
    out.i64(attempts);
    out.i64(accepted);
    out.i64(rejected);
    {
        // The generator's whole state, in the text form the standard defines.
        std::ostringstream state;
        state << rng;
        out.str(state.str());
    }
    out.matrix(rigidTranslation);
    out.f64(lastTrialEnergy);
    out.f64(lastTrialProbability);
    out.i32(lastTrialMonomer);
    out.flag(lastTrialAccepted);
    out.f64(latticeEnergy);
    out.i32(relaxationSubsteps);
    out.i32(lastNewtonIterations);
    out.i32(lastSolverIterations);
    out.i64(newtonIterationsSinceLog);
    out.i64(solverIterationsSinceLog);
    out.i64(relaxationsSinceLog);
    out.flag(lastStepCapped);
    out.i64(cappedSteps);
    out.i64(implicitSteps);
    out.i64(solverCeilingHits);
    out.i64(negativeCurvatureStops);
    out.i64(factorBuilds);
    out.i64(static_cast<long long>(membraneForceOnPoints.size()));
    for (const Matrix &force : membraneForceOnPoints)
    {
        out.matrix(force);
    }

    // The preconditioner. The factor itself is not written: it is a
    // function of the poses it was built at, the step and the active set,
    // and those are.
    out.tag("assembly-factor");
    const bool factorInUse = latticeFactor.factorized() && factorActiveCount == active_count() &&
                             factorPoses.size() == static_cast<std::size_t>(monomer_count());
    out.flag(factorInUse);
    out.i32(factorActiveCount);
    out.f64(factorTimeStep);
    out.flag(factorStale);
    out.flag(factorFresh);
    out.i32(factorFreshIterations);
    out.i64(factorExcessIterations);
    if (factorInUse)
    {
        out.vec(factorPoses);
    }
    out.tag("assembly-end");
}

void ProteinAssembly::load_state(slimed::BinaryReader &in)
{
    const std::string where = "[ProteinAssembly::load_state] ";
    in.tag("assembly");
    const int n = in.i32();
    if (n != monomer_count())
    {
        throw std::runtime_error(where + "the checkpoint is of a lattice of " + std::to_string(n) +
                                 " monomers; this run's has " + std::to_string(monomer_count()) + ".");
    }
    in.vec(addOrder);
    in.vec(addIteration);
    if (addOrder.size() != addIteration.size())
    {
        throw std::runtime_error(where + "the checkpoint's addition order and iterations disagree in length.");
    }
    for (const int monomer : addOrder)
    {
        if (monomer < 0 || monomer >= n || !mesh.scaffolding_point_active(monomer))
        {
            throw std::runtime_error(where + "the checkpoint's addition order names monomer " +
                                     std::to_string(monomer) + ", which the restored lattice does not hold as active.");
        }
    }
    attempts = in.i64();
    accepted = in.i64();
    rejected = in.i64();
    {
        std::istringstream state(in.str());
        state >> rng;
        if (!state)
        {
            throw std::runtime_error(where + "the checkpoint's random stream could not be read.");
        }
    }
    in.matrix(rigidTranslation);
    lastTrialEnergy = in.f64();
    lastTrialProbability = in.f64();
    lastTrialMonomer = in.i32();
    lastTrialAccepted = in.flag();
    latticeEnergy = in.f64();
    relaxationSubsteps = in.i32();
    lastNewtonIterations = in.i32();
    lastSolverIterations = in.i32();
    newtonIterationsSinceLog = in.i64();
    solverIterationsSinceLog = in.i64();
    relaxationsSinceLog = in.i64();
    lastStepCapped = in.flag();
    cappedSteps = in.i64();
    implicitSteps = in.i64();
    solverCeilingHits = in.i64();
    negativeCurvatureStops = in.i64();
    const long long savedFactorBuilds = in.i64();
    const long long nForces = in.i64();
    if (nForces < 0 || nForces > n)
    {
        throw std::runtime_error(where + "the checkpoint's membrane forces do not fit the lattice.");
    }
    membraneForceOnPoints.assign(static_cast<std::size_t>(nForces), Matrix());
    for (Matrix &force : membraneForceOnPoints)
    {
        in.matrix(force);
    }

    in.tag("assembly-factor");
    const bool factorInUse = in.flag();
    const int savedActiveCount = in.i32();
    const double savedTimeStep = in.f64();
    const bool savedStale = in.flag();
    const bool savedFresh = in.flag();
    const int savedFreshIterations = in.i32();
    const long long savedExcessIterations = in.i64();
    latticeFactor = BlockCholesky();
    factorPoses.clear();
    if (factorInUse)
    {
        std::vector<lattice_kernel::Pose> savedPoses;
        in.vec(savedPoses);
        if (savedPoses.size() != static_cast<std::size_t>(n) || savedActiveCount != active_count())
        {
            throw std::runtime_error(where + "the checkpoint's preconditioner does not fit the lattice.");
        }
        // The build the interrupted run did, again: same poses, same step,
        // same active set in the same order.
        factorActiveCount = -1;
        build_lattice_factor(savedTimeStep, savedPoses);
    }
    factorActiveCount = savedActiveCount;
    factorTimeStep = savedTimeStep;
    factorStale = savedStale;
    factorFresh = savedFresh;
    factorFreshIterations = savedFreshIterations;
    factorExcessIterations = savedExcessIterations;
    factorBuilds = savedFactorBuilds;
    in.tag("assembly-end");

    // The logs this run appends to already have their headers.
    logHeaderWritten = true;
    frameHeaderWritten = true;
}

void ProteinAssembly::load_seed(const slimed::DynamicsSeed &seed)
{
    Param &param = mesh.param;
    const std::string where = "[ProteinAssembly::load_seed] ";
    const int n = monomer_count();
    if (n == 0 || referencePoints.size() != static_cast<std::size_t>(n) || bonds.size() != static_cast<std::size_t>(n))
    {
        throw std::runtime_error(where + "the lattice has not been set up.");
    }
    const int nActive = static_cast<int>(seed.subunits.size());
    if (nActive == 0 || nActive > n)
    {
        throw std::runtime_error(where + "the seed holds " + std::to_string(nActive) + " subunits; the lattice has " +
                                 std::to_string(n) + " monomers.");
    }

    // The seed against the lattice: every subunit a monomer of it, once,
    // and each after the first bonded to one before it, as a cluster grown
    // on this lattice is.
    {
        std::vector<char> listed(n, 0);
        for (int k = 0; k < nActive; k++)
        {
            const slimed::DynamicsSeedSubunit &subunit = seed.subunits[k];
            const int i = subunit.monomer;
            if (i < 0 || i >= n)
            {
                throw std::runtime_error(where + "the seed names monomer " + std::to_string(i) +
                                         "; the lattice has " + std::to_string(n) + ".");
            }
            if (listed[i])
            {
                throw std::runtime_error(where + "the seed lists monomer " + std::to_string(i) + " twice.");
            }
            const double length = std::sqrt(subunit.normal[0] * subunit.normal[0] + subunit.normal[1] * subunit.normal[1] +
                                            subunit.normal[2] * subunit.normal[2]);
            if (!(length > 0.5) || !(length < 2.0))
            {
                throw std::runtime_error(where + "the normal of monomer " + std::to_string(i) + " is not a unit vector.");
            }
            if (k > 0)
            {
                bool attached = false;
                for (const int j : bonds[i])
                {
                    attached = attached || listed[j];
                }
                if (!attached)
                {
                    throw std::runtime_error(where + "monomer " + std::to_string(i) +
                                             " is bonded to none of the subunits listed before it: the seed is not "
                                             "of a cluster grown on this lattice.");
                }
            }
            listed[i] = 1;
        }
    }

    // Back to what setup() left before it placed its first monomer, then
    // the seed's cluster in the seed's order.
    param.scaffoldingPoints = referencePoints;
    if (!rigid())
    {
        for (int i = 0; i < n; i++)
        {
            mesh.gagSubunits[i].rotation = referenceRotations[i];
        }
    }
    mesh.scaffoldingPointActive.assign(n, 0);
    addOrder.clear();
    addIteration.clear();
    rigidTranslation = Matrix(3, 1, true);
    seedFit = SeedFit();
    seedFit.subunits = nActive;
    for (const slimed::DynamicsSeedSubunit &subunit : seed.subunits)
    {
        const int i = subunit.monomer;
        param.scaffoldingPoints[i] = column3(subunit.position[0], subunit.position[1], subunit.position[2]);
        mesh.scaffoldingPointActive[i] = 1;
        addOrder.push_back(i);
        addIteration.push_back(static_cast<int>(subunit.addedAt));
    }

    if (rigid())
    {
        // One translation of the whole lattice, assembled or not.
        Matrix shift(3, 1, true);
        for (const int i : addOrder)
        {
            shift += position(i) - referencePoints[i];
        }
        shift /= static_cast<double>(nActive);
        for (const int i : addOrder)
        {
            seedFit.rigidMismatch =
                std::max(seedFit.rigidMismatch, (position(i) - referencePoints[i] - shift).calculate_norm());
        }
        for (int i = 0; i < n; i++)
        {
            param.scaffoldingPoints[i] = referencePoints[i] + shift;
        }
        rigidTranslation = shift;
    }
    else
    {
        // Every frame as base[k] turned by angle[k] about the logged normal.
        std::vector<lattice_kernel::Pose> poseOf = poses();
        std::vector<std::array<double, 3>> axis(nActive);
        std::vector<std::array<double, 9>> base(nActive);
        for (int k = 0; k < nActive; k++)
        {
            const slimed::DynamicsSeedSubunit &subunit = seed.subunits[k];
            const int i = subunit.monomer;
            Matrix unit = column3(subunit.normal[0], subunit.normal[1], subunit.normal[2]);
            unit /= unit.calculate_norm();
            const double a[3] = {unit(0, 0), unit(1, 0), unit(2, 0)};
            // The frame that puts the reference normal on the logged one by
            // the shortest turn...
            const Matrix aligned = rotation_aligning(referenceRotations[i] * bodyNormals[i], unit);
            // ... and the turn about the normal that brings the reference
            // bond directions closest to the neighbours as they stand: the
            // angle phi maximizing sum_j (Rot(a, phi) u_j) . v_j.
            double sinSum = 0.0;
            double cosSum = 0.0;
            for (const int j : bonds[i])
            {
                if (!is_active(j))
                {
                    continue;
                }
                const Matrix reference = aligned * (referencePoints[j] - referencePoints[i]);
                const Matrix current = position(j) - position(i);
                const double referenceLength = reference.calculate_norm();
                const double currentLength = current.calculate_norm();
                if (!(referenceLength > 0.0) || !(currentLength > 0.0))
                {
                    continue;
                }
                const double u[3] = {reference(0, 0) / referenceLength, reference(1, 0) / referenceLength,
                                     reference(2, 0) / referenceLength};
                const double v[3] = {current(0, 0) / currentLength, current(1, 0) / currentLength,
                                     current(2, 0) / currentLength};
                const double au = a[0] * u[0] + a[1] * u[1] + a[2] * u[2];
                const double av = a[0] * v[0] + a[1] * v[1] + a[2] * v[2];
                cosSum += u[0] * v[0] + u[1] * v[1] + u[2] * v[2] - au * av;
                sinSum += (a[1] * u[2] - a[2] * u[1]) * v[0] + (a[2] * u[0] - a[0] * u[2]) * v[1] +
                          (a[0] * u[1] - a[1] * u[0]) * v[2];
            }
            const double phi = (sinSum == 0.0 && cosSum == 0.0) ? 0.0 : std::atan2(sinSum, cosSum);
            const Matrix rotation = rotation_from_axis_angle(unit, phi) * aligned * referenceRotations[i];
            for (int r = 0; r < 3; r++)
            {
                for (int c = 0; c < 3; c++)
                {
                    base[k][3 * r + c] = rotation(r, c);
                }
                axis[k][r] = a[r];
            }
        }

        // The lattice energy and the torque about each normal (minus the
        // energy's derivative in that angle) at the given angles.
        std::vector<double> generalized(6 * static_cast<std::size_t>(n), 0.0);
        auto evaluate = [&](const std::vector<double> &phi, std::vector<double> &torque) {
            for (int k = 0; k < nActive; k++)
            {
                const int i = addOrder[k];
                const double theta[3] = {phi[k] * axis[k][0], phi[k] * axis[k][1], phi[k] * axis[k][2]};
                rotate_pose(base[k].data(), theta, poseOf[i].rotation);
            }
            const double energy = latticeTerms.empty() ? 0.0 : lattice_forces_at(poseOf, generalized);
            for (int k = 0; k < nActive; k++)
            {
                const double *g = &generalized[6 * static_cast<std::size_t>(addOrder[k]) + 3];
                torque[k] = latticeTerms.empty() ? 0.0 : g[0] * axis[k][0] + g[1] * axis[k][1] + g[2] * axis[k][2];
            }
            return energy;
        };
        auto dot = [](const std::vector<double> &x, const std::vector<double> &y) {
            double sum = 0.0;
            for (std::size_t k = 0; k < x.size(); k++)
            {
                sum += x[k] * y[k];
            }
            return sum;
        };

        std::vector<double> angle(nActive, 0.0);
        std::vector<double> torque(nActive, 0.0);
        double energy = evaluate(angle, torque);
        seedFit.energyAfterGuess = energy;

        // Conjugate gradients (Polak-Ribiere, restarted when it stops
        // pointing downhill). The line search takes one trial step, reads
        // the slope there and goes to where the two slopes say the minimum
        // along the line is, which is exact for a quadratic energy; a step
        // that does not lower the energy is shortened. The first trial is
        // the inverse of a bound on the stiffness about a normal.
        int maxDegree = 0;
        for (const std::vector<int> &adjacency : bonds)
        {
            maxDegree = std::max(maxDegree, static_cast<int>(adjacency.size()));
        }
        const double d = std::max(param.proteinAssemblyInterfaceDistance, 1.0e-6);
        const double stiffness = std::max(1.0, maxDegree * (2.0 * param.gagKtheta + param.gagKphi + param.gagKomega +
                                                            param.gagKsigma * d * d));
        // A torque this small is an angle of about 1e-8 rad from the minimum,
        // the last digit the frame's positions are printed with. Below it the
        // energy differences the line search compares are rounding, so the
        // search also stops when twenty steps in a row have gained less than
        // a part in 1e13 of the energy.
        const double torqueTolerance = 1.0e-8 * stiffness;
        int stalled = 0;
        double step = 1.0 / stiffness;
        std::vector<double> direction = torque;
        std::vector<double> trial(nActive, 0.0);
        std::vector<double> trialTorque(nActive, 0.0);
        std::vector<double> second(nActive, 0.0);
        std::vector<double> secondTorque(nActive, 0.0);
        bool steepest = true;
        const int maxIterations = 20000;
        while (seedFit.iterations < maxIterations)
        {
            double largest = 0.0;
            for (const double t : torque)
            {
                largest = std::max(largest, std::fabs(t));
            }
            if (largest <= torqueTolerance)
            {
                break;
            }
            double slope = dot(torque, direction);
            if (!(slope > 0.0))
            {
                direction = torque;
                slope = dot(torque, torque);
                steepest = true;
            }
            bool moved = false;
            double trialEnergy = energy;
            double taken = step;
            for (int shortening = 0; shortening < 40 && !moved; shortening++)
            {
                for (int k = 0; k < nActive; k++)
                {
                    trial[k] = angle[k] + step * direction[k];
                }
                trialEnergy = evaluate(trial, trialTorque);
                taken = step;
                // Where the slope along the line, read at 0 and at the
                // trial, crosses zero.
                const double trialSlope = dot(trialTorque, direction);
                double best = (slope - trialSlope > 0.0) ? step * slope / (slope - trialSlope) : 2.0 * step;
                best = std::min(std::max(best, 0.1 * step), 10.0 * step);
                if (std::fabs(best - step) > 0.05 * step)
                {
                    for (int k = 0; k < nActive; k++)
                    {
                        second[k] = angle[k] + best * direction[k];
                    }
                    const double secondEnergy = evaluate(second, secondTorque);
                    if (secondEnergy < trialEnergy)
                    {
                        trial.swap(second);
                        trialTorque.swap(secondTorque);
                        trialEnergy = secondEnergy;
                        taken = best;
                    }
                }
                if (trialEnergy <= energy - 1.0e-4 * taken * slope)
                {
                    moved = true;
                }
                else
                {
                    step = 0.25 * std::min(step, best);
                }
            }
            if (!moved)
            {
                if (steepest)
                {
                    break; // no lower energy along the torque itself: at the floor of the arithmetic
                }
                direction = torque;
                steepest = true;
                step = 1.0 / stiffness;
                continue;
            }
            seedFit.iterations++;
            stalled = (energy - trialEnergy > 1.0e-13 * std::fabs(energy)) ? 0 : stalled + 1;
            if (stalled >= 20)
            {
                angle = trial;
                torque = trialTorque;
                energy = trialEnergy;
                break;
            }
            double numerator = 0.0;
            for (int k = 0; k < nActive; k++)
            {
                numerator += trialTorque[k] * (trialTorque[k] - torque[k]);
            }
            const double beta = std::max(0.0, numerator / dot(torque, torque));
            for (int k = 0; k < nActive; k++)
            {
                direction[k] = trialTorque[k] + beta * direction[k];
            }
            steepest = (beta == 0.0);
            angle = trial;
            torque = trialTorque;
            energy = trialEnergy;
            step = taken;
        }
        // The poses at the angles kept (the last evaluation may have been a
        // refused trial).
        energy = evaluate(angle, torque);
        seedFit.energyAfterFit = energy;
        for (int k = 0; k < nActive; k++)
        {
            seedFit.maxTorque = std::max(seedFit.maxTorque, std::fabs(torque[k]));
            seedFit.maxTurn = std::max(seedFit.maxTurn, std::fabs(angle[k]));
            const int i = addOrder[k];
            for (int r = 0; r < 3; r++)
            {
                for (int c = 0; c < 3; c++)
                {
                    mesh.gagSubunits[i].rotation.set(r, c, poseOf[i].rotation[3 * r + c]);
                }
            }
        }
        latticeEnergy = energy;
    }
    mesh.invalidate_gag_scaffolding_internal_energy();

    // The foot points: the closest ones for everybody, then the logged one
    // wherever the seed gives it and its face still has those corners.
    mesh.set_scaffolding_vertices_correspondence();
    if (mesh.scaffolding_binds_surface())
    {
        for (const slimed::DynamicsSeedSubunit &subunit : seed.subunits)
        {
            const int i = subunit.monomer;
            bool placed = false;
            if (subunit.face >= 0 && subunit.face < static_cast<int>(mesh.faces.size()) &&
                i < static_cast<int>(mesh.scaffoldingSurfaceBindings.size()))
            {
                const std::vector<int> &corners = mesh.faces[subunit.face].adjacentVertices;
                double bary[3] = {0.0, 0.0, 0.0};
                int matched = 0;
                for (int k = 0; k < 3; k++)
                {
                    for (int j = 0; j < 3; j++)
                    {
                        if (corners[k] == subunit.corner[j])
                        {
                            bary[k] = subunit.bary[j];
                            matched++;
                        }
                    }
                }
                ScaffoldSurfaceBinding binding;
                if (matched == 3)
                {
                    mesh.place_surface_binding(binding, subunit.face, bary);
                    if (mesh.fill_surface_binding(binding))
                    {
                        mesh.scaffoldingSurfaceBindings[i] = binding;
                        const int dominant = (bary[0] >= bary[1] && bary[0] >= bary[2]) ? 0 : (bary[1] >= bary[2] ? 1 : 2);
                        param.scaffoldingPoints_correspondingVertexIndex[i] = corners[dominant];
                        placed = true;
                    }
                }
            }
            (placed ? seedFit.loggedFootPoints : seedFit.closestFootPoints)++;
        }
        mesh.set_scaffolding_insertion_curvature();
    }

    // Counters as the frame had them; everything of the implicit step
    // starts over.
    attempts = (seed.attempts >= 0) ? seed.attempts : nActive - 1;
    accepted = (seed.accepted >= 0) ? seed.accepted : nActive - 1;
    rejected = (seed.rejected >= 0) ? seed.rejected : 0;
    lastTrialMonomer = (nActive > 1) ? addOrder.back() : -1;
    lastTrialEnergy = 0.0;
    lastTrialProbability = 1.0;
    lastTrialAccepted = nActive > 1;
    lastNewtonIterations = 0;
    lastSolverIterations = 0;
    newtonIterationsSinceLog = 0;
    solverIterationsSinceLog = 0;
    relaxationsSinceLog = 0;
    lastStepCapped = false;
    cappedSteps = 0;
    implicitSteps = 0;
    solverCeilingHits = 0;
    negativeCurvatureStops = 0;
    factorBuilds = 0;
    latticeFactor = BlockCholesky();
    factorActiveCount = -1;
    factorTimeStep = 0.0;
    factorStale = true;
    factorFresh = false;
    factorFreshIterations = 0;
    factorExcessIterations = 0;
    factorPoses.clear();
    membraneForceOnPoints.clear();
    logHeaderWritten = false;
    frameHeaderWritten = false;

    std::cout << "[ProteinAssembly] Seeded with " << nActive << " of " << n << " monomers";
    if (rigid())
    {
        std::cout << "; lattice translated by (" << rigidTranslation(0, 0) << ", " << rigidTranslation(1, 0) << ", "
                  << rigidTranslation(2, 0) << ") nm, largest mismatch " << seedFit.rigidMismatch << " nm";
    }
    else
    {
        std::cout << "; frames fitted about the logged normals: lattice energy " << seedFit.energyAfterGuess
                  << " pN.nm from the bond directions, " << seedFit.energyAfterFit << " after "
                  << seedFit.iterations << " minimization steps (largest turn " << seedFit.maxTurn
                  << " rad, largest remaining torque " << seedFit.maxTorque << " pN.nm)";
    }
    if (mesh.scaffolding_binds_surface())
    {
        std::cout << "; " << seedFit.loggedFootPoints << " foot points as logged, " << seedFit.closestFootPoints
                  << " at the closest surface point";
    }
    std::cout << "." << std::endl;
}
