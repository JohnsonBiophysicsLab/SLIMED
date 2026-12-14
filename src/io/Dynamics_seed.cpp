/**
 * @file Dynamics_seed.cpp
 * @brief Starting the dynamics driver from one trajectory frame of an
 * earlier run. See include/io/Dynamics_seed.hpp.
 */
#include "io/Dynamics_seed.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "Dynamics.hpp"
#include "dynamics/Protein_assembly.hpp"

namespace
{

/// First line of the file; the number is the layout's version.
const char *const kSeedMagic = "SLIMED_DYNAMICS_SEED_V1";

/// The next word of the stream, which must be @p keyword.
void expect_keyword(std::istream &in, const std::string &keyword, const std::string &where)
{
    std::string word;
    if (!(in >> word) || word != keyword)
    {
        throw std::runtime_error(where + "expected \"" + keyword + "\"" +
                                 (word.empty() ? " and the file ended." : ", found \"" + word + "\"."));
    }
}

template <class T>
T read_value(std::istream &in, const std::string &what, const std::string &where)
{
    T value{};
    if (!(in >> value))
    {
        throw std::runtime_error(where + "could not read " + what + ".");
    }
    return value;
}

double read_finite(std::istream &in, const std::string &what, const std::string &where)
{
    const double value = read_value<double>(in, what, where);
    if (!std::isfinite(value))
    {
        throw std::runtime_error(where + what + " is not a finite number.");
    }
    return value;
}

} // namespace

namespace slimed
{

DynamicsSeed read_dynamics_seed(const std::string &path)
{
    const std::string where = "[read_dynamics_seed] " + path + ": ";
    std::ifstream file(path);
    if (!file.is_open())
    {
        throw std::runtime_error(where + "could not be opened.");
    }
    // Comment lines out, the rest as one stream of words.
    std::string firstLine;
    std::getline(file, firstLine);
    if (!firstLine.empty() && firstLine.back() == '\r')
    {
        firstLine.pop_back();
    }
    if (firstLine != kSeedMagic)
    {
        throw std::runtime_error(where + "not a seed file of this version of the code (its first line is not " +
                                 kSeedMagic + ").");
    }
    std::ostringstream body;
    for (std::string line; std::getline(file, line);)
    {
        const std::size_t first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos || line[first] == '#')
        {
            continue;
        }
        body << line << '\n';
    }
    std::istringstream in(body.str());

    DynamicsSeed seed;
    expect_keyword(in, "iteration", where);
    seed.iteration = read_value<long long>(in, "the iteration", where);
    if (seed.iteration < 0)
    {
        throw std::runtime_error(where + "the iteration is negative.");
    }
    expect_keyword(in, "box", where);
    for (int axis = 0; axis < 3; axis++)
    {
        seed.boxScale[axis] = read_finite(in, "the box scale", where);
        if (!(seed.boxScale[axis] > 0.0))
        {
            throw std::runtime_error(where + "the box scale must be positive.");
        }
    }

    expect_keyword(in, "vertices", where);
    const long long nVertices = read_value<long long>(in, "the number of vertices", where);
    if (nVertices <= 0 || nVertices > 100000000LL)
    {
        throw std::runtime_error(where + "the number of vertices is " + std::to_string(nVertices) + ".");
    }
    seed.vertices.resize(static_cast<std::size_t>(nVertices));
    for (long long v = 0; v < nVertices; v++)
    {
        for (int d = 0; d < 3; d++)
        {
            seed.vertices[v][d] = read_finite(in, "the coordinates of vertex " + std::to_string(v), where);
        }
    }

    expect_keyword(in, "faces", where);
    const long long nFaces = read_value<long long>(in, "the number of faces", where);
    if (nFaces <= 0 || nFaces > 100000000LL)
    {
        throw std::runtime_error(where + "the number of faces is " + std::to_string(nFaces) + ".");
    }
    seed.faces.resize(static_cast<std::size_t>(nFaces));
    for (long long f = 0; f < nFaces; f++)
    {
        for (int k = 0; k < 3; k++)
        {
            seed.faces[f][k] = read_value<int>(in, "the corners of face " + std::to_string(f), where);
        }
    }

    expect_keyword(in, "subunits", where);
    const long long nSubunits = read_value<long long>(in, "the number of subunits", where);
    if (nSubunits < 0 || nSubunits > 100000000LL)
    {
        throw std::runtime_error(where + "the number of subunits is " + std::to_string(nSubunits) + ".");
    }
    seed.attempts = read_value<long long>(in, "the assembly's attempts", where);
    seed.accepted = read_value<long long>(in, "the assembly's accepted additions", where);
    seed.rejected = read_value<long long>(in, "the assembly's refused additions", where);
    seed.subunits.resize(static_cast<std::size_t>(nSubunits));
    for (long long k = 0; k < nSubunits; k++)
    {
        DynamicsSeedSubunit &subunit = seed.subunits[k];
        const std::string what = "subunit " + std::to_string(k);
        subunit.monomer = read_value<int>(in, what, where);
        subunit.addedAt = read_value<long long>(in, what, where);
        for (int d = 0; d < 3; d++)
        {
            subunit.position[d] = read_finite(in, what, where);
        }
        for (int d = 0; d < 3; d++)
        {
            subunit.normal[d] = read_finite(in, what, where);
        }
        subunit.face = read_value<int>(in, what, where);
        for (int d = 0; d < 3; d++)
        {
            subunit.corner[d] = read_value<int>(in, what, where);
        }
        for (int d = 0; d < 3; d++)
        {
            subunit.bary[d] = read_finite(in, what, where);
        }
    }
    expect_keyword(in, "end", where);
    return seed;
}

bool write_dynamics_seed(const std::string &path, const DynamicsSeed &seed)
{
    std::ofstream out(path);
    if (!out.is_open())
    {
        return false;
    }
    out << kSeedMagic << '\n';
    out << std::setprecision(17);
    out << "iteration " << seed.iteration << '\n';
    out << "box " << seed.boxScale[0] << ' ' << seed.boxScale[1] << ' ' << seed.boxScale[2] << '\n';
    out << "vertices " << seed.vertices.size() << '\n';
    for (const std::array<double, 3> &vertex : seed.vertices)
    {
        out << vertex[0] << ' ' << vertex[1] << ' ' << vertex[2] << '\n';
    }
    out << "faces " << seed.faces.size() << '\n';
    for (const std::array<int, 3> &face : seed.faces)
    {
        out << face[0] << ' ' << face[1] << ' ' << face[2] << '\n';
    }
    out << "subunits " << seed.subunits.size() << ' ' << seed.attempts << ' ' << seed.accepted << ' '
        << seed.rejected << '\n';
    for (const DynamicsSeedSubunit &subunit : seed.subunits)
    {
        out << subunit.monomer << ' ' << subunit.addedAt;
        for (int d = 0; d < 3; d++)
        {
            out << ' ' << subunit.position[d];
        }
        for (int d = 0; d < 3; d++)
        {
            out << ' ' << subunit.normal[d];
        }
        out << ' ' << subunit.face << ' ' << subunit.corner[0] << ' ' << subunit.corner[1] << ' '
            << subunit.corner[2] << ' ' << subunit.bary[0] << ' ' << subunit.bary[1] << ' ' << subunit.bary[2]
            << '\n';
    }
    out << "end\n";
    out.close();
    return static_cast<bool>(out);
}

void apply_dynamics_seed(const DynamicsSeed &seed, DynamicModel &model, ProteinAssembly *assembly)
{
    const std::string where = "[apply_dynamics_seed] ";
    DynamicMesh &mesh = model.mesh;
    const Param &param = mesh.param;

    if (seed.vertices.size() != mesh.vertices.size() || seed.faces.size() != mesh.faces.size())
    {
        throw std::runtime_error(where + "the seed is of a mesh of " + std::to_string(seed.vertices.size()) +
                                 " vertices and " + std::to_string(seed.faces.size()) + " faces; this run's has " +
                                 std::to_string(mesh.vertices.size()) + " and " + std::to_string(mesh.faces.size()) +
                                 ". A seed fits only the input its run was made from.");
    }
    if (seed.subunits.empty() != (assembly == nullptr))
    {
        throw std::runtime_error(where + (assembly == nullptr
                                              ? "the seed holds assembled subunits and this run has no protein assembly."
                                              : "this run has a protein assembly and the seed holds no subunit."));
    }
    for (int axis = 0; axis < 3; axis++)
    {
        if (!mesh.boxPeriodicAxis[axis] && std::fabs(seed.boxScale[axis] - 1.0) > 1.0e-12)
        {
            throw std::runtime_error(where + "the seed's box is strained by " + std::to_string(seed.boxScale[axis]) +
                                     " along axis " + std::to_string(axis) +
                                     ", along which this run's sheet does not wrap.");
        }
    }

    // The connectivity first: it is the one thing that can be refused, and
    // it is refused with the mesh as it was.
    std::string why;
    if (!mesh.restore_face_connectivity(seed.faces, &why))
    {
        throw std::runtime_error(where + "the seed's connectivity could not be restored: " + why);
    }

    // The box. The control points are about to be overwritten; what the
    // strain is applied for are the images' offsets, the period and the
    // reference coordinates, which stretch with the frame.
    std::array<double, 3> factor = {{1.0, 1.0, 1.0}};
    for (int axis = 0; axis < 3; axis++)
    {
        if (mesh.boxPeriodicAxis[axis])
        {
            factor[axis] = seed.boxScale[axis] / mesh.boxScale[axis];
        }
    }
    mesh.apply_box_scale(factor);
    for (int axis = 0; axis < 3; axis++)
    {
        if (mesh.boxPeriodicAxis[axis])
        {
            // The product of the factors, without their rounding.
            mesh.boxScale[axis] = seed.boxScale[axis];
        }
    }

    // The control points; an image goes where its source and the strained
    // offset put it, which is where the frame has it to its printed digits.
    const int nVertices = static_cast<int>(mesh.vertices.size());
    for (int v = 0; v < nVertices; v++)
    {
        for (int d = 0; d < 3; d++)
        {
            mesh.vertices[v].coord.set(d, 0, seed.vertices[v][d]);
        }
    }
    mesh.sync_periodic_images();
    mesh.update_previous_coord_for_vertex();
    mesh.update_vertices_mat_with_vector();
    mesh.calculate_element_area_volume();

    if (assembly != nullptr)
    {
        assembly->load_seed(seed);
    }

    // As the set-up does for the flat sheet: energy and forces of the
    // starting state, and the bond reactions the first relaxation of the
    // proteins moves them by.
    mesh.Compute_Energy_And_Force();
    mesh.update_previous_coord_for_vertex();
    mesh.update_previous_force_for_vertex();
    if (assembly != nullptr)
    {
        assembly->refresh_bond_forces();
    }
    mesh.update_vertices_mat_with_vector();
    mesh.apply_mesh_to_surface();
    if (param.elasticBoxEnabled)
    {
        model.refresh_box_tension();
        model.boxTensionRunningSum = 0.0;
        model.boxSteps = 0;
        model.boxClippedSteps = 0;
    }

    std::cout << "[apply_dynamics_seed] Seeded at iteration " << seed.iteration << ": box scale ("
              << mesh.boxScale[0] << ", " << mesh.boxScale[1] << "), membrane area " << param.area
              << " nm^2 against a relaxed area of " << param.area0 << " nm^2, " << seed.subunits.size()
              << " subunits." << std::endl;
}

} // namespace slimed
