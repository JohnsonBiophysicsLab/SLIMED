/**
 * @file Sphere_mesh.hpp
 * @brief The generated closed sphere: a geodesic icosphere sized from a
 * radius and a target edge length.
 *
 * The flat sheet is not the only mesh SLIMED can build for itself. A closed
 * vesicle is the other geometry the thermal theory is written for (the
 * quasi-spherical spectrum in spherical harmonics), and it is the geometry
 * the volume constraint needs. `isSphere = true` in the parameter file makes
 * setup_mesh_from_parameters() build this mesh in place of the sheet.
 */
#pragma once

#include <vector>

namespace slimed
{

/// A sphere as the two tables Mesh::setup_from_vertices_faces() takes.
struct SphereMeshData
{
    std::vector<std::vector<double>> vertices; ///< x, y, z of every control vertex
    std::vector<std::vector<int>> faces;       ///< three corner indices, wound outward
    int frequency = 0;                         ///< edges per icosahedron edge
    double meanEdgeLength = 0.0;               ///< mean control-net edge length
    double controlRadius = 0.0;                ///< radius the control vertices sit on
};

/**
 * @brief The frequency (edges per icosahedron edge) whose vertex count puts
 * one vertex on every (sqrt(3)/2) lFace^2 of the sphere -- the area a vertex
 * of the regular flat lattice stands for.
 *
 * A frequency-n icosphere has 10 n^2 + 2 vertices, so
 * n = round(sqrt((4 pi R^2 / ((sqrt(3)/2) lFace^2) - 2) / 10)), at least 1.
 *
 * @throw std::invalid_argument unless radius and lFace are finite and positive.
 */
int sphere_mesh_frequency(double radius, double lFace);

/**
 * @brief A closed sphere of limit-surface radius @p radius meshed at about
 * @p lFace.
 *
 * Every face of an icosahedron is divided into frequency^2 triangles and the
 * new vertices are pushed out onto the sphere, which leaves the twelve
 * icosahedron corners at valence 5 and every other vertex at valence 6. The
 * vertices are then relaxed along the sphere as a net of springs with one
 * rest length, until they stop moving: the plain projection makes the
 * triangles at a face centre twice the area of those at its corners (edges
 * spread by 1.26), and the relaxed net keeps every edge between 0.85 and 1.1
 * of the mean, the shortest being the five at each valence-5 corner. The relaxation is a Jacobi sweep, so the result keeps the
 * icosahedron's symmetry.
 *
 * The vertices returned are control vertices. Their limit surface lies
 * inside them, by about lFace^2 / (4 R), so the net is scaled until the
 * mean radius of the limit positions (half the vertex, half the mean of its
 * neighbours -- the mask the dynamics' surface map uses) is @p radius.
 *
 * Faces are wound counter-clockwise seen from outside, which is the
 * orientation that gives a positive enclosed volume.
 *
 * @throw std::invalid_argument unless radius and lFace are finite and positive.
 */
SphereMeshData build_sphere_mesh(double radius, double lFace);

} // namespace slimed
