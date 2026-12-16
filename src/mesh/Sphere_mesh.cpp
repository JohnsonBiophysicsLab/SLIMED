#include "mesh/Sphere_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

namespace slimed
{

namespace
{
using Point = std::array<double, 3>;

const double kPi = 3.14159265358979323846;

Point normalized(const Point &p)
{
    const double n = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    return Point{{p[0] / n, p[1] / n, p[2] / n}};
}

void check_sphere_arguments(double radius, double lFace)
{
    if (!std::isfinite(radius) || radius <= 0.0 || !std::isfinite(lFace) || lFace <= 0.0)
    {
        throw std::invalid_argument("[build_sphere_mesh] rSphere and lFace must be finite and positive; got rSphere = " +
                                    std::to_string(radius) + ", lFace = " + std::to_string(lFace));
    }
}

std::uint64_t edge_key(int a, int b)
{
    const std::uint64_t lo = static_cast<std::uint32_t>(std::min(a, b));
    const std::uint64_t hi = static_cast<std::uint32_t>(std::max(a, b));
    return (lo << 32) | hi;
}
} // namespace

int sphere_mesh_frequency(double radius, double lFace)
{
    check_sphere_arguments(radius, lFace);
    const double areaPerVertex = 0.5 * std::sqrt(3.0) * lFace * lFace;
    const double nVertices = 4.0 * kPi * radius * radius / areaPerVertex;
    const double frequency = std::sqrt(std::max(nVertices - 2.0, 0.0) / 10.0);
    return std::max(1, static_cast<int>(std::lround(frequency)));
}

SphereMeshData build_sphere_mesh(double radius, double lFace)
{
    const int n = sphere_mesh_frequency(radius, lFace);

    // The icosahedron, corners on the unit sphere, faces wound outward.
    const double phi = 0.5 * (1.0 + std::sqrt(5.0));
    std::vector<Point> points = {{{-1, phi, 0}}, {{1, phi, 0}},  {{-1, -phi, 0}}, {{1, -phi, 0}},
                                 {{0, -1, phi}}, {{0, 1, phi}},  {{0, -1, -phi}}, {{0, 1, -phi}},
                                 {{phi, 0, -1}}, {{phi, 0, 1}},  {{-phi, 0, -1}}, {{-phi, 0, 1}}};
    const std::vector<std::array<int, 3>> icosahedron = {
        {{0, 11, 5}}, {{0, 5, 1}},  {{0, 1, 7}},   {{0, 7, 10}}, {{0, 10, 11}}, {{1, 5, 9}},  {{5, 11, 4}},
        {{11, 10, 2}}, {{10, 7, 6}}, {{7, 1, 8}},   {{3, 9, 4}},  {{3, 4, 2}},   {{3, 2, 6}},  {{3, 6, 8}},
        {{3, 8, 9}},  {{4, 9, 5}},  {{2, 4, 11}},  {{6, 2, 10}}, {{8, 6, 7}},   {{9, 8, 1}}};
    for (Point &p : points)
    {
        p = normalized(p);
    }

    // The n - 1 vertices inside every icosahedron edge, shared by its two
    // faces: stored from the lower-indexed corner to the higher.
    std::map<std::pair<int, int>, std::vector<int>> edgeVertices;
    const auto edge_vertex = [&](int a, int b, int k) -> int {
        // The k-th vertex from a towards b, k in [0, n].
        if (k == 0)
        {
            return a;
        }
        if (k == n)
        {
            return b;
        }
        const std::pair<int, int> key = (a < b) ? std::make_pair(a, b) : std::make_pair(b, a);
        auto found = edgeVertices.find(key);
        if (found == edgeVertices.end())
        {
            std::vector<int> inside(n - 1);
            for (int j = 1; j < n; j++)
            {
                const double t = static_cast<double>(j) / n;
                const Point &lo = points[key.first];
                const Point &hi = points[key.second];
                inside[j - 1] = static_cast<int>(points.size());
                points.push_back(normalized(Point{{(1.0 - t) * lo[0] + t * hi[0], (1.0 - t) * lo[1] + t * hi[1],
                                                   (1.0 - t) * lo[2] + t * hi[2]}}));
            }
            found = edgeVertices.emplace(key, inside).first;
        }
        return (a < b) ? found->second[k - 1] : found->second[n - 1 - k];
    };

    SphereMeshData data;
    data.frequency = n;
    for (const std::array<int, 3> &corner : icosahedron)
    {
        // The lattice point (i, j) of this face is corner 0 + (i/n)(corner 1
        // - corner 0) + (j/n)(corner 2 - corner 0), with i + j <= n.
        std::vector<std::vector<int>> grid(n + 1);
        for (int i = 0; i <= n; i++)
        {
            grid[i].assign(n + 1 - i, -1);
            for (int j = 0; j <= n - i; j++)
            {
                if (j == 0)
                {
                    grid[i][j] = edge_vertex(corner[0], corner[1], i);
                }
                else if (i == 0)
                {
                    grid[i][j] = edge_vertex(corner[0], corner[2], j);
                }
                else if (i + j == n)
                {
                    grid[i][j] = edge_vertex(corner[1], corner[2], j);
                }
                else
                {
                    const double a = static_cast<double>(n - i - j) / n;
                    const double b = static_cast<double>(i) / n;
                    const double c = static_cast<double>(j) / n;
                    const Point &p0 = points[corner[0]];
                    const Point &p1 = points[corner[1]];
                    const Point &p2 = points[corner[2]];
                    grid[i][j] = static_cast<int>(points.size());
                    points.push_back(normalized(Point{{a * p0[0] + b * p1[0] + c * p2[0], a * p0[1] + b * p1[1] + c * p2[1],
                                                       a * p0[2] + b * p1[2] + c * p2[2]}}));
                }
            }
        }
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n - i; j++)
            {
                data.faces.push_back({grid[i][j], grid[i + 1][j], grid[i][j + 1]});
                if (i + j < n - 1)
                {
                    data.faces.push_back({grid[i + 1][j], grid[i + 1][j + 1], grid[i][j + 1]});
                }
            }
        }
    }

    // Neighbours, from the faces.
    const int nVertices = static_cast<int>(points.size());
    std::vector<std::vector<int>> neighbours(nVertices);
    {
        std::unordered_map<std::uint64_t, char> seen;
        for (const std::vector<int> &face : data.faces)
        {
            for (int k = 0; k < 3; k++)
            {
                const int a = face[k];
                const int b = face[(k + 1) % 3];
                if (seen.emplace(edge_key(a, b), 1).second)
                {
                    neighbours[a].push_back(b);
                    neighbours[b].push_back(a);
                }
            }
        }
    }

    // Relax along the sphere towards edges of one length: every edge is a
    // spring whose rest length is the current mean, every vertex takes a
    // step down the springs' energy and is put back on the sphere, all
    // vertices at once (Jacobi). The long wavelengths of the projection's
    // distortion decay slowest, by about 6 / n^2 per sweep at this step.
    //
    // Springs, not the mean of the neighbours: moving every vertex to the
    // centroid of its ring approximates a conformal map, which shrinks the
    // net around each valence-5 corner without limit as the mesh is refined
    // (shortest edge 0.74 of the mean at n = 7, 0.67 at n = 12).
    const double relaxationStep = 0.1;
    const int maxSweeps = 200 + 20 * n * n;
    std::vector<Point> next(nVertices);
    for (int sweep = 0; sweep < maxSweeps; sweep++)
    {
        double meanLength = 0.0;
        long long nDirected = 0;
        for (int v = 0; v < nVertices; v++)
        {
            for (const int w : neighbours[v])
            {
                const double dx = points[w][0] - points[v][0];
                const double dy = points[w][1] - points[v][1];
                const double dz = points[w][2] - points[v][2];
                meanLength += std::sqrt(dx * dx + dy * dy + dz * dz);
                nDirected++;
            }
        }
        meanLength /= static_cast<double>(nDirected);

        double largestMove = 0.0;
        for (int v = 0; v < nVertices; v++)
        {
            Point moved = points[v];
            for (const int w : neighbours[v])
            {
                const double d[3] = {points[w][0] - points[v][0], points[w][1] - points[v][1],
                                     points[w][2] - points[v][2]};
                const double length = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
                const double pull = relaxationStep * (length - meanLength) / length;
                moved[0] += pull * d[0];
                moved[1] += pull * d[1];
                moved[2] += pull * d[2];
            }
            next[v] = normalized(moved);
            for (int axis = 0; axis < 3; axis++)
            {
                largestMove = std::max(largestMove, std::fabs(next[v][axis] - points[v][axis]));
            }
        }
        points.swap(next);
        if (largestMove < 1.0e-12)
        {
            break;
        }
    }

    // Scale the control net so that the limit positions sit at the radius
    // asked for, on average.
    double meanLimitRadius = 0.0;
    for (int v = 0; v < nVertices; v++)
    {
        Point limit{{0.5 * points[v][0], 0.5 * points[v][1], 0.5 * points[v][2]}};
        const double weight = 0.5 / static_cast<double>(neighbours[v].size());
        for (const int w : neighbours[v])
        {
            limit[0] += weight * points[w][0];
            limit[1] += weight * points[w][1];
            limit[2] += weight * points[w][2];
        }
        meanLimitRadius += std::sqrt(limit[0] * limit[0] + limit[1] * limit[1] + limit[2] * limit[2]);
    }
    meanLimitRadius /= nVertices;
    data.controlRadius = radius / meanLimitRadius;

    data.vertices.reserve(nVertices);
    for (const Point &p : points)
    {
        data.vertices.push_back({data.controlRadius * p[0], data.controlRadius * p[1], data.controlRadius * p[2]});
    }

    double edgeSum = 0.0;
    long long edgeCount = 0;
    for (int v = 0; v < nVertices; v++)
    {
        for (const int w : neighbours[v])
        {
            if (w > v)
            {
                const double dx = data.vertices[v][0] - data.vertices[w][0];
                const double dy = data.vertices[v][1] - data.vertices[w][1];
                const double dz = data.vertices[v][2] - data.vertices[w][2];
                edgeSum += std::sqrt(dx * dx + dy * dy + dz * dz);
                edgeCount++;
            }
        }
    }
    data.meanEdgeLength = edgeSum / static_cast<double>(edgeCount);
    return data;
}

} // namespace slimed
