/**
 * @file Scaffolding_surface_binding.cpp
 * @brief The scaffolding bond to a point of the limit surface
 * (Param::scaffoldingBindingSite = surface).
 *
 * The bond the minimizer introduced ties every scaffolding point to its
 * nearest control point. That is a statement about the mesh, not about the
 * membrane: on a mesh coarser than the lattice several monomers share one
 * control point, their springs meet in it, and the lattice is pulled towards
 * a sphere of radius lbond about that point. Here the bond ends on the
 * membrane itself, the Loop limit surface the bending energy is integrated
 * over, at the foot of the perpendicular from the monomer:
 *
 *     E_i = (k / 2) (|x(f_i, b_i) - p_i| - l)^2,   x(f, b) = sum_k w_k(b) X_k
 *
 * with (f_i, b_i) the face and barycentric coordinates of the closest point.
 * Because (f, b) minimises the distance, dE/dX at fixed (f, b) is the whole
 * gradient (the envelope theorem), so the nodal force w_k F is conservative
 * as long as the foot point is re-found every step, exactly as the nearest
 * vertex rule is; held for longer, the bond is to a material point of the
 * membrane and gains a tangential component.
 *
 * @see include/mesh/Limit_surface_point.hpp, docs/protein_assembly.md
 */

#include "mesh/Mesh.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{

inline double dot3(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/**
 * The point of the triangle (a, b, c) closest to p, as barycentric
 * coordinates on (a, b, c). Ericson, Real-Time Collision Detection 5.1.5:
 * the Voronoi region of p decides between a corner, an edge and the face.
 */
void closest_on_triangle(const double p[3], const double a[3], const double b[3], const double c[3],
                         double bary[3])
{
    double ab[3], ac[3], ap[3], bp[3], cp[3];
    for (int k = 0; k < 3; k++)
    {
        ab[k] = b[k] - a[k];
        ac[k] = c[k] - a[k];
        ap[k] = p[k] - a[k];
        bp[k] = p[k] - b[k];
        cp[k] = p[k] - c[k];
    }
    const double d1 = dot3(ab, ap);
    const double d2 = dot3(ac, ap);
    if (d1 <= 0.0 && d2 <= 0.0)
    {
        bary[0] = 1.0;
        bary[1] = 0.0;
        bary[2] = 0.0;
        return;
    }
    const double d3 = dot3(ab, bp);
    const double d4 = dot3(ac, bp);
    if (d3 >= 0.0 && d4 <= d3)
    {
        bary[0] = 0.0;
        bary[1] = 1.0;
        bary[2] = 0.0;
        return;
    }
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0)
    {
        const double v = (d1 - d3 != 0.0) ? d1 / (d1 - d3) : 0.0;
        bary[0] = 1.0 - v;
        bary[1] = v;
        bary[2] = 0.0;
        return;
    }
    const double d5 = dot3(ab, cp);
    const double d6 = dot3(ac, cp);
    if (d6 >= 0.0 && d5 <= d6)
    {
        bary[0] = 0.0;
        bary[1] = 0.0;
        bary[2] = 1.0;
        return;
    }
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0)
    {
        const double w = (d2 - d6 != 0.0) ? d2 / (d2 - d6) : 0.0;
        bary[0] = 1.0 - w;
        bary[1] = 0.0;
        bary[2] = w;
        return;
    }
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0)
    {
        const double denominator = (d4 - d3) + (d5 - d6);
        const double w = (denominator != 0.0) ? (d4 - d3) / denominator : 0.0;
        bary[0] = 0.0;
        bary[1] = 1.0 - w;
        bary[2] = w;
        return;
    }
    const double sum = va + vb + vc;
    if (!(sum > 0.0))
    {
        // A degenerate triangle that none of the regions above claimed.
        bary[0] = 1.0;
        bary[1] = 0.0;
        bary[2] = 0.0;
        return;
    }
    bary[1] = vb / sum;
    bary[2] = vc / sum;
    bary[0] = 1.0 - bary[1] - bary[2];
}

/// The corner (0, 1 or 2) carrying the largest barycentric coordinate.
int dominant_corner(const double bary[3])
{
    int corner = 0;
    for (int k = 1; k < 3; k++)
    {
        if (bary[k] > bary[corner])
        {
            corner = k;
        }
    }
    return corner;
}

/// Pull a point a little off the triangle's corners: the surface's natural
/// parametrisation is singular at an extraordinary one, and a projection
/// started exactly there starts from a derivative that says nothing.
void nudge_inward(double bary[3])
{
    const double shrink = 0.02;
    for (int k = 0; k < 3; k++)
    {
        bary[k] = (1.0 - shrink) * bary[k] + shrink / 3.0;
    }
}

} // namespace

bool Mesh::face_carries_limit_surface(int iFace) const
{
    if (iFace < 0 || iFace >= static_cast<int>(faces.size()))
    {
        return false;
    }
    const Face &face = faces[iFace];
    if (face.isGhost || face.isBoundary || face.oneRingVertices.empty() ||
        static_cast<int>(face.oneRingVertices.size()) > slimed::kMaxControlPoints)
    {
        return false;
    }
    if (face.patchKind == PatchKind::Regular || face.patchKind == PatchKind::SingleExtraordinary)
    {
        return true;
    }
    return face.patchKind == PatchKind::MultiExtraordinary && face.patchEntry >= 0;
}

bool Mesh::limit_surface_weights(int iFace, const double bary[3], slimed::LimitPointWeights &out) const
{
    if (!face_carries_limit_surface(iFace))
    {
        return false;
    }
    const Face &face = faces[iFace];
    const slimed::LimitSurfaceEvaluator &evaluator = slimed::LimitSurfaceEvaluator::instance();
    // The two directions the derivatives are taken along, as rates of change
    // of (b0, b1, b2): from corner 0 towards corner 1, and towards corner 2.
    const double dir1[3] = {-1.0, 1.0, 0.0};
    const double dir2[3] = {-1.0, 0.0, 1.0};

    if (face.patchKind == PatchKind::MultiExtraordinary)
    {
        evaluator.evaluate_multi(multiPatchTable.entry(face.patchEntry), multiPatchTable.data(), bary,
                                 dir1, dir2, out);
    }
    else
    {
        // (d4, d7, d8) is the face's corners read from the anchor: the
        // extraordinary corner when there is one, corner 0 otherwise -- the
        // rotation build_one_ring_for_face() ordered the control net by.
        int anchor = 0;
        if (face.patchKind == PatchKind::SingleExtraordinary)
        {
            for (int k = 0; k < 3; k++)
            {
                if (face.patchValence[k] != 6)
                {
                    anchor = k;
                    break;
                }
            }
        }
        const int next = (anchor + 1) % 3;
        const int last = (anchor + 2) % 3;
        const double lambda[3] = {bary[anchor], bary[next], bary[last]};
        const double local1[3] = {dir1[anchor], dir1[next], dir1[last]};
        const double local2[3] = {dir2[anchor], dir2[next], dir2[last]};
        const int valence = (face.patchKind == PatchKind::Regular) ? 6 : face.patchValence[anchor];
        evaluator.evaluate_single(valence, lambda, local1, local2, out);
    }
    return out.nControl == static_cast<int>(face.oneRingVertices.size());
}

void Mesh::place_surface_binding(ScaffoldSurfaceBinding &binding, int iFace, const double bary[3]) const
{
    binding.face = iFace;
    for (int k = 0; k < 3; k++)
    {
        binding.bary[k] = bary[k];
        binding.corner[k] = (iFace >= 0 && iFace < static_cast<int>(faces.size()))
                                ? faces[iFace].adjacentVertices[k]
                                : -1;
    }
}

bool Mesh::fill_surface_binding(ScaffoldSurfaceBinding &binding) const
{
    // The barycentric coordinates belong to vertices, not to positions in
    // the face's corner list: a flip that is tried and undone hands the two
    // faces back as the same triangles, but may list their corners from a
    // different one. Re-read them in the order the face has now.
    if (binding.face >= 0 && binding.face < static_cast<int>(faces.size()) && binding.corner[0] >= 0)
    {
        const Face &now = faces[binding.face];
        double reordered[3] = {0.0, 0.0, 0.0};
        int matched = 0;
        for (int k = 0; k < 3; k++)
        {
            for (int j = 0; j < 3; j++)
            {
                if (now.adjacentVertices[k] == binding.corner[j])
                {
                    reordered[k] = binding.bary[j];
                    matched++;
                }
            }
        }
        if (matched != 3)
        {
            // The triangle the point was on is gone.
            binding.face = -1;
            binding.nControl = 0;
            return false;
        }
        place_surface_binding(binding, binding.face, reordered);
    }
    else if (binding.face >= 0 && binding.face < static_cast<int>(faces.size()))
    {
        place_surface_binding(binding, binding.face, binding.bary);
    }
    slimed::LimitPointWeights weights;
    if (!limit_surface_weights(binding.face, binding.bary, weights))
    {
        binding.face = -1;
        binding.nControl = 0;
        return false;
    }
    const Face &face = faces[binding.face];
    binding.nControl = weights.nControl;
    for (int k = 0; k < weights.nControl; k++)
    {
        binding.control[k] = face.oneRingVertices[k];
        binding.weight[k] = weights.value[k];
        binding.tangent1[k] = weights.dB1[k];
        binding.tangent2[k] = weights.dB2[k];
    }
    return true;
}

int Mesh::scaffolding_sheet_orientation() const
{
    if (scaffoldingSheetOrientation != 0)
    {
        return scaffoldingSheetOrientation;
    }
    // The winding of the faces: the z component of (v1 - v0) x (v2 - v0),
    // summed, against the area it would be if every face faced z.
    double signedArea = 0.0;
    double area = 0.0;
    for (int iFace = 0; iFace < static_cast<int>(faces.size()); iFace++)
    {
        if (!face_carries_limit_surface(iFace))
        {
            continue;
        }
        const Face &face = faces[iFace];
        const Matrix &a = vertices[face.adjacentVertices[0]].coord;
        const Matrix &b = vertices[face.adjacentVertices[1]].coord;
        const Matrix &c = vertices[face.adjacentVertices[2]].coord;
        const double e1[3] = {b(0, 0) - a(0, 0), b(1, 0) - a(1, 0), b(2, 0) - a(2, 0)};
        const double e2[3] = {c(0, 0) - a(0, 0), c(1, 0) - a(1, 0), c(2, 0) - a(2, 0)};
        const double n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
                             e1[0] * e2[1] - e1[1] * e2[0]};
        signedArea += 0.5 * n[2];
        area += 0.5 * std::sqrt(dot3(n, n));
    }
    if (!(area > 0.0) || std::fabs(signedArea) < 0.5 * area)
    {
        throw std::runtime_error(
            "scaffoldingBondSignedBy = normal needs a mesh that starts as a sheet facing z (its +z side is "
            "the side the membrane keeps away from the lattice); this mesh's faces do not agree on one.");
    }
    scaffoldingSheetOrientation = (signedArea > 0.0) ? 1 : -1;
    return scaffoldingSheetOrientation;
}

void Mesh::surface_binding_normal(const ScaffoldSurfaceBinding &binding, double normal[3]) const
{
    double t1[3] = {0.0, 0.0, 0.0};
    double t2[3] = {0.0, 0.0, 0.0};
    for (int k = 0; k < binding.nControl; k++)
    {
        const Matrix &coord = vertices[binding.control[k]].coord;
        for (int axis = 0; axis < 3; axis++)
        {
            t1[axis] += binding.tangent1[k] * coord(axis, 0);
            t2[axis] += binding.tangent2[k] * coord(axis, 0);
        }
    }
    double n[3] = {t1[1] * t2[2] - t1[2] * t2[1], t1[2] * t2[0] - t1[0] * t2[2], t1[0] * t2[1] - t1[1] * t2[0]};
    double length = std::sqrt(dot3(n, n));
    if (!(length > 1.0e-12) || !std::isfinite(length))
    {
        // Exactly on an extraordinary corner the natural parametrisation
        // has no tangents; the triangle's own normal has the same winding.
        if (binding.face >= 0 && binding.face < static_cast<int>(faces.size()))
        {
            const Face &face = faces[binding.face];
            const Matrix &a = vertices[face.adjacentVertices[0]].coord;
            const Matrix &b = vertices[face.adjacentVertices[1]].coord;
            const Matrix &c = vertices[face.adjacentVertices[2]].coord;
            const double e1[3] = {b(0, 0) - a(0, 0), b(1, 0) - a(1, 0), b(2, 0) - a(2, 0)};
            const double e2[3] = {c(0, 0) - a(0, 0), c(1, 0) - a(1, 0), c(2, 0) - a(2, 0)};
            n[0] = e1[1] * e2[2] - e1[2] * e2[1];
            n[1] = e1[2] * e2[0] - e1[0] * e2[2];
            n[2] = e1[0] * e2[1] - e1[1] * e2[0];
            length = std::sqrt(dot3(n, n));
        }
    }
    const double scale = (length > 0.0 && std::isfinite(length)) ? scaffolding_sheet_orientation() / length : 0.0;
    for (int axis = 0; axis < 3; axis++)
    {
        normal[axis] = scale * n[axis];
    }
}

bool Mesh::scaffolding_bond_is_behind(const double diff[3], const ScaffoldSurfaceBinding *binding) const
{
    if (!param.scaffoldingBondSigned)
    {
        return false;
    }
    if (param.scaffoldingBondSignedBy == "normal")
    {
        if (binding == nullptr || binding->face < 0)
        {
            throw std::runtime_error("scaffoldingBondSignedBy = normal needs scaffoldingBindingSite = surface.");
        }
        double normal[3];
        surface_binding_normal(*binding, normal);
        return dot3(diff, normal) < 0.0;
    }
    return diff[2] < 0.0; // getDistance()'s rule: negative when the membrane is below
}

void Mesh::surface_binding_position(const ScaffoldSurfaceBinding &binding, double position[3]) const
{
    position[0] = 0.0;
    position[1] = 0.0;
    position[2] = 0.0;
    for (int k = 0; k < binding.nControl; k++)
    {
        const Matrix &coord = vertices[binding.control[k]].coord;
        position[0] += binding.weight[k] * coord(0, 0);
        position[1] += binding.weight[k] * coord(1, 0);
        position[2] += binding.weight[k] * coord(2, 0);
    }
}

double Mesh::closest_point_on_face(int iFace, const double target[3], double bary[3]) const
{
    if (!face_carries_limit_surface(iFace))
    {
        return std::numeric_limits<double>::infinity();
    }
    const Face &face = faces[iFace];
    const int nControl = static_cast<int>(face.oneRingVertices.size());
    double control[slimed::kMaxControlPoints * 3];
    for (int k = 0; k < nControl; k++)
    {
        const Matrix &coord = vertices[face.oneRingVertices[k]].coord;
        control[3 * k] = coord(0, 0);
        control[3 * k + 1] = coord(1, 0);
        control[3 * k + 2] = coord(2, 0);
    }

    // The surface point and its two tangents at given barycentric coordinates.
    slimed::LimitPointWeights weights;
    auto evaluate = [&](const double at[3], double x[3], double t1[3], double t2[3]) {
        limit_surface_weights(iFace, at, weights);
        for (int axis = 0; axis < 3; axis++)
        {
            x[axis] = 0.0;
            t1[axis] = 0.0;
            t2[axis] = 0.0;
        }
        for (int k = 0; k < nControl; k++)
        {
            for (int axis = 0; axis < 3; axis++)
            {
                x[axis] += weights.value[k] * control[3 * k + axis];
                t1[axis] += weights.dB1[k] * control[3 * k + axis];
                t2[axis] += weights.dB2[k] * control[3 * k + axis];
            }
        }
    };
    auto squared_distance = [&](const double x[3]) {
        const double r[3] = {target[0] - x[0], target[1] - x[1], target[2] - x[2]};
        return dot3(r, r);
    };

    double x[3], t1[3], t2[3];
    evaluate(bary, x, t1, t2);
    double best = squared_distance(x);

    // Levenberg-Marquardt on (b1, b2), b0 = 1 - b1 - b2 following, with the
    // triangle as an active-set constraint. Plain Gauss-Newton drops the
    // curvature term r . x_ab of the Hessian, which is fine while the gap is
    // small against the radius of curvature and oscillates when it is not (a
    // creased patch a few nanometres under the monomer); the damping makes
    // every accepted step a descent step whatever the curvature. A
    // coordinate at zero that the step would make negative is held there
    // and the step taken along that edge instead; at a corner, along
    // whichever of its two edges goes downhill.
    const double atBound = 1.0e-10;
    double damping = 1.0e-3;
    for (int iteration = 0; iteration < 80; iteration++)
    {
        const double r[3] = {target[0] - x[0], target[1] - x[1], target[2] - x[2]};
        const double g1 = dot3(r, t1);
        const double g2 = dot3(r, t2);
        const double a = dot3(t1, t1);
        const double b = dot3(t1, t2);
        const double c = dot3(t2, t2);

        bool moved = false;
        double moveSize = 0.0;
        for (int attempt = 0; attempt < 14 && !moved; attempt++)
        {
            const double boost = 1.0 + damping;
            double step[3] = {0.0, 0.0, 0.0}; // change of (b0, b1, b2), summing to zero
            const double det = a * boost * c * boost - b * b;
            if (det > 0.0)
            {
                step[1] = (c * boost * g1 - b * g2) / det;
                step[2] = (a * boost * g2 - b * g1) / det;
            }
            step[0] = -step[1] - step[2];

            bool held[3];
            int nHeld = 0;
            for (int k = 0; k < 3; k++)
            {
                held[k] = (bary[k] <= atBound && step[k] < 0.0);
                nHeld += held[k] ? 1 : 0;
            }
            // A step along an edge of the triangle: from corner `from`
            // towards corner `to`, by the damped one-dimensional minimiser.
            auto along_edge = [&](int from, int to, double out[3]) {
                double direction[3] = {0.0, 0.0, 0.0};
                direction[from] = -1.0;
                direction[to] = 1.0;
                double tangent[3];
                for (int axis = 0; axis < 3; axis++)
                {
                    tangent[axis] = direction[1] * t1[axis] + direction[2] * t2[axis];
                }
                const double length2 = dot3(tangent, tangent);
                const double slope = dot3(r, tangent);
                const double amount = (length2 > 0.0) ? slope / (length2 * boost) : 0.0;
                for (int k = 0; k < 3; k++)
                {
                    out[k] = amount * direction[k];
                }
                return (length2 > 0.0) ? slope / std::sqrt(length2) : 0.0;
            };
            if (nHeld == 1)
            {
                // On the edge opposite the held corner: slide along it.
                const int k = held[0] ? 0 : (held[1] ? 1 : 2);
                along_edge((k + 1) % 3, (k + 2) % 3, step);
            }
            else if (nHeld >= 2)
            {
                // At a corner: the steeper of its two edges, if either descends.
                int corner = 0;
                for (int k = 1; k < 3; k++)
                {
                    if (bary[k] > bary[corner])
                    {
                        corner = k;
                    }
                }
                double first[3];
                double second[3];
                const double slopeFirst = along_edge(corner, (corner + 1) % 3, first);
                const double slopeSecond = along_edge(corner, (corner + 2) % 3, second);
                const double *chosen = (slopeFirst >= slopeSecond) ? first : second;
                const double slope = std::max(slopeFirst, slopeSecond);
                for (int k = 0; k < 3; k++)
                {
                    step[k] = (slope > 0.0) ? chosen[k] : 0.0;
                }
            }

            // Stop at the triangle's boundary.
            double fraction = 1.0;
            for (int k = 0; k < 3; k++)
            {
                if (step[k] < 0.0)
                {
                    fraction = std::min(fraction, std::max(bary[k], 0.0) / (-step[k]));
                }
            }
            double trial[3];
            double sum = 0.0;
            moveSize = 0.0;
            for (int k = 0; k < 3; k++)
            {
                trial[k] = bary[k] + fraction * step[k];
                if (trial[k] < atBound)
                {
                    trial[k] = 0.0;
                }
                sum += trial[k];
                moveSize = std::max(moveSize, std::fabs(fraction * step[k]));
            }
            if (!(sum > 0.0) || moveSize < 1.0e-13)
            {
                break; // nowhere to go: a constrained stationary point
            }
            for (int k = 0; k < 3; k++)
            {
                trial[k] /= sum;
            }
            double xTrial[3], t1Trial[3], t2Trial[3];
            evaluate(trial, xTrial, t1Trial, t2Trial);
            const double distance = squared_distance(xTrial);
            if (distance < best)
            {
                best = distance;
                for (int k = 0; k < 3; k++)
                {
                    bary[k] = trial[k];
                    x[k] = xTrial[k];
                    t1[k] = t1Trial[k];
                    t2[k] = t2Trial[k];
                }
                moved = true;
                damping = std::max(0.2 * damping, 1.0e-7);
            }
            else
            {
                damping *= 6.0;
            }
        }
        if (!moved || moveSize < 1.0e-11)
        {
            break;
        }
    }
    return best;
}

double Mesh::walk_to_closest_surface_point(const double target[3], int startFace, const double startBary[3],
                                           ScaffoldSurfaceBinding &binding) const
{
    int current = startFace;
    double bary[3] = {startBary[0], startBary[1], startBary[2]};
    double best = closest_point_on_face(current, target, bary);
    std::vector<int> visited(1, current);

    const double onEdge = 1.0e-9;
    for (int hop = 0; hop < 16; hop++)
    {
        const Face &face = faces[current];
        int pinned[3];
        int nPinned = 0;
        for (int k = 0; k < 3; k++)
        {
            if (bary[k] < onEdge)
            {
                pinned[nPinned++] = k;
            }
        }
        if (nPinned == 0)
        {
            break; // an interior minimum: the foot of the perpendicular
        }

        int bestFace = -1;
        double bestBary[3] = {0.0, 0.0, 0.0};
        double bestDistance = best;
        auto try_face = [&](int candidate, const int vertexAt[3], const double weightAt[3]) {
            if (candidate == current || !face_carries_limit_surface(candidate) ||
                std::find(visited.begin(), visited.end(), candidate) != visited.end())
            {
                return;
            }
            // The same surface point, in the candidate's own corners.
            double start[3] = {0.0, 0.0, 0.0};
            const Face &other = faces[candidate];
            for (int k = 0; k < 3; k++)
            {
                for (int j = 0; j < 3; j++)
                {
                    if (vertexAt[j] >= 0 && other.adjacentVertices[k] == vertexAt[j])
                    {
                        start[k] = weightAt[j];
                    }
                }
            }
            const double sum = start[0] + start[1] + start[2];
            if (!(sum > 0.0))
            {
                return;
            }
            for (int k = 0; k < 3; k++)
            {
                start[k] /= sum;
            }
            if (nPinned >= 2)
            {
                nudge_inward(start);
            }
            const double distance = closest_point_on_face(candidate, target, start);
            if (distance < bestDistance)
            {
                bestDistance = distance;
                bestFace = candidate;
                bestBary[0] = start[0];
                bestBary[1] = start[1];
                bestBary[2] = start[2];
            }
        };

        if (nPinned == 1)
        {
            // On the edge opposite corner `pinned[0]`: the face across it.
            const int a = (pinned[0] + 1) % 3;
            const int b = (pinned[0] + 2) % 3;
            const int vertexAt[3] = {face.adjacentVertices[a], face.adjacentVertices[b], -1};
            const double weightAt[3] = {bary[a], bary[b], 0.0};
            for (const int candidate : vertices[vertexAt[0]].adjacentFaces)
            {
                const Face &other = faces[candidate];
                if (candidate != current &&
                    std::find(other.adjacentVertices.begin(), other.adjacentVertices.end(), vertexAt[1]) !=
                        other.adjacentVertices.end())
                {
                    try_face(candidate, vertexAt, weightAt);
                }
            }
        }
        else
        {
            // At a corner: every face around that vertex.
            const int corner = dominant_corner(bary);
            const int vertexAt[3] = {face.adjacentVertices[corner], -1, -1};
            const double weightAt[3] = {1.0, 0.0, 0.0};
            for (const int candidate : vertices[vertexAt[0]].adjacentFaces)
            {
                try_face(candidate, vertexAt, weightAt);
            }
        }

        if (bestFace < 0 || !(bestDistance < best - 1.0e-14 * (1.0 + best)))
        {
            break;
        }
        current = bestFace;
        bary[0] = bestBary[0];
        bary[1] = bestBary[1];
        bary[2] = bestBary[2];
        best = bestDistance;
        visited.push_back(current);
    }

    place_surface_binding(binding, current, bary);
    return best;
}

void Mesh::snap_binding_to_resolution(const double target[3], ScaffoldSurfaceBinding &binding) const
{
    const int n = param.scaffoldingBindingResolution;
    if (n <= 0 || binding.face < 0)
    {
        return;
    }
    // The lattice nodes (i, j, k) / n around the continuous foot point: the
    // corners of the sub-triangle it lies in. The closest of them in space,
    // not in the parameter, so that the choice between two nodes changes
    // where they are equally far and the bond energy stays continuous.
    const int i0 = static_cast<int>(std::floor(n * binding.bary[0] + 1.0e-12));
    const int j0 = static_cast<int>(std::floor(n * binding.bary[1] + 1.0e-12));
    double bestDistance = std::numeric_limits<double>::infinity();
    double bestBary[3] = {binding.bary[0], binding.bary[1], binding.bary[2]};
    bool found = false;
    for (int di = 0; di <= 1; di++)
    {
        for (int dj = 0; dj <= 1; dj++)
        {
            const int i = i0 + di;
            const int j = j0 + dj;
            const int k = n - i - j;
            if (i < 0 || j < 0 || k < 0 || i > n || j > n)
            {
                continue;
            }
            ScaffoldSurfaceBinding node;
            const double nodeBary[3] = {static_cast<double>(i) / n, static_cast<double>(j) / n,
                                        static_cast<double>(k) / n};
            place_surface_binding(node, binding.face, nodeBary);
            if (!fill_surface_binding(node))
            {
                continue;
            }
            double x[3];
            surface_binding_position(node, x);
            const double r[3] = {target[0] - x[0], target[1] - x[1], target[2] - x[2]};
            const double distance = dot3(r, r);
            if (distance < bestDistance)
            {
                bestDistance = distance;
                bestBary[0] = node.bary[0];
                bestBary[1] = node.bary[1];
                bestBary[2] = node.bary[2];
                found = true;
            }
        }
    }
    if (found)
    {
        place_surface_binding(binding, binding.face, bestBary);
    }
}

bool Mesh::closest_surface_binding(const double target[3], ScaffoldSurfaceBinding &binding) const
{
    binding = ScaffoldSurfaceBinding();

    // The nearest control point that has a face with a limit surface.
    int nearest = -1;
    double nearestDistance = std::numeric_limits<double>::infinity();
    const int nVertices = static_cast<int>(vertices.size());
    for (int v = 0; v < nVertices; v++)
    {
        const Matrix &coord = vertices[v].coord;
        const double dx = coord(0, 0) - target[0];
        const double dy = coord(1, 0) - target[1];
        const double dz = coord(2, 0) - target[2];
        const double distance = dx * dx + dy * dy + dz * dz;
        if (!(distance < nearestDistance))
        {
            continue;
        }
        bool carries = false;
        for (const int iFace : vertices[v].adjacentFaces)
        {
            if (face_carries_limit_surface(iFace))
            {
                carries = true;
                break;
            }
        }
        if (carries)
        {
            nearestDistance = distance;
            nearest = v;
        }
    }
    if (nearest < 0)
    {
        return false;
    }

    // Of the faces around it, the one whose flat triangle is closest: where
    // the projection onto the surface itself starts.
    int startFace = -1;
    double startBary[3] = {0.0, 0.0, 0.0};
    double startDistance = std::numeric_limits<double>::infinity();
    for (const int iFace : vertices[nearest].adjacentFaces)
    {
        if (!face_carries_limit_surface(iFace))
        {
            continue;
        }
        const Face &face = faces[iFace];
        double corner[3][3];
        for (int k = 0; k < 3; k++)
        {
            const Matrix &coord = vertices[face.adjacentVertices[k]].coord;
            corner[k][0] = coord(0, 0);
            corner[k][1] = coord(1, 0);
            corner[k][2] = coord(2, 0);
        }
        double bary[3];
        closest_on_triangle(target, corner[0], corner[1], corner[2], bary);
        double r[3];
        for (int axis = 0; axis < 3; axis++)
        {
            r[axis] = target[axis] - (bary[0] * corner[0][axis] + bary[1] * corner[1][axis] +
                                      bary[2] * corner[2][axis]);
        }
        const double distance = dot3(r, r);
        if (distance < startDistance)
        {
            startDistance = distance;
            startFace = iFace;
            startBary[0] = bary[0];
            startBary[1] = bary[1];
            startBary[2] = bary[2];
        }
    }
    if (startFace < 0)
    {
        return false;
    }
    nudge_inward(startBary);
    walk_to_closest_surface_point(target, startFace, startBary, binding);
    snap_binding_to_resolution(target, binding);
    return fill_surface_binding(binding);
}

void Mesh::set_scaffolding_surface_correspondence()
{
    const int nPoints = static_cast<int>(param.scaffoldingPoints.size());
    std::vector<ScaffoldSurfaceBinding> bindings(nPoints);
    std::vector<int> correspondence(nPoints, -1);
    // Built before the threads ask for it.
    slimed::LimitSurfaceEvaluator::instance();

    #pragma omp parallel for schedule(static) if (nPoints >= 32)
    for (int i = 0; i < nPoints; i++)
    {
        if (!scaffolding_point_active(i))
        {
            continue; // not part of the run (yet): no bond
        }
        const double target[3] = {param.scaffoldingPoints[i](0, 0), param.scaffoldingPoints[i](1, 0),
                                  param.scaffoldingPoints[i](2, 0)};
        ScaffoldSurfaceBinding binding;
        if (closest_surface_binding(target, binding))
        {
            bindings[i] = binding;
            // The corner the point is nearest to stands in for "its vertex"
            // wherever one index per point is expected (the logs, and the
            // test for a point being bonded at all).
            correspondence[i] = faces[binding.face].adjacentVertices[dominant_corner(binding.bary)];
        }
    }
    scaffoldingSurfaceBindings = std::move(bindings);
    param.scaffoldingPoints_correspondingVertexIndex = correspondence;
    set_scaffolding_insertion_curvature();
}

bool Mesh::scaffolding_bound_position(int pointIndex, double position[3]) const
{
    if (pointIndex < 0)
    {
        return false;
    }
    if (scaffolding_binds_surface())
    {
        if (pointIndex >= static_cast<int>(scaffoldingSurfaceBindings.size()) ||
            scaffoldingSurfaceBindings[pointIndex].face < 0)
        {
            return false;
        }
        surface_binding_position(scaffoldingSurfaceBindings[pointIndex], position);
        return true;
    }
    const std::vector<int> &correspondence = param.scaffoldingPoints_correspondingVertexIndex;
    if (pointIndex >= static_cast<int>(correspondence.size()) || correspondence[pointIndex] < 0 ||
        correspondence[pointIndex] >= static_cast<int>(vertices.size()))
    {
        return false;
    }
    const Matrix &coord = vertices[correspondence[pointIndex]].coord;
    position[0] = coord(0, 0);
    position[1] = coord(1, 0);
    position[2] = coord(2, 0);
    return true;
}

double Mesh::scaffolding_bond_energy(const Matrix &point, const double membranePoint[3],
                                     const ScaffoldSurfaceBinding *binding) const
{
    if (binding == nullptr && scaffolding_vertex_bond_is_continuous())
    {
        // A control point under the continuous vertex bond: the side is
        // charged by its wall, not by the sign of the distance.
        Matrix vertexCoord(3, 1);
        for (int axis = 0; axis < 3; axis++)
        {
            vertexCoord.set(axis, 0, membranePoint[axis]);
        }
        return scaffolding_vertex_bond(point, vertexCoord);
    }
    return scaffolding_surface_bond(point, membranePoint, binding);
}

bool Mesh::scaffolding_surface_bond_is_continuous() const
{
    return param.scaffoldingBondSigned && param.harmonicBondSideWidth > 0.0;
}

double Mesh::scaffolding_surface_bond(const Matrix &point, const double membranePoint[3],
                                      const ScaffoldSurfaceBinding *binding, double forceOnMembranePoint[3],
                                      double (*forceOnControl)[3]) const
{
    const double diff[3] = {membranePoint[0] - point(0, 0), membranePoint[1] - point(1, 0),
                            membranePoint[2] - point(2, 0)};
    const double length = std::sqrt(dot3(diff, diff));
    if (forceOnControl != nullptr && binding != nullptr)
    {
        for (int k = 0; k < binding->nControl; k++)
        {
            forceOnControl[k][0] = forceOnControl[k][1] = forceOnControl[k][2] = 0.0;
        }
    }

    if (!scaffolding_surface_bond_is_continuous())
    {
        // The plain bond, or harmonicBondSideWidth = 0: the signed distance,
        // -|d| on the far side, whose energy jumps by 2 k l |d| where an
        // oblique bond changes side.
        double distance = length;
        if (scaffolding_bond_is_behind(diff, binding))
        {
            distance = -distance;
        }
        const double stretch = distance - param.lbond;
        if (forceOnMembranePoint != nullptr)
        {
            // Towards the rest length, reversed on the signed rule's far side.
            double scale = 0.0;
            if (length > 0.0)
            {
                scale = (distance > 0.0 ? -1.0 : 1.0) * param.springConst * stretch / length;
            }
            for (int axis = 0; axis < 3; axis++)
            {
                forceOnMembranePoint[axis] = scale * diff[axis];
            }
        }
        return 0.5 * param.springConst * stretch * stretch;
    }

    // The signed bond, made continuous. On the near side it is the plain bond,
    // 0.5 k (|d| - l)^2, by the same arithmetic as above. The far side's
    // charge, 2 k l |d| in the signed distance, is turned on with the square
    // of the cosine c of the angle the bond makes with the far direction
    // -e (e the lab z axis, or the surface normal at the bonded point):
    //   E_side = 2 k l |d| c^2 = 2 k l u^2 / |d|,  u = -d . e > 0 the depth.
    // Straight behind (c = 1) that is the signed distance's 0.5 k (|d| + l)^2,
    // so along e the energy is 0.5 k (phi - l)^2 in the signed distance phi,
    // smooth through the membrane and with its one minimum; where the bond
    // turns tangent (c = 0) the charge and its gradient vanish, so the jump
    // of the signed distance is gone and the energy is C1 for |d| > 0.
    const double k = param.springConst;
    const double l = param.lbond;
    const double stretch = length - l;
    double energy = 0.5 * k * stretch * stretch;
    double force[3] = {0.0, 0.0, 0.0};
    if (length > 0.0)
    {
        const double scale = -1.0 * k * stretch / length;
        for (int axis = 0; axis < 3; axis++)
        {
            force[axis] = scale * diff[axis];
        }
    }

    const bool byNormal = param.scaffoldingBondSignedBy == "normal";
    double e[3] = {0.0, 0.0, 1.0};
    if (byNormal)
    {
        if (binding == nullptr || binding->face < 0)
        {
            throw std::runtime_error("scaffoldingBondSignedBy = normal needs scaffoldingBindingSite = surface.");
        }
        surface_binding_normal(*binding, e);
    }
    const double depth = -dot3(diff, e);
    if (depth > 0.0 && length > 0.0)
    {
        const double c = depth / length;
        energy += 2.0 * k * l * depth * c;
        // -dE_side/dd = 2 k l (2 c e + c^2 d / |d|): out of the far side
        // along e, and along the bond.
        for (int axis = 0; axis < 3; axis++)
        {
            force[axis] += 2.0 * k * l * (2.0 * c * e[axis] + c * c * diff[axis] / length);
        }
        if (byNormal && forceOnControl != nullptr)
        {
            // The normal moves with the control points, and the depth with
            // it: e = s N / |N|, N = t1 x t2, t1 = sum_k a_k X_k,
            // t2 = sum_k b_k X_k. For a displacement of X_k,
            //   d . de = (s / |N|) dX_k . ((a_k t2 - b_k t1) x d_perp),
            // d_perp the part of d across e, so the force on X_k is
            // 4 k l c (s / |N|) (a_k t2 - b_k t1) x d_perp. It sums to zero
            // over k and vanishes for a bond along the normal (d_perp = 0),
            // which is every bond at a point just re-found.
            double t1[3] = {0.0, 0.0, 0.0};
            double t2[3] = {0.0, 0.0, 0.0};
            for (int j = 0; j < binding->nControl; j++)
            {
                const Matrix &coord = vertices[binding->control[j]].coord;
                for (int axis = 0; axis < 3; axis++)
                {
                    t1[axis] += binding->tangent1[j] * coord(axis, 0);
                    t2[axis] += binding->tangent2[j] * coord(axis, 0);
                }
            }
            const double N[3] = {t1[1] * t2[2] - t1[2] * t2[1], t1[2] * t2[0] - t1[0] * t2[2],
                                 t1[0] * t2[1] - t1[1] * t2[0]};
            const double normN = std::sqrt(dot3(N, N));
            // Not on the triangle-normal fallback of surface_binding_normal()
            // (exactly on an extraordinary corner), where e is held fixed.
            if (normN > 1.0e-12 && std::isfinite(normN))
            {
                const double along = dot3(diff, e);
                const double perp[3] = {diff[0] - along * e[0], diff[1] - along * e[1], diff[2] - along * e[2]};
                const double factor = 4.0 * k * l * c * scaffolding_sheet_orientation() / normN;
                for (int j = 0; j < binding->nControl; j++)
                {
                    const double a = binding->tangent1[j];
                    const double b = binding->tangent2[j];
                    const double v[3] = {a * t2[0] - b * t1[0], a * t2[1] - b * t1[1], a * t2[2] - b * t1[2]};
                    forceOnControl[j][0] = factor * (v[1] * perp[2] - v[2] * perp[1]);
                    forceOnControl[j][1] = factor * (v[2] * perp[0] - v[0] * perp[2]);
                    forceOnControl[j][2] = factor * (v[0] * perp[1] - v[1] * perp[0]);
                }
            }
        }
    }
    if (forceOnMembranePoint != nullptr)
    {
        for (int axis = 0; axis < 3; axis++)
        {
            forceOnMembranePoint[axis] = force[axis];
        }
    }
    return energy;
}

double Mesh::scaffolding_bond_energy_at(const Matrix &point) const
{
    double membranePoint[3] = {0.0, 0.0, 0.0};
    if (scaffolding_binds_surface())
    {
        const double target[3] = {point(0, 0), point(1, 0), point(2, 0)};
        ScaffoldSurfaceBinding binding;
        if (!closest_surface_binding(target, binding))
        {
            return 0.0;
        }
        surface_binding_position(binding, membranePoint);
        return scaffolding_bond_energy(point, membranePoint, &binding);
    }
    int nearest = -1;
    double nearestDistance = std::numeric_limits<double>::infinity();
    for (int v = 0; v < static_cast<int>(vertices.size()); v++)
    {
        const Matrix &coord = vertices[v].coord;
        const double dx = coord(0, 0) - point(0, 0);
        const double dy = coord(1, 0) - point(1, 0);
        const double dz = coord(2, 0) - point(2, 0);
        const double distance = dx * dx + dy * dy + dz * dz;
        if (distance < nearestDistance)
        {
            nearestDistance = distance;
            nearest = v;
        }
    }
    if (nearest < 0)
    {
        return 0.0;
    }
    membranePoint[0] = vertices[nearest].coord(0, 0);
    membranePoint[1] = vertices[nearest].coord(1, 0);
    membranePoint[2] = vertices[nearest].coord(2, 0);
    return scaffolding_bond_energy(point, membranePoint);
}

double Mesh::scaffolding_surface_bond_energy_force(bool addToVertexTotal)
{
    double energy = 0.0;
    const int nPoints = static_cast<int>(param.scaffoldingPoints.size());
    if (static_cast<int>(scaffoldingSurfaceBindings.size()) != nPoints)
    {
        return 0.0; // nothing has been bound yet
    }
    // The bond slot of a control point is the sum over the points whose
    // surface point depends on it; start every one of them from zero.
    for (int i = 0; i < nPoints; i++)
    {
        const ScaffoldSurfaceBinding &binding = scaffoldingSurfaceBindings[i];
        if (binding.face < 0)
        {
            continue;
        }
        for (int k = 0; k < binding.nControl; k++)
        {
            vertices[binding.control[k]].force.forceHarmonicBond.set_all(0.0);
        }
    }

    for (int i = 0; i < nPoints; i++)
    {
        const ScaffoldSurfaceBinding &binding = scaffoldingSurfaceBindings[i];
        if (binding.face < 0)
        {
            continue;
        }
        double x[3];
        surface_binding_position(binding, x);
        const Matrix &point = param.scaffoldingPoints[i];
        // The bond's energy, the force on the membrane point, and what the
        // control points feel through the normal (the continuous bond
        // signed by the normal, on its far side; zero otherwise).
        double force[3] = {0.0, 0.0, 0.0};
        double normalForce[slimed::kMaxControlPoints][3];
        energy += scaffolding_surface_bond(point, x, &binding, force, normalForce);
        for (int k = 0; k < binding.nControl; k++)
        {
            Force &vertexForce = vertices[binding.control[k]].force;
            const double w = binding.weight[k];
            for (int axis = 0; axis < 3; axis++)
            {
                vertexForce.forceHarmonicBond.set(axis, 0, vertexForce.forceHarmonicBond(axis, 0) + w * force[axis]);
                if (addToVertexTotal)
                {
                    vertexForce.forceTotal.set(axis, 0, vertexForce.forceTotal(axis, 0) + w * force[axis]);
                }
                if (normalForce[k][axis] != 0.0)
                {
                    vertexForce.forceHarmonicBond.set(axis, 0,
                                                      vertexForce.forceHarmonicBond(axis, 0) + normalForce[k][axis]);
                    if (addToVertexTotal)
                    {
                        vertexForce.forceTotal.set(axis, 0, vertexForce.forceTotal(axis, 0) + normalForce[k][axis]);
                    }
                }
            }
        }
        // The weights sum to one and the normal's part sums to zero, so the
        // reaction on the monomer is minus the force on the surface point,
        // whatever the control points.
        for (int axis = 0; axis < 3; axis++)
        {
            forceTotalOnScaffolding.set(axis, 0, forceTotalOnScaffolding(axis, 0) - force[axis]);
            forceOnScaffoldingPoints[i].set(axis, 0, forceOnScaffoldingPoints[i](axis, 0) - force[axis]);
        }
    }
    return energy;
}

ScaffoldFlipCarry Mesh::scaffolding_prepare_flip(const std::vector<int> &patch) const
{
    ScaffoldFlipCarry carry;
    if (!scaffolding_binds_surface() || !param.isEnergyHarmonicBondIncluded)
    {
        return carry;
    }
    const std::vector<int> &correspondence = param.scaffoldingPoints_correspondingVertexIndex;
    for (int i = 0; i < static_cast<int>(scaffoldingSurfaceBindings.size()); i++)
    {
        const ScaffoldSurfaceBinding &binding = scaffoldingSurfaceBindings[i];
        if (binding.face < 0 || !std::binary_search(patch.begin(), patch.end(), binding.face))
        {
            continue;
        }
        std::array<double, 3> position{{0.0, 0.0, 0.0}};
        surface_binding_position(binding, position.data());
        carry.points.push_back(i);
        carry.saved.push_back(binding);
        carry.position.push_back(position);
        carry.savedVertex.push_back(i < static_cast<int>(correspondence.size()) ? correspondence[i] : -1);
    }
    return carry;
}

void Mesh::scaffolding_carry_after_flip(const ScaffoldFlipCarry &carry, int face0, int face1)
{
    // Whether the bond is to the closest point (re-found every step) or to
    // the material point the last search found.
    const bool closestPointBond = param.proteinAssemblyRebindInterval == 1;
    for (std::size_t n = 0; n < carry.points.size(); n++)
    {
        const int i = carry.points[n];
        ScaffoldSurfaceBinding &binding = scaffoldingSurfaceBindings[i];
        const double monomer[3] = {param.scaffoldingPoints[i](0, 0), param.scaffoldingPoints[i](1, 0),
                                   param.scaffoldingPoints[i](2, 0)};
        if (binding.face == face0 || binding.face == face1)
        {
            const double *was = carry.position[n].data();
            int bestFace = -1;
            double bestBary[3] = {0.0, 0.0, 0.0};
            double bestDistance = std::numeric_limits<double>::infinity();
            for (const int iFace : {face0, face1})
            {
                if (!face_carries_limit_surface(iFace))
                {
                    continue;
                }
                const Face &face = faces[iFace];
                double corner[3][3];
                for (int k = 0; k < 3; k++)
                {
                    const Matrix &coord = vertices[face.adjacentVertices[k]].coord;
                    corner[k][0] = coord(0, 0);
                    corner[k][1] = coord(1, 0);
                    corner[k][2] = coord(2, 0);
                }
                double bary[3];
                closest_on_triangle(was, corner[0], corner[1], corner[2], bary);
                nudge_inward(bary);
                const double distance = closest_point_on_face(iFace, was, bary);
                if (distance < bestDistance)
                {
                    bestDistance = distance;
                    bestFace = iFace;
                    bestBary[0] = bary[0];
                    bestBary[1] = bary[1];
                    bestBary[2] = bary[2];
                }
            }
            if (bestFace < 0)
            {
                binding.face = -1;
                binding.nControl = 0;
                param.scaffoldingPoints_correspondingVertexIndex[i] = -1;
                continue;
            }
            place_surface_binding(binding, bestFace, bestBary);
            if (closestPointBond)
            {
                walk_to_closest_surface_point(monomer, bestFace, bestBary, binding);
            }
            snap_binding_to_resolution(closestPointBond ? monomer : was, binding);
        }
        if (fill_surface_binding(binding))
        {
            param.scaffoldingPoints_correspondingVertexIndex[i] =
                faces[binding.face].adjacentVertices[dominant_corner(binding.bary)];
        }
        else
        {
            param.scaffoldingPoints_correspondingVertexIndex[i] = -1;
        }
    }
}

void Mesh::scaffolding_restore_after_flip(const ScaffoldFlipCarry &carry)
{
    for (std::size_t n = 0; n < carry.points.size(); n++)
    {
        const int i = carry.points[n];
        scaffoldingSurfaceBindings[i] = carry.saved[n];
        if (i < static_cast<int>(param.scaffoldingPoints_correspondingVertexIndex.size()))
        {
            param.scaffoldingPoints_correspondingVertexIndex[i] = carry.savedVertex[n];
        }
    }
}

double Mesh::scaffolding_bond_energy_of_points(const std::vector<int> &points) const
{
    double energy = 0.0;
    for (const int i : points)
    {
        double membranePoint[3];
        if (scaffolding_bound_position(i, membranePoint))
        {
            energy += scaffolding_bond_energy(param.scaffoldingPoints[i], membranePoint,
                                              scaffolding_binds_surface() ? &scaffoldingSurfaceBindings[i] : nullptr);
        }
    }
    return energy;
}
