/**
 * @file Limit_surface_point.hpp
 * @brief The Loop limit surface at an arbitrary barycentric point of a face,
 * as weights on the face's own control points.
 *
 * The energy kernels only ever need the surface at the quadrature samples,
 * which is what param.shapeFunctions, IrregularPatchRowTable and
 * MultiPatchTable tabulate. Binding something to the membrane *between* the
 * control points (the scaffolding bond of Param::scaffoldingBindingSite =
 * surface) needs the same surface at any (b0, b1, b2):
 *
 *     x(b) = sum_k w_k(b) X_k          X = the face's oneRingVertices
 *
 * and, since x is linear in X, a force F acting at x(b) is the nodal force
 * w_k F on control point k. Nothing here depends on coordinates: the weights
 * are a function of the valences of the face's corners and of b alone.
 *
 * Three cases, following the three patch kinds the mesh carries:
 *
 *  - regular (6, 6, 6): the quartic box spline, get_shapefunction().
 *  - one extraordinary corner: Stam's reduction. With (l4, l7, l8) the
 *    barycentric coordinates on (d4, d7, d8), d4 the extraordinary corner,
 *    the point lies at level d = floor(-log2(l7 + l8)) of the recursion, in
 *    one of that level's three regular children (build_subdivision_matrices()
 *    documents which is which), and its weights are the box spline of that
 *    child composed with the child's 12 x (N+6) selection chain
 *    P_c Abar (P4 Abar)^d. The corner itself, the limit of the recursion, is
 *    the limit mask: 1/2 on the vertex, 1/(2N) on each of its N neighbours
 *    (Warren's weight 3/(8N)).
 *  - several extraordinary corners: one subdivision of the face's own control
 *    net (MultiPatchTable) splits it into three corner children and a regular
 *    centre; the point lies in one of them, which is one of the two cases
 *    above over a control net that is a linear image of the parent's.
 *
 * The derivatives returned are along the face's own barycentric directions,
 * dB1 = d/d(b1) - d/d(b0) and dB2 = d/d(b2) - d/d(b0), so that x + s dB1 X is
 * the surface a parameter step s from corner 0 towards corner 1 away. They
 * are what a closest-point projection needs. At an extraordinary corner the
 * Loop surface's natural parametrisation has a vanishing (N < 6) or
 * unbounded (N > 6) derivative; the values returned there are those of the
 * deepest tabulated level.
 */
#pragma once

#include <vector>

#include "energy_force/Patch_kernel.hpp"
#include "mesh/Multi_extraordinary_patch.hpp"
#include "mesh/Subdivision_matrices.hpp"

namespace slimed
{

/// Levels of Stam's recursion tabulated; a point closer than 2^-this (in the
/// face's parameter) to an extraordinary corner is evaluated as the corner.
constexpr int kLimitPointMaxDepth = 20;

/// The weights of one limit-surface point on a face's control points.
struct LimitPointWeights
{
    int nControl = 0;
    double value[kMaxControlPoints];
    double dB1[kMaxControlPoints]; ///< along corner 0 -> corner 1
    double dB2[kMaxControlPoints]; ///< along corner 0 -> corner 2
};

class LimitSurfaceEvaluator
{
public:
    LimitSurfaceEvaluator();

    /// The one instance: the tables depend on nothing but the valence.
    static const LimitSurfaceEvaluator &instance();

    /**
     * @brief A patch with at most one extraordinary corner.
     *
     * @param valence   valence of d4 (6 = regular); the control net is the
     *                  canonical one-ring of that valence, valence + 6 wide.
     * @param lambda    barycentric coordinates on (d4, d7, d8).
     * @param dir1,dir2 the two directions the derivatives are wanted along,
     *                  as rates of change of lambda (each sums to zero).
     * @param forceRecursion evaluate valence 6 through Stam's recursion as
     *                  well, instead of directly: the two must agree, which
     *                  is what the tests use to pin the child layout.
     */
    void evaluate_single(int valence, const double lambda[3], const double dir1[3],
                         const double dir2[3], LimitPointWeights &out,
                         bool forceRecursion = false) const;

    /**
     * @brief A face with several extraordinary corners.
     *
     * @param entry     the face's MultiPatchTable entry.
     * @param tableData MultiPatchTable::data().
     * @param bary      barycentric coordinates on the face's corners 0, 1, 2.
     */
    void evaluate_multi(const MultiPatchTable::Entry &entry, const double *tableData,
                        const double bary[3], const double dir1[3], const double dir2[3],
                        LimitPointWeights &out) const;

private:
    /// The box spline on (d4, d7, d8) of the regular 12-point patch: value
    /// and the two directional derivatives, 12 each.
    void regular(const double mu[3], const double dir1[3], const double dir2[3], double value[12],
                 double d1[12], double d2[12]) const;

    /// P_c Abar (P4 Abar)^d for one valence: 12 x (N+6), row-major.
    const double *chain(int valence, int depth, int child) const;

    /// Per valence 4..8: kLimitPointMaxDepth * 3 blocks of 12 * (N+6).
    std::vector<std::vector<double>> chains_;
    /// Per valence: the column of d4, and of its N neighbours.
    std::vector<std::vector<int>> fanColumns_;
    /// Whether get_shapefunction()'s v is the coordinate of d7 (else of d8).
    bool vIsD7_ = true;
};

} // namespace slimed
