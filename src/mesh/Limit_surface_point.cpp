#include "mesh/Limit_surface_point.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "mesh/Gauss_quadrature.hpp"

namespace slimed
{

namespace
{
constexpr int kValenceCount = kMaxIrregularValence - kMinIrregularValence + 1;
/// Columns of d4, d7 and d8 in the regular 12-point patch (d1..d12).
constexpr int kRegularD4 = 3;
constexpr int kRegularD7 = 6;

std::vector<double> flatten(const Matrix &matrix)
{
    std::vector<double> flat(static_cast<std::size_t>(matrix.nrow()) * matrix.ncol());
    for (int i = 0; i < matrix.nrow(); i++)
    {
        for (int j = 0; j < matrix.ncol(); j++)
        {
            flat[static_cast<std::size_t>(i) * matrix.ncol() + j] = matrix(i, j);
        }
    }
    return flat;
}

Matrix identity(int n)
{
    std::vector<std::vector<double>> values(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; i++)
    {
        values[i][i] = 1.0;
    }
    return Matrix(values);
}
} // namespace

LimitSurfaceEvaluator::LimitSurfaceEvaluator()
{
    // Which of v, w is d7's coordinate: read off the shape functions rather
    // than assumed. At a corner of the triangle the box spline is the regular
    // limit mask, 1/2 on that corner's own control point.
    {
        Matrix vwu = mat_calloc(1, 3);
        vwu.set(0, 0, 1.0);
        Matrix shape(7, 12);
        get_shapefunction(vwu, shape);
        vIsD7_ = std::fabs(shape(0, kRegularD7) - 0.5) < 1.0e-12;
        vwu.set(0, 0, 0.0);
        vwu.set(0, 2, 1.0);
        get_shapefunction(vwu, shape);
        if (std::fabs(shape(0, kRegularD4) - 0.5) > 1.0e-12)
        {
            throw std::logic_error("[LimitSurfaceEvaluator] the regular shape functions do not put "
                                   "u on d4; the child layout below assumes they do.");
        }
    }

    chains_.resize(kValenceCount);
    fanColumns_.resize(kValenceCount);
    for (int valence = kMinIrregularValence; valence <= kMaxIrregularValence; valence++)
    {
        const int slot = valence - kMinIrregularValence;
        const int width = valence + 6;
        const SubdivisionMatrices matrices = build_subdivision_matrices(valence);
        const Matrix *children[3] = {&matrices.p1, &matrices.p2, &matrices.p3};
        const Matrix descend = matrices.p4 * matrices.abar;
        Matrix level = identity(width);

        std::vector<double> &store = chains_[slot];
        store.reserve(static_cast<std::size_t>(kLimitPointMaxDepth) * 3 * 12 * width);
        for (int d = 0; d < kLimitPointMaxDepth; d++)
        {
            for (int c = 0; c < 3; c++)
            {
                const std::vector<double> block = flatten((*children[c]) * matrices.abar * level);
                store.insert(store.end(), block.begin(), block.end());
            }
            level = descend * level;
        }

        // d4 and its fan, in the canonical column order the mesh's one-rings use.
        const std::vector<int> columnOf = canonical_control_order(valence);
        fanColumns_[slot].assign(columnOf.begin(), columnOf.begin() + valence + 1);
    }
}

const LimitSurfaceEvaluator &LimitSurfaceEvaluator::instance()
{
    static const LimitSurfaceEvaluator evaluator;
    return evaluator;
}

const double *LimitSurfaceEvaluator::chain(int valence, int depth, int child) const
{
    const int width = valence + 6;
    return chains_[valence - kMinIrregularValence].data() +
           (static_cast<std::size_t>(depth) * 3 + child) * 12 * width;
}

void LimitSurfaceEvaluator::regular(const double mu[3], const double dir1[3], const double dir2[3],
                                    double value[12], double d1[12], double d2[12]) const
{
    const int iv = vIsD7_ ? 1 : 2;
    const int iw = vIsD7_ ? 2 : 1;
    Matrix vwu(1, 3);
    vwu.set(0, 0, mu[iv]);
    vwu.set(0, 1, mu[iw]);
    vwu.set(0, 2, mu[0]);
    Matrix shape(7, 12);
    get_shapefunction(vwu, shape);
    for (int k = 0; k < 12; k++)
    {
        value[k] = shape(0, k);
        // Rows 1 and 2 are d/dv and d/dw with u = 1 - v - w following.
        d1[k] = shape(1, k) * dir1[iv] + shape(2, k) * dir1[iw];
        d2[k] = shape(1, k) * dir2[iv] + shape(2, k) * dir2[iw];
    }
}

void LimitSurfaceEvaluator::evaluate_single(int valence, const double lambda[3], const double dir1[3],
                                            const double dir2[3], LimitPointWeights &out,
                                            bool forceRecursion) const
{
    if (valence < kMinIrregularValence || valence > kMaxIrregularValence)
    {
        throw std::invalid_argument("[LimitSurfaceEvaluator] valence " + std::to_string(valence) +
                                    " is outside the supported range");
    }
    if (valence == 6 && !forceRecursion)
    {
        out.nControl = 12;
        regular(lambda, dir1, dir2, out.value, out.dB1, out.dB2);
        return;
    }

    const int width = valence + 6;
    out.nControl = width;

    // The level: l7 + l8 in (2^-(d+1), 2^-d]. Past the tabulated depth the
    // point is the extraordinary corner itself, to within 2^-depth of the
    // face.
    const double s = lambda[1] + lambda[2];
    const bool atCorner = !(s > std::ldexp(1.0, -kLimitPointMaxDepth));
    int depth = kLimitPointMaxDepth - 1;
    double scale = std::ldexp(1.0, depth);
    double l7 = 0.25;
    double l8 = 0.25;
    if (!atCorner)
    {
        int exponent = 0;
        std::frexp(s, &exponent); // s = m 2^exponent, m in [1/2, 1)
        depth = std::min(std::max(-exponent, 0), kLimitPointMaxDepth - 1);
        scale = std::ldexp(1.0, depth);
        l7 = scale * lambda[1];
        l8 = scale * lambda[2];
    }
    const double l4 = 1.0 - l7 - l8;
    const double a1[3] = {-scale * (dir1[1] + dir1[2]), scale * dir1[1], scale * dir1[2]};
    const double a2[3] = {-scale * (dir2[1] + dir2[2]), scale * dir2[1], scale * dir2[2]};

    // The three regular children of this level, as build_subdivision_matrices()
    // builds them, each with its own (d4, d7, d8):
    //   p1 (child 0)  (m48, m78, d8)    where l8 >= 1/2
    //   p3 (child 2)  (m47, d7,  m78)   where l7 >= 1/2
    //   p2 (child 1)  (m47, m78, m48)   the centre
    int child = 1;
    double mu[3];
    double m1[3];
    double m2[3];
    if (l8 >= 0.5)
    {
        child = 0;
        mu[0] = 2.0 * l4;
        mu[1] = 2.0 * l7;
        mu[2] = 2.0 * l8 - 1.0;
        for (int k = 0; k < 3; k++)
        {
            m1[k] = 2.0 * a1[k];
            m2[k] = 2.0 * a2[k];
        }
    }
    else if (l7 >= 0.5)
    {
        child = 2;
        mu[0] = 2.0 * l4;
        mu[1] = 2.0 * l7 - 1.0;
        mu[2] = 2.0 * l8;
        for (int k = 0; k < 3; k++)
        {
            m1[k] = 2.0 * a1[k];
            m2[k] = 2.0 * a2[k];
        }
    }
    else
    {
        child = 1;
        mu[0] = 1.0 - 2.0 * l8;
        mu[1] = 1.0 - 2.0 * l4;
        mu[2] = 1.0 - 2.0 * l7;
        m1[0] = -2.0 * a1[2];
        m1[1] = -2.0 * a1[0];
        m1[2] = -2.0 * a1[1];
        m2[0] = -2.0 * a2[2];
        m2[1] = -2.0 * a2[0];
        m2[2] = -2.0 * a2[1];
    }

    double value[12];
    double d1[12];
    double d2[12];
    regular(mu, m1, m2, value, d1, d2);

    const double *rows = chain(valence, depth, child);
    for (int j = 0; j < width; j++)
    {
        double sumValue = 0.0;
        double sum1 = 0.0;
        double sum2 = 0.0;
        for (int i = 0; i < 12; i++)
        {
            const double entry = rows[i * width + j];
            sumValue += value[i] * entry;
            sum1 += d1[i] * entry;
            sum2 += d2[i] * entry;
        }
        out.value[j] = sumValue;
        out.dB1[j] = sum1;
        out.dB2[j] = sum2;
    }

    if (atCorner)
    {
        // The limit of the recursion: Loop's limit mask with Warren's weight.
        const std::vector<int> &fan = fanColumns_[valence - kMinIrregularValence];
        std::fill(out.value, out.value + width, 0.0);
        out.value[fan[0]] = 0.5;
        for (int k = 1; k <= valence; k++)
        {
            out.value[fan[k]] = 0.5 / static_cast<double>(valence);
        }
    }
}

void LimitSurfaceEvaluator::evaluate_multi(const MultiPatchTable::Entry &entry, const double *tableData,
                                           const double bary[3], const double dir1[3],
                                           const double dir2[3], LimitPointWeights &out) const
{
    // The 1-to-4 split: corner a's child is (c_a, E(a, a+1), E(a, a+2)) and
    // holds the points with b_a >= 1/2; the centre child is (E01, E12, E20).
    int which = 3;
    for (int a = 0; a < 3; a++)
    {
        if (bary[a] >= 0.5)
        {
            which = a;
            break;
        }
    }
    double mu[3];
    double m1[3];
    double m2[3];
    if (which < 3)
    {
        const int a = which;
        const int b = (a + 1) % 3;
        const int c = (a + 2) % 3;
        mu[0] = 2.0 * bary[a] - 1.0;
        mu[1] = 2.0 * bary[b];
        mu[2] = 2.0 * bary[c];
        m1[0] = 2.0 * dir1[a];
        m1[1] = 2.0 * dir1[b];
        m1[2] = 2.0 * dir1[c];
        m2[0] = 2.0 * dir2[a];
        m2[1] = 2.0 * dir2[b];
        m2[2] = 2.0 * dir2[c];
    }
    else
    {
        mu[0] = 1.0 - 2.0 * bary[2];
        mu[1] = 1.0 - 2.0 * bary[0];
        mu[2] = 1.0 - 2.0 * bary[1];
        m1[0] = -2.0 * dir1[2];
        m1[1] = -2.0 * dir1[0];
        m1[2] = -2.0 * dir1[1];
        m2[0] = -2.0 * dir2[2];
        m2[1] = -2.0 * dir2[0];
        m2[2] = -2.0 * dir2[1];
    }

    const MultiPatchTable::Child &child = entry.children[which];
    LimitPointWeights local;
    evaluate_single(child.valence, mu, m1, m2, local);

    const int width = entry.nControl;
    const double *prolongation = tableData + child.offset;
    out.nControl = width;
    for (int j = 0; j < width; j++)
    {
        double sumValue = 0.0;
        double sum1 = 0.0;
        double sum2 = 0.0;
        for (int i = 0; i < child.nControl; i++)
        {
            const double entryValue = prolongation[static_cast<std::size_t>(i) * width + j];
            sumValue += local.value[i] * entryValue;
            sum1 += local.dB1[i] * entryValue;
            sum2 += local.dB2[i] * entryValue;
        }
        out.value[j] = sumValue;
        out.dB1[j] = sum1;
        out.dB2[j] = sum2;
    }
}

} // namespace slimed
