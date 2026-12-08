/**
 * @file Block_cholesky.cpp
 * @brief Sparse block Cholesky factorisation (Block_cholesky.hpp).
 */
#include "dynamics/Block_cholesky.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <stdexcept>
#include <string>

// Definitions of the in-class constants, for C++14 code that binds a
// reference to one.
const int BlockCholesky::B;
const int BlockCholesky::BB;

namespace
{
const int B = BlockCholesky::B;
const int BB = BlockCholesky::BB;

/// In-place Cholesky of one block: the lower triangle becomes L, the upper
/// is zeroed. False on a pivot that is not positive.
bool factor_block(double *a)
{
    for (int j = 0; j < B; j++)
    {
        double pivot = a[B * j + j];
        for (int k = 0; k < j; k++)
        {
            pivot -= a[B * j + k] * a[B * j + k];
        }
        if (!(pivot > 0.0) || !std::isfinite(pivot))
        {
            return false;
        }
        const double l = std::sqrt(pivot);
        a[B * j + j] = l;
        for (int i = j + 1; i < B; i++)
        {
            double value = a[B * i + j];
            for (int k = 0; k < j; k++)
            {
                value -= a[B * i + k] * a[B * j + k];
            }
            a[B * i + j] = value / l;
        }
        for (int i = 0; i < j; i++)
        {
            a[B * i + j] = 0.0;
        }
    }
    return true;
}

/// v <- L^-1 v for the lower-triangular block L.
inline void forward(const double *L, double *v)
{
    for (int i = 0; i < B; i++)
    {
        double value = v[i];
        for (int k = 0; k < i; k++)
        {
            value -= L[B * i + k] * v[k];
        }
        v[i] = value / L[B * i + i];
    }
}

/// v <- L^-T v.
inline void backward(const double *L, double *v)
{
    for (int i = B - 1; i >= 0; i--)
    {
        double value = v[i];
        for (int k = i + 1; k < B; k++)
        {
            value -= L[B * k + i] * v[k];
        }
        v[i] = value / L[B * i + i];
    }
}

/// c -= x y^T for blocks.
inline void subtract_product_transposed(double *c, const double *x, const double *y)
{
    for (int i = 0; i < B; i++)
    {
        for (int j = 0; j < B; j++)
        {
            double sum = 0.0;
            for (int k = 0; k < B; k++)
            {
                sum += x[B * i + k] * y[B * j + k];
            }
            c[B * i + j] -= sum;
        }
    }
}
} // namespace

void BlockCholesky::analyze(int nodes, const std::vector<std::pair<int, int>> &edges)
{
    if (nodes < 0)
    {
        throw std::invalid_argument("BlockCholesky::analyze: negative node count");
    }
    n = nodes;
    isAnalyzed = false;
    isFactorized = false;
    std::vector<std::vector<int>> adjacency(n);
    for (const std::pair<int, int> &edge : edges)
    {
        if (edge.first < 0 || edge.first >= n || edge.second < 0 || edge.second >= n)
        {
            throw std::invalid_argument("BlockCholesky::analyze: edge (" + std::to_string(edge.first) + ", " +
                                        std::to_string(edge.second) + ") names a node outside 0 .. " +
                                        std::to_string(n - 1));
        }
        if (edge.first != edge.second)
        {
            adjacency[edge.first].push_back(edge.second);
            adjacency[edge.second].push_back(edge.first);
        }
    }
    for (std::vector<int> &list : adjacency)
    {
        std::sort(list.begin(), list.end());
        list.erase(std::unique(list.begin(), list.end()), list.end());
    }
    // Minimum degree: eliminate the node with the fewest neighbours left
    // (the lowest index among equals), join its neighbours to each other,
    // repeat. The neighbours a node has when it goes are the rows of its
    // column in the factor.
    elimination.assign(n, -1);
    position.assign(n, -1);
    std::vector<char> gone(n, 0);
    std::vector<std::vector<int>> column(n);
    std::vector<int> merged;
    for (int k = 0; k < n; k++)
    {
        int best = -1;
        for (int v = 0; v < n; v++)
        {
            if (!gone[v] && (best < 0 || adjacency[v].size() < adjacency[best].size()))
            {
                best = v;
            }
        }
        elimination[k] = best;
        position[best] = k;
        gone[best] = 1;
        const std::vector<int> &neighbours = adjacency[best];
        for (const int u : neighbours)
        {
            merged.clear();
            std::set_union(adjacency[u].begin(), adjacency[u].end(), neighbours.begin(), neighbours.end(),
                           std::back_inserter(merged));
            merged.erase(std::remove_if(merged.begin(), merged.end(), [&](int w) { return w == u || w == best; }),
                         merged.end());
            adjacency[u].swap(merged);
        }
        column[k].swap(adjacency[best]);
    }
    colStart.assign(n + 1, 0);
    rowIndex.clear();
    for (int k = 0; k < n; k++)
    {
        std::vector<int> rows;
        rows.reserve(column[k].size());
        for (const int node : column[k])
        {
            rows.push_back(position[node]);
        }
        std::sort(rows.begin(), rows.end());
        rowIndex.insert(rowIndex.end(), rows.begin(), rows.end());
        colStart[k + 1] = static_cast<int>(rowIndex.size());
    }
    diag.assign(static_cast<std::size_t>(n) * BB, 0.0);
    off.assign(rowIndex.size() * BB, 0.0);
    work.assign(static_cast<std::size_t>(n) * B, 0.0);
    isAnalyzed = true;
}

void BlockCholesky::clear()
{
    std::fill(diag.begin(), diag.end(), 0.0);
    std::fill(off.begin(), off.end(), 0.0);
    isFactorized = false;
}

int BlockCholesky::find(int row, int col) const
{
    const std::vector<int>::const_iterator first = rowIndex.begin() + colStart[col];
    const std::vector<int>::const_iterator last = rowIndex.begin() + colStart[col + 1];
    const std::vector<int>::const_iterator it = std::lower_bound(first, last, row);
    if (it == last || *it != row)
    {
        return -1;
    }
    return static_cast<int>(it - rowIndex.begin());
}

void BlockCholesky::add(int row, int col, const double *block)
{
    if (!isAnalyzed || isFactorized)
    {
        throw std::logic_error("BlockCholesky::add: analyze() and clear() come first");
    }
    if (row < 0 || row >= n || col < 0 || col >= n)
    {
        throw std::logic_error("BlockCholesky::add: block (" + std::to_string(row) + ", " + std::to_string(col) +
                               ") is outside the matrix");
    }
    if (row == col)
    {
        double *target = &diag[static_cast<std::size_t>(position[row]) * BB];
        for (int q = 0; q < BB; q++)
        {
            target[q] += block[q];
        }
        return;
    }
    const int pr = position[row];
    const int pc = position[col];
    const int entry = (pr > pc) ? find(pr, pc) : find(pc, pr);
    if (entry < 0)
    {
        throw std::logic_error("BlockCholesky::add: (" + std::to_string(row) + ", " + std::to_string(col) +
                               ") is not an edge given to analyze()");
    }
    double *target = &off[static_cast<std::size_t>(entry) * BB];
    if (pr > pc)
    {
        for (int q = 0; q < BB; q++)
        {
            target[q] += block[q];
        }
    }
    else
    {
        for (int i = 0; i < B; i++)
        {
            for (int j = 0; j < B; j++)
            {
                target[B * i + j] += block[B * j + i];
            }
        }
    }
}

void BlockCholesky::add_identity(double scale)
{
    if (!isAnalyzed || isFactorized)
    {
        throw std::logic_error("BlockCholesky::add_identity: analyze() and clear() come first");
    }
    for (int k = 0; k < n; k++)
    {
        for (int d = 0; d < B; d++)
        {
            diag[static_cast<std::size_t>(k) * BB + B * d + d] += scale;
        }
    }
}

bool BlockCholesky::factorize()
{
    if (!isAnalyzed)
    {
        throw std::logic_error("BlockCholesky::factorize: analyze() comes first");
    }
    isFactorized = false;
    for (int k = 0; k < n; k++)
    {
        double *Lkk = &diag[static_cast<std::size_t>(k) * BB];
        if (!factor_block(Lkk))
        {
            return false;
        }
        const int first = colStart[k];
        const int last = colStart[k + 1];
        // L(i, k) = A(i, k) L(k, k)^-T: every row of the block solved
        // against L(k, k).
        for (int e = first; e < last; e++)
        {
            double *block = &off[static_cast<std::size_t>(e) * BB];
            for (int r = 0; r < B; r++)
            {
                forward(Lkk, block + B * r);
            }
        }
        // A(i, j) -= L(i, k) L(j, k)^T for the rows i >= j of this column.
        // Rows ascend in both columns, and every row of column k beyond j
        // is a row of column j, so one walk down column j finds them.
        for (int a = first; a < last; a++)
        {
            const int j = rowIndex[a];
            const double *Ljk = &off[static_cast<std::size_t>(a) * BB];
            subtract_product_transposed(&diag[static_cast<std::size_t>(j) * BB], Ljk, Ljk);
            int f = colStart[j];
            const int fEnd = colStart[j + 1];
            for (int b = a + 1; b < last; b++)
            {
                const int i = rowIndex[b];
                while (f < fEnd && rowIndex[f] < i)
                {
                    f++;
                }
                if (f == fEnd || rowIndex[f] != i)
                {
                    throw std::logic_error("BlockCholesky::factorize: the fill structure is inconsistent");
                }
                subtract_product_transposed(&off[static_cast<std::size_t>(f) * BB],
                                            &off[static_cast<std::size_t>(b) * BB], Ljk);
            }
        }
    }
    isFactorized = true;
    return true;
}

void BlockCholesky::solve(const double *b, double *x) const
{
    if (!isFactorized)
    {
        throw std::logic_error("BlockCholesky::solve: factorize() comes first");
    }
    double *w = work.data();
    for (int k = 0; k < n; k++)
    {
        const double *source = b + static_cast<std::size_t>(elimination[k]) * B;
        for (int d = 0; d < B; d++)
        {
            w[static_cast<std::size_t>(k) * B + d] = source[d];
        }
    }
    // L w' = w.
    for (int k = 0; k < n; k++)
    {
        double *wk = w + static_cast<std::size_t>(k) * B;
        forward(&diag[static_cast<std::size_t>(k) * BB], wk);
        for (int e = colStart[k]; e < colStart[k + 1]; e++)
        {
            const double *L = &off[static_cast<std::size_t>(e) * BB];
            double *wi = w + static_cast<std::size_t>(rowIndex[e]) * B;
            for (int i = 0; i < B; i++)
            {
                double sum = 0.0;
                for (int j = 0; j < B; j++)
                {
                    sum += L[B * i + j] * wk[j];
                }
                wi[i] -= sum;
            }
        }
    }
    // L^T x' = w'.
    for (int k = n - 1; k >= 0; k--)
    {
        double *wk = w + static_cast<std::size_t>(k) * B;
        for (int e = colStart[k]; e < colStart[k + 1]; e++)
        {
            const double *L = &off[static_cast<std::size_t>(e) * BB];
            const double *wi = w + static_cast<std::size_t>(rowIndex[e]) * B;
            for (int j = 0; j < B; j++)
            {
                double sum = 0.0;
                for (int i = 0; i < B; i++)
                {
                    sum += L[B * i + j] * wi[i];
                }
                wk[j] -= sum;
            }
        }
        backward(&diag[static_cast<std::size_t>(k) * BB], wk);
    }
    for (int k = 0; k < n; k++)
    {
        double *target = x + static_cast<std::size_t>(elimination[k]) * B;
        for (int d = 0; d < B; d++)
        {
            target[d] = w[static_cast<std::size_t>(k) * B + d];
        }
    }
}
