/**
 * @file Block_cholesky.hpp
 * @brief Sparse Cholesky factorisation of a symmetric positive definite
 * matrix made of 6 x 6 blocks, one diagonal block per node of a graph and
 * one block per edge.
 *
 * Written for the implicit lattice step of the protein assembly
 * (ProteinAssembly::relax_implicit), whose matrix I + dt S H S has one node
 * per subunit (three translations, three rotations) and one edge per lattice
 * bond. The factor preconditions that step's conjugate gradients; see
 * docs/integrator_options.md section 4.1 for why a factorisation and not a
 * diagonal or an incomplete one.
 *
 * The nodes are eliminated in a minimum-degree order, found once per graph
 * (analyze()); the numeric factorisation (factorize()) can then be repeated
 * for new values on the same graph. On the three-coordinated protein
 * lattices this order keeps the factor at a few times the blocks of the
 * matrix. Nothing here depends on the lattice: the class is a plain sparse
 * solver for block matrices and is tested as one (tests/test_block_cholesky.cpp).
 */
#pragma once

#include <utility>
#include <vector>

class BlockCholesky
{
public:
    static const int B = 6;   ///< Rows of a block.
    static const int BB = 36; ///< Entries of a block, row-major.

    /**
     * @brief Choose the elimination order and the structure of the factor
     * for a matrix with a diagonal block per node and a block per edge.
     *
     * Edges may repeat and may be given in either direction; an edge from a
     * node to itself is ignored. Discards any values and any factor.
     */
    void analyze(int nodes, const std::vector<std::pair<int, int>> &edges);

    /// Set the matrix to zero (the structure stays). Call before add().
    void clear();

    /**
     * @brief A(row, col) += block and, off the diagonal, A(col, row) +=
     * block^T, so that one call per edge keeps the matrix symmetric.
     *
     * A diagonal block is taken as given: the caller adds a symmetric one.
     * @throws std::logic_error when (row, col) is neither the diagonal nor
     * an edge given to analyze(), or after factorize().
     */
    void add(int row, int col, const double *block);

    /// A += scale * identity.
    void add_identity(double scale);

    /**
     * @brief Replace the matrix by its Cholesky factor.
     * @return false when a pivot is not positive (the matrix is not positive
     * definite to working precision); the values are then unusable until
     * clear() and add() rebuild them.
     */
    bool factorize();

    /// x = A^-1 b for vectors of B * nodes() entries in the caller's node
    /// order; x may be b. Requires factorized(). Not safe to call from two
    /// threads at once (one work vector).
    void solve(const double *b, double *x) const;

    int nodes() const { return n; }
    bool analyzed() const { return isAnalyzed; }
    bool factorized() const { return isFactorized; }
    /// Off-diagonal blocks of the factor (the matrix has one per edge).
    long long factor_blocks() const { return static_cast<long long>(rowIndex.size()); }
    /// order()[k] is the node eliminated k-th.
    const std::vector<int> &order() const { return elimination; }

private:
    int n = 0;
    bool isAnalyzed = false;
    bool isFactorized = false;
    std::vector<int> elimination; ///< elimination[k] = node eliminated k-th
    std::vector<int> position;    ///< position[node] = k
    /// Column k of the factor holds the blocks (rowIndex[e], k) for e in
    /// [colStart[k], colStart[k + 1]), rows ascending and all > k.
    std::vector<int> colStart;
    std::vector<int> rowIndex;
    std::vector<double> diag; ///< n blocks
    std::vector<double> off;  ///< rowIndex.size() blocks
    mutable std::vector<double> work;

    int find(int row, int col) const;
};
