#include "test_block_cholesky.hpp"

/**
 * What can go wrong in a sparse factorisation: a block stored transposed or
 * in the wrong slot, fill that the symbolic step did not foresee, an
 * elimination order that is not a permutation, a solve that mixes the
 * caller's node order with the elimination order, and a matrix that is not
 * positive definite passing as one. Each test builds the same matrix densely
 * and compares.
 */

namespace
{

const int B = BlockCholesky::B;

struct BlockMatrix
{
    int nodes = 0;
    std::vector<std::pair<int, int>> edges;
    std::vector<std::vector<double>> diagonal; ///< one symmetric block per node
    std::vector<std::vector<double>> coupling; ///< one block per edge: A(first, second)

    /// The dense matrix, row-major.
    std::vector<double> dense() const
    {
        const int size = B * nodes;
        std::vector<double> A(static_cast<std::size_t>(size) * size, 0.0);
        for (int v = 0; v < nodes; v++)
        {
            for (int r = 0; r < B; r++)
            {
                for (int c = 0; c < B; c++)
                {
                    A[(B * v + r) * size + B * v + c] += diagonal[v][B * r + c];
                }
            }
        }
        for (std::size_t e = 0; e < edges.size(); e++)
        {
            const int a = edges[e].first;
            const int b = edges[e].second;
            for (int r = 0; r < B; r++)
            {
                for (int c = 0; c < B; c++)
                {
                    A[(B * a + r) * size + B * b + c] += coupling[e][B * r + c];
                    A[(B * b + c) * size + B * a + r] += coupling[e][B * r + c];
                }
            }
        }
        return A;
    }

    void load(BlockCholesky &solver) const
    {
        solver.analyze(nodes, edges);
        solver.clear();
        for (int v = 0; v < nodes; v++)
        {
            solver.add(v, v, diagonal[v].data());
        }
        for (std::size_t e = 0; e < edges.size(); e++)
        {
            solver.add(edges[e].first, edges[e].second, coupling[e].data());
        }
    }
};

/// Random couplings on the given graph, with diagonal blocks that make the
/// matrix strictly diagonally dominant by `margin`, hence positive definite.
BlockMatrix dominant_matrix(int nodes, const std::vector<std::pair<int, int>> &edges, double margin, unsigned seed)
{
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    BlockMatrix m;
    m.nodes = nodes;
    m.edges = edges;
    std::vector<double> rowSum(static_cast<std::size_t>(B) * nodes, 0.0);
    for (const std::pair<int, int> &edge : edges)
    {
        std::vector<double> block(BlockCholesky::BB);
        for (int r = 0; r < B; r++)
        {
            for (int c = 0; c < B; c++)
            {
                block[B * r + c] = u(rng);
                rowSum[B * edge.first + r] += std::abs(block[B * r + c]);
                rowSum[B * edge.second + c] += std::abs(block[B * r + c]);
            }
        }
        m.coupling.push_back(block);
    }
    for (int v = 0; v < nodes; v++)
    {
        std::vector<double> block(BlockCholesky::BB, 0.0);
        for (int r = 0; r < B; r++)
        {
            for (int c = r + 1; c < B; c++)
            {
                block[B * r + c] = block[B * c + r] = u(rng);
            }
        }
        for (int r = 0; r < B; r++)
        {
            double others = rowSum[B * v + r];
            for (int c = 0; c < B; c++)
            {
                others += (c == r) ? 0.0 : std::abs(block[B * r + c]);
            }
            block[B * r + r] = others + margin;
        }
        m.diagonal.push_back(block);
    }
    return m;
}

/// A ring of `nodes` with a chord from every third node to the one `skip` on.
std::vector<std::pair<int, int>> ring_with_chords(int nodes, int skip)
{
    std::vector<std::pair<int, int>> edges;
    for (int v = 0; v < nodes; v++)
    {
        edges.emplace_back(v, (v + 1) % nodes);
        if (v % 3 == 0)
        {
            edges.emplace_back((v + skip) % nodes, v); // given backwards on purpose
        }
    }
    return edges;
}

double residual(const std::vector<double> &A, const std::vector<double> &x, const std::vector<double> &b)
{
    const std::size_t size = b.size();
    double worst = 0.0;
    for (std::size_t r = 0; r < size; r++)
    {
        double sum = -b[r];
        for (std::size_t c = 0; c < size; c++)
        {
            sum += A[r * size + c] * x[c];
        }
        worst = std::max(worst, std::abs(sum));
    }
    return worst;
}

std::vector<double> random_vector(std::size_t size, unsigned seed)
{
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::vector<double> out(size);
    for (double &value : out)
    {
        value = u(rng);
    }
    return out;
}

} // namespace

TEST(BlockCholesky, SolvesARingWithChordsAsTheDenseMatrixDoes)
{
    const BlockMatrix m = dominant_matrix(31, ring_with_chords(31, 7), 0.5, 11u);
    BlockCholesky solver;
    m.load(solver);
    ASSERT_TRUE(solver.factorize());
    EXPECT_TRUE(solver.factorized());
    const std::vector<double> A = m.dense();
    const std::vector<double> b = random_vector(static_cast<std::size_t>(B) * m.nodes, 12u);
    std::vector<double> x(b.size());
    solver.solve(b.data(), x.data());
    EXPECT_LT(residual(A, x, b), 1.0e-10);
    // In place.
    std::vector<double> inPlace = b;
    solver.solve(inPlace.data(), inPlace.data());
    for (std::size_t q = 0; q < b.size(); q++)
    {
        EXPECT_EQ(inPlace[q], x[q]) << q;
    }
    // The chords make fill: the factor holds more blocks than the matrix.
    EXPECT_GT(solver.factor_blocks(), static_cast<long long>(m.edges.size()));
}

TEST(BlockCholesky, TheOrderIsAPermutationAndAChainFillsNothing)
{
    // A chain eliminated from its ends has no fill at all; a bad order
    // (from the middle) would have.
    const int nodes = 40;
    std::vector<std::pair<int, int>> edges;
    for (int v = 0; v + 1 < nodes; v++)
    {
        edges.emplace_back(v, v + 1);
    }
    const BlockMatrix m = dominant_matrix(nodes, edges, 0.2, 21u);
    BlockCholesky solver;
    m.load(solver);
    std::vector<int> seen(nodes, 0);
    for (const int node : solver.order())
    {
        ASSERT_GE(node, 0);
        ASSERT_LT(node, nodes);
        seen[node]++;
    }
    for (int v = 0; v < nodes; v++)
    {
        EXPECT_EQ(seen[v], 1) << v;
    }
    EXPECT_EQ(solver.factor_blocks(), nodes - 1);
    ASSERT_TRUE(solver.factorize());
    const std::vector<double> b = random_vector(static_cast<std::size_t>(B) * nodes, 22u);
    std::vector<double> x(b.size());
    solver.solve(b.data(), x.data());
    EXPECT_LT(residual(m.dense(), x, b), 1.0e-10);
}

TEST(BlockCholesky, RepeatedEdgesAccumulateAndTheValuesCanBeReplaced)
{
    // The same edge twice, once in each direction: the two blocks add, the
    // second transposed into the first's slot.
    BlockMatrix m = dominant_matrix(6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {1, 0}}, 1.0, 31u);
    BlockCholesky solver;
    m.load(solver);
    ASSERT_TRUE(solver.factorize());
    const std::vector<double> b = random_vector(static_cast<std::size_t>(B) * m.nodes, 32u);
    std::vector<double> x(b.size());
    solver.solve(b.data(), x.data());
    EXPECT_LT(residual(m.dense(), x, b), 1.0e-10);
    // New values on the same structure, without analyze().
    const BlockMatrix other = dominant_matrix(6, m.edges, 2.0, 33u);
    solver.clear();
    EXPECT_FALSE(solver.factorized());
    for (int v = 0; v < other.nodes; v++)
    {
        solver.add(v, v, other.diagonal[v].data());
    }
    for (std::size_t e = 0; e < other.edges.size(); e++)
    {
        solver.add(other.edges[e].first, other.edges[e].second, other.coupling[e].data());
    }
    ASSERT_TRUE(solver.factorize());
    solver.solve(b.data(), x.data());
    EXPECT_LT(residual(other.dense(), x, b), 1.0e-10);
}

TEST(BlockCholesky, TheIdentityPlusNothingSolvesToTheRightHandSide)
{
    BlockCholesky solver;
    solver.analyze(5, {});
    solver.clear();
    solver.add_identity(4.0);
    ASSERT_TRUE(solver.factorize());
    const std::vector<double> b = random_vector(static_cast<std::size_t>(B) * 5, 41u);
    std::vector<double> x(b.size());
    solver.solve(b.data(), x.data());
    for (std::size_t q = 0; q < b.size(); q++)
    {
        EXPECT_DOUBLE_EQ(x[q], b[q] / 4.0);
    }
}

TEST(BlockCholesky, AMatrixThatIsNotPositiveDefiniteIsRefused)
{
    BlockMatrix m = dominant_matrix(12, ring_with_chords(12, 5), 0.5, 51u);
    // One negative diagonal entry deep in the matrix.
    m.diagonal[7][B * 2 + 2] = -1.0;
    BlockCholesky solver;
    m.load(solver);
    EXPECT_FALSE(solver.factorize());
    EXPECT_FALSE(solver.factorized());
    std::vector<double> b(static_cast<std::size_t>(B) * m.nodes, 1.0);
    EXPECT_THROW(solver.solve(b.data(), b.data()), std::logic_error);
}

TEST(BlockCholesky, MisuseIsRefused)
{
    BlockCholesky solver;
    const std::vector<double> block(BlockCholesky::BB, 1.0);
    EXPECT_THROW(solver.add(0, 0, block.data()), std::logic_error); // before analyze()
    EXPECT_THROW(solver.factorize(), std::logic_error);
    EXPECT_THROW(solver.analyze(3, {{0, 3}}), std::invalid_argument);
    solver.analyze(4, {{0, 1}, {1, 2}, {2, 3}});
    solver.clear();
    EXPECT_NO_THROW(solver.add(1, 0, block.data()));
    EXPECT_THROW(solver.add(0, 3, block.data()), std::logic_error); // not an edge
    EXPECT_THROW(solver.add(0, 4, block.data()), std::logic_error); // not a node
    solver.clear();
    solver.add_identity(1.0);
    ASSERT_TRUE(solver.factorize());
    EXPECT_THROW(solver.add(0, 0, block.data()), std::logic_error); // after factorize()
    EXPECT_THROW(solver.add_identity(1.0), std::logic_error);
}
