/**
 * @file Protein_assembly.hpp
 * @brief A protein lattice that grows one monomer at a time during the
 * membrane's Brownian dynamics (Param::proteinAssembly*).
 *
 * The lattice is the scaffolding point cloud of the minimizer's scaffolding
 * mode: every point is a monomer's centre of mass, and the points that are
 * close enough to each other are the lattice bonds. The run starts from one
 * monomer tied to the membrane by the harmonic bond and adds a lattice
 * neighbour of the assembled cluster at a fixed interval, unconditionally or
 * through a Metropolis test, until the whole file is in. The membrane's
 * dynamics is untouched; the proteins themselves have no Brownian motion of
 * their own and relax deterministically down the force on them between
 * additions. See docs/protein_assembly.md.
 */
#pragma once

#include <cstdint>
#include <random>
#include <string>
#include <vector>

#include "Block_cholesky.hpp"
#include "Dynamics.hpp"
#include "Lattice_kernel.hpp"
#include "io/Binary_stream.hpp"
#include "io/Dynamics_seed.hpp"
#include "io/Trajectory_file.hpp"

class ProteinAssembly
{
public:
    explicit ProteinAssembly(DynamicMesh &mesh);

    /**
     * @brief Build the lattice from the scaffolding file and place the seed.
     *
     * Loads Param::scaffoldingFileName into param.scaffoldingPoints unless
     * the points are already there; fits a sphere through them for the
     * outward normals; finds the lattice bonds (every pair closer than the
     * cutoff) and refuses a lattice that is not connected, since it could
     * never be assembled; in the bonded mode builds the subunit frames and
     * interactions (from the NERDSS reference files when the Gag or
     * idealized mode names them, else in memory from the point cloud, with
     * an interface proteinAssemblyInterfaceDistance from each COM along each
     * bond and the sphere normal as the frame's reference vector); rotates
     * and translates the whole lattice so that the seed monomer's outward
     * normal is +z and the seed sits lbond below the membrane at
     * (proteinAssemblyCenterX, Y); activates the seed and ties it to its
     * nearest vertex. Must run before the first force evaluation.
     */
    void setup();

    /// Whether an addition is tried at this iteration (counted from 0, the
    /// seed's): at proteinAssemblyStartIteration and every
    /// proteinAssemblyAddInterval after it, while monomers remain.
    bool addition_due(int iteration) const;

    /**
     * @brief Try to add one monomer at this iteration.
     *
     * Picks a candidate among the inactive monomers bonded to the cluster
     * (Param::proteinAssemblySelection), works out where the cluster puts it
     * (rigid: its lattice position; bonded: the position and frame its
     * assembled neighbours' frames imply), and under "metropolis" accepts it
     * with min(1, exp(-(dE + dG) / kT)). An accepted monomer is activated,
     * tied to its nearest vertex, and its bond forces are refreshed.
     * @return true when a monomer was added.
     */
    bool attempt_addition(int iteration);

    /**
     * @brief One relaxation step of the proteins, from the forces of the
     * last force evaluation (Mesh::forceOnScaffoldingPoints).
     *
     * Rigid: the whole lattice translates by mobility * F_total * dt, every
     * point of it, assembled or not. Bonded: every assembled subunit moves
     * by mobility * (F_membrane + F_lattice) * dt and rotates by
     * rotationalMobility * torque_lattice * dt, the lattice force and torque
     * from central differences of the interactions touching it. dt is
     * proteinAssemblyPropagateInterval time steps, taken in
     * proteinAssemblyPropagateSubsteps Euler substeps with the bond forces
     * refreshed between them. Nothing happens off the interval.
     */
    void relax(int iteration);

    /**
     * @brief Re-evaluate the bond on the vertices and keep the reactions.
     *
     * Mesh::refresh_scaffolding_bond_forces(), and a copy of the per-monomer
     * reactions in membraneForceOnPoints. The Brownian step that follows is
     * driven by the vertex forces this leaves; the relaxation step after it
     * moves the proteins by these reactions, so membrane and proteins take
     * one simultaneous Euler step from the same configuration and the same
     * bonds. Moving the proteins by the force of the evaluation after the
     * Brownian step instead is a statistical action-reaction error once the
     * bonds are re-chosen every step: the vertex just chosen as nearest is
     * the one that had fluctuated closest, it pushes the membrane with that
     * compressed bond, and one step later, regressed, it pushes the lattice
     * with less. The membrane and lattice then rise together without bound
     * (docs/protein_assembly.md section 6d).
     */
    void refresh_bond_forces();
    /// The membrane's force on every monomer at the last refresh_bond_forces().
    std::vector<Matrix> membraneForceOnPoints;

    /// Append one row for this iteration to the assembly log (header when
    /// the file is new): counts, energies, centroid, translation, stretch.
    void append_log(const std::string &filepath, int iteration);

    /// Append the assembled monomers' positions, normals and bonded vertices
    /// for this iteration to the protein trajectory (header when new).
    void append_frame(const std::string &filepath, int iteration);

    /// The columns of append_frame() as arrays of a binary trajectory frame
    /// (io/Trajectory_file.hpp), one row per assembled monomer.
    void add_frame_arrays(slimed::TrajectoryArrays &frame) const;

    /// @name State the driver and the tests read
    /// @{
    int monomer_count() const { return static_cast<int>(mesh.param.scaffoldingPoints.size()); }
    int active_count() const { return static_cast<int>(addOrder.size()); }
    bool complete() const { return active_count() == monomer_count(); }
    bool rigid() const { return mesh.param.proteinAssemblyMode == "rigid"; }
    bool is_active(int monomer) const { return mesh.scaffolding_point_active(monomer); }
    /// The monomers in the order they were added, and the iteration of each.
    std::vector<int> addOrder;
    std::vector<int> addIteration;
    long long attempts = 0;  ///< Addition trials made.
    long long accepted = 0;  ///< Of them, accepted (= active_count() - 1).
    long long rejected = 0;  ///< Of them, refused by the Metropolis test.
    /// Lattice adjacency: bonds[i] are the monomers bonded to monomer i.
    std::vector<std::vector<int>> bonds;
    double bondCutoff = 0.0;              ///< The cutoff actually used, nm.
    std::array<double, 3> sphereCenter = {{0.0, 0.0, 0.0}}; ///< Fitted, in the file's frame.
    double sphereRadius = 0.0;            ///< Fitted; 0 when the fit failed (flat lattice).
    int seedMonomer = -1;                 ///< The first monomer.
    /// Every monomer's position and frame right after setup: where the
    /// lattice puts it. The bonded mode places a new monomer from these.
    std::vector<Matrix> referencePoints;
    std::vector<Matrix> referenceRotations;
    /// The outward normal of every monomer in its own frame (bonded) or in
    /// the lattice frame (rigid): the current normal is rotation * this.
    std::vector<Matrix> bodyNormals;
    /// Rigid mode: the translation applied to the lattice since setup.
    Matrix rigidTranslation = Matrix(3, 1, true);
    /// The last trial's strain energy and acceptance probability, for the log.
    double lastTrialEnergy = 0.0;
    double lastTrialProbability = 1.0;
    int lastTrialMonomer = -1;
    bool lastTrialAccepted = false;
    /// Lattice energy of the active cluster at the last evaluation, pN.nm.
    double latticeEnergy = 0.0;
    /// Euler substeps each relaxation step actually takes: the parameter, or
    /// more when the lattice's stiffness asks for it (see relaxation_substeps()).
    int relaxationSubsteps = 1;
    /**
     * @brief The substeps the explicit relaxation needs to be stable.
     *
     * A subunit with n bonds feels, per unit displacement, about
     * n (k_sigma + 2 k_theta / d^2) from its bonds (d the interface
     * distance: a shift of its COM turns both theta of every bond by
     * shift / d) and, per unit rotation, about n (2 k_theta + k_omega +
     * k_sigma d^2). The Euler step mobility * k * dt / substeps must stay
     * below 1/2 for each, with n the largest degree in the lattice; this
     * returns the smaller count that keeps both there, and setup() takes
     * the larger of it and proteinAssemblyPropagateSubsteps. Measured
     * without it: a 109-mer at k_theta = 10^4 and four substeps relaxed
     * uphill into a strained state of 3000 kT with no membrane at all.
     */
    int relaxation_substeps() const;
    /// @}

    /// The current position of monomer i (param.scaffoldingPoints[i]).
    const Matrix &position(int monomer) const { return mesh.param.scaffoldingPoints[monomer]; }
    /// The current outward normal of monomer i.
    Matrix normal(int monomer) const;
    /// The inactive monomers bonded to at least one active one.
    std::vector<int> frontier() const;
    /// Where the cluster would put monomer i now, and with what frame.
    void placement_of(int monomer, Matrix &point, Matrix &rotation) const;
    /// The energy monomer i would carry at that placement: its membrane
    /// bond at its nearest vertex plus its lattice bonds to the cluster.
    double trial_energy(int monomer, const Matrix &point, const Matrix &rotation) const;
    /// The lattice force and torque on every active subunit (bonded mode):
    /// lattice_forces_analytic() or lattice_forces_fd() by
    /// Param::proteinAssemblyLatticeForces.
    void lattice_forces(std::vector<Matrix> &forces, std::vector<Matrix> &torques) const;
    /// ... by central differences of the interactions touching each subunit
    /// (the original scheme: twelve energy evaluations per subunit).
    void lattice_forces_fd(std::vector<Matrix> &forces, std::vector<Matrix> &torques) const;
    /// ... in closed form from the cached terms (Lattice_kernel.hpp), one
    /// pass over the active interactions.
    void lattice_forces_analytic(std::vector<Matrix> &forces, std::vector<Matrix> &torques) const;
    /**
     * @brief The generalized lattice force at the given poses, into
     * generalized[6 i .. 6 i + 5] = force, torque of monomer i, for the
     * active monomers (the rest untouched).
     * @return the lattice energy at those poses.
     */
    double lattice_forces_at(const std::vector<lattice_kernel::Pose> &poses, std::vector<double> &generalized) const;
    /// The current pose of every monomer (position and frame).
    std::vector<lattice_kernel::Pose> poses() const;
    /// The interactions of the lattice as the kernel reads them, built by
    /// setup() from mesh.gagInteractions.
    std::vector<lattice_kernel::Term> latticeTerms;
    /// Counters of the implicit step, for the log: Newton iterations and
    /// conjugate-gradient iterations at the last relaxation.
    int lastNewtonIterations = 0;
    int lastSolverIterations = 0;
    /// Sums of the two since the last log row, and the relaxations counted.
    long long newtonIterationsSinceLog = 0;
    long long solverIterationsSinceLog = 0;
    long long relaxationsSinceLog = 0;
    /// Whether the last implicit step stopped at
    /// Param::proteinAssemblyImplicitMaxStep, and how many did in this run.
    bool lastStepCapped = false;
    long long cappedSteps = 0;
    long long implicitSteps = 0;
    /// Conjugate-gradient solves of the implicit step that stopped at
    /// Param::proteinAssemblyImplicitMaxIterations without reaching the
    /// tolerance: the step taken was then not the implicit Euler step.
    long long solverCeilingHits = 0;
    /// Solves stopped on negative curvature: a strained state in which
    /// I + dt S H S is indefinite, so that the step kept is a partial one
    /// (see relax_implicit()).
    long long negativeCurvatureStops = 0;
    /// Times the preconditioner of the implicit step was built
    /// (Param::proteinAssemblyImplicitPreconditioner = factor).
    long long factorBuilds = 0;
    /// The current lattice energy of the active cluster (bonded mode).
    double lattice_energy() const;

    /**
     * @name Checkpoint and restart (docs/protein_assembly.md, "Checkpoint and restart")
     *
     * What the assembly itself carries from one step to the next: the
     * order and iterations of the additions, the counters, the random
     * stream of the selection and the Metropolis test, the membrane's
     * reactions the next relaxation moves the proteins by, and the state
     * of the implicit step's preconditioner. The monomers' positions,
     * frames, activity and foot points live on the Mesh and are saved with
     * it (io/Dynamics_checkpoint.hpp). Everything setup() derives from the
     * lattice file and the starting mesh (the bonds, the reference
     * placement, the kernel's terms) is not saved: a restart runs setup()
     * again on the same input and then calls load_state().
     * @{
     */
    void save_state(slimed::BinaryWriter &out) const;
    /// Requires setup() to have run and the Mesh's scaffolding state to
    /// have been restored first. Rebuilds the preconditioner's factor from
    /// the poses it was built at, which is the same arithmetic as the
    /// build the interrupted run did, so the solves that follow are the
    /// same to the last bit.
    void load_state(slimed::BinaryReader &in);
    /** @} */

    /**
     * @brief Take the assembled cluster of a seed (io/Dynamics_seed.hpp):
     * one trajectory frame of an earlier run of the same lattice.
     *
     * Requires setup() to have run and the Mesh to hold the seed's control
     * points and connectivity already. Activates the seed's subunits in its
     * order at its positions and gives each a frame:
     *  - the logged normal fixes two of the three angles exactly;
     *  - the angle about the normal is first the one that turns the
     *    subunit's reference bond directions onto the directions to its
     *    assembled neighbours as they stand (closed form, per subunit);
     *  - and then the one that minimizes the lattice energy over those
     *    angles alone, all subunits together, at the logged positions and
     *    normals. The run it came from relaxes the frames far faster than
     *    the positions move (rotational mobility x stiffness x dt >> 1), so
     *    its frames sat at that minimum to within the lag of one step.
     * The foot points are the logged ones where the seed gives them and the
     * face still has those corners, otherwise the closest surface point. In
     * the rigid mode the lattice is translated by the mean displacement of
     * the seed's subunits from where setup() put them.
     *
     * Counters are taken from the seed; the preconditioner starts unbuilt
     * and the random stream fresh. The bond forces are not refreshed here:
     * the caller evaluates the mesh first.
     */
    void load_seed(const slimed::DynamicsSeed &seed);
    /// What load_seed() found, for the log and the tests.
    struct SeedFit
    {
        int subunits = 0;
        double energyAfterGuess = 0.0; ///< Lattice energy with the bond-direction angles, pN.nm.
        double energyAfterFit = 0.0;   ///< ... after the minimization.
        int iterations = 0;            ///< Line searches of the minimization.
        double maxTorque = 0.0;        ///< Largest remaining torque about a normal, pN.nm.
        double maxTurn = 0.0;          ///< Largest angle the minimization turned a subunit by, rad.
        int loggedFootPoints = 0;      ///< Subunits bound where the seed said.
        int closestFootPoints = 0;     ///< Subunits bound to the closest point instead.
        double rigidMismatch = 0.0;    ///< Rigid mode: largest distance of a seed position from the translated lattice, nm.
    };
    SeedFit seedFit;

private:
    DynamicMesh &mesh;
    std::mt19937_64 rng;
    bool logHeaderWritten = false;
    bool frameHeaderWritten = false;
    bool bondedTopologyFromFiles = false;

    void fit_sphere();
    void build_bonds();
    void build_in_memory_lattice();
    void build_lattice_terms();
    /// One backward Euler step of the active subunits over dt under the
    /// lattice force and the given membrane force (held fixed).
    void relax_implicit(double dt, const std::vector<Matrix> &membraneForce);
    /**
     * @brief Build the preconditioner of the implicit step at the given
     * poses: a sparse Cholesky factor of I + dt S H+ S over the active
     * subunits.
     *
     * H+ is the lattice Hessian assembled bond by bond, each bond's 12 x 12
     * block from central differences of the kernel's generalized force,
     * symmetrized, with its negative eigenvalues set to zero. A strained
     * bond's block is indefinite (a stretched or compressed spring has a
     * negative transverse stiffness); the clipped sum is positive
     * semi-definite, so the matrix is at least the identity and the
     * factorization cannot fail, and as a preconditioner it is as good as
     * the unclipped one (analysis/integrator_study/preconditioner_design_check.py).
     * @return false when the factorization failed all the same (not finite
     * poses); the step then runs unpreconditioned.
     */
    bool build_lattice_factor(double dt, const std::vector<lattice_kernel::Pose> &poseOf);
    /// Work vector of the kernel pass that gives the Mesh the lattice
    /// energy (refresh_bond_forces()).
    std::vector<double> energyScratch;
    BlockCholesky latticeFactor;
    int factorActiveCount = -1;      ///< Active subunits the factor was built for.
    double factorTimeStep = 0.0;     ///< The dt it was built for.
    bool factorStale = true;         ///< Rebuild before the next solve.
    bool factorFresh = false;        ///< No solve has used it yet.
    int factorFreshIterations = 0;   ///< CG iterations of the first solve after the build.
    long long factorExcessIterations = 0; ///< Iterations beyond that, summed since the build.
    /// The poses the factor was built at: what a restart rebuilds it from.
    std::vector<lattice_kernel::Pose> factorPoses;
    void orient_lattice();
    void activate(int monomer, int iteration, const Matrix &point, const Matrix &rotation);

    /// Where monomer @p i is bound on the limit surface, and the surface
    /// point itself (zero when it is not bound).
    ScaffoldSurfaceBinding binding_and_point(int i, double bound[3]) const;
    int choose_candidate(const std::vector<int> &candidates);
    double membrane_bond_energy(const Matrix &point) const;
    int nearest_vertex(const Matrix &point) const;
    Matrix cluster_centroid() const;
};
