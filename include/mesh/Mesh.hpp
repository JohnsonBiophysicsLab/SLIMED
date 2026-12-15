/**
 * @file Mesh.hpp
 * @author Y Ying
 * @brief This file defines mesh class containing a
 * vector of vertices and a vector of faces that are
 * required to build up a triangular mesh that represents
 * a limit surface. It provides functions to calculate
 * limit surface from control mesh and control mesh from
 * limit surface.
 *
 * The model class combines mesh and parameter to provide
 * a full environment for simulation.
 * @date 2023-02-01
 *
 * @copyright Copyright (c) 2023
 *
 */

#pragma once

#include <math.h>
#include <cmath>
#include <memory>
#include <cstdint>
#include <vector>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <stdexcept>
#include <array>
#include <map>
#include <unordered_map>
#include <omp.h>
#include <algorithm>
// model setup
#include "mesh/Edge.hpp"
#include "mesh/Face.hpp"
#include "mesh/Multi_extraordinary_patch.hpp"
#include "mesh/Patch_kind.hpp"
#include "cuda/Cuda_force_backend.hpp"
#include "cuda/Device_mesh_layout.hpp"
#include "energy_force/Patch_rows_flat.hpp"
#include "mesh/Irregular_patch_rows.hpp"
#include "mesh/Limit_surface_point.hpp"
#include "mesh/Vertex.hpp"
#include "energy_force/Energy.hpp"
#include "energy_force/Force.hpp"
#include "mesh/Gauss_quadrature.hpp"
// matrix math
#include "linalg/Linear_algebra.hpp"
// parameters
#include "Parameters.hpp"


using namespace std;

/**
 * @brief The energy and geometry carried by a set of faces.
 *
 * The pieces of the Hamiltonian that live on faces, summed over a subset of
 * them. Area and volume are geometry rather than energy: the constraints they
 * feed are quadratic in the mesh-wide totals, so a local move contributes
 * through its change in the total, not through a per-face term.
 *
 * @see docs/edge_flip_plan.md section 3.4
 */
struct FaceSubsetEnergy
{
    double bending = 0.0;        ///< Sum of Face::energy.energyCurvature.
    double regularization = 0.0; ///< Sum of Face::energy.energyRegularization.
    double area = 0.0;           ///< Sum of Face::elementArea, ghosts excluded.
    double volume = 0.0;         ///< Sum of Face::elementVolume, ghosts excluded.
    /// Local lipid flow: sum of the faces' own stretching energies
    /// (K / 2 c_f)(S_f - S0_f)^2. Zero in the other modes, where the area
    /// term is a function of the total.
    double stretching = 0.0;

    /// The part of the total energy that is a sum over these faces.
    double local_energy() const { return bending + regularization + stretching; }
};

/**
 * @brief What flipping one edge would do to the total energy.
 *
 * Broken out by term because the two global constraints do not behave like the
 * local ones: they are quadratic in the mesh-wide area and volume, so their
 * contribution depends on how far the membrane already sits from its reference
 * as well as on how much this flip moves it.
 */
struct EdgeFlipDelta
{
    double energy = 0.0;           ///< The total, and the only number Metropolis needs.
    double bending = 0.0;          ///< Change in summed bending energy.
    double regularization = 0.0;   ///< Change in summed regularization energy.
    double areaConstraint = 0.0;   ///< Change in the global area-constraint energy.
    double volumeConstraint = 0.0; ///< Change in the global volume-constraint energy.
    /// Change in the scaffolding bond energy of the points bound to the
    /// flip's patch; zero unless Param::scaffoldingBindingSite = surface.
    double scaffolding = 0.0;
    double area = 0.0;             ///< Change in total membrane area.
    double volume = 0.0;           ///< Change in total enclosed volume.
    /// Under meshWallType = hard: the flip would break a wall. `energy` is
    /// then +infinity, so Metropolis rejects it without a special case.
    bool wallViolated = false;
};

/**
 * @brief Where on the membrane one scaffolding point is bonded, under
 * Param::scaffoldingBindingSite = surface.
 *
 * The point of the Loop limit surface at barycentric coordinates `bary` on
 * the corners of `face` (in the order of Face::adjacentVertices), and that
 * point written out on the control points it depends on:
 * x = sum_k weight[k] * vertices[control[k]].coord. The weights are a
 * function of (face, bary) and of the connectivity around the face, not of
 * any coordinate, so they are computed when the point is (re-)bound and
 * after an edge flip, and reused by every force evaluation in between.
 */
struct ScaffoldSurfaceBinding
{
    int face = -1; ///< -1: not bound (an inactive point).
    double bary[3] = {0.0, 0.0, 0.0};
    /// The vertices bary[] refers to: the face's corners when it was set. A
    /// face can come back from a trial flip as the same triangle listed from
    /// another corner, so the coordinates are keyed by vertex, not position.
    int corner[3] = {-1, -1, -1};
    int nControl = 0;
    int control[slimed::kMaxControlPoints];
    double weight[slimed::kMaxControlPoints];
    /// The two tangents of the surface at the point, on the same control
    /// points: along the face's corner 0 -> 1 and corner 0 -> 2. Their cross
    /// product is the normal the signed bond tests
    /// (Param::scaffoldingBondSignedBy = normal).
    double tangent1[slimed::kMaxControlPoints];
    double tangent2[slimed::kMaxControlPoints];
};

/// What Mesh::scaffolding_prepare_flip() remembers about the points bound to
/// a flip's patch: who they are, where on the surface they were, and their
/// bindings as they stood, to put back after a trial.
struct ScaffoldFlipCarry
{
    std::vector<int> points;
    std::vector<ScaffoldSurfaceBinding> saved;
    std::vector<std::array<double, 3>> position;
    std::vector<int> savedVertex;
};

/**
 * @brief What moving one vertex (and its periodic copies) would do to the
 * total energy. The vertex-move counterpart of EdgeFlipDelta.
 */
struct VertexMoveDelta
{
    double energy = 0.0;           ///< The total, and the only number Metropolis needs.
    double bending = 0.0;          ///< Change in summed bending energy.
    double regularization = 0.0;   ///< Change in the soft walls' energy; zero under hard walls.
    double areaConstraint = 0.0;   ///< Change in the global area-constraint energy.
    double volumeConstraint = 0.0; ///< Change in the global volume-constraint energy.
    double area = 0.0;             ///< Change in total membrane area.
    double volume = 0.0;           ///< Change in total enclosed volume.
    /// Under meshWallType = hard: the move would break a wall. `energy` is
    /// then +infinity and the other fields are not filled.
    bool wallViolated = false;
};

/// What one Metropolis vertex-move sweep did.
struct VertexMoveSweepStats
{
    long long attempted = 0;    ///< Trial moves proposed.
    long long wallRejected = 0; ///< Of those, refused by a hard wall.
    long long accepted = 0;     ///< Of those, moves Metropolis kept.
    double deltaEnergy = 0.0;   ///< Summed over accepted moves.

    /// Accepted over attempted, wall rejections included in the denominator.
    double acceptance() const
    {
        return (attempted > 0) ? static_cast<double>(accepted) / attempted : 0.0;
    }

    VertexMoveSweepStats &operator+=(const VertexMoveSweepStats &other)
    {
        attempted += other.attempted;
        wallRejected += other.wallRejected;
        accepted += other.accepted;
        deltaEnergy += other.deltaEnergy;
        return *this;
    }
};

/// How many of each hard wall a mesh currently breaks. See Mesh::count_wall_violations().
struct WallViolations
{
    int tether = 0;   ///< Edges outside [edgeTetherMinRatio, edgeTetherMaxRatio] * l0.
    int altitude = 0; ///< Faces with an altitude under the floor.
    int crease = 0;   ///< Interior edges creased past creaseWallAngle.

    int total() const { return tether + altitude + crease; }
};

/**
 * @brief One attempted flip, for the diagnostic log.
 *
 * Every dynamically triangulated surface paper reports an acceptance rate, and
 * it is the first number to look at when a fluid run misbehaves: too low and
 * the membrane is a solid with extra steps, too high and the move is not
 * sampling anything the energy cares about.
 */
struct EdgeFlipRecord
{
    long long iteration = 0;
    int edge = -1;
    int vertex[4] = {-1, -1, -1, -1}; ///< The two endpoints, then the two targets.
    double deltaEnergy = 0.0;
    bool accepted = false;
};

/// What one Metropolis flip sweep did.
struct EdgeFlipSweepStats
{
    int drawn = 0;         ///< Attempts the Poisson draw asked for.
    int attempted = 0;     ///< Of those, edges that passed the admission test.
    int accepted = 0;      ///< Of those, flips Metropolis kept.
    double deltaEnergy = 0.0; ///< Summed over accepted flips.

    /// Accepted over attempted -- the flip rate the DTS literature reports.
    double acceptance() const
    {
        return (attempted > 0) ? static_cast<double>(accepted) / attempted : 0.0;
    }
};

/**
 * @brief Append a flip log to a CSV, writing the header if the file is new.
 *
 * One line per attempt, accepted or not. The acceptance rate is the first
 * number to look at when a fluid run misbehaves, and the energy differences
 * say whether the move is sampling anything the Hamiltonian cares about or
 * just shuffling degenerate configurations.
 */
void write_edge_flip_log_csv(const std::vector<EdgeFlipRecord> &records,
                             const std::string &path);

/**
 * @brief Append one row to the vertex-move log, writing the header if the
 * file is new.
 *
 * One row per trajectory frame rather than per attempt -- a sweep makes as
 * many attempts as the mesh has vertices -- with the counts since the
 * previous row and what the walls look like on the frame's mesh:
 * `iteration,attempted,wallRejected,accepted,acceptance,deltaEnergy,
 * tetherOutside,altitudeOutside,creaseOutside`.
 */
void write_vertex_move_log_csv(const std::string &path, long long iteration,
                               const VertexMoveSweepStats &sinceLastRow,
                               const WallViolations &walls);

/**
 * @brief The irregular-patch quadrature a Param asks for:
 * irregularPatchDepths, irregularPatchTailCorrection and
 * irregularPatchDepthScale, as IrregularPatchRowTable::build() takes them.
 */
IrregularPatchQuadrature irregular_patch_quadrature(const Param &param);

/**
 * @brief A class representing a triangular mesh that defines a
 * limit surface.
 *
 */
class Mesh
{
public:
    struct GagReactionTarget
    {
        std::string interface1;
        std::string interface2;
        double sigma = 0.0;
        std::array<double, 5> assocAngles = {{0.0, 0.0, 0.0, 0.0, 0.0}};
    };

    struct GagBond
    {
        int point1 = -1;
        int point2 = -1;
        std::string interface1;
        std::string interface2;
        double expectedLength = 0.0;
        double thetaAtPoint1 = 0.0;
        double thetaAtPoint2 = 0.0;
        double expectedPhi = 0.0;
        double expectedOmega = 0.0;
    };

    struct GagSubunit
    {
        int pointIndex = -1;
        int moleculeId = -1;
        Matrix rotation = Matrix(3, 3, true);
        std::unordered_map<std::string, Matrix> localInterfaces;
        Matrix localReferenceVector = Matrix(3, 1);
        bool hasReferenceVector = false;
    };

    struct GagInteraction
    {
        int subunit1 = -1;
        int subunit2 = -1;
        std::string interface1;
        std::string interface2;
        double expectedSigma = 0.0;
        std::array<double, 5> assocAngles = {{0.0, 0.0, 0.0, 0.0, 0.0}};
    };

    struct GagAngle
    {
        int point1 = -1;
        int point2 = -1;
        int point3 = -1;
        double expectedAngle = 0.0;
    };

    struct GagTorsion
    {
        int point1 = -1;
        int point2 = -1;
        int point3 = -1;
        int point4 = -1;
        double expectedDihedral = 0.0;
        double expectedPhi = 0.0;
        double expectedOmega = 0.0;
    };

    std::vector<Vertex> vertices; ///< Vector to store all vertices in the mesh
    std::vector<Face> faces;      ///< Vector to store all faces in the mesh
    Param& param;                  ///< Object of the Param class containing all necessary parameters for building the Mesh object
    // Scaffolding points, see Scaffolding_points.cpp
    Matrix centerScaffoldingSphere; ///< Center of the scaffolding cap sphere
    /**
     * @brief Limit-surface rows for irregular patches, built once at startup.
     *
     * Depends only on the valence and the quadrature rule, never on the mesh,
     * so it is immutable after construction and shared across threads.
     */
    IrregularPatchRowTable irregularRows;

    /**
     * @brief Prolongation matrices for faces with several extraordinary corners.
     *
     * Keyed on the valence triple alone, so a fluid membrane with thousands of
     * such faces holds a few dozen entries. Built lazily -- a mesh whose
     * extraordinary vertices are isolated never touches it -- and, like
     * irregularRows, depends only on topology, never on coordinates.
     *
     * @see include/mesh/Multi_extraordinary_patch.hpp
     */
    MultiPatchTable multiPatchTable;

    /**
     * @brief Resolve Face::patchEntry for every multi-extraordinary face.
     *
     * Separate from build_one_ring_for_face() because that one runs inside an
     * OpenMP loop and this one mutates a shared table. Cheap and idempotent:
     * it only looks at faces whose entry is still unresolved.
     *
     * @param onlyFaces When given, restrict the pass to these faces -- what a
     *                  flip needs, since it disturbs about eighteen of them
     *                  rather than all of them.
     */
    void ensure_multi_patch_entries(const std::vector<int> *onlyFaces = nullptr);

    /**
     * @brief The same rows as irregularRows and param.shapeFunctions, repacked
     * flat for the force kernel.
     *
     * Built lazily on the first Compute_Energy_And_Force() so that every way
     * of constructing a Mesh -- including the ones the tests use -- picks it
     * up without each having to remember to build it. Immutable afterwards,
     * for the same reason irregularRows is.
     */
    PatchRowsFlat patchRowsFlat;

    /**
     * @brief Build patchRowsFlat if it has not been built yet.
     *
     * Every entry point that reads the flat rows calls this first. Doing it
     * lazily rather than in the constructors is deliberate: there are several
     * ways to build a Mesh -- Run_flat, the dynamics driver, and each test
     * fixture -- and a setup step any of them can forget is a null-pointer bug
     * waiting for whichever one gets added next.
     *
     * Not thread safe, so call it before entering a parallel region, never
     * from inside one.
     */
    void ensure_patch_rows_flat();

    /**
     * @brief The mesh flattened for the GPU-shaped force backends.
     *
     * Built alongside patchRowsFlat and, like it, only when something asks for
     * it -- a CPU run never pays for it.
     */
    slimed::DeviceMeshLayout deviceLayout;

    /**
     * @brief Build deviceLayout if it is missing or stale.
     *
     * Staleness is checked by face and vertex count rather than assumed away.
     * A global Loop pre-refinement (see Mesh_refine.cpp) replaces both, and a
     * layout built before it would index vertices that no longer exist.
     */
    void ensure_device_layout();

    /// The connectivity version deviceLayout was built for. See topologyVersion.
    long long deviceLayoutTopologyVersion = -1;

    /**
     * @brief Which backend Compute_Energy_And_Force() delegates its per-face
     * work to, chosen once from param.forceBackend.
     *
     * Held by value rather than resolved per call: constructing
     * CudaForceBackend queries the driver and uploads the topology, neither of
     * which belongs in a line search that runs this a couple of hundred times
     * per iteration.
     */
    enum class ForceBackendChoice
    {
        Unresolved,
        Cpu,
        Cuda,
    };
    ForceBackendChoice forceBackendChoice = ForceBackendChoice::Unresolved;
    std::unique_ptr<slimed::CudaForceBackend> cudaBackend;

    /// Read param.forceBackend and set up whichever backend it names. Throws
    /// if it names "gpu" and no device can be used.
    void resolve_force_backend();

    /// The per-face and per-vertex half of the force evaluation, on the CPU.
    /// The device backend stands in for exactly this much.
    void compute_face_energies_and_forces();

    /**
     * @brief The force each face puts on its own control points, from the
     * last pass that evaluated it.
     *
     * One block per face of kMaxControlPoints x 3 doubles for each of the
     * bending, area and volume terms, in the order of Face::oneRingVertices.
     * The CPU pass writes every face's block and then sums the blocks onto
     * the vertices (scatter_face_forces_to_vertices()), so the vertex forces
     * are a function of this store alone. That is what lets
     * Compute_Energy_And_Force_After_Flips() rewrite a few blocks and rebuild
     * the rest from memory. See Param::edgeFlipIncrementalForces.
     *
     * When incremental_flip_forces_active() the area and volume blocks hold
     * the unscaled gradients dS/dx and dV/dx and the global constraint factor
     * is applied in the scatter; otherwise they hold the scaled force exactly
     * as the kernel always produced it.
     */
    std::vector<double> faceForceStore;

    /**
     * @brief The faces whose control nets the accepted flips of the sweep in
     * progress changed: the union of flip_patch_faces() over those flips,
     * taken before each flip, since the set is invariant under the move.
     * Filled by edge_flip_sweep(), consumed and cleared by
     * Compute_Energy_And_Force_After_Flips(), cleared by a whole-mesh pass.
     */
    std::vector<int> flipTouchedFaces;
    /// One flag per face: whether it is already in flipTouchedFaces.
    std::vector<char> flipTouchedMark;

    /**
     * @brief Whether the post-flip pass may be incremental: the parameter is
     * on, flips are on, the CPU backend evaluates the forces, and the area
     * constraint is a global factor (not local lipid flow).
     *
     * Decides the kernel's scaling in every pass, not only the incremental
     * one, so that a whole-mesh pass and an incremental pass in the same run
     * are the same arithmetic.
     */
    bool incremental_flip_forces_active() const;

    /// Add @p faceList to flipTouchedFaces, once each.
    void note_flip_touched_faces(const std::vector<int> &faceList);

    /// Forget the touched faces; a whole-mesh pass has described all of them.
    void clear_flip_touched_faces();

    /**
     * @brief Compute_Energy_And_Force() after a flip sweep, at fixed
     * coordinates: only flipTouchedFaces are re-integrated.
     *
     * Their element areas and volumes, patch energies and control-point
     * forces are recomputed; every other face keeps what the last pass left
     * on it and in faceForceStore. The totals, the vertex forces, the
     * closed-form mesh-quality terms and everything Compute_Energy_And_Force()
     * does after its face loop are then rebuilt exactly as that routine
     * builds them, so the two agree bit for bit when both are run in a mode
     * where incremental_flip_forces_active(). Falls back to the whole-mesh
     * pass when it is not active, or when nothing was touched.
     */
    void Compute_Energy_And_Force_After_Flips();

    /// The loop-invariant inputs of one face's patch evaluation.
    struct FacePatchContext;

    /**
     * @brief Integrate one face's patch: bending energy, mean curvature and
     * normal onto the face, its control-point forces into faceForceStore.
     * The body of the face loop of compute_face_energies_and_forces(), shared
     * with the post-flip pass.
     */
    void evaluate_face_patch(int iFace, const FacePatchContext &context);

    /// One face's elementArea and elementVolume, by the same quadrature the
    /// energy uses. The body of calculate_element_area_volume().
    void integrate_face_area_volume(int iFace);

    /**
     * @brief Sum faceForceStore onto the vertices' bending, area and volume
     * force slots, through per-thread buffers in a fixed face-to-thread map.
     * @param factorConstraintScales Multiply the area and volume sums by the
     *        global constraint factors the kernel left out.
     */
    void scatter_face_forces_to_vertices(bool factorConstraintScales);

    /// Steps 4 to 8 of Compute_Energy_And_Force(): the totals, the constraint
    /// energies, the scaffolding term, the virial and the boundary handling.
    void finalize_energy_and_force();

    /**
     * @brief The fluid-mode mesh-quality terms: the edge tether, the
     * triangle-shape term and the crease wall, each behind its own flag.
     *
     * The tail of step 3 of the force evaluation, split out so that the CPU
     * loop and the device backend run the same thing after their per-face
     * work: these are sums over the edge table with closed-form gradients,
     * and they stay on the host on both paths. When the spring is on the
     * device's regularization stage writes zeros, which energy_force_edge_spring()
     * then overwrites -- the same replacement the CPU loop makes by not
     * calling energy_force_regularization() at all.
     */
    void energy_force_fluid_terms();

    /**
     * @brief Whether the regularization slot counts toward the totals:
     * Energy::energyTotal on every face and on param.energy, and
     * Force::forceTotal on every vertex, which calculate_mean_force() and
     * get_max_force_magnitude() read.
     *
     * True for the energy minimization, which descends that total and so has
     * the term in its Hamiltonian by construction. A Brownian run is
     * different: DynamicModel::next_step() drives the membrane with the
     * bending and area forces and takes the slot in only when
     * Param::edgeSpringEnabled puts the fluid mesh-quality terms there. With
     * the spring off the slot holds the reference-length regularization,
     * which is still evaluated -- it is the record of how far the triangles
     * have strayed from where they started -- but which the run does not
     * sample, so DynamicMesh::finish_dynamic_setup() clears this and the
     * totals describe the Hamiltonian the trajectory was drawn from.
     *
     * Only the sums change. Face::energy.energyRegularization,
     * param.energy.energyRegularization and Force::forceRegularization hold
     * what they always held, on the CPU and the device path alike: both write
     * the slots and leave the summing to Compute_Energy_And_Force().
     */
    bool regularizationInTotals = true;

    Matrix forceTotalOnScaffolding; ///< Total force exerted on the scaffolding lattice
    Matrix scaffoldingMovementVector; ///< Vector representing the movement of scaffolding over the course of simulation
    std::vector<Matrix> forceOnScaffoldingPoints; ///< Per-point force used when propagating the scaffold
    /**
     * @brief One flag per scaffolding point: whether it is part of the run.
     *
     * Empty means every point is, which is what every run before the
     * protein assembly had. The assembly (docs/protein_assembly.md) marks the
     * monomers it has not added yet as 0: they ride along with the lattice
     * but carry no harmonic bond (their correspondence index is -1), no
     * lattice-bond energy and no force. Indexed like param.scaffoldingPoints.
     */
    std::vector<char> scaffoldingPointActive;
    /// Whether scaffolding point i takes part in the energy (see scaffoldingPointActive).
    bool scaffolding_point_active(int pointIndex) const
    {
        return scaffoldingPointActive.empty() ||
               (pointIndex >= 0 && pointIndex < static_cast<int>(scaffoldingPointActive.size()) &&
                scaffoldingPointActive[pointIndex] != 0);
    }
    bool gagScaffoldingTopologyInitialized = false; ///< Whether Gag-specific reference geometry has been initialized
    /**
     * @brief Tell the Mesh the internal lattice energy of the lattice as it
     * stands, so that calculate_gag_scaffolding_internal_energy() returns it
     * without computing anything until the lattice changes.
     *
     * For a caller that has that energy from a cheaper evaluation of the
     * same function: the protein assembly's closed-form kernel
     * (Param::proteinAssemblyLatticeEnergy = kernel). See
     * latticeEnergyMemo.
     */
    void set_gag_scaffolding_internal_energy(double energy) const;
    /// Forget the remembered lattice energy. Whoever rebuilds the lattice's
    /// reference geometry (gagSubunits' local vectors, gagInteractions)
    /// calls this; a change of the positions, rotations, activity or
    /// stiffnesses is noticed without it.
    void invalidate_gag_scaffolding_internal_energy() const;
    std::vector<GagBond> gagBonds; ///< Gag-specific COM bond list
    std::vector<GagAngle> gagAngles; ///< Gag-specific COM angle list
    std::vector<GagTorsion> gagTorsions; ///< Gag-specific COM torsion list
    std::vector<GagSubunit> gagSubunits; ///< Gag rigid subunits whose COMs are the scaffolding points
    std::vector<GagInteraction> gagInteractions; ///< Gag pair interactions defined on rigid subunits
    Matrix gagInitialAlignmentRotation = Matrix(3, 3, true); ///< Initial lattice-to-membrane alignment rotation

    // ---------------------------------------------------------------------
    // Edge table and connectivity versioning -- see docs/edge_flip_plan.md
    // ---------------------------------------------------------------------

    /**
     * @brief Every undirected edge of the control mesh.
     *
     * Built once by build_edge_table() and thereafter mutated in place by
     * flip_edge(). Empty until build_edge_table() is called, which the setup
     * paths do; a mesh that never flips can ignore it entirely.
     */
    std::vector<MeshEdge> edges;

    /// undirected_edge_key(a, b) -> index into edges. Kept in step by flip_edge().
    std::unordered_map<std::uint64_t, int> edgeIndex;

    /**
     * @brief Bumped by every accepted connectivity change.
     *
     * Everything derived from connectivity -- the device layout, the CUDA
     * topology upload, the limit-surface conversion matrices -- records the
     * version it was built for and rebuilds when it differs. Before this, the
     * only staleness check in the tree was on the face and vertex *counts*
     * (Mesh::ensure_device_layout()), and a flip changes neither, so a flipped
     * mesh would have been evaluated against a stale layout with no
     * indication.
     */
    long long topologyVersion = 0;

    /**
     * @brief Vertices that must not take part in a flip, one entry per vertex.
     *
     * Empty means nothing is frozen. DynamicMesh fills it from
     * isSlavedPeriodic, because a periodic duplicate is not an independent
     * coordinate and flipping around one would desynchronise it from the
     * partner that overwrites it every step. Ghost vertices are excluded
     * separately and do not need an entry here.
     */
    std::vector<char> flipFrozenVertex;

    // ---------------------------------------------------------------------
    // Per-vertex boundary condition (BoundaryType::Mixed)
    // -- see docs/mixed_boundary_conditions.md
    // ---------------------------------------------------------------------

    /**
     * @brief Every vertex typed Periodic, in index order.
     *
     * Filled by apply_vertex_boundary_types() once the mirror chains are
     * flattened, so each entry's reflectiveVertexIndex names a source. Empty
     * under the global boundary modes and on a mesh with no images, which is
     * what makes sync_periodic_images() and fold_forces_onto_periodic_sources()
     * no-ops there.
     */
    std::vector<int> periodicImageVertices;

    /// Whether the mesh carries any periodic image.
    bool has_periodic_images() const { return !periodicImageVertices.empty(); }

    // ---------------------------------------------------------------------
    // The virial, for the elastic box (Param::elasticBoxEnabled)
    // -- see docs/elastic_box.md
    // ---------------------------------------------------------------------

    /**
     * @brief Per force term and axis: the sum over every vertex of
     * coord[axis] * F[axis], from the last force evaluation.
     *
     * Taken on the raw accumulated forces, before the boundary handling
     * zeroes the ghosts and folds the images onto their sources, and over
     * every vertex the energy-carrying patches reference. That makes it
     * exactly -dE/d(ln lambda) for an affine rescale of the whole control
     * net along that axis with the images and ghosts moving along: the
     * derivative the box needs. Folding first would lose the sum over images
     * of offset * F_image, which is the force carried across the seam and is
     * most of the answer on a stretched sheet. Filled by
     * Compute_Energy_And_Force() when param.elasticBoxEnabled is true, and
     * left at zero otherwise.
     */
    std::array<double, 3> virialCurvature = {{0.0, 0.0, 0.0}};
    /// The area constraint's part of the same sum.
    std::array<double, 3> virialArea = {{0.0, 0.0, 0.0}};
    /// The mesh-quality term's part: the tether, altitude floor and crease
    /// wall in fluid mode, the reference-length regularization otherwise.
    std::array<double, 3> virialRegularization = {{0.0, 0.0, 0.0}};

    /// Fill the three virials from the vertices' current forces and coordinates.
    void accumulate_virial();

    // ---------------------------------------------------------------------
    // Lipid flow (Param::lipidFlowMode) -- docs/lipid_flow_plan.md
    // ---------------------------------------------------------------------

    /// Which mode the parameters ask for.
    bool lipid_flow_local() const { return param.lipidFlowMode == "local"; }
    bool lipid_flow_global() const { return param.lipidFlowMode == "global"; }
    bool lipid_flow_on() const { return lipid_flow_local() || lipid_flow_global(); }

    /// c: the sheet's relaxed area as built, the fixed normalisation of the
    /// stretching modulus under either mode. Zero until initialized.
    double lipidAreaNormalization = 0.0;

    /// a_f: the relaxed area of every face, nm^2; zero on a face that carries
    /// no patch. Empty unless the local mode is on and initialized.
    std::vector<double> faceArea0;
    /// a_f as initialized. The reservoir's mobility is built on it, so that
    /// the mobility does not depend on the variable it moves.
    std::vector<double> faceArea0Initial;
    /// sigma_f = K (S_f / a_f - 1) from the last force evaluation, pN/nm.
    std::vector<double> faceTension;

    /// One physical edge between two faces that carry lipids.
    struct LipidLink
    {
        int faceA = -1;      ///< lipid-carrying face on one side
        int faceB = -1;      ///< and on the other; across a periodic seam, the face the copy stands for
        int localFaceA = -1; ///< the same two faces as they sit side by side in the mesh, for the geometry
        int localFaceB = -1;
        int v0 = -1;         ///< the shared edge's endpoints, in that local picture
        int v1 = -1;
    };
    std::vector<LipidLink> lipidLinks;
    /// Faces along an open or clamped boundary: where a rim reservoir acts.
    std::vector<char> lipidRimFace;

    /// Whether a face carries a patch, and so an area, an energy and lipids.
    bool face_carries_lipids(int iFace) const;
    /// Give every face a_f = S_f * (area0 / total area): the uniform strain
    /// the global constraint would start from. Needs the element areas.
    void initialize_lipid_flow();
    /// Build lipidLinks and lipidRimFace from the edge table and the images.
    void build_lipid_links();
    /// The area the face's modulus is referred to: abar_f under the linear
    /// form, a_f itself otherwise.
    double lipid_modulus_area(int iFace) const;
    /// sigma_f = K (S_f - a_f) / (modulus area): the tension the force uses.
    double lipid_face_tension(int iFace) const;
    /// pi_f = -de_f/da_f, what the lipids respond to: sigma_f under the
    /// linear form, (K / 2) ((S_f / a_f)^2 - 1) otherwise.
    double lipid_exchange_tension(int iFace) const;
    /// The sum of a_f.
    double total_face_area0() const;

    /// Local mode: the stretching energy of one face from the areas as they stand.
    double lipid_face_stretching_energy(int iFace) const;

    /**
     * @brief Local mode, right after flip_edge(iEdge): carry the two faces'
     * relaxed areas and normalisations onto the two new triangles.
     *
     * No arithmetic on the field -- each old triangle's (a_f, c_f) is
     * re-attached whole to one of the new triangles, so the sum is conserved
     * bitwise and the flip is an involution on the field: flipping the new
     * edge straight back restores exactly the state before. That is what
     * makes a Metropolis flip with a per-face field sample exp(-E/kT) with
     * the plain min(1, e^{-dE/kT}) acceptance. Pooling and re-splitting by
     * area, which is what a dynamics code does (Batty et al. 2012), is not
     * invertible and would equalise the strain of every flipped pair at the
     * flip rate, independent of the energy.
     *
     * Which old triangle goes to which new one has to be decided by a rule
     * that reads the same from both sides of the flip. flip_edge() pairs the
     * records by corner index, which is such a rule, but it knows nothing of
     * the geometry; the field uses a better one on top and swaps the two
     * records' values when the two rules disagree: "the larger old triangle
     * takes the larger new one" (flat triangle areas, computed in a canonical
     * corner order so both sides see the same bits), which keeps the lipid
     * mass relabelled by the flip as small as the pairing allows. On a tie
     * it falls back to flip_edge()'s own index rule. `before` is the edge
     * record as it was before flip_edge() ran. See docs/lipid_flow_plan.md
     * section 5.
     */
    void lipid_carry_after_flip(int iEdge, const MeshEdge &before);

    /// Flat area of the triangle (a, b, c), independent of the corner order.
    double flat_triangle_area(int a, int b, int c) const;

    /// Local mode with Param::lipidFlipResampling other than "none".
    bool lipid_flip_resampling() const
    {
        return lipid_flow_local() && param.lipidFlipResampling != "none";
    }

    /**
     * @brief The faces whose relaxed areas an accepted flip of iEdge redraws:
     * the edge's two faces ("pair") or its whole flip patch ("patch"). The
     * set is the same before and after the flip.
     */
    std::vector<int> lipid_resample_set(int iEdge) const;

    /**
     * @brief The stretching energy of faceList that the Metropolis ratio
     * sees under flip resampling: every face's own (K / 2 c_f)(S_f - S0_f)^2,
     * except that the faces in `pooled` enter with that sum minimised over
     * the split of their pooled relaxed area, (K / 2 sum c)(sum S - sum S0)^2.
     *
     * That is the energy of the equal-tension split, and it is what the
     * compound move "flip, then redraw the pooled faces' relaxed areas from
     * their conditional Boltzmann distribution" is accepted on: the
     * conditional is Gaussian with a Hessian diag(K / c_f) that does not
     * depend on the geometry, so its normalisation is the same before and
     * after and only the minimum survives in the ratio. `faceAreas` are the
     * per-face areas evaluate_face_subset() returns for faceList.
     */
    double lipid_stretching_energy_with_pooled(const std::vector<int> &faceList,
                                               const std::vector<double> &faceAreas,
                                               const std::vector<int> &pooled) const;

    /**
     * @brief After an accepted flip under resampling: redraw the relaxed
     * areas of `set` at the areas `faceAreas` (as evaluate_face_subset()
     * returns them for `set`), keeping their total.
     *
     *     S0_f = S_f - sigma* c_f / K + eta_f - (c_f / sum c) sum eta ,
     *     sigma* = K (sum S - sum S0) / sum c ,   eta_f ~ N(0, kT c_f / K) ,
     *
     * the conditional Gaussian of independent (K / 2 c_f)(S_f - S0_f)^2 terms
     * given their sum of S0. Without Param::lipidFlowThermal the eta are zero
     * and the set is left at one tension. `key` seeds the counter-based
     * draws; the lane is the face index.
     */
    void lipid_resample_after_flip(const std::vector<int> &set, const std::vector<double> &faceAreas,
                                   std::uint64_t key);

    /// Connectivity the links were built for; rebuilt lazily when it moves.
    long long lipidLinksTopologyVersion = -1;

    /**
     * @brief Give the generated flat sheet its per-vertex types from
     * param.boundaryConditionX and param.boundaryConditionY.
     *
     * A periodic axis gets the band the global Periodic mode lays out --
     * three rings of images and one ring of duplicates on each side -- as
     * Periodic vertices mirroring the vertex one period away, so every real
     * face has a complete one-ring. A fixed axis clamps the outermost
     * param.fixedBoundaryRings rings. A free axis leaves the edge open.
     *
     * @param faceIsCopy Filled with one flag per face: the faces of the image
     *                   band, which duplicate a physical face and carry no
     *                   energy. The same layout the global mode calls ghost.
     * @throw std::runtime_error if an axis type is not one of the three, or a
     *        periodic axis is too short to hold its band and a period.
     */
    void set_boundary_types_flat_mixed(std::vector<char> &faceIsCopy);

    /**
     * @brief Turn the vertices' types into the boundary treatment.
     *
     * Flattens every mirror chain to its source and records each image's
     * offset (resolve_periodic_images()); decides which faces carry energy
     * (mark_periodic_copy_faces()); marks as ghost the images that touch no
     * energy-carrying face; and freezes every image for the flip move.
     * Requires Vertex::adjacentFaces to be populated.
     *
     * @param faceIsCopy One flag per face saying which faces are copies, or
     *                   nullptr to derive them from the mirror map.
     */
    void apply_vertex_boundary_types(const std::vector<char> *faceIsCopy);

    /**
     * @brief Resolve every Periodic vertex to its source and fix its offset.
     *
     * An image of an image is flattened to the source at the end of the
     * chain. The offset is coord - coord(source) as the vertices stand now,
     * so call this on the initial geometry.
     *
     * @throw std::invalid_argument on a mirror index out of range, a vertex
     *        mirroring itself, or a chain that never reaches a source.
     */
    void resolve_periodic_images();

    /**
     * @brief Decide which faces are copies of a physical face (Face::isGhost).
     *
     * Two faces are copies of the same physical face when their corners map
     * to the same three sources. Exactly one of them keeps the energy. With
     * explicit flags that is the caller's choice; otherwise the face with the
     * most source corners is kept, and the lowest index among equals. A face
     * with a corner typed Ghost is scaffolding and never carries energy.
     */
    void mark_periodic_copy_faces(const std::vector<char> *faceIsCopy);

    /**
     * @brief Put every periodic image at its source's position plus its offset.
     *
     * The one place an image's coordinate is ever written after setup: the
     * minimizer calls it after every coordinate update, and the surface
     * solver applies the same rule to its own rows.
     */
    void sync_periodic_images();

    /**
     * @brief Add the force accumulated on every image to its source, and zero
     * the image.
     *
     * The energy is a function of the sources alone, with each image at a
     * fixed offset from its source, so by the chain rule the gradient with
     * respect to a source is its own accumulated force plus that of every
     * image. This is what makes the periodic seam exact: the global Periodic
     * mode discards the image forces instead.
     */
    void fold_forces_onto_periodic_sources();

    /**
     * @brief Under the global BoundaryType::Periodic, the real vertex whose
     * displacement a ghost vertex copies; the vertex itself for a real one.
     *
     * The minimizer moves the three ghost rows and columns on each side by
     * the displacement of the rows and columns one period in
     * (Model::enforce_boundary_conditions_after_coordinate_update()); a
     * corner ghost copies both shifts. This is that map, flattened.
     */
    int legacy_periodic_source(int iVertex) const;

    /**
     * @brief Under the global BoundaryType::Periodic, add every ghost's force
     * to legacy_periodic_source(ghost) before the ghosts are zeroed.
     *
     * The ghosts follow their sources, so the energy is a function of the
     * real vertices alone and its gradient with respect to a source is its
     * own force plus that of every ghost copying it. Zeroing the ghosts
     * instead leaves -F.d short of the slope of the energy (by 0.73x in the
     * area term on the shipped bud, with the regularization term's sign
     * reversed), and a line search along F then stops on points where the
     * energy still goes down. Only the minimizer moves ghosts this way, so
     * only run_flat sets this, from Param::periodicGhostForceFolding; the
     * dynamics keeps its own handling of the periodic rows. See
     * manage_force_for_boundary_ghost_vertex().
     */
    bool foldLegacyPeriodicGhostForces = false;

    /**
     * @brief Whether a vertex is a coordinate the model integrates or minimizes.
     *
     * False for ghosts, clamped vertices and periodic images; true for
     * everything else, a free vertex on an open edge included.
     */
    bool is_independent_vertex(int iVertex) const;

    /// One line: how many vertices of each type, how many faces carry energy.
    void report_vertex_boundary_summary() const;

    /**
     * @brief Build `edges` and `edgeIndex` from the current face list.
     *
     * O(F). Safe to call again; it rebuilds from scratch. Requires
     * Face::adjacentVertices to be populated and consistently wound, which is
     * what sort_vertices_on_faces() guarantees.
     */
    void build_edge_table();

    /// Index into `edges` of the edge joining @p a and @p b, or -1.
    int edge_between(int a, int b) const;

    /**
     * @brief Recompute MeshEdge::flippable for one edge from the current
     * connectivity and the frozen-vertex list.
     */
    void refresh_edge_flippability(int iEdge);

    /**
     * @brief Whether flipping @p iEdge right now would leave a mesh the
     * evaluator can still describe.
     *
     * The dynamic half of the admission test: valences after the flip within
     * the row-table range, and the two opposite corners not already joined
     * (which would make the flip create a duplicate edge and pinch the
     * surface). Checked per attempt rather than cached, because an accepted
     * flip elsewhere in the same sweep can change the answer.
     *
     * @param iEdge Edge to test.
     * @param why   Optional; filled with the reason when the answer is false.
     */
    bool edge_flip_is_admissible(int iEdge, std::string *why = nullptr) const;

    /**
     * @brief The faces whose energy a flip of @p iEdge would change.
     *
     * The energy of a face is a functional of its control net -- the union of
     * its three corners' one-rings -- so a flip changes the energy of every
     * face incident to any of the four vertices it touches, roughly eighteen
     * on a near-regular mesh, not just the two it retriangulates. This is the
     * same "flip patch" TriMem locks for a parallel flip.
     *
     * Returned sorted and deduplicated.
     */
    std::vector<int> flip_patch_faces(int iEdge) const;

    /**
     * @brief Flip @p iEdge: retriangulate its two incident faces across the
     * other diagonal of the quadrilateral they form.
     *
     * Replaces the edge (a, b) with (c0, c1), where c0 and c1 are the two
     * opposite corners, and rewrites every adjacency the change touches: the
     * two faces' corners, the four vertices' adjacentVertices and
     * adjacentFaces, the five affected edge records, Face::adjacentFaces on
     * the faces around the quadrilateral, and the one-rings of every face in
     * the flip patch. Bumps topologyVersion.
     *
     * Winding is preserved without any geometric test: both new triangles are
     * wound along the same boundary cycle of the quadrilateral that the two
     * old ones were.
     *
     * Flipping the same edge index twice restores the mesh exactly -- every
     * triangle, every adjacency, every edge record, and which face *index*
     * names which triangle. The last of those is not automatic. The obvious
     * rule, "face[0] takes the new triangle on the side of its own first
     * endpoint", composes to an exchange: two flips leave the two records
     * holding each other's triangle (OpenMesh's flip does this), and then a
     * rejected Metropolis trial silently permutes everything keyed by face
     * index. The rule used instead pairs the record whose old corner has the
     * smaller index with the new triangle whose corner has the smaller
     * index; corners and endpoints trade roles under the flip, so the rule
     * is its own inverse. Per-face state therefore survives a trial, and an
     * accepted flip carries it onto a triangle chosen by index -- which is
     * why edge_flip_is_admissible() still refuses an edge whose two faces
     * disagree about their spontaneous curvature, and why the lipid field
     * decides its own pairing in lipid_carry_after_flip().
     *
     * @param iEdge Edge to flip. Must be interior; call
     *              edge_flip_is_admissible() first.
     * @throw std::invalid_argument if the edge is out of range or on a boundary.
     */
    void flip_edge(int iEdge);

    /**
     * @brief The regularization energy of one face, without its force.
     *
     * energy_force_regularization() computes this for every face while
     * assembling the force. A Metropolis trial needs the energy of eighteen
     * faces and none of the force, twice per attempt, so it needs the term on
     * its own. LocalPatchEnergyTest pins the two against each other face by
     * face, which is what keeps the duplication honest.
     */
    double face_regularization_energy(int iFace) const;

    /**
     * @brief The tether energy of a single edge at a given length.
     *
     * One definition of the term's shape, so the whole-mesh force pass and the
     * flip trial cannot disagree about it. See Param::edgeTetherShape.
     */
    double edge_tether_energy(double length) const;

    /**
     * @brief Whether an edge is part of the membrane rather than of the copies
     * around it.
     *
     * The periodic sheet is surrounded by ghost rings and a ring of
     * duplicates whose *positions* are copied from the far side every step
     * but whose *connectivity* is the lattice they were built with -- a flip
     * is refused wherever it would touch one. Once the interior has mixed,
     * an edge joining two such vertices connects positions that stopped being
     * neighbours long ago: measured on the 100 nm sheet, those edges reached
     * 17 nm and carried 93-98% of the reported tether energy while the
     * interior's stayed flat. Worse than the bookkeeping, the tether force on
     * a duplicate is spread into the interior by the M^-T map before the
     * duplicate is overwritten, and that injection is what folded a face at
     * the seam and diverged the run.
     *
     * An edge with at least one free endpoint is the membrane's; one with
     * both endpoints ghost or duplicate is a copy, and a stale one. On a mesh
     * without ghosts or duplicates -- a closed surface, or a plain Mesh --
     * every edge qualifies.
     */
    bool edge_carries_tether(const MeshEdge &edge) const;

    /**
     * @brief The triangle-shape term of one face, without its force.
     *
     * The three altitude walls of Param::triangleShapeEnabled, for one face:
     * the same expression energy_force_triangle_shape() differentiates, so
     * the flip trial and the force pass cannot disagree about it. Zero for a
     * ghost face and for any face all of whose altitudes clear the floor.
     */
    double face_shape_energy(int iFace) const;

    /**
     * @brief A face's share of the crease-wall energy of its three edges.
     *
     * Half of each interior edge's energy, as for the tether, so that the sum
     * over faces is the sum over edges and the flip trial differences the
     * same term the force pass computes. See Param::creaseWallEnabled.
     */
    double face_crease_energy(int iFace) const;

    /**
     * @brief A face's share of the tether energy of its three edges.
     *
     * The mesh-quality term is a sum over edges, but every energy in this tree
     * is accumulated per face, so an edge's energy is split between the two
     * faces it separates -- the same convention energy_force_edge_spring()
     * uses, so summing this over every face gives the same total.
     *
     * This is what a flip trial must difference when the tether is in force.
     * Using face_regularization_energy() there instead -- which measures each
     * face against its own edges in coordRef -- gives the trial a different
     * Hamiltonian from the one the dynamics integrates, and the Metropolis
     * chain then samples neither. Measured before this existed: every accepted
     * flip reported about -750 pN.nm while the mesh's total energy rose.
     */
    double face_tether_energy(int iFace) const;

    /**
     * @brief Energy and geometry of a set of faces, with no side effects.
     *
     * Evaluates exactly what the whole-mesh passes evaluate, over a subset:
     * the same rows, the same quadrature, the same ghost-face rule. Nothing on
     * the mesh is written, so it can be called on a speculative configuration
     * and again on the real one.
     *
     * Not const only because the flat row tables are built lazily; it writes
     * nothing else.
     */
    FaceSubsetEnergy evaluate_face_subset(const std::vector<int> &faceList,
                                          std::vector<double> *faceAreas = nullptr);

    /**
     * @brief What flipping @p iEdge would do to the total energy.
     *
     * Flips the edge, measures the neighbourhood again, and flips back, so the
     * mesh is left as it was found -- up to the exchange of the two incident
     * face labels that flip_edge() documents, which nothing observable depends
     * on.
     *
     * The energy of a face is a functional of its control net, so only the
     * faces incident to the four vertices the flip touches can change: about
     * eighteen of them, and the rest cancel exactly. The two global
     * constraints are quadratic in the mesh-wide totals and so cannot be
     * summed per face, but their change is still exact from the local change
     * in area and volume:
     *
     *     dE_A = (uSurf / 2 area0) * dA * (dA + 2 (A - area0))
     *
     * and likewise for the volume. The scaffolding term is untouched because a
     * flip moves no vertex.
     *
     * @param delta Filled with the change, broken out by term.
     * @param why   Optional; filled when the flip is inadmissible.
     * @return Whether the flip is admissible. The mesh is untouched if not.
     */
    bool evaluate_edge_flip(int iEdge, EdgeFlipDelta &delta, std::string *why = nullptr);

    /**
     * @brief One Metropolis sweep of edge flips.
     *
     * The move that makes the membrane a fluid. The number of attempts is
     * drawn from a Poisson distribution with mean
     *
     *     lambda = edgeFlipAttemptRate * timeStep * edgeFlipInterval * N_flippable
     *
     * so the physical attempt rate per edge is what the parameter says and does
     * not move when the time step does. Drawing the count rather than fixing it
     * is what makes that true: a fixed count per step would double the rate
     * when the step halved.
     *
     * Each attempt takes a uniformly chosen edge and accepts with
     * `min(1, exp(-dE / kT))`. A uniform choice makes the proposal symmetric --
     * the reverse flip is proposed from the new state with the same
     * probability, since a flip is an involution and the edge count is
     * conserved -- so there is no proposal ratio to correct for.
     *
     * Flips are evaluated one at a time rather than in a batch. Accepting
     * several at once multiplies their acceptance probabilities, which is not
     * the same chain; TriMem makes the same point and keeps the acceptance
     * step serial for it.
     *
     * Coordinates are not touched. The running totals param.area and param.vol
     * are updated after each accepted flip, because the next attempt's
     * constraint difference is measured against them. The caller is
     * responsible for recomputing forces afterwards if any flip was accepted --
     * the stored per-face energies and forces describe the old connectivity.
     *
     * @param iteration Mixed into the RNG key, so a sweep is reproducible from
     *                  the seed and the step number alone.
     * @param log       Optional; appended with one record per attempt.
     */
    EdgeFlipSweepStats edge_flip_sweep(long long iteration,
                                       std::vector<EdgeFlipRecord> *log = nullptr);

    // ---------------------------------------------------------------------
    // Monte Carlo vertex moves and hard walls
    // -- see docs/monte_carlo_vertex_moves.md
    // ---------------------------------------------------------------------

    /// Whether the mesh-quality walls are constraints rather than energies.
    bool walls_are_hard() const { return param.meshWallType == "hard"; }

    /**
     * @brief Whether every wall that touches the given faces is respected.
     *
     * The three walls of the fluid mesh-quality term, read as constraints at
     * the positions the soft terms put them: each edge of each face inside
     * the tether range, each altitude of each face above the floor, and the
     * crease across each of its edges within the angle. An edge or a face
     * the soft terms would not charge -- a stale copy in the ghost band, a
     * ghost face -- is not constrained either, so the two modes agree about
     * what the membrane is.
     *
     * @param faceList Faces to check; a face's three edges are checked with it.
     * @param tally    Optional; counts what is broken (an edge shared by two
     *                 listed faces is counted once per face).
     */
    bool faces_satisfy_walls(const std::vector<int> &faceList,
                             WallViolations *tally = nullptr) const;

    /// What the whole mesh breaks right now, each edge and face counted once.
    WallViolations count_wall_violations() const;

    /**
     * @brief The independent vertices a Monte Carlo move may pick, and for
     * each the copies that move with it.
     *
     * Built from the boundary treatment: under the per-vertex boundary the
     * followers of a source are its periodic images; under the global
     * Periodic mode every vertex of the generated sheet outside the periodic
     * tile follows the tile vertex one or more periods away; a clamped or
     * ghost vertex is neither a candidate nor a follower. Rebuilt on demand
     * when the vertex count changes; connectivity does not enter it.
     *
     * @throw std::runtime_error under the global Free mode, whose rim is an
     *        extrapolation rather than a set of coordinates -- use
     *        boundaryType = Mixed there.
     */
    void build_vertex_move_table();

    /// Independent vertices, in index order. Empty until build_vertex_move_table().
    std::vector<int> vertexMoveCandidates;
    /// Per vertex: the vertices that copy its displacement. Empty for most.
    std::vector<std::vector<int>> vertexMoveFollowers;

    /**
     * @brief The faces whose energy a move of @p iVertex would change.
     *
     * A face's energy is a functional of its control net -- its corners and
     * their neighbours -- so it changes when the moved vertex, or one of its
     * followers, is a corner of the face or a neighbour of one: every face
     * incident to the closed one-ring of a moved vertex, about twenty-four
     * on a regular mesh. Sorted and deduplicated.
     */
    std::vector<int> vertex_move_patch_faces(int iVertex) const;

    /**
     * @brief What displacing @p iVertex by @p displacement would do to the
     * total energy. The mesh is left exactly as it was found.
     *
     * The vertex and its followers are moved, the patch is measured again
     * and everything is put back. Under hard walls the walls around the
     * moved vertices are checked first, and a violation returns at once with
     * `wallViolated` set and an infinite energy, before any patch integral
     * is evaluated.
     *
     * The energy differenced is the one the run samples: bending and the two
     * global constraints always, the soft walls when the fluid mesh-quality
     * term is on and soft. The reference-length regularization of solid mode
     * is not part of it, because the Brownian step does not integrate it.
     */
    VertexMoveDelta evaluate_vertex_move(int iVertex, const double displacement[3]);

    /// Displace @p iVertex and its followers. No energy bookkeeping.
    void displace_vertex_with_followers(int iVertex, const double displacement[3]);

    /**
     * @brief One Metropolis sweep of single-vertex moves.
     *
     * `vertexMoveAttemptsPerVertex * N` attempts (stochastically rounded),
     * each on an independent vertex chosen uniformly at random, displaced by
     * a vector uniform in the cube of half-width `vertexMoveStepRatio *
     * lFace` and accepted with `min(1, exp(-dE / kT))`. Choosing the vertex
     * at random and the displacement from a distribution symmetric about
     * zero makes every attempt reversible on its own, so there is no
     * proposal ratio.
     *
     * param.area and param.vol are kept current across accepted moves; the
     * stored per-face energies and vertex forces are not, so the caller
     * recomputes them afterwards if anything was accepted.
     *
     * @param iteration Mixed into the RNG key, so a sweep is reproducible
     *                  from the seed and the step number alone.
     */
    VertexMoveSweepStats vertex_move_sweep(long long iteration);

    /**
     * @brief Replace the face corner lists and rebuild everything derived.
     *
     * A restart checkpoint of a fluid run carries the connectivity the run had
     * reached, which is not the connectivity `setup_flat()` builds. Reloading
     * the coordinates onto the setup triangulation would give a mesh whose
     * every energy is wrong with nothing to indicate it, so the checkpoint
     * carries the faces and this puts them back.
     *
     * Only the corner lists move. Ghost flags, insertion patches and
     * spontaneous curvatures are per-face or per-vertex attributes of a grid
     * position rather than of an adjacency, and a flip never touched them.
     *
     * The mesh is left untouched if the restore would not produce a
     * two-manifold, so a corrupt checkpoint fails rather than half-loads.
     *
     * @param faceCorners One triple per face, in face-index order.
     * @param why Optional; filled with the reason on refusal.
     * @return false if the corners were rejected, in which case nothing moved.
     */
    bool restore_face_connectivity(const std::vector<std::array<int, 3>> &faceCorners,
                                   std::string *why = nullptr);

    /**
     * @brief Check that the mesh is still a consistently wound two-manifold.
     *
     * Every edge in at most two faces, every interior vertex fan closed, every
     * shared edge traversed in opposite directions by its two faces, and the
     * edge table in step with the face list. A test helper and a debugging
     * aid, not something the hot path calls.
     *
     * @param why Optional; filled with the first violation found.
     */
    bool validate_manifold_topology(std::string *why = nullptr) const;

    /**
     * @brief Classify one face's subdivision patch without side effects.
     *
     * The predicate the flip sweep needs: setup uses it and throws on the
     * kinds it cannot evaluate, while a Metropolis trial uses it to reject a
     * move instead.
     */
    PatchClass classify_face(int iFace) const;

    /**
     * @brief Build Face::oneRingVertices for one face from the live adjacency.
     *
     * The per-face body of set_one_ring_vertices_sorted(), extracted so that a
     * flip can rebuild just the faces it disturbed. Clears the one-ring first,
     * so a face that stops being evaluable does not keep a stale patch.
     *
     * @param iFace Face to rebuild.
     * @param why   Optional; filled with the reason when the answer is false.
     * @return Whether the face now carries an evaluable patch.
     */
    bool build_one_ring_for_face(int iFace, std::string *why = nullptr);

    /**
     * @brief Build the control net of a face with several extraordinary corners.
     *
     * Lists the face's one-ring in the internal numbering
     * GenericFacePatch documents -- three corners, three edge-opposite
     * vertices, then each corner's private fan -- which is the column order
     * the prolongation matrices are written in.
     *
     * Rejects rather than throws when the real mesh identifies two control
     * points the generic patch keeps apart, which happens on a closed surface
     * too small for the face's own one-ring to be embedded.
     */
    bool build_multi_extraordinary_one_ring(int iFace, std::string *why = nullptr);

    // New members... for halfedge mesh
    //std::vector<Halfedge> halfedges; ///< Vector to store all halfedges in the mesh


    /**
     * @brief Construct a new Mesh object with parameters. Initialize
     * vertices and faces with other functions like setVerticesFlat.
     *
     * @param param
     */
    Mesh(Param &srcParam);

    /**
     * 
     * @deprecated This function is deprecated, initialize with Mesh(Param &srcParam)
     * and setup with setup_from_vertices_faces instead.
     * @brief Construct a new mesh object with given vertices, faces,
     * and parameters.
     */
    Mesh(const std::vector<Vertex> &srcVertices, const std::vector<Face> &srcFaces, Param &srcParam)
    __attribute__((deprecated("Initialize with Mesh(Param &srcParam) and setup with setup_from_vertices_faces instead.")));


    /**
     * @brief Initialize halfedges based on the mesh's vertices and faces.
     */
    //void initializeHalfedges();

    /**
     * @brief Helper function to create a new halfedge.
     * 
     * @param vertexIndex Index of the vertex associated with the halfedge.
     * @param faceIndex Index of the face associated with the halfedge.
     * @return Halfedge* Pointer to the created halfedge.
     */
    //Halfedge* createHalfedge(int vertexIndex, int faceIndex);

    // setup

    /**
     * @brief Initialize flat membrane with properities specified in
     * the param} member variable. Equivalent to call:
     * (1) this->set_axes_division_flat
     * (2) this->set_vertices_faces_flat
     * (3) this->set_adjacent_faces_of_vertices_sorted
     * (4) this->determine_ghost_vertices_faces
     *
     */
    void setup_flat();

    /**
     * @brief Initialize membrane with arbitrary vertices and faces imported
     * from files. Sets up the membrane from data and then call:
     * (1) this->set_adjacent_faces_of_vertices_sorted
     * (2) this->determine_ghost_vertices_faces
     * 
     * @param verticesData 2D double vector containing the coordinates of vertices
     * @param facesData 2D int vector containing the indices of vertices on each face
     */
    void setup_from_vertices_faces(const std::vector<std::vector<double>>& verticesData, 
                                   const std::vector<std::vector<int>>& facesData);

    /**
     * @brief The same, with the boundary condition of each vertex.
     *
     * Under BoundaryType::Mixed the types drive the whole boundary treatment
     * (apply_vertex_boundary_types()). Under a global mode the types must all
     * be Free -- the global modes decide the boundary from grid position and
     * would silently ignore anything else, so anything else is refused.
     *
     * @param vertexTypes    One per vertex, or empty for all Free.
     * @param mirrorVertices One per vertex: the source a Periodic vertex
     *                       mirrors, -1 for the rest. Empty means no mirrors.
     * @param faceIsCopy     One per face, or empty to derive which faces are
     *                       copies from the mirror map.
     */
    void setup_from_vertices_faces(const std::vector<std::vector<double>>& verticesData,
                                   const std::vector<std::vector<int>>& facesData,
                                   const std::vector<VertexType>& vertexTypes,
                                   const std::vector<int>& mirrorVertices,
                                   const std::vector<char>& faceIsCopy);

    /**
     * @brief Divide x,y axis to nx*dx (number of faces times length of
     * each face) and ny*dy based on X, Y side length of the mesh and
     * side length of faces in parameter. Note:
     *
     * (1) y-axis is in a zig-zag shape and in perpendicular direction,
     * h(y) = sqrt(3)/2 * h(x) assuming equilateral triangles
     * (2) number of vertices along axes = number of faces (edges) + 1
     *
     */
    void set_axes_division_flat();

    /**
     * @brief Set vertices and faces according to mesh
     * and face side lengths in param for flat mesh. This also
     * sets adjacent vertices of faces.
     */
    void set_vertices_faces_flat();

    /**
     * @brief Set adjacentFaces properties based on the current
     * vertices and mesh. Sort the adjacent vertices so that the adjacent
     * vertices property of vertices follow the counterclockwise order
     * and therefore the the adjacent faces with index number difference
     * of one are adjacent to each other. This sorting streamlines the
     * shapefunction calculation.
     *
     */
    /**
     * @brief Fill Vertex::adjacentFaces from the face list, in face order.
     *
     * The general form, valid for any triangulation. The sorted variant below
     * reorders these into a fan using the generated grid's face numbering,
     * which is only meaningful while the mesh still is that grid.
     */
    void set_adjacent_faces_of_vertices_unsorted();

    void set_adjacent_faces_of_vertices_sorted();

    /**
     * @brief Return true if two faces share edge.
     * 
     * @note Will also return true if face1 and face2 are the same face.
     * 
     * @note This function overloads faces_share_edge(const Face& face1, const Face& face2, )
     * 
     * @param face1 
     * @param face2 
     * @return true 
     * @return false 
     */
    bool faces_share_edge(const Face& face1, const Face& face2);

    /**
     * @brief Return true if two faces share edge. Store the vector of common elements
     * in input commonElements
     * 
     * @note Will also return true if face1 and face2 are the same face.
     * 
     * @note Used in set_adjacent_faces_of_faces()
     * @note see faces_share_edge(const Face& face1, const Face& face2, )
     * 
     * @param face1 
     * @param face2 
     * @param commonElements 
     * @return true 
     * @return false 
     */
    bool faces_share_edge(const Face& face1, const Face& face2, std::vector<int>& commonElements);

    /**
     * @brief Set adjacentFaces properties of faces based on the current
     * geometry of mesh.
     * 
     * This function iterates over the faces of the mesh and populates the
     * adjacentFaces property of each face by finding neighboring faces that
     * share an edge.
     */
    void set_adjacent_faces_of_faces();

    /**
     * @brief Set adjacentVertices of vertices based on current
     * mesh.
     * @todo Sorting to be implemented.
     *
     */
    void set_adjacent_vertices_of_vertices_sorted();

    /**
     * @brief Find the vertex that is adjacent to node1 and node2
     * but not node3. Particularly, when the three nodes are vertices of
     * a triangle, then the function returns the the index of node4 that
     * forms a parallegram with 1->3->2->4.
     *
     * @param node1
     * @param node2
     * @param node3
     * @return int vertex index
     */
    /**
     * @brief The corner across the edge (@p node1, @p node2) from @p node3.
     *
     * Reads the edge table, so it needs build_edge_table() to have run. An
     * edge of a two-manifold has exactly two incident faces and so exactly two
     * candidates; inferring them from the two vertices' shared neighbours
     * instead is only correct on a near-regular mesh, which is not what a
     * fluid membrane is.
     *
     * @return The corner, or -1 if there is no such edge or nothing across it.
     */
    int find_opposite_node_index(const int &node1, const int &node2, const int &node3) const;

    /**
     * @brief find out the one-ring vertices aound face_i. It should be 12 for the flat surface because we set it up only with regular patch.
     *The boundary faces do not have complete one-ring, neither it will be called in the code, so no need to store their one-ring-vertex
     *
     */
    void set_one_ring_vertices_sorted();

    /**
     * @brief Print the mesh's vertex-valence histogram and the number of faces
     * carrying more than one extraordinary corner.
     *
     * The uniform-patch reduction in
     * docs/irregular_patch_valence_4_to_8_plan.md assumes each irregular face
     * has exactly one extraordinary corner, so the second number is the one
     * that decides whether pre-refinement (WP7) is needed on real inputs.
     */
    void report_valence_histogram() const;

    /**
     * @brief Apply one global Loop refinement pass to the control mesh.
     *
     * For meshes that cannot be generated with isolated extraordinary
     * vertices. One pass splits every triangle into four; every new vertex
     * sits on an old edge and has valence 6, and every old vertex keeps its
     * valence but becomes adjacent only to new vertices. So no face can carry
     * two extraordinary corners afterwards, whatever the input was -- the
     * guarantee is structural, not statistical.
     *
     * Deliberately global. Loop's rules are uniform, so refining part of a
     * control mesh changes the limit surface elsewhere; local refinement
     * around adjacent extraordinary vertices is a different and wrong thing.
     *
     * Must run before the adjacency members are populated -- it reads topology
     * from the face list, and it invalidates everything derived from the old
     * one.
     *
     * @note Off by default. It roughly quadruples the vertices, and the
     * control mesh is the dynamical degrees of freedom, so refining
     * rebaselines the run. WP7 of
     * docs/irregular_patch_valence_4_to_8_plan.md.
     */
    void refine_loop_once();

    /**
     * @brief True when the vertex has a closed one-ring fan.
     *
     * adjacentVertices is built as the union of the other two corners of every
     * adjacent face, so a closed fan gives `adjacentFaces.size() ==
     * adjacentVertices.size()` while an open one -- a boundary vertex -- gives
     * exactly one more vertex than faces.
     */
    bool is_interior_vertex(int iVertex) const;

    /**
     * @deprecated Currently the isBoundary property is not used
     * in any part of the model. This is a placeholder in case any future
     * functions need the property.
     * @brief Iterate through vertices and faces and set the isBoundary}
     * property of boundary vertices and faces to true}.
     *
     */
    void determine_boundary_vertices_faces();

    /**
     * @brief Iterate through vertices and faces and set the isGhost
     * property of ghost vertices and face to true. The number of layers
     * of ghost vertices in a flat membrane is dependent upon the boundary conditions:
     * free boundary condition has 1 layer of ghost vertices and faces while
     * periodic bounary condition has 3 layers of ghost vertices.
     *
     */
    void determine_ghost_vertices_faces();

    /**
     * @brief Reject a volume constraint on a surface that does not enclose a volume.
     *
     * Signed volume by the divergence theorem is only defined for a closed,
     * consistently oriented two-manifold. On an open sheet the accumulator in
     * Mesh::enumerate_gauss_quadrature_point_area_volume() still returns a
     * number, but that number is not a volume and is not even independent of
     * where the coordinate origin sits -- so a constraint built on it drives
     * the trajectory toward a meaningless target.
     *
     * Called at the end of setup_flat() and setup_from_vertices_faces(). Does
     * nothing when `param.uVol == 0.0`: without a constraint the volume is
     * only ever reported, never fed back into the dynamics, and the flat and
     * periodic workloads must keep running.
     *
     * The surface is rejected when it is periodic or free, carries ghost
     * faces, has boundary edges (an edge with a single incident face),
     * has non-manifold edges (more than two), or is inconsistently oriented
     * (two faces traversing one edge the same way).
     *
     * @throw std::runtime_error naming `uVol` and every reason the surface
     * failed, when `param.uVol != 0.0` and the surface is not closed.
     *
     * @note See docs/volume_functional_split.md, step 3.
     */
    void validate_volume_constraint_topology() const;

    /**
     * @brief Sort vertices on faces so that the unit normal vector indicates
     * the orientation of the local patch of the membrane.
     * 
     * For example, if a face has vertices A->B->C, then the unit normal vector
     * is calculated as AB x BC. This follows a "half-edge" data structure:
     * if face ABC and face BCD shares edge BC, and ABC has vertices A->B->C, then
     * on BCD, the edge sequence of BC needs to be reverse and therefore BCD has
     * vertices C->B->D.
     * 
     */
    void sort_vertices_on_faces();

    /**
     * @brief Sets the isInsertionPatch flag for each face in the insertion patch.
     * This also sets with spontaneous curvature after setting the flag with
     * set_spontaneous_curvature_for_face function.
     *
     * @param insertionPatch A vector of vectors containing the indices of faces in the insertion patch
     */
    void set_insertion_patch(const vector<vector<int>> &insertionPatch);

    /**
     * @brief Sets the spontaneous curvature for each face in the mesh.
     *
     * This method sets the "spontaneous curvature" of each face in the mesh, which is a
     * parameter used to describe the shape and behavior of lipid membranes. The spontaneous
     * curvature can be different for faces inside and outside of an "insertion patch," which
     * are specified by the `insertCurv` and `spontCurv` parameters, respectively.
     *
     * The method takes two double parameters: `insertCurv` and `spontCurv`. The former specifies
     * the spontaneous curvature for faces within the insertion patch, while the latter specifies
     * the spontaneous curvature for faces outside of the insertion patch.
     *
     * The method loops over all faces in the mesh and sets the `spontCurvature` member variable
     * of each face to either `insertCurv` or `spontCurv`, depending on whether the face is part
     * of the insertion patch or not.
     * @param insertCurv The spontaneous curvature for faces in the insertion patch
     * @param spontCurv The spontaneous curvature for faces outside the insertion patch
     */
    void set_spontaneous_curvature_for_face(const double &insertCurv, const double &spontCurv);

    /**
     * @brief Calculates the area and volume of each element in the mesh.
     *
     * This method computes and sets the area and volume of each element in the mesh,
     * where an "element" refers to a face in the mesh. The method uses Gaussian quadrature
     * to calculate the area and volume of each element, with 3 points used for regular patches
     * and multiple iterations of subdivision used for irregular patches.
     *
     * The method first defines some matrices used for subdivision of the irregular patch,
     * including `M`, `M1`, `M2`, `M3`, and `M4`. It then loops over all faces in the mesh
     * in parallel using OpenMP.
     *
     * For each face, the method checks whether it is a ghost face; if so, it skips to the
     * next face. Otherwise, it initializes variables to accumulate the area and volume of the
     * element and determines the number of one-ring vertices (`nOneRingVertex`) for the face.
     *
     * If `nOneRingVertex` is equal to 12, the face corresponds to a regular patch, and the method
     * calls the `get_one_ring_vertex_matrix` function to compute a matrix representing the
     * coordinates of the one-ring vertices. It then uses Gaussian quadrature with 3 points to
     * compute the area and volume of the element.
     *
     * If `nOneRingVertex` is equal to 11, the face corresponds to an irregular patch. In this case,
     * the method again calls `get_one_ring_vertex_matrix` to compute the matrix of one-ring vertex
     * coordinates, but then performs multiple iterations of subdivision using the `M`, `M1`, `M2`,
     * `M3`, and `M4` matrices to estimate the area and volume of the element.
     *
     * Finally, the method sets the `elementArea` and `elementVolume` member variables of the face
     * to the computed area and volume, respectively.
     */
    void calculate_element_area_volume();

    /**
     * @brief This function calculates the total membrane area and volume of non-ghost faces in a given set of faces.
     * @note This function only sums up to element area and volume of all faces. It does
     * not update the element area and volume based on the current state of the mesh.
     * If you need to update and calculate the total area and volume of the mesh, please
     * call calculate_element_area_volume first before calling this function.
     *
     * @param area  a reference to a double variable to store the computed area
     * @param volume a reference to a double variable to store the computed volume
     */
    void sum_membrane_area_and_volume(double &area, double &volume);

    /**
     * @brief TEMPORARY: the volume this mesh would have reported before the
     * dot_row fix, summed over non-ghost faces.
     *
     * Reproduces the x-only integrand paired with the full-divergence 1/6
     * factor, including the old bare literal, so the number matches what
     * earlier runs printed to the last digit. Reporting only -- it never
     * reaches energy, force, or the volume constraint.
     *
     * @deprecated Step 4 of docs/volume_functional_split.md. Delete this,
     * enumerate_legacy_x_only_volume(), report_volume_rebaseline(), and
     * src/mesh/Mesh_legacy_volume.cpp after one release.
     */
    double sum_legacy_x_only_volume();

    /**
     * @brief TEMPORARY: print `param.vol0` on both the corrected and the
     * pre-fix scale, with the ratio between them.
     *
     * Call once at startup, after vol0 has been computed. On a closed surface
     * the ratio is exactly 3 and converts any previously recorded volume; on
     * an open surface it is configuration dependent and converts nothing.
     *
     * @deprecated See sum_legacy_x_only_volume().
     */
    void report_volume_rebaseline();

    /**
     *
     * @brief Computes the energy and force on each vertex and face of the mesh.
     *
     * This function performs the following steps:
     *       Calculates the area and volume of each element triangle and sums up the total area and volume of the membrane.
     *       Iterates through faces and calculates the energy and force on each triangular patch.
     *       Regularizes the force and energy.
     *       Sums up the energy and force on each vertex and face.
     *       Calculates the energy due to area constraint.
     *       Calculates the energy due to volume constraint.
     *       Calculates the energy due to scaffolding.
     *
     * @return void
     */
    void Compute_Energy_And_Force();

    /**
     * @brief The purpose of this function is to calculate the energy and forces
     * for a regular element of a given mesh using the provided information about
     * the element and its one-ring neighborhood.
     *
     * @param coordOneRingVertices a constant reference to a vector of matrices
     * representing the coordinates of the vertices in the mesh's one-ring neighborhood.
     * @param spontCurv a constant double representing the spontaneous curvature.
     * @param meanCurv a non-constant double reference representing the mean curvature of the element.
     * @param normVector a non-constant matrix reference representing the normal vector of the element.
     * @param eBend a non-constant double reference representing the bending energy of the element.
     * @param fBend a non-constant matrix reference representing the bending force of the element.
     * @param fArea a non-constant matrix reference representing the area constraint force of the element.
     * @param fVolume a non-constant matrix reference representing the volume constraint force of the element.
     */
    /**
     * @brief The area and volume quadrature as it was before the flat-array
     * rewrite, kept as the numerical oracle for it.
     *
     * Nothing in the simulation path calls this; slimed::element_area_volume_pod()
     * replaced it. It exists so tests/test_patch_kernel.cpp can assert the
     * fast version still integrates to the same area and volume, which is what
     * the area and volume constraint energies are measured against. Delete it
     * only together with that test.
     */
    void enumerate_gauss_quadrature_point_area_volume_reference(const std::vector<Matrix> &sampleRows,
                                                      const Matrix &dots,
                                                      double &area,
                                                      double &volume);

    /**
     * @brief The patch kernel as it was before the flat-array rewrite, kept as
     * the numerical oracle for it.
     *
     * Identical in meaning to slimed::element_energy_force_patch_pod() but
     * expressed over heap-allocated Matrix objects and GSL calls. Nothing in the simulation
     * path calls this -- it exists so tests/test_patch_kernel.cpp can assert
     * that the fast kernel still produces the old numbers, which is the only
     * thing standing between a performance rewrite and a silent physics
     * change. Delete it only together with that test.
     */
    void element_energy_force_patch_reference(const std::vector<Matrix> &sampleRows,
                                              const std::vector<Matrix> &coordOneRingVertices,
                                              Face &face,
                                              const double spontCurv,
                                              double &meanCurv,
                                              Matrix &normVector,
                                              double &eBend,
                                              Matrix &fBend,
                                              Matrix &fArea,
                                              Matrix &fVolume);

    /**
     * @brief Calculates the regularization energy and force for each face
     *
     * This function calculates the regularization energy and force
     * for each face in the mesh. The regularization energy is
     * calculated based on the deformation of the face's shape and
     * area relative to an equilateral triangle with the same side length.
     * The regularization force is then calculated based on the energy
     * and applied to the vertices of the face. The function also updates
     * the deformation counts for shapes and areas.
     *
     * @return void
     *
     */
    void energy_force_regularization();

    /**
     * @brief The fluid-mode mesh-quality term: a spring on every edge.
     *
     * E = (k / 2) * sum over edges of (l - l0)^2, with its force written into
     * the same slots energy_force_regularization() uses. The two are
     * alternatives: param.edgeSpringEnabled picks between them.
     *
     * Why a replacement rather than an addition. The regularization term
     * measures a face's edges against the same face's edges in coordRef, which
     * is a solid's memory of its own reference configuration. A fluid membrane
     * has no such memory, and an edge a flip has just created has no reference
     * length at all -- coordRef would hand it whatever the two endpoints
     * happened to be, which is not a rest length, it is an accident.
     *
     * Each edge's energy is split between its incident faces so that the sum
     * over faces is still the total.
     */
    void energy_force_edge_spring();

    /**
     * @brief The triangle-shape term: energy into the regularization slot,
     * force added to forceRegularization.
     *
     * Adds rather than sets, so it runs after whichever edge-based term wrote
     * the slot. See Param::triangleShapeEnabled.
     */
    void energy_force_triangle_shape();

    /**
     * @brief The crease wall: energy into the regularization slot, force
     * added to forceRegularization. See Param::creaseWallEnabled.
     */
    void energy_force_crease_wall();

    /**
     * @brief Manages forces depending on different boundary conditions.
     *
     * This method sets the force of nodes that are part of the mesh's boundaries and ghost vertices to zero, based
     * on the type of boundary condition specified in the input parameters.
     *
     * @note See enum BoundaryType in Parameters.hpp
     *
     */
    void manage_force_for_boundary_ghost_vertex();

    /**
     * @brief Get the max force scale of vertices.force.get_total_force_magnitude()
     * 
     * @return double max force magnitude
     */
    double get_max_force_magnitude();

    /**
     * @brief Get the mean force magnitude on all vertices
     * 
     * @return mean force magnitude
     * 
     */
    double calculate_mean_force();

    // defines in update.cpp

    /**
     * @brief This function updates the coordPrev member variable for each vertex
     * in the mesh. It does this by copying the current value of coord to coordPrev
     *
     */
    void update_previous_coord_for_vertex();

    /**
     * @brief Update the reference coordinates for each vertex in the mesh
     *
     * The `coordRef` member variable for each vertex is updated with the
     * current value of `coordPrev`.
     */
    void update_reference_coord_from_previous_coord();

    /**
     * @brief Update the previous force vectors for each vertex in the mesh
     *
     * The `forcePrev` member variable for each vertex is updated with the
     * current value of `force`.
     */
    void update_previous_force_for_vertex();

    /**
     * @brief Update the previous energy values for each face in the mesh
     *
     * The `energyPrev` member variable for each face is updated with the
     * current value of `energy`.
     */
    void update_previous_energy_for_face();

    /**
     * @brief this function sets the force member variable of each vertex, and the energy
     * member variable of each face to their default values. This is useful to clear out
     * any residual forces or energies before computing new ones.
     *
     */
    void clear_force_on_vertices_and_energy_on_faces();

    // implemented in scaffolding_points.cpp

    int findClosestRcap(double membraneCapRadius);

    double interpolateHeight(double r, const std::vector<double>& r_vals, const std::vector<double>& h_vals);

    // --- 3. Load and use in case3 ---
    void loadMembraneShapeProfile(double membraneCapRadius,
                                std::vector<double>& r_vals,
                                std::vector<double>& h_vals);

    /**
     * @brief
     * This method takes in the vector of spline point and calculate the
     * average coordinates. Based on the difference between spline points
     * and mesh vertices, a difference vector is calculated and compared to
     * the target bond length. (Supposed only in Z direction). Afterwards,
     * all the mesh points are moved in the direction of the target difference
     * vector.
     *
     * @param fixDir default to true; fix move vector to (0, 0, 50) if set to
     * true; otherwise move vector is determined based on average scaffolding points
     * @return true if success
     */
    bool move_vertices_based_on_scaffolding(bool fixDir = true);

    /**
     * @brief A function that finds the center of the scaffolding sphere.
     * Currently the function assumes that the spherical cap is oriented
     * in a way that the point with biggest z-coord corresponds to the
     * x,y of the spherical center.
     * 
     * @note this function does NOT find the radius of the sphere. It takes
     * in the gag sphere radius from the parameter structure in mesh (this->param).
     * 
     * @param use_default if set to true, the function with return the defautl
     * center of scaffolding sphere (0, 0, 0)
     * @return instance of Matrix(3, 1) that represents the center of scaffolding
     * sphere.
     */
    Matrix& find_center_of_scaffolding_sphere(bool use_default);


    /**
     * @brief Approximates the radius of the scaffolding cap.
     *
     * This function approximates the radius of the scaffolding cap based on the furthest point from the center of the scaffolding sphere in terms of x and y coordinates.
     * 
     * @param use_default Flag indicating whether to use the default center of scaffolding sphere.
     *                    If set to true, the default center (0,0,0) will be used.
     *                    If set to false, the center will be determined based on the maximum z-coordinate of the scaffolding points.
     * 
     * @return The radius of the scaffolding cap.
     */
    double approximate_scaffolding_cap_radius(bool use_default);

    /**
     * @brief
     * Get a vector of indexes of vertices that are closest to
     * the scaffoldingPoints vector provided. Then set the
     * param.scaffoldingPoints_correspondingVertexIndex}
     * to represent the vertices bonded with each scaffolding point.
     *
     */
    void set_scaffolding_vertices_correspondence();

    /**
     * @brief Sets insertion spontaneous curvature on faces adjacent to
     * scaffold-bonded membrane vertices.
     */
    void set_scaffolding_insertion_curvature();

    /**
     *
     * @brief Calculates the energy and force due to the harmonic bond between scaffold points and membrane vertices.
     * @param doLocalSearch Flag indicating whether or not to perform a local search for each vertex (default=false).
     * @return double The total energy of the system due to the scaffold-membrane interactions.
     *
     * The function iterates over each scaffold point, calculates the distance between the point and its corresponding vertex,
     * and calculates the energy and force due to the harmonic bond between the two. If the energy flag is not set to include
     * harmonic bonding, the function returns 0.
     *
     * @param[in] doLocalSearch Flag to indicate whether a local search should be performed for each vertex (default=false).
     *
     *
     * @note The energy is calculated according to the formula: E = 0.5 * k * (r - l)^2, where k is the spring constant, r is the
     * distance between the scaffold point and vertex, and l is the resting length of the bond.
     * @note The force is calculated according to the formula: F = -k * (r - l) * (unit vector pointing from vertex to scaffold point).
     * @note If the distance between the scaffold point and vertex is negative, the force is multiplied by -1 in order to prevent
     * overlapping between the scaffold and membrane.
     * @note If the verbose flag is set, the function prints out information about each vertex's force due to the scaffold-membrane bond.
     */
    double calculate_scaffolding_energy_force(bool doLocalSearch, bool addToVertexTotal = true);

    /**
     * @brief Re-evaluate the harmonic bond on the current scaffolding points
     * without a full force evaluation.
     *
     * Zeroes every vertex's forceHarmonicBond slot, evaluates the bond
     * (and the lattice energy, when one is on) on the points as they are
     * now, and zeroes the slot again on every vertex the dynamics does not
     * integrate, which is what the boundary handling of the full evaluation
     * does to it. forceTotal is left alone, so the mean force the run logs
     * is still that of the last full evaluation. The protein assembly calls
     * this after it has moved the proteins, so the next Brownian step pulls
     * on the membrane from where they are rather than from where they were.
     * @return the scaffolding energy, as calculate_scaffolding_energy_force().
     */
    double refresh_scaffolding_bond_forces();

    /// @name The scaffolding bond to a point of the limit surface
    /// (Param::scaffoldingBindingSite = surface; Scaffolding_surface_binding.cpp)
    /// @{

    /// One binding per scaffolding point, indexed like param.scaffoldingPoints.
    std::vector<ScaffoldSurfaceBinding> scaffoldingSurfaceBindings;
    /// scaffolding_sheet_orientation(), once found (0: not yet).
    mutable int scaffoldingSheetOrientation = 0;

    /// Whether the scaffolding points are bonded to surface points.
    bool scaffolding_binds_surface() const { return param.scaffoldingBindingSite == "surface"; }

    /// Whether a face carries a limit surface a point can be bound to.
    bool face_carries_limit_surface(int iFace) const;

    /**
     * @brief The limit surface of face @p iFace at barycentric @p bary, as
     * weights on its oneRingVertices, with the derivatives along the face's
     * corner 0 -> 1 and corner 0 -> 2 directions.
     * @return false when the face carries no patch.
     */
    bool limit_surface_weights(int iFace, const double bary[3], slimed::LimitPointWeights &out) const;

    /// Put a binding at barycentric @p bary of face @p iFace, in the order
    /// of the face's corners as they are now (weights not filled).
    void place_surface_binding(ScaffoldSurfaceBinding &binding, int iFace, const double bary[3]) const;

    /// Fill control[] and weight[] of a binding from its face and bary,
    /// re-reading bary in the face's current corner order.
    /// @return false (and face = -1) when the face carries no patch, or is
    /// no longer the triangle the binding was placed on.
    bool fill_surface_binding(ScaffoldSurfaceBinding &binding) const;

    /// The bonded surface point of a binding, from the current coordinates.
    void surface_binding_position(const ScaffoldSurfaceBinding &binding, double position[3]) const;

    /**
     * @brief The point of face @p iFace's patch closest to @p target, by a
     * Gauss-Newton projection confined to the triangle, started at @p bary
     * and returned there.
     * @return the squared distance, or infinity when the face has no patch.
     */
    double closest_point_on_face(int iFace, const double target[3], double bary[3]) const;

    /**
     * @brief Walk from (startFace, bary) to the surface point closest to
     * @p target: project on the face, cross the edge or corner the
     * projection is pinned to whenever the face beyond it is closer, repeat.
     * @return the squared distance; the face and bary in @p binding (not its
     * weights: fill_surface_binding()).
     */
    double walk_to_closest_surface_point(const double target[3], int startFace, const double startBary[3],
                                         ScaffoldSurfaceBinding &binding) const;

    /**
     * @brief The surface point closest to @p target over the whole mesh: the
     * faces around the nearest control point that carries one, the flat
     * triangle among them the target projects closest to, then the walk.
     * Applies Param::scaffoldingBindingResolution and fills the weights.
     * @return false when no face of the mesh carries a limit surface.
     */
    bool closest_surface_binding(const double target[3], ScaffoldSurfaceBinding &binding) const;

    /// Move a binding to the node of the barycentric lattice of
    /// Param::scaffoldingBindingResolution closest to @p target (no-op at 0).
    void snap_binding_to_resolution(const double target[3], ScaffoldSurfaceBinding &binding) const;

    /// set_scaffolding_vertices_correspondence() under surface binding: one
    /// closest_surface_binding() per active point.
    void set_scaffolding_surface_correspondence();

    /**
     * @brief The membrane point scaffolding point @p pointIndex is bonded
     * to: its vertex, or its surface point.
     * @return false when the point is not bonded.
     */
    bool scaffolding_bound_position(int pointIndex, double position[3]) const;

    /// The unit normal of the limit surface at a binding, oriented to the
    /// side of the sheet that faced +z (scaffolding_sheet_orientation()).
    /// The flat triangle's normal where the surface's parametrisation is
    /// singular (exactly on an extraordinary corner).
    void surface_binding_normal(const ScaffoldSurfaceBinding &binding, double normal[3]) const;

    /**
     * @brief +1 when the faces of the mesh are wound counter-clockwise seen
     * from +z, -1 when clockwise; found on the first call and kept, since
     * neither a step nor a flip changes a winding.
     * @throws std::runtime_error when the mesh is not a sheet facing z (the
     * signed area of its faces along z is under half their area).
     */
    int scaffolding_sheet_orientation() const;

    /**
     * @brief Whether the signed rule counts this bond's distance negative:
     * @p diff = membrane point - scaffolding point points to the far side.
     * Always false for the plain bond. By Param::scaffoldingBondSignedBy:
     * diff_z < 0, or diff . normal < 0 at @p binding.
     * @throws std::runtime_error for "normal" without a surface binding.
     */
    bool scaffolding_bond_is_behind(const double diff[3], const ScaffoldSurfaceBinding *binding) const;

    /**
     * @brief Whether the bond to a control point (scaffoldingBindingSite =
     * vertex) is the continuous one: the signed rule
     * (Param::scaffoldingBondSigned) with Param::harmonicBondSideWidth > 0.
     * The plain bond has no side to charge, and a width of 0 selects the
     * legacy signed distance.
     */
    bool scaffolding_vertex_bond_is_continuous() const;

    /**
     * @brief The bond of a scaffolding point to a control point: its energy,
     * and the force on the control point when @p forceOnVertex is given.
     *
     * The one definition of the vertex bond, for the force evaluation
     * (calculate_scaffolding_energy_force()) and for everything that prices
     * a bond without evaluating the mesh (scaffolding_bond_energy(), the
     * protein assembly's trial energy and log). Three rules:
     *  - plain (scaffoldingBondSigned = false): 0.5 k (|r| - l)^2;
     *  - continuous (signed, harmonicBondSideWidth > 0): the same plus a
     *    rounded wall in the depth below the point's plane;
     *  - legacy (signed, harmonicBondSideWidth = 0): the signed distance,
     *    -|r| below the plane, with its force reversed there.
     */
    double scaffolding_vertex_bond(const Matrix &point, const Matrix &vertexCoord,
                                   Matrix *forceOnVertex = nullptr) const;

    /**
     * @brief Whether the bond to a surface point (scaffoldingBindingSite =
     * surface) is the continuous one: the signed rule with
     * Param::harmonicBondSideWidth > 0. The width only switches it: this
     * bond's far-side charge has no length of its own.
     */
    bool scaffolding_surface_bond_is_continuous() const;

    /**
     * @brief The bond of a scaffolding point to a point of the limit
     * surface: its energy, and when asked the force on the membrane point
     * (@p forceOnMembranePoint, to be spread over the binding's control
     * points by its weights) and the further force on each control point
     * through the surface normal (@p forceOnControl, binding->nControl rows).
     *
     * The one definition of the surface bond, for the force evaluation and
     * for everything that prices a bond alone. Three rules:
     *  - plain (scaffoldingBondSigned = false): 0.5 k (|d| - l)^2;
     *  - continuous (signed, harmonicBondSideWidth > 0): the same plus
     *    2 k l u^2 / |d| for a depth u = -d . e > 0 behind the bonded point,
     *    e the lab z axis or the surface normal
     *    (Param::scaffoldingBondSignedBy). Equal to the signed distance's
     *    energy on the near side and straight behind, C1 in between;
     *  - legacy (signed, harmonicBondSideWidth = 0): the signed distance.
     * @p forceOnControl is non-zero only for the continuous rule signed by
     * the normal, on the far side, for a bond oblique to the normal.
     */
    double scaffolding_surface_bond(const Matrix &point, const double membranePoint[3],
                                    const ScaffoldSurfaceBinding *binding,
                                    double forceOnMembranePoint[3] = nullptr,
                                    double (*forceOnControl)[3] = nullptr) const;

    /// The bond energy of one point against a membrane point, by the rule of
    /// Param::scaffoldingBondSigned; @p binding is the surface binding the
    /// membrane point is, when it is one (scaffolding_surface_bond()).
    /// Without one the membrane point is a control point and the energy is
    /// scaffolding_vertex_bond()'s.
    double scaffolding_bond_energy(const Matrix &point, const double membranePoint[3],
                                   const ScaffoldSurfaceBinding *binding = nullptr) const;

    /// The bond energy a scaffolding point at @p point would carry, bound
    /// where the binding rule in force would bind it.
    double scaffolding_bond_energy_at(const Matrix &point) const;

    /**
     * @brief Before a flip of an edge whose patch is @p patch (sorted):
     * the points bound to those faces, their bindings and surface positions.
     * Empty unless surface binding is on.
     */
    ScaffoldFlipCarry scaffolding_prepare_flip(const std::vector<int> &patch) const;

    /**
     * @brief After the flip: carry the bindings onto the new triangulation.
     *
     * A point bound to one of the two retriangulated faces is put at the
     * point of the two new triangles closest to where it was on the surface,
     * which is as near as "the same material point" comes when the surface
     * itself has changed; with the foot point re-found every step
     * (proteinAssemblyRebindInterval = 1) it is then walked to the point
     * closest to its monomer, which is what the bond energy is a function
     * of. A point bound to another face of the patch keeps its face and
     * barycentric coordinates; only its weights are rebuilt, because that
     * face's control net is not the one it was.
     */
    void scaffolding_carry_after_flip(const ScaffoldFlipCarry &carry, int face0, int face1);

    /// Put the bindings of a trial flip back as scaffolding_prepare_flip() found them.
    void scaffolding_restore_after_flip(const ScaffoldFlipCarry &carry);

    /// The summed bond energy of the listed scaffolding points.
    double scaffolding_bond_energy_of_points(const std::vector<int> &points) const;

    /**
     * @brief The surface-bond half of calculate_scaffolding_energy_force():
     * the bond energy of every bound point, w_k F summed into the
     * forceHarmonicBond slot (and forceTotal, on request) of its control
     * points, and the reactions into forceOnScaffoldingPoints.
     */
    double scaffolding_surface_bond_energy_force(bool addToVertexTotal);
    /// @}

    /**
     * @brief Initializes the Gag-specific reference geometry from the selected complex file.
     *
     * @return true if the topology was successfully initialized
     * @return false otherwise
     */
    bool initialize_gag_scaffolding_topology();

    /**
     * @brief Orients the imported scaffold COM cloud so its best-fit plane is parallel to the membrane plane.
     */
    bool orient_scaffolding_plane_to_membrane();

    /**
     * @brief Calculates the internal Gag scaffold energy for the current COM positions.
     *
     * @return double The internal Gag scaffold energy.
     */
    double calculate_gag_scaffolding_internal_energy() const;

    /**
     * @brief The last internal lattice energy and the state it belongs to.
     *
     * A dynamics step asks for the lattice energy of one and the same
     * lattice more than once (the full evaluation, then the bond-force
     * refresh after the lattice has moved, whose state is the next full
     * evaluation's), and each evaluation walks every interaction through
     * string-keyed lookups and Matrix temporaries: 13 force evaluations'
     * worth, a quarter of a step at a few hundred subunits
     * (docs/integrator_options.md). The energy is a function of the
     * subunits' positions, rotations and activity, the stiffnesses and
     * the reference geometry; the key holds all but the last bit for bit
     * (the reference geometry is covered by a counter,
     * invalidate_gag_scaffolding_internal_energy(), and a sum over the
     * interactions' reference values), so a remembered energy is returned
     * only for a state that is the same to the last bit, and is then the
     * number a new evaluation would give.
     */
    struct LatticeEnergyMemo
    {
        bool known = false;
        double energy = 0.0;
        long long topologyVersion = 0;
        long long evaluations = 0; ///< times the energy was computed, not remembered
        std::vector<double> key;
        std::vector<double> scratch;
    };
    mutable LatticeEnergyMemo latticeEnergyMemo;
    /// The state the internal lattice energy depends on, as numbers; false
    /// (and nothing is remembered) for a lattice whose points and
    /// rotations are not 3 x 1 and 3 x 3.
    bool gag_scaffolding_energy_key(std::vector<double> &key) const;

    /**
     * @brief Calculates the internal Gag scaffold energy for an arbitrary set of COM positions.
     *
     * @param scaffoldingPoints The scaffold COM positions to evaluate.
     * @return double The internal Gag scaffold energy.
     */
    double calculate_gag_scaffolding_internal_energy(const std::vector<Matrix> &scaffoldingPoints) const;

    /**
     * @brief Calculates the internal Gag scaffold energy for arbitrary COM positions and rigid-subunit orientations.
     *
     * @param scaffoldingPoints The scaffold COM positions to evaluate.
     * @param subunits The rigid-subunit states to evaluate.
     * @return double The internal Gag scaffold energy.
     */
    double calculate_gag_scaffolding_internal_energy(const std::vector<Matrix> &scaffoldingPoints,
                                                     const std::vector<GagSubunit> &subunits) const;

    /**
     * @brief The energy of one lattice interaction, given the two COMs and
     * the two subunit frames it joins.
     *
     * The body of calculate_gag_scaffolding_internal_energy()'s loop, so
     * that a caller can difference the energy of the interactions touching
     * one subunit without evaluating the whole lattice: the protein
     * assembly's relaxation step does this for its forces and torques.
     * accumulate adds the terms onto total in the loop's own order; the
     * value form returns them.
     */
    void gag_accumulate_interaction_energy(const GagInteraction &interaction,
                                           const Matrix &com1, const Matrix &com2,
                                           const GagSubunit &subunit1, const GagSubunit &subunit2,
                                           double &total) const;
    double gag_interaction_energy(const GagInteraction &interaction,
                                  const Matrix &com1, const Matrix &com2,
                                  const GagSubunit &subunit1, const GagSubunit &subunit2) const;

    /**
     * @brief Computes per-point Gag scaffold forces using finite differences on the internal energy.
     *
     * @return std::vector<Matrix> The negative energy gradient on each scaffold point.
     */
    std::vector<Matrix> calculate_gag_scaffolding_forces_fd() const;

    /**
     * @brief Computes rigid-subunit COM translation forces from the Gag scaffold energy.
     */
    std::vector<Matrix> calculate_gag_subunit_translation_forces_fd();

    /**
     * @brief Computes rigid-subunit rotational torques from the Gag scaffold energy.
     */
    std::vector<Matrix> calculate_gag_subunit_rotation_torques_fd();

    /**
     * @brief Propagate the scaffolding based on energy and force calculated from
     * calculate_scaffolding_energy_force(bool doLocalSearch).
     * 
     * @return true if success 
     * @return false 
     */
    bool propagate_scaffolding();

    /**
     * @brief Pre-relaxes the Gag scaffold using only internal Gag energy before membrane coupling is initialized.
     *
     * @return true if a pre-relaxation stage was executed
     * @return false otherwise
     */
    bool pre_relax_gag_scaffolding();

    // io

    /**
     * @brief Writes a csv file containing the adjacent vertices for each face in the mesh
     *
     * @param outfile_name The name of the output csv file
     */
    void write_faces_csv(const std::string &outfile_name);

    /**
     * @brief Writes a csv file containing the coordinates of each vertex in the mesh
     *
     * @param outfile_name The name of the output csv file
     */
    void write_vertices_csv(const std::string &outfile_name);

    /**
     * @brief Writes a csv file containing the coordinates and types of each vertex in the mesh
     *
     * @param outfile_name The name of the output csv file
     */
    void write_vertices_csv_with_type(const std::string &outfile_name);

    /**
     * @brief Writes the current Gag scaffold state in a selected-complex style .dat layout.
     *
     * @param outfile_name The name of the output .dat file
     */
    void write_gag_scaffolding_state_dat(const std::string &outfile_name) const;

    /**
     * @brief Overrides the operator << in ostream.
     */
    friend std::ostream &operator<<(std::ostream &stream, const Mesh &mesh);

protected:
    /**
     * @brief
     * Private member used in calculating element area volume:
     * Calculates the area and volume at a Gauss quadrature point for a given set of shape functions and dots.
     *
     * @param dots The matrix of dots representing the coordinates of the quadrature point.
     * @param gaussQuadratureCoeff The matrix of Gauss quadrature coefficients.
     * @param area A reference to a double variable storing the accumulated area.
     * @param volume A reference to a double variable storing the accumulated volume.
     */

    /**
     * @brief
     * Private member used in calculating element area volume:
     * Computes a matrix containing the coordinates of the one-ring vertices for the input face.
     *
     */
    Matrix get_one_ring_vertex_matrix(const Face &face);

    /**
     * @brief TEMPORARY: per-patch half of sum_legacy_x_only_volume().
     *
     * @deprecated See sum_legacy_x_only_volume().
     */
    double enumerate_legacy_x_only_volume(const Matrix &matOneRingVertex);

    /**
     * @brief
     * Private member used in calculating correspondence between scaffolding points and vertices
     * Calculate the squared distance between two points denoted by (3,1) Matrix
     * and Vertex respectively.
     * @return the squared distance
     *
     */
    double get_squared_distance_sp_and_v(const Matrix &scaffoldingPoint, const Vertex &vertex);
};
