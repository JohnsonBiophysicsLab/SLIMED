/**
 * @file Dynamics_seed.hpp
 * @brief Starting the dynamics driver from one trajectory frame of an
 * earlier run (Param::seedStateFile).
 *
 * A run that ended without a checkpoint (io/Dynamics_checkpoint.hpp) still
 * left its frames: the control points, the connectivity, the box and the
 * assembled subunits at every meshpointOutputInterval. A seed file is one
 * such frame in one text file, written from the run's outputs by
 * analysis/nerdss_lattice/make_seed.py, and apply_dynamics_seed() puts it
 * over a run that has just been set up from the same input.
 *
 * This is a new trajectory from the frame's configuration, not the
 * continuation a checkpoint gives. What a frame does not hold:
 *  - each subunit's rotation about its normal (only the normal is logged);
 *    ProteinAssembly::load_seed() fits it, first to the directions of the
 *    subunit's bonds and then by minimizing the lattice energy over those
 *    angles alone;
 *  - the edge numbering and the order of the neighbour lists, which the
 *    edge table and the surface solver are rebuilt without, so the flip
 *    sweep draws other edges than the run would have;
 *  - the coordinates past their printed digits (8 for the control points,
 *    10 for the subunits), the forces, the virials and the state of the
 *    preconditioner, all of which are computed again.
 * What is kept from the set-up, as a checkpoint keeps it: the relaxed area
 * and volume, the box's mobility, the divergence bounds and the reference
 * coordinates, all those of the flat sheet the input describes.
 *
 * The seeded run counts its iterations from the frame's and writes its own
 * outputs from that frame on. See docs/protein_assembly.md, "Starting from
 * a frame".
 */
#pragma once

#include <array>
#include <string>
#include <vector>

class DynamicModel;
class ProteinAssembly;

namespace slimed
{

/// One assembled subunit of a seed, as inputproteins.csv logs it.
struct DynamicsSeedSubunit
{
    int monomer = -1;       ///< Index in the lattice file.
    long long addedAt = 0;  ///< The iteration it was added at.
    double position[3] = {0.0, 0.0, 0.0};
    double normal[3] = {0.0, 0.0, 1.0}; ///< Its outward normal now.
    /// Where on the membrane it is bound (scaffoldingBindingSite = surface):
    /// the face, its corners when the binding was made, and the barycentric
    /// coordinates on them. face < 0: not given, bind to the closest point.
    int face = -1;
    int corner[3] = {-1, -1, -1};
    double bary[3] = {0.0, 0.0, 0.0};
};

struct DynamicsSeed
{
    long long iteration = 0; ///< The frame's iteration: the seeded run's first.
    /// The box's strain against the sheet as built (inputbox.csv scaleX..Z).
    std::array<double, 3> boxScale = {{1.0, 1.0, 1.0}};
    std::vector<std::array<double, 3>> vertices; ///< Every control point.
    std::vector<std::array<int, 3>> faces;       ///< Every face's corners.
    /// The assembled subunits in the order they were added; empty for a run
    /// without proteinAssemblyEnabled.
    std::vector<DynamicsSeedSubunit> subunits;
    /// The assembly's counters at the frame; negative: not given, taken
    /// from the number of subunits.
    long long attempts = -1;
    long long accepted = -1;
    long long rejected = -1;
};

/// Read a seed file. Throws std::runtime_error naming the line that could
/// not be read, or what the file lacks.
DynamicsSeed read_dynamics_seed(const std::string &path);

/// Write a seed file, with 17 significant digits. @return false when the
/// file could not be written.
bool write_dynamics_seed(const std::string &path, const DynamicsSeed &seed);

/**
 * @brief Put a seed over a run that has been set up and has evaluated its
 * starting state.
 *
 * In this order: the connectivity is restored and every table derived from
 * it rebuilt; the box is strained to the seed's scale (the images' offsets
 * and the reference coordinates stretch with it); the control points
 * are set and the periodic images placed from their sources; the subunits
 * are activated in the seed's order with fitted rotations and their logged
 * foot points (ProteinAssembly::load_seed()); energy and forces are
 * evaluated on the result and the bond reactions refreshed. The relaxed
 * area and volume, the box mobility and the reference coordinates are left
 * as the set-up made them.
 *
 * Throws std::runtime_error when the seed does not fit the run (vertex or
 * face count, a connectivity that is not a manifold, subunits for a run
 * without an assembly or the reverse); the connectivity is checked before
 * anything else is changed, but a seed refused later leaves the run in no
 * state to go on from.
 */
void apply_dynamics_seed(const DynamicsSeed &seed, DynamicModel &model, ProteinAssembly *assembly);

} // namespace slimed
