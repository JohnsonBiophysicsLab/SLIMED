/**
 * @file Dynamics_checkpoint.hpp
 * @brief Checkpoint and restart of the dynamics driver (run_dynamics_flat).
 *
 * A checkpoint is taken at the end of an iteration and holds what the next
 * iteration reads, so a run restarted from it continues the trajectory of
 * the run that wrote it bit for bit (at one thread; see
 * docs/protein_assembly.md, "Checkpoint and restart", for what several
 * threads change). The keys are the minimizer's: Param::restartInputFile,
 * Param::checkpointOutputFile and Param::checkpointOutputInterval. The file
 * is not the minimizer's, for two reasons:
 *
 * - **The connectivity has to come back as it was, not as it would be
 *   built.** load_model_restart_checkpoint() restores the face list and
 *   rebuilds the edge table, the adjacency lists and the one-rings from
 *   it. On a mesh that has flipped that gives the same triangulation with
 *   the edges numbered and the neighbours listed in another order. The
 *   flip sweep draws edges by their position in the table and the sparse
 *   surface solver sums neighbours in list order, so the restarted run
 *   would attempt other flips and round differently from the first step
 *   on. This file carries the edge table, every adjacency list and every
 *   one-ring as they stand, and the solver's own tables as well: a refused
 *   flip trial reorders two neighbour lists without the solver being
 *   rebuilt, so even the lists as they stand are not what it sums over
 *   (SurfaceSolver::save_state()).
 * - **The minimizer's file has none of the dynamics' state**: the elastic
 *   box, the per-term forces and energies the next step is driven and
 *   logged with, the virials, the assembly, the foot points on the limit
 *   surface, the lengths of the outputs a restarted run appends to.
 *
 * What is not in the file is whatever the driver derives from the
 * parameter file and the starting mesh before its first step (reference
 * areas, the box's mobility, the lattice's bonds and reference placement,
 * the divergence bounds): a restart runs that start-up again on the same
 * input and then loads the checkpoint over it.
 */
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "Dynamics.hpp"

class ProteinAssembly;

namespace slimed
{

/// What the driver itself carries from one iteration to the next, outside
/// the mesh, the model and the assembly.
struct DynamicsDriverState
{
    /// The iteration the restarted loop begins at: one past the last
    /// completed one.
    long long nextIteration = 0;
    /// The flip totals of the run so far.
    EdgeFlipSweepStats edgeFlipTotals;
    /// The connectivity of the last per-frame face file (io: dynamics_output_face_frame()).
    long long lastFaceFrameTopologyVersion = -1;
    /**
     * @brief Every output the run appends to, with its length in bytes when
     * the checkpoint was taken (-1: the file did not exist yet).
     *
     * A run stopped after its last checkpoint has gone on writing. The
     * restart cuts each file back to this length, so the rows the
     * restarted run writes follow the checkpoint's without a gap or a
     * repeat.
     */
    std::vector<std::pair<std::string, long long>> outputLengths;
};

/**
 * @brief Write the checkpoint to @p path: into `path + ".tmp"`, synced to
 * disk, then renamed over @p path, so that a run killed while writing
 * leaves the previous checkpoint whole.
 *
 * @param assembly The protein assembly, or nullptr when the run has none.
 * @return false (with a message on stderr) when the file could not be written.
 */
bool write_dynamics_checkpoint(const std::string &path, const DynamicModel &model,
                               const ProteinAssembly *assembly, const DynamicsDriverState &driver);

/**
 * @brief Load the checkpoint at @p path over a run that has been set up
 * from the same input.
 *
 * The file is verified as a whole (length, checksum, and the sizes of the
 * mesh and the lattice against this run's) before anything is applied.
 * Leaves the outputs alone: see restore_output_lengths().
 *
 * @throw std::runtime_error if the file is missing, damaged, written by
 *        another version of the code, or does not belong to this mesh and
 *        lattice.
 */
void load_dynamics_checkpoint(const std::string &path, DynamicModel &model, ProteinAssembly *assembly,
                              DynamicsDriverState &driver);

/// The length of a file in bytes, or -1 when it does not exist.
long long output_file_length(const std::string &path);

/// outputLengths for these paths, as the files stand now. Flush them first.
std::vector<std::pair<std::string, long long>> measure_output_lengths(const std::vector<std::string> &paths);

/**
 * @brief Cut every recorded output back to the length it had at the
 * checkpoint; remove one that did not exist then.
 *
 * @throw std::runtime_error, before any file is touched, if a recorded
 *        output is missing or shorter than recorded: the checkpoint then
 *        does not belong to the outputs in this directory, and appending
 *        would leave a trajectory with a hole in it.
 */
void restore_output_lengths(const std::vector<std::pair<std::string, long long>> &outputLengths);

/**
 * @name The stop request
 *
 * SIGTERM (what `timeout -s TERM` and Slurm send) and SIGUSR1 set a flag;
 * the driver reads it at the end of each iteration, writes a checkpoint
 * and returns. Installed only by a run that checkpoints: any other run
 * dies on the signal as it always did.
 * @{
 */
void install_dynamics_stop_handlers();
/// Put back the handlers install_dynamics_stop_handlers() replaced, and clear the flag.
void restore_dynamics_stop_handlers();
bool dynamics_stop_requested();
/// Set the flag as the signal would. For tests.
void request_dynamics_stop();
/** @} */

} // namespace slimed
