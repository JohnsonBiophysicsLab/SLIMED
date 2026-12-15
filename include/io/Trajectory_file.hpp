/**
 * @file Trajectory_file.hpp
 * @brief The binary trajectory of the dynamics driver
 * (Param::trajectoryFormat): one file, `trajectory<name>.sltrj`, in place of
 * meshpoint/surfacepoint/faceenergy/vertexforce<name>.csv,
 * `<name>face_<n>.csv`, `<name>proteins.csv` and EnergyForce.csv.
 *
 * The layout, the keys and the Python reader (analysis/slimed_trajectory.py)
 * are described in docs/binary_trajectory.md. In short, little-endian
 * throughout:
 *
 *     file    "SLMTRAJ\n", u32 version, u32 0x01020304, then chunks
 *     chunk   u32 "SLCK", u32 kind, i64 iteration, u64 payload bytes,
 *             u32 crc32(payload), u32 crc32(the 28 bytes before), payload
 *     payload u32 arrays, then per array: u8 name length, name, u8 type
 *             (f d i), u8 codec, u8 dimensions, i64 per dimension,
 *             u64 stored bytes, the bytes
 *
 * An array is stored component by component (Fortran order), which puts all
 * x beside each other; codec 1 is a byte shuffle followed by zlib, codec 0
 * the plain elements. No chunk refers to another, except that the faces are
 * written only when the connectivity has changed: the triangles of a frame
 * are those of the last frame at or before it that has them.
 *
 * The file only ever grows, by whole chunks that are flushed as they are
 * written. A run that is killed leaves at most one unfinished chunk at the
 * end, which the readers drop, and a restart cuts the file back to the
 * length in its checkpoint like any other output.
 */
#pragma once

#include <cstdint>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

namespace slimed
{

/// What a chunk holds.
enum class TrajectoryChunkKind : std::uint32_t
{
    Metadata = 1, ///< one 'text' array: `key = value` lines
    Frame = 2,    ///< the mesh, and the proteins when there are any
    Energy = 3    ///< the rows of EnergyForce.csv since the last such chunk
};

/// The arrays of one chunk, encoded as they are added.
class TrajectoryArrays
{
public:
    /// @param singlePrecision Store reals as float32 rather than float64.
    explicit TrajectoryArrays(bool singlePrecision) : single_(singlePrecision) {}

    /// A rows x columns table of reals, given row by row.
    void reals(const std::string &name, std::size_t rows, std::size_t columns, const std::vector<double> &values);
    /// A rows x columns table of 32-bit integers, given row by row.
    void integers(const std::string &name, std::size_t rows, std::size_t columns, const std::vector<int> &values);

    std::string payload() const;

private:
    void add(const std::string &name, char type, std::size_t rows, std::size_t columns, std::size_t itemSize,
             const std::string &elements);

    bool single_;
    std::uint32_t count_ = 0;
    std::string body_;
};

class TrajectoryWriter
{
public:
    /**
     * @brief Start a new file at @p path, replacing one that is there.
     * @param metadata What an analysis needs beside the numbers.
     * @throw std::runtime_error if it cannot be written.
     */
    void create(const std::string &path, bool singlePrecision,
                const std::vector<std::pair<std::string, std::string>> &metadata);

    /**
     * @brief Go on with the file of an interrupted run.
     * @throw std::runtime_error if it is missing or is not whole: every chunk
     *        header up to its end is checked, the payloads are not.
     */
    void resume(const std::string &path, bool singlePrecision);

    bool is_open() const { return out_.is_open(); }

    /// An empty chunk in this file's precision.
    TrajectoryArrays arrays() const { return TrajectoryArrays(single_); }

    /**
     * @brief Append a chunk and flush it.
     * @throw std::runtime_error if it did not reach the file (a full disk):
     *        what followed a half-written chunk could not be read back.
     */
    void write(TrajectoryChunkKind kind, long long iteration, const TrajectoryArrays &arrays);

private:
    void append(const std::string &bytes);

    std::string path_;
    std::ofstream out_;
    bool single_ = true;
};

/// One array as read back: values row by row, whatever type they were stored in.
struct TrajectoryArray
{
    std::string name;
    char type = 0;
    std::size_t rows = 0;
    std::size_t columns = 0;
    std::vector<double> values;
};

struct TrajectoryChunk
{
    TrajectoryChunkKind kind = TrajectoryChunkKind::Frame;
    long long iteration = 0;
    std::vector<TrajectoryArray> arrays;

    /// The array of that name, or nullptr.
    const TrajectoryArray *find(const std::string &name) const;
};

/**
 * @brief Read a whole file into memory. An unfinished chunk at the end is
 * left out, as a killed run leaves one.
 * @throw std::runtime_error if the file is not a trajectory, or is damaged
 *        anywhere before its end.
 */
std::vector<TrajectoryChunk> read_trajectory_file(const std::string &path);

/// Whether this build compresses (zlib was found when it was compiled).
bool trajectory_compression_available();

} // namespace slimed
