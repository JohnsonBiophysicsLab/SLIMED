/**
 * @file test_trajectory_file.cpp
 * @brief The binary trajectory file (include/io/Trajectory_file.hpp): what
 * goes in comes out, and a file that is cut short or damaged is told from a
 * whole one. The driver's use of it is tested in test_run_drivers.cpp and
 * test_dynamics_checkpoint.cpp.
 */
#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

#include "io/Trajectory_file.hpp"

namespace
{

using slimed::TrajectoryChunkKind;

/// The name of a temporary file that is removed with the object.
class TempFile
{
public:
    TempFile()
    {
        const char *tmpdir = std::getenv("TMPDIR");
        std::string pattern = std::string(tmpdir != nullptr && tmpdir[0] != '\0' ? tmpdir : "/tmp") +
                              "/slimed_trajectory_XXXXXX";
        const int descriptor = mkstemp(&pattern[0]);
        if (descriptor < 0)
        {
            throw std::runtime_error("mkstemp failed");
        }
        close(descriptor);
        path_ = pattern;
    }
    ~TempFile() { std::remove(path_.c_str()); }
    TempFile(const TempFile &) = delete;
    TempFile &operator=(const TempFile &) = delete;
    const std::string &path() const { return path_; }

private:
    std::string path_;
};

std::string read_bytes(const std::string &path)
{
    std::ifstream in(path, std::ios::binary);
    std::ostringstream buffer;
    buffer << in.rdbuf();
    return buffer.str();
}

void write_bytes(const std::string &path, const std::string &bytes)
{
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

/// Coordinates with nothing regular in their last digits.
std::vector<double> some_reals(std::size_t count, double phase)
{
    std::vector<double> values;
    for (std::size_t i = 0; i < count; i++)
    {
        values.push_back(250.0 * std::sin(0.37 * static_cast<double>(i) + phase));
    }
    return values;
}

/// Two frames, the faces in the first only.
void write_two_frames(const std::string &path, bool singlePrecision)
{
    slimed::TrajectoryWriter writer;
    writer.create(path, singlePrecision, {{"timeStep", "0.12"}, {"faces", "2"}});
    slimed::TrajectoryArrays first = writer.arrays();
    first.reals("mesh", 400, 3, some_reals(1200, 0.0));
    first.integers("faces", 2, 3, {0, 1, 2, 2, 1, 399});
    writer.write(TrajectoryChunkKind::Frame, 0, first);
    slimed::TrajectoryArrays second = writer.arrays();
    second.reals("mesh", 400, 3, some_reals(1200, 0.5));
    writer.write(TrajectoryChunkKind::Frame, 3333, second);
}

} // namespace

TEST(TrajectoryFile, DoublePrecisionReturnsEveryBit)
{
    TempFile file;
    write_two_frames(file.path(), false);
    const std::vector<slimed::TrajectoryChunk> chunks = slimed::read_trajectory_file(file.path());
    ASSERT_EQ(chunks.size(), 3u);
    EXPECT_EQ(chunks[0].kind, TrajectoryChunkKind::Metadata);
    EXPECT_EQ(chunks[1].kind, TrajectoryChunkKind::Frame);
    EXPECT_EQ(chunks[1].iteration, 0);
    EXPECT_EQ(chunks[2].iteration, 3333);

    const slimed::TrajectoryArray *mesh = chunks[2].find("mesh");
    ASSERT_NE(mesh, nullptr);
    EXPECT_EQ(mesh->rows, 400u);
    EXPECT_EQ(mesh->columns, 3u);
    EXPECT_EQ(mesh->values, some_reals(1200, 0.5));
    ASSERT_NE(chunks[1].find("faces"), nullptr);
    EXPECT_EQ(chunks[1].find("faces")->values, (std::vector<double>{0, 1, 2, 2, 1, 399}));
    EXPECT_EQ(chunks[2].find("faces"), nullptr);
}

TEST(TrajectoryFile, SinglePrecisionRoundsToTheNearestFloatAndIsSmaller)
{
    TempFile single;
    TempFile exact;
    write_two_frames(single.path(), true);
    write_two_frames(exact.path(), false);
    const std::vector<double> given = some_reals(1200, 0.0);
    const std::vector<slimed::TrajectoryChunk> chunks = slimed::read_trajectory_file(single.path());
    ASSERT_EQ(chunks.size(), 3u);
    const std::vector<double> &back = chunks[1].find("mesh")->values;
    ASSERT_EQ(back.size(), given.size());
    for (std::size_t i = 0; i < given.size(); i++)
    {
        EXPECT_EQ(back[i], static_cast<double>(static_cast<float>(given[i]))) << i;
    }
    EXPECT_LT(read_bytes(single.path()).size(), read_bytes(exact.path()).size());
}

TEST(TrajectoryFile, TheFramesOfARunThatBlewUpAreKept)
{
    const double inf = std::numeric_limits<double>::infinity();
    TempFile file;
    slimed::TrajectoryWriter writer;
    writer.create(file.path(), true, {});
    slimed::TrajectoryArrays frame = writer.arrays();
    frame.reals("mesh", 1, 4, {1.0e206, -1.0e206, std::nan(""), -inf});
    frame.reals("nothing", 0, 3, {});
    writer.write(TrajectoryChunkKind::Frame, 7, frame);
    const std::vector<slimed::TrajectoryChunk> chunks = slimed::read_trajectory_file(file.path());
    ASSERT_EQ(chunks.size(), 2u);
    const std::vector<double> &values = chunks[1].find("mesh")->values;
    EXPECT_EQ(values[0], inf);
    EXPECT_EQ(values[1], -inf);
    EXPECT_TRUE(std::isnan(values[2]));
    EXPECT_EQ(values[3], -inf);
    ASSERT_NE(chunks[1].find("nothing"), nullptr);
    EXPECT_TRUE(chunks[1].find("nothing")->values.empty());
}

TEST(TrajectoryFile, AnUnfinishedChunkAtTheEndIsDroppedAndCannotBeAppendedTo)
{
    TempFile file;
    write_two_frames(file.path(), true);
    const std::string whole = read_bytes(file.path());
    // In the last chunk's contents, then in its header.
    for (const std::size_t lost : {std::size_t(1), std::size_t(100)})
    {
        write_bytes(file.path(), whole.substr(0, whole.size() - lost));
        EXPECT_EQ(slimed::read_trajectory_file(file.path()).size(), 2u);
        slimed::TrajectoryWriter writer;
        EXPECT_THROW(writer.resume(file.path(), true), std::runtime_error);
        EXPECT_FALSE(writer.is_open());
    }
}

TEST(TrajectoryFile, AResumedFileGoesOnWhereItWas)
{
    TempFile file;
    write_two_frames(file.path(), false);
    slimed::TrajectoryWriter writer;
    writer.resume(file.path(), false);
    slimed::TrajectoryArrays frame = writer.arrays();
    frame.reals("mesh", 1, 3, {1.0, 2.0, 3.0});
    writer.write(TrajectoryChunkKind::Frame, 6666, frame);
    const std::vector<slimed::TrajectoryChunk> chunks = slimed::read_trajectory_file(file.path());
    ASSERT_EQ(chunks.size(), 4u);
    EXPECT_EQ(chunks[3].iteration, 6666);
    EXPECT_EQ(chunks[3].find("mesh")->values, (std::vector<double>{1.0, 2.0, 3.0}));
}

TEST(TrajectoryFile, DamageBeforeTheEndIsRefused)
{
    TempFile file;
    write_two_frames(file.path(), true);
    const std::string whole = read_bytes(file.path());
    // A byte of the file header, of the first chunk's header, and of the
    // middle of the file.
    for (const std::size_t at : {std::size_t(2), std::size_t(20), whole.size() / 2})
    {
        std::string damaged = whole;
        damaged[at] = static_cast<char>(damaged[at] ^ 0x10);
        write_bytes(file.path(), damaged);
        EXPECT_THROW(slimed::read_trajectory_file(file.path()), std::runtime_error) << "byte " << at;
    }
    write_bytes(file.path(), "1.0,2.0,3.0,\n");
    EXPECT_THROW(slimed::read_trajectory_file(file.path()), std::runtime_error);
    slimed::TrajectoryWriter writer;
    EXPECT_THROW(writer.resume(file.path() + ".not_there", true), std::runtime_error);
    EXPECT_THROW(writer.create("/no/such/directory/x.sltrj", true, {}), std::runtime_error);
}

TEST(TrajectoryFile, AnArrayWhoseShapeIsWrongIsRefused)
{
    slimed::TrajectoryArrays arrays(true);
    EXPECT_THROW(arrays.reals("mesh", 2, 3, {1.0}), std::logic_error);
    EXPECT_THROW(arrays.integers("faces", 2, 3, {1}), std::logic_error);
}
