/**
 * @file Binary_stream.hpp
 * @brief Typed binary writes and reads for the dynamics checkpoint
 * (include/io/Dynamics_checkpoint.hpp).
 *
 * A restart has to continue a run bit for bit, so every double goes to disk
 * as its eight bytes rather than through a decimal conversion. The writer
 * fills a buffer in memory and the reader walks one, so a checkpoint is
 * checked as a whole (length and checksum) before any of it is applied, and
 * a short or damaged file is a refusal instead of a half-restored run.
 * The byte order is the machine's: a checkpoint is read back on the kind of
 * machine that wrote it.
 */
#pragma once

#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "linalg/Linear_algebra.hpp"

namespace slimed
{

class BinaryWriter
{
public:
    /// The bytes written so far.
    const std::string &bytes() const { return buffer_; }

    template <class T>
    void pod(const T &value)
    {
        static_assert(std::is_trivially_copyable<T>::value, "BinaryWriter::pod needs a trivially copyable type");
        buffer_.append(reinterpret_cast<const char *>(&value), sizeof(T));
    }

    void i32(int value) { pod<std::int32_t>(static_cast<std::int32_t>(value)); }
    void i64(long long value) { pod<std::int64_t>(static_cast<std::int64_t>(value)); }
    void f64(double value) { pod<double>(value); }
    void flag(bool value) { pod<std::uint8_t>(value ? 1 : 0); }

    void str(const std::string &value)
    {
        i64(static_cast<long long>(value.size()));
        buffer_.append(value);
    }

    /// A section marker: the reader checks it, so a reader and a writer that
    /// disagree about the layout stop at the first section they differ in.
    void tag(const std::string &name) { str("#" + name); }

    /// A vector of trivially copyable elements, as its length and its bytes.
    template <class T>
    void vec(const std::vector<T> &values)
    {
        static_assert(std::is_trivially_copyable<T>::value, "BinaryWriter::vec needs trivially copyable elements");
        i64(static_cast<long long>(values.size()));
        if (!values.empty())
        {
            buffer_.append(reinterpret_cast<const char *>(values.data()), values.size() * sizeof(T));
        }
    }

    /// A Matrix with its shape; one that was never allocated is recorded as such.
    void matrix(const Matrix &value)
    {
        if (value.mat == NULL)
        {
            i32(-1);
            i32(-1);
            return;
        }
        const int rows = static_cast<int>(value.mat->size1);
        const int cols = static_cast<int>(value.mat->size2);
        i32(rows);
        i32(cols);
        for (int r = 0; r < rows; r++)
        {
            for (int c = 0; c < cols; c++)
            {
                f64(gsl_matrix_get(value.mat, r, c));
            }
        }
    }

private:
    std::string buffer_;
};

class BinaryReader
{
public:
    BinaryReader(const char *data, std::size_t size) : data_(data), size_(size) {}

    std::size_t remaining() const { return size_ - at_; }

    template <class T>
    T pod()
    {
        static_assert(std::is_trivially_copyable<T>::value, "BinaryReader::pod needs a trivially copyable type");
        need(sizeof(T));
        T value;
        std::memcpy(&value, data_ + at_, sizeof(T));
        at_ += sizeof(T);
        return value;
    }

    int i32() { return static_cast<int>(pod<std::int32_t>()); }
    long long i64() { return static_cast<long long>(pod<std::int64_t>()); }
    double f64() { return pod<double>(); }
    bool flag() { return pod<std::uint8_t>() != 0; }

    std::string str()
    {
        const long long length = i64();
        if (length < 0)
        {
            throw std::runtime_error("the checkpoint holds a string of negative length");
        }
        need(static_cast<std::size_t>(length));
        std::string value(data_ + at_, static_cast<std::size_t>(length));
        at_ += static_cast<std::size_t>(length);
        return value;
    }

    void tag(const std::string &name)
    {
        const std::string found = str();
        if (found != "#" + name)
        {
            throw std::runtime_error("the checkpoint's section \"" + found + "\" is where \"#" + name +
                                     "\" was expected: it was written by a different version of the code");
        }
    }

    template <class T>
    void vec(std::vector<T> &values)
    {
        static_assert(std::is_trivially_copyable<T>::value, "BinaryReader::vec needs trivially copyable elements");
        const long long count = i64();
        if (count < 0)
        {
            throw std::runtime_error("the checkpoint holds a vector of negative length");
        }
        need(static_cast<std::size_t>(count) * sizeof(T));
        values.resize(static_cast<std::size_t>(count));
        if (count > 0)
        {
            std::memcpy(values.data(), data_ + at_, static_cast<std::size_t>(count) * sizeof(T));
            at_ += static_cast<std::size_t>(count) * sizeof(T);
        }
    }

    /// Read a Matrix into @p value, keeping its storage when the shape agrees.
    void matrix(Matrix &value)
    {
        const int rows = i32();
        const int cols = i32();
        if (rows < 0 || cols < 0)
        {
            value = Matrix();
            return;
        }
        if (value.mat == NULL || static_cast<int>(value.mat->size1) != rows ||
            static_cast<int>(value.mat->size2) != cols)
        {
            value = Matrix(rows, cols, true);
        }
        for (int r = 0; r < rows; r++)
        {
            for (int c = 0; c < cols; c++)
            {
                gsl_matrix_set(value.mat, r, c, f64());
            }
        }
    }

private:
    void need(std::size_t count) const
    {
        if (count > size_ - at_)
        {
            throw std::runtime_error("the checkpoint ends before its contents do");
        }
    }

    const char *data_;
    std::size_t size_;
    std::size_t at_ = 0;
};

} // namespace slimed
