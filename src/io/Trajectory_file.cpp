#include "io/Trajectory_file.hpp"

#include <cmath>
#include <cstring>
#include <limits>
#include <sstream>
#include <stdexcept>

#ifdef SLIMED_WITH_ZLIB
#include <zlib.h>
#endif

namespace slimed
{

namespace
{

const char kFileMagic[] = "SLMTRAJ\n";
constexpr std::size_t kFileMagicLength = 8;
constexpr std::uint32_t kVersion = 1;
/// Reads back as another number on a machine of the other byte order.
constexpr std::uint32_t kByteOrder = 0x01020304u;
constexpr std::size_t kFileHeaderLength = kFileMagicLength + 8;

constexpr std::uint32_t kChunkMagic = 0x4b434c53u; // "SLCK"
constexpr std::size_t kChunkHeaderLength = 32;

constexpr std::uint8_t kCodecPlain = 0;
constexpr std::uint8_t kCodecShuffleZlib = 1;

/// The CRC-32 of zlib and Python's zlib.crc32. Here rather than zlib's, so
/// that a build without zlib writes the same headers.
std::uint32_t crc32_of(const char *data, std::size_t size)
{
    struct Table
    {
        std::uint32_t entry[256];
        Table()
        {
            for (std::uint32_t n = 0; n < 256; n++)
            {
                std::uint32_t c = n;
                for (int bit = 0; bit < 8; bit++)
                {
                    c = (c & 1u) ? 0xedb88320u ^ (c >> 1) : c >> 1;
                }
                entry[n] = c;
            }
        }
    };
    static const Table table;
    std::uint32_t c = 0xffffffffu;
    for (std::size_t i = 0; i < size; i++)
    {
        c = table.entry[(c ^ static_cast<unsigned char>(data[i])) & 0xffu] ^ (c >> 8);
    }
    return c ^ 0xffffffffu;
}

template <class T>
void put(std::string &out, T value)
{
    out.append(reinterpret_cast<const char *>(&value), sizeof(T));
}

/// Walks a payload, refusing to read past its end.
class Cursor
{
public:
    Cursor(const char *data, std::size_t size) : data_(data), size_(size) {}

    const char *take(std::size_t count)
    {
        if (count > size_ - at_)
        {
            throw std::runtime_error("an array runs past the end of its chunk");
        }
        const char *here = data_ + at_;
        at_ += count;
        return here;
    }

    template <class T>
    T get()
    {
        T value;
        std::memcpy(&value, take(sizeof(T)), sizeof(T));
        return value;
    }

private:
    const char *data_;
    std::size_t size_;
    std::size_t at_ = 0;
};

std::size_t item_size(char type)
{
    switch (type)
    {
    case 'f':
    case 'i':
        return 4;
    case 'd':
        return 8;
    case 'b':
        return 1;
    default:
        throw std::runtime_error(std::string("unknown array type '") + type + "'");
    }
}

#ifdef SLIMED_WITH_ZLIB
/// All first bytes, then all second bytes, ...: the sign and exponent bytes
/// of neighbouring coordinates are alike and compress, the last bytes of the
/// mantissas are noise and no longer get in their way.
std::string shuffle(const std::string &elements, std::size_t itemSize)
{
    const std::size_t n = elements.size() / itemSize;
    std::string out(elements.size(), '\0');
    for (std::size_t b = 0; b < itemSize; b++)
    {
        for (std::size_t i = 0; i < n; i++)
        {
            out[b * n + i] = elements[i * itemSize + b];
        }
    }
    return out;
}

std::string unshuffle(const std::string &bytes, std::size_t itemSize)
{
    const std::size_t n = bytes.size() / itemSize;
    std::string out(bytes.size(), '\0');
    for (std::size_t b = 0; b < itemSize; b++)
    {
        for (std::size_t i = 0; i < n; i++)
        {
            out[i * itemSize + b] = bytes[b * n + i];
        }
    }
    return out;
}
#endif

/// @p elements compressed, or empty when that is not available or not shorter.
std::string compressed(const std::string &elements, std::size_t itemSize)
{
#ifdef SLIMED_WITH_ZLIB
    const std::string shuffled = shuffle(elements, itemSize);
    uLongf length = compressBound(static_cast<uLong>(shuffled.size()));
    std::string out(length, '\0');
    const int status = compress2(reinterpret_cast<Bytef *>(&out[0]), &length,
                                 reinterpret_cast<const Bytef *>(shuffled.data()),
                                 static_cast<uLong>(shuffled.size()), 6);
    if (status == Z_OK && length < elements.size())
    {
        out.resize(length);
        return out;
    }
#else
    (void)elements;
    (void)itemSize;
#endif
    return std::string();
}

std::string decompressed(const char *data, std::size_t size, std::size_t expected, std::size_t itemSize)
{
#ifdef SLIMED_WITH_ZLIB
    std::string out(expected, '\0');
    uLongf length = static_cast<uLongf>(expected);
    if (uncompress(reinterpret_cast<Bytef *>(&out[0]), &length, reinterpret_cast<const Bytef *>(data),
                   static_cast<uLong>(size)) != Z_OK ||
        length != expected)
    {
        throw std::runtime_error("an array does not decompress to its size");
    }
    return unshuffle(out, itemSize);
#else
    (void)data;
    (void)size;
    (void)expected;
    (void)itemSize;
    throw std::runtime_error("the file is compressed and this build has no zlib");
#endif
}

struct ChunkHeader
{
    std::uint32_t kind;
    std::int64_t iteration;
    std::uint64_t length;
    std::uint32_t payloadCrc;
};

std::string encode_header(TrajectoryChunkKind kind, long long iteration, const std::string &payload)
{
    std::string header;
    put<std::uint32_t>(header, kChunkMagic);
    put<std::uint32_t>(header, static_cast<std::uint32_t>(kind));
    put<std::int64_t>(header, iteration);
    put<std::uint64_t>(header, payload.size());
    put<std::uint32_t>(header, crc32_of(payload.data(), payload.size()));
    put<std::uint32_t>(header, crc32_of(header.data(), header.size()));
    return header;
}

bool decode_header(const char *bytes, ChunkHeader &header)
{
    Cursor in(bytes, kChunkHeaderLength);
    const std::uint32_t magic = in.get<std::uint32_t>();
    header.kind = in.get<std::uint32_t>();
    header.iteration = in.get<std::int64_t>();
    header.length = in.get<std::uint64_t>();
    header.payloadCrc = in.get<std::uint32_t>();
    return magic == kChunkMagic &&
           in.get<std::uint32_t>() == crc32_of(bytes, kChunkHeaderLength - sizeof(std::uint32_t));
}

/// The file's length and its first chunk's position, after checking its header.
std::uint64_t open_and_check(std::ifstream &in, const std::string &path)
{
    in.open(path, std::ios::binary);
    if (!in.is_open())
    {
        throw std::runtime_error("[trajectory file] cannot open " + path);
    }
    in.seekg(0, std::ios::end);
    const std::uint64_t size = static_cast<std::uint64_t>(in.tellg());
    in.seekg(0);
    char header[kFileHeaderLength] = {};
    in.read(header, kFileHeaderLength);
    if (!in || std::memcmp(header, kFileMagic, kFileMagicLength) != 0)
    {
        throw std::runtime_error("[trajectory file] " + path + " is not a SLIMED trajectory");
    }
    std::uint32_t version = 0;
    std::uint32_t order = 0;
    std::memcpy(&version, header + kFileMagicLength, 4);
    std::memcpy(&order, header + kFileMagicLength + 4, 4);
    if (order != kByteOrder || version != kVersion)
    {
        throw std::runtime_error("[trajectory file] " + path + " has a version or byte order this build does not read");
    }
    return size;
}

TrajectoryArray decode_array(Cursor &in)
{
    TrajectoryArray array;
    const std::size_t nameLength = in.get<std::uint8_t>();
    array.name.assign(in.take(nameLength), nameLength);
    array.type = static_cast<char>(in.get<std::uint8_t>());
    const std::uint8_t codec = in.get<std::uint8_t>();
    const std::uint8_t dimensions = in.get<std::uint8_t>();
    if (dimensions != 2)
    {
        throw std::runtime_error("array " + array.name + " is not a table");
    }
    array.rows = static_cast<std::size_t>(in.get<std::int64_t>());
    array.columns = static_cast<std::size_t>(in.get<std::int64_t>());
    const std::size_t stored = static_cast<std::size_t>(in.get<std::uint64_t>());
    const char *data = in.take(stored);

    const std::size_t itemSize = item_size(array.type);
    const std::size_t count = array.rows * array.columns;
    if (codec != kCodecPlain && codec != kCodecShuffleZlib)
    {
        throw std::runtime_error("array " + array.name + " has an unknown codec");
    }
    const std::string elements = (codec == kCodecPlain) ? std::string(data, stored)
                                                        : decompressed(data, stored, count * itemSize, itemSize);
    if (elements.size() != count * itemSize)
    {
        throw std::runtime_error("array " + array.name + " does not have its size");
    }
    array.values.resize(count);
    Cursor items(elements.data(), elements.size());
    for (std::size_t c = 0; c < array.columns; c++)
    {
        for (std::size_t r = 0; r < array.rows; r++)
        {
            double value = 0.0;
            switch (array.type)
            {
            case 'f':
                value = items.get<float>();
                break;
            case 'd':
                value = items.get<double>();
                break;
            case 'i':
                value = items.get<std::int32_t>();
                break;
            default:
                value = items.get<std::uint8_t>();
                break;
            }
            array.values[r * array.columns + c] = value;
        }
    }
    return array;
}

/// A float32 that keeps an out-of-range value as an infinity: the frames of
/// a run that blew up are written too.
float to_single(double value)
{
    const double limit = static_cast<double>(std::numeric_limits<float>::max());
    if (std::fabs(value) > limit)
    {
        return value > 0.0 ? std::numeric_limits<float>::infinity() : -std::numeric_limits<float>::infinity();
    }
    return static_cast<float>(value);
}

} // namespace

// ---------------------------------------------------------------------------
// Writing
// ---------------------------------------------------------------------------

void TrajectoryArrays::add(const std::string &name, char type, std::size_t rows, std::size_t columns,
                           std::size_t itemSize, const std::string &elements)
{
    const std::string packed = compressed(elements, itemSize);
    const std::string &stored = packed.empty() ? elements : packed;
    put<std::uint8_t>(body_, static_cast<std::uint8_t>(name.size()));
    body_.append(name);
    put<std::uint8_t>(body_, static_cast<std::uint8_t>(type));
    put<std::uint8_t>(body_, packed.empty() ? kCodecPlain : kCodecShuffleZlib);
    put<std::uint8_t>(body_, 2);
    put<std::int64_t>(body_, static_cast<std::int64_t>(rows));
    put<std::int64_t>(body_, static_cast<std::int64_t>(columns));
    put<std::uint64_t>(body_, stored.size());
    body_.append(stored);
    count_++;
}

void TrajectoryArrays::reals(const std::string &name, std::size_t rows, std::size_t columns,
                             const std::vector<double> &values)
{
    if (values.size() != rows * columns)
    {
        throw std::logic_error("[TrajectoryArrays::reals] " + name + " is not rows x columns");
    }
    std::string elements;
    elements.reserve(values.size() * (single_ ? 4 : 8));
    for (std::size_t c = 0; c < columns; c++)
    {
        for (std::size_t r = 0; r < rows; r++)
        {
            const double value = values[r * columns + c];
            if (single_)
            {
                put<float>(elements, to_single(value));
            }
            else
            {
                put<double>(elements, value);
            }
        }
    }
    add(name, single_ ? 'f' : 'd', rows, columns, single_ ? 4 : 8, elements);
}

void TrajectoryArrays::integers(const std::string &name, std::size_t rows, std::size_t columns,
                                const std::vector<int> &values)
{
    if (values.size() != rows * columns)
    {
        throw std::logic_error("[TrajectoryArrays::integers] " + name + " is not rows x columns");
    }
    std::string elements;
    elements.reserve(values.size() * 4);
    for (std::size_t c = 0; c < columns; c++)
    {
        for (std::size_t r = 0; r < rows; r++)
        {
            put<std::int32_t>(elements, static_cast<std::int32_t>(values[r * columns + c]));
        }
    }
    add(name, 'i', rows, columns, 4, elements);
}

std::string TrajectoryArrays::payload() const
{
    std::string out;
    put<std::uint32_t>(out, count_);
    out.append(body_);
    return out;
}

void TrajectoryWriter::create(const std::string &path, bool singlePrecision,
                              const std::vector<std::pair<std::string, std::string>> &metadata)
{
    path_ = path;
    single_ = singlePrecision;
    out_.close();
    out_.clear();
    out_.open(path, std::ios::binary | std::ios::trunc);
    if (!out_.is_open())
    {
        throw std::runtime_error("[TrajectoryWriter] cannot open " + path + " for writing");
    }
    std::string header(kFileMagic, kFileMagicLength);
    put<std::uint32_t>(header, kVersion);
    put<std::uint32_t>(header, kByteOrder);

    std::string text;
    for (const std::pair<std::string, std::string> &entry : metadata)
    {
        text += entry.first + " = " + entry.second + "\n";
    }
    // One array of bytes, 'b'.
    std::string payload;
    put<std::uint32_t>(payload, 1);
    put<std::uint8_t>(payload, 4);
    payload += "text";
    put<std::uint8_t>(payload, static_cast<std::uint8_t>('b'));
    put<std::uint8_t>(payload, kCodecPlain);
    put<std::uint8_t>(payload, 2);
    put<std::int64_t>(payload, static_cast<std::int64_t>(text.size()));
    put<std::int64_t>(payload, 1);
    put<std::uint64_t>(payload, text.size());
    payload += text;
    append(header + encode_header(TrajectoryChunkKind::Metadata, 0, payload) + payload);
}

void TrajectoryWriter::resume(const std::string &path, bool singlePrecision)
{
    {
        std::ifstream in;
        const std::uint64_t size = open_and_check(in, path);
        std::uint64_t at = kFileHeaderLength;
        while (at < size)
        {
            char bytes[kChunkHeaderLength] = {};
            ChunkHeader header;
            in.seekg(static_cast<std::streamoff>(at));
            in.read(bytes, kChunkHeaderLength);
            if (!in || !decode_header(bytes, header) || header.length > size - at - kChunkHeaderLength)
            {
                throw std::runtime_error("[TrajectoryWriter] " + path + " is damaged at byte " + std::to_string(at) +
                                         "; nothing can be appended to it");
            }
            at += kChunkHeaderLength + header.length;
        }
    }
    path_ = path;
    single_ = singlePrecision;
    out_.close();
    out_.clear();
    out_.open(path, std::ios::binary | std::ios::app);
    if (!out_.is_open())
    {
        throw std::runtime_error("[TrajectoryWriter] cannot open " + path + " for appending");
    }
}

void TrajectoryWriter::write(TrajectoryChunkKind kind, long long iteration, const TrajectoryArrays &arrays)
{
    const std::string payload = arrays.payload();
    append(encode_header(kind, iteration, payload) + payload);
}

void TrajectoryWriter::append(const std::string &bytes)
{
    out_.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    out_.flush();
    if (!out_)
    {
        throw std::runtime_error("[TrajectoryWriter] could not write to " + path_ + ": is the disk full?");
    }
}

// ---------------------------------------------------------------------------
// Reading
// ---------------------------------------------------------------------------

const TrajectoryArray *TrajectoryChunk::find(const std::string &name) const
{
    for (const TrajectoryArray &array : arrays)
    {
        if (array.name == name)
        {
            return &array;
        }
    }
    return nullptr;
}

std::vector<TrajectoryChunk> read_trajectory_file(const std::string &path)
{
    std::ifstream in;
    const std::uint64_t size = open_and_check(in, path);
    std::vector<TrajectoryChunk> chunks;
    std::uint64_t at = kFileHeaderLength;
    while (size - at >= kChunkHeaderLength)
    {
        char bytes[kChunkHeaderLength] = {};
        ChunkHeader header;
        in.seekg(static_cast<std::streamoff>(at));
        in.read(bytes, kChunkHeaderLength);
        const std::string where = "[trajectory file] " + path + ", chunk at byte " + std::to_string(at) + ": ";
        if (!in || !decode_header(bytes, header))
        {
            throw std::runtime_error(where + "damaged header");
        }
        if (header.length > size - at - kChunkHeaderLength)
        {
            break; // the chunk a killed run was writing
        }
        std::string payload(static_cast<std::size_t>(header.length), '\0');
        in.read(&payload[0], static_cast<std::streamsize>(payload.size()));
        if (!in || crc32_of(payload.data(), payload.size()) != header.payloadCrc)
        {
            throw std::runtime_error(where + "damaged contents");
        }
        TrajectoryChunk chunk;
        chunk.kind = static_cast<TrajectoryChunkKind>(header.kind);
        chunk.iteration = header.iteration;
        try
        {
            Cursor cursor(payload.data(), payload.size());
            const std::uint32_t count = cursor.get<std::uint32_t>();
            for (std::uint32_t a = 0; a < count; a++)
            {
                chunk.arrays.push_back(decode_array(cursor));
            }
        }
        catch (const std::runtime_error &error)
        {
            throw std::runtime_error(where + error.what());
        }
        chunks.push_back(std::move(chunk));
        at += kChunkHeaderLength + header.length;
    }
    return chunks;
}

bool trajectory_compression_available()
{
#ifdef SLIMED_WITH_ZLIB
    return true;
#else
    return false;
#endif
}

} // namespace slimed
