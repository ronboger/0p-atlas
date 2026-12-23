#include <algorithm>
#include <array>
#include <atomic>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <mutex>
#include <queue>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <vector>

#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>

namespace fs = std::filesystem;

namespace {

constexpr size_t partitions = 128;
constexpr size_t chunk_edges = 1 << 16;
constexpr size_t sort_chunk = 1 << 19;
constexpr size_t flush_rows = 512;
constexpr size_t merge_fan_in = 32;

struct __attribute__((packed)) IncomingDomainEdge {
    uint32_t source_id;
    uint16_t q_start, q_end, t_start, t_end;
    uint16_t k, kh;
    uint8_t tm_q, tm_t, lr_q, lr_t;
};
static_assert(sizeof(IncomingDomainEdge) == 20, "must be 20 bytes");

struct Candidate {
    double rank;
    uint32_t target;
    IncomingDomainEdge edge;
    bool reciprocal;
};

struct Options {
    fs::path shards, meta, out, scratch, family_map;
    unsigned threads = 6, top_k = 24, max_shards = 32, max_per_family = 4;
};

constexpr char usage[] =
    "Usage: build_incoming_domain_edges --shards DIR --meta PATH --out DIR\n"
    "       [--threads 6] [--top-k 24] [--family-map PATH] [--max-per-family 4]\n"
    "       [--max-shards 32] [--scratch DIR]\n";

unsigned positive_number(const std::string& arg, const std::string& name)
{
    unsigned value = 0;
    const auto parsed = std::from_chars(arg.data(), arg.data() + arg.size(), value);
    if (parsed.ec != std::errc{} || parsed.ptr != arg.data() + arg.size() || !value)
        throw std::runtime_error("expected a positive integer for " + name);
    return value;
}

Options parse_args(int argc, char** argv)
{
    Options opts;
    for (int i = 1; i < argc; i += 2) {
        const std::string name = argv[i];
        if (i + 1 == argc)
            throw std::runtime_error("missing value for " + name);
        const std::string value = argv[i + 1];
        if (name == "--shards") opts.shards = value;
        else if (name == "--meta") opts.meta = value;
        else if (name == "--out") opts.out = value;
        else if (name == "--scratch") opts.scratch = value;
        else if (name == "--family-map") opts.family_map = value;
        else if (name == "--threads") opts.threads = positive_number(value, name);
        else if (name == "--top-k") opts.top_k = positive_number(value, name);
        else if (name == "--max-per-family") opts.max_per_family = positive_number(value, name);
        else if (name == "--max-shards") opts.max_shards = positive_number(value, name);
        else throw std::runtime_error("unknown option " + name);
    }
    if (opts.shards.empty() || opts.meta.empty() || opts.out.empty())
        throw std::runtime_error("--shards, --meta and --out are required");
    if (opts.max_shards > 32)
        throw std::runtime_error("--max-shards must be at most 32");
    if (opts.scratch.empty())
        opts.scratch = opts.out;
    return opts;
}

class TemporaryDirectory {
public:
    explicit TemporaryDirectory(const fs::path& parent)
    {
        fs::create_directories(parent);
        std::string name = (parent / ".incoming_domain.XXXXXX").string();
        if (!mkdtemp(name.data()))
            throw std::runtime_error("cannot create a temporary directory in " + parent.string());
        path = name;
    }

    ~TemporaryDirectory()
    {
        std::error_code ignored;
        fs::remove_all(path, ignored);
    }
    TemporaryDirectory(const TemporaryDirectory&) = delete;
    TemporaryDirectory& operator=(const TemporaryDirectory&) = delete;
    fs::path path;
};

std::ifstream input(const fs::path& path)
{
    std::ifstream stream(path, std::ios::binary);
    if (!stream)
        throw std::runtime_error("cannot read " + path.string());
    return stream;
}

std::ofstream output(const fs::path& path, std::ios::openmode mode = std::ios::trunc)
{
    std::ofstream stream(path, std::ios::binary | mode);
    if (!stream)
        throw std::runtime_error("cannot write " + path.string());
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    return stream;
}

void read_exact(std::istream& stream, void* data, size_t bytes)
{
    if (!stream.read(static_cast<char*>(data), bytes))
        throw std::runtime_error("unexpected end of binary input");
}

uint16_t le16(const uint8_t* bytes)
{
    return bytes[0] | (uint16_t(bytes[1]) << 8);
}

uint32_t le32(const uint8_t* bytes)
{
    return le16(bytes) | (uint32_t(le16(bytes + 2)) << 16);
}

std::vector<uint16_t> read_lengths(const fs::path& path)
{
    auto stream = input(path);
    std::array<uint8_t, 64> header;
    read_exact(stream, header.data(), header.size());
    if (std::memcmp(header.data(), "0PDBv4", 6) != 0)
        throw std::runtime_error("unexpected metadata magic in " + path.string());
    size_t count = le32(header.data() + 8);
    if (fs::file_size(path) < header.size() + uint64_t(count) * 32)
        throw std::runtime_error("truncated metadata in " + path.string());
    std::vector<uint16_t> lengths(count);
    std::vector<uint8_t> block(chunk_edges * 32);
    for (size_t i = 0; i < count;) {
        size_t rows = std::min(chunk_edges, count - i);
        read_exact(stream, block.data(), rows * 32);
        for (size_t j = 0; j < rows; ++j)
            lengths[i + j] = le16(block.data() + 32 * j + 14);
        i += rows;
    }
    return lengths;
}

template <typename T>
T little_endian(T value)
{
    const uint16_t one = 1;
    if (*reinterpret_cast<const unsigned char*>(&one) != 1) {
        auto* bytes = reinterpret_cast<unsigned char*>(&value);
        std::reverse(bytes, bytes + sizeof(T));
    }
    return value;
}

template <typename T>
struct Column {
    fs::path path;
    std::ifstream stream;
    uint64_t size;
    std::vector<T> buffer;

    Column(const fs::path& file, uint64_t count, size_t capacity)
        : path(file), stream(input(file)), size(fs::file_size(file)), buffer(capacity)
    {
        if (size % sizeof(T) || (count != unknown && size / sizeof(T) != count))
            throw std::runtime_error("unexpected size for " + path.string());
        size /= sizeof(T);
    }

    void read(size_t count)
    {
        read_exact(stream, buffer.data(), count * sizeof(T));
        for (size_t i = 0; i < count; ++i)
            buffer[i] = little_endian(buffer[i]);
    }

    T next()
    {
        if (position == available) {
            available = std::min<uint64_t>(size - loaded, buffer.size());
            if (!available)
                throw std::runtime_error("unexpected end of " + path.string());
            read(available);
            loaded += available;
            position = 0;
        }
        return buffer[position++];
    }

    static constexpr uint64_t unknown = std::numeric_limits<uint64_t>::max();

private:
    size_t position = 0, available = 0;
    uint64_t loaded = 0;
};

template <class Work>
void parallel_for(size_t count, unsigned requested, Work work)
{
    std::atomic<size_t> next{0};
    std::atomic<bool> failed{false};
    std::mutex mutex;
    std::exception_ptr error;
    auto worker = [&] {
        try {
            while (!failed.load(std::memory_order_relaxed)) {
                size_t i = next.fetch_add(1, std::memory_order_relaxed);
                if (i >= count)
                    break;
                work(i);
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex);
            if (!error)
                error = std::current_exception();
            failed.store(true, std::memory_order_relaxed);
        }
    };
    std::vector<std::thread> threads;
    try {
        for (size_t i = 1; i < std::min<size_t>(count, requested); ++i)
            threads.emplace_back(worker);
    } catch (...) {
        failed.store(true, std::memory_order_relaxed);
        for (auto& thread : threads)
            thread.join();
        throw;
    }
    worker();
    for (auto& thread : threads)
        thread.join();
    if (error)
        std::rethrow_exception(error);
}

class PartitionFiles {
public:
    PartitionFiles(const fs::path& dir, const char* prefix)
    {
        for (size_t i = 0; i < partitions; ++i)
            paths[i] = dir / (prefix + std::to_string(i));
    }

    void append(size_t i, const std::vector<Candidate>& rows)
    {
        if (rows.empty())
            return;
        std::lock_guard<std::mutex> lock(mutexes[i]);
        auto stream = output(paths[i], std::ios::app);
        stream.write(reinterpret_cast<const char*>(rows.data()), rows.size() * sizeof(Candidate));
        stream.close();
    }

    std::array<fs::path, partitions> paths;

private:
    std::array<std::mutex, partitions> mutexes;
};

class PartitionBuffer {
public:
    explicit PartitionBuffer(PartitionFiles& files) : files(files) {}

    void add(size_t bucket, const Candidate& row)
    {
        auto& rows = buffers[bucket];
        rows.push_back(row);
        if (rows.size() == flush_rows) {
            files.append(bucket, rows);
            rows.clear();
        }
    }

    void finish()
    {
        for (size_t i = 0; i < partitions; ++i)
            files.append(i, buffers[i]);
    }

private:
    PartitionFiles& files;
    std::array<std::vector<Candidate>, partitions> buffers;
};

struct ScanStats {
    uint64_t eligible = 0, strong = 0, rescue = 0, multidomain = 0, peer = 0;
};

uint8_t quantize(float score)
{
    return static_cast<uint8_t>(std::lround(255.0 * std::clamp(score, 0.0f, 1.0f)));
}

bool eligible(const std::vector<uint16_t>& lengths, uint32_t q, uint32_t t,
              IncomingDomainEdge edge, float tm_q, float tm_t, float lr_q, float lr_t,
              ScanStats& stats, Candidate& row)
{
    if (q == t || q >= lengths.size() || t >= lengths.size())
        return false;
    int lq = lengths[q], lt = lengths[t], k = edge.k, kh = edge.kh;
    if (edge.q_start > edge.q_end || edge.q_end >= lq ||
        edge.t_start > edge.t_end || edge.t_end >= lt ||
        k == 0 || kh > k || 2 * kh < k ||
        !std::isfinite(tm_q) || !std::isfinite(tm_t) ||
        !std::isfinite(lr_q) || !std::isfinite(lr_t))
        return false;

    int shorter = std::min(lq, lt), longer = std::max(lq, lt);
    if (k < std::min(60, (4 * shorter + 4) / 5) ||
        kh < std::min(36, (3 * shorter + 4) / 5))
        return false;

    bool cross = 4 * shorter < 3 * longer;
    float tm = cross ? (lq <= lt ? tm_q : tm_t) : std::min(tm_q, tm_t);
    float lr = cross ? (lq <= lt ? lr_q : lr_t) : std::min(lr_q, lr_t);
    if (cross) {
        bool strong = tm >= 0.45f && lr >= 0.35f && 2 * k >= shorter;
        bool rescue = tm >= 0.32f && lr >= 0.50f && 5 * k >= 2 * shorter;
        bool multi = k >= 220 && 5 * k >= 3 * shorter && 5 * kh >= 3 * k
                  && tm >= 0.26f && lr >= 0.23f && (tm + lr) >= 0.54f;
        if (!strong && !rescue && !multi)
            return false;
        stats.strong += strong;
        stats.rescue += rescue;
        stats.multidomain += multi;
    } else {
        if (tm < 0.30f || tm >= 0.55f || lr < 0.35f || 2 * k < shorter)
            return false;
        ++stats.peer;
    }

    double coverage = double(k) / shorter, confidence = double(kh) / k;
    double quality = 0.42 * tm + 0.30 * lr + 0.16 * coverage + 0.12 * confidence;
    double extent = (4 * lq < 3 * lt && lt >= 300) ? std::min(1.0, double(k) / 100.0) : 1.0;
    edge.tm_q = quantize(tm_q);
    edge.tm_t = quantize(tm_t);
    edge.lr_q = quantize(lr_q);
    edge.lr_t = quantize(lr_t);
    row = {quality * extent, t, edge, false};
    ++stats.eligible;
    return true;
}

uint64_t pair_key(const Candidate& row)
{
    uint32_t q = row.edge.source_id, t = row.target;
    return (uint64_t(std::min(q, t)) << 32) | std::max(q, t);
}

size_t pair_partition(const Candidate& row)
{
    uint64_t key = pair_key(row);
    // Mix both IDs before taking the bucket so neighboring IDs spread out.
    key ^= key >> 33;
    key *= UINT64_C(0xff51afd7ed558ccd);
    key ^= key >> 33;
    return key % partitions;
}

void scan_shard(const fs::path& dir, size_t id, const std::vector<uint16_t>& lengths,
                PartitionFiles& files, ScanStats& stats)
{
    const std::string prefix = "shard_" + std::string(id < 10 ? "0" : "") + std::to_string(id);
    auto file = [&](const char* suffix) { return dir / (prefix + "." + suffix); };
    Column<uint32_t> qids(file("qids.u32"), Column<uint32_t>::unknown, chunk_edges);
    Column<uint64_t> offsets(file("offsets.u64"), qids.size + 1, chunk_edges);
    uint64_t limit = offsets.next();
    if (limit != 0)
        throw std::runtime_error("offsets must start at zero");

    Column<uint32_t> targets(file("tids.u32"), Column<uint32_t>::unknown, chunk_edges);
    uint64_t count = targets.size;
    Column<float> tm_q(file("tm.f32"), count, chunk_edges);
    Column<float> tm_t(file("tm_t.f32"), count, chunk_edges);
    Column<float> lr_q(file("lddt.f32"), count, chunk_edges);
    Column<float> lr_t(file("lrlddt_t.f32"), count, chunk_edges);
    Column<uint16_t> k(file("k.u16"), count, chunk_edges);
    Column<uint16_t> kh(file("kh.u16"), count, chunk_edges);
    Column<uint16_t> qs(file("q_start.u16"), count, chunk_edges);
    Column<uint16_t> qe(file("q_end.u16"), count, chunk_edges);
    Column<uint16_t> ts(file("t_start.u16"), count, chunk_edges);
    Column<uint16_t> te(file("t_end.u16"), count, chunk_edges);
    PartitionBuffer buffer(files);
    uint32_t query = 0;
    uint64_t queries_read = 0;
    auto next_query = [&] {
        if (queries_read == qids.size)
            throw std::runtime_error("offsets do not cover all edges");
        query = qids.next();
        ++queries_read;
        uint64_t end = offsets.next();
        if (end < limit || end > count)
            throw std::runtime_error("offsets are out of order or extend past the edge arrays");
        limit = end;
    };

    for (uint64_t start = 0; start < count;) {
        size_t rows = std::min<uint64_t>(chunk_edges, count - start);
        targets.read(rows);
        tm_q.read(rows);
        tm_t.read(rows);
        lr_q.read(rows);
        lr_t.read(rows);
        k.read(rows);
        kh.read(rows);
        qs.read(rows);
        qe.read(rows);
        ts.read(rows);
        te.read(rows);
        for (size_t i = 0; i < rows; ++i) {
            while (start + i >= limit)
                next_query();
            IncomingDomainEdge edge{query, qs.buffer[i], qe.buffer[i], ts.buffer[i], te.buffer[i],
                                    k.buffer[i], kh.buffer[i], 0, 0, 0, 0};
            Candidate row;
            if (eligible(lengths, query, targets.buffer[i], edge, tm_q.buffer[i], tm_t.buffer[i],
                         lr_q.buffer[i], lr_t.buffer[i], stats, row))
                buffer.add(pair_partition(row), row);
        }
        start += rows;
    }
    while (queries_read < qids.size)
        next_query();
    buffer.finish();
}

bool better(const Candidate& a, const Candidate& b)
{
    if (a.reciprocal != b.reciprocal) return !a.reciprocal;
    if (a.rank != b.rank) return a.rank > b.rank;
    if (a.edge.kh != b.edge.kh) return a.edge.kh > b.edge.kh;
    if (a.edge.source_id != b.edge.source_id) return a.edge.source_id < b.edge.source_id;
    // Duplicate directed edges with equal rank choose a canonical record.
    const auto& x = a.edge;
    const auto& y = b.edge;
    return std::make_tuple(x.q_start, x.q_end, x.t_start, x.t_end, x.k, x.tm_q, x.tm_t, x.lr_q, x.lr_t)
         < std::make_tuple(y.q_start, y.q_end, y.t_start, y.t_end, y.k, y.tm_q, y.tm_t, y.lr_q, y.lr_t);
}

bool pair_order(const Candidate& a, const Candidate& b)
{
    uint64_t x = pair_key(a), y = pair_key(b);
    if (x != y) return x < y;
    if (a.target != b.target) return a.target < b.target;
    return better(a, b);
}

bool target_order(const Candidate& a, const Candidate& b)
{
    if (a.target != b.target) return a.target < b.target;
    return better(a, b);
}

template <class Less, class Consume>
void merge_runs(const std::vector<fs::path>& runs, size_t begin, size_t end,
                Less less, Consume consume)
{
    struct Entry { Candidate row; size_t stream; };
    auto later = [&](const Entry& a, const Entry& b) { return less(b.row, a.row); };
    std::priority_queue<Entry, std::vector<Entry>, decltype(later)> pending(later);
    std::vector<std::ifstream> streams;
    auto advance = [&](size_t i) {
        Candidate row;
        auto& stream = streams[i];
        if (stream.read(reinterpret_cast<char*>(&row), sizeof(row)))
            pending.push({row, i});
        else if (stream.bad() || !stream.eof() || stream.gcount())
            throw std::runtime_error("cannot read sorted scratch run");
    };
    for (size_t i = begin; i < end; ++i) {
        streams.push_back(input(runs[i]));
        advance(i - begin);
    }
    while (!pending.empty()) {
        auto entry = pending.top();
        pending.pop();
        consume(entry.row);
        advance(entry.stream);
    }
}

template <class Less, class Consume>
void sorted_partition(const fs::path& path, Less less, Consume consume)
{
    if (!fs::exists(path))
        return;
    uint64_t bytes = fs::file_size(path);
    if (bytes % sizeof(Candidate))
        throw std::runtime_error("truncated scratch partition " + path.string());
    uint64_t count = bytes / sizeof(Candidate);
    auto stream = input(path);
    std::vector<Candidate> rows(std::min<uint64_t>(count, sort_chunk));
    std::vector<fs::path> runs;
    for (uint64_t remaining = count; remaining != 0;) {
        rows.resize(std::min<uint64_t>(remaining, sort_chunk));
        read_exact(stream, rows.data(), rows.size() * sizeof(Candidate));
        std::sort(rows.begin(), rows.end(), less);
        remaining -= rows.size();
        if (runs.empty() && !remaining) {
            for (const auto& row : rows)
                consume(row);
            break;
        }
        runs.emplace_back(path.string() + ".run" + std::to_string(runs.size()));
        auto run = output(runs.back());
        run.write(reinterpret_cast<const char*>(rows.data()), rows.size() * sizeof(Candidate));
        run.close();
    }
    stream.close();
    fs::remove(path);
    size_t pass = 0;
    while (runs.size() > merge_fan_in) {
        std::vector<fs::path> merged;
        for (size_t i = 0; i < runs.size(); i += merge_fan_in) {
            merged.emplace_back(path.string() + ".merge" + std::to_string(pass) +
                                "." + std::to_string(i));
            auto run = output(merged.back());
            size_t end = std::min(i + merge_fan_in, runs.size());
            merge_runs(runs, i, end, less, [&](const Candidate& row) {
                run.write(reinterpret_cast<const char*>(&row), sizeof(row));
            });
            run.close();
            for (size_t j = i; j < end; ++j)
                fs::remove(runs[j]);
        }
        runs = std::move(merged);
        ++pass;
    }
    merge_runs(runs, 0, runs.size(), less, consume);
    for (const auto& run : runs)
        fs::remove(run);
}

struct PairStats {
    uint64_t unique = 0, reciprocal = 0;
};

void reduce_pairs(const fs::path& path, size_t n, PartitionFiles& files, PairStats& stats)
{
    PartitionBuffer targets(files);
    std::array<Candidate, 2> directions;
    size_t count = 0;
    uint64_t last_pair = 0;
    auto flush = [&] {
        for (size_t i = 0; i < count; ++i) {
            Candidate& row = directions[i];
            row.reciprocal = count == 2;
            targets.add(uint64_t(row.target) * partitions / n, row);
            stats.reciprocal += row.reciprocal;
            ++stats.unique;
        }
        count = 0;
    };
    sorted_partition(path, pair_order, [&](const Candidate& row) {
        uint64_t pair = pair_key(row);
        if (pair != last_pair) {
            flush();
            last_pair = pair;
        }
        if (!count || row.target != directions[count - 1].target)
            directions[count++] = row;
    });
    flush();
    targets.finish();
}

struct TargetStats {
    uint64_t incoming_only = 0, targets = 0, overflow = 0;
};

constexpr uint32_t unplaced_family = 0xffffffffu;
constexpr unsigned unplaced_bucket_cap = 6;
constexpr unsigned unplaced_tiny_cap = 2;

uint64_t fnv1a64_update(uint64_t hash, const void* data, size_t size)
{
    const auto* bytes = static_cast<const uint8_t*>(data);
    for (size_t i = 0; i < size; ++i) {
        hash ^= bytes[i];
        hash *= UINT64_C(1099511628211);
    }
    return hash;
}

std::vector<uint32_t> read_family_map(const fs::path& path, size_t n_proteins, uint64_t* hash_out = nullptr)
{
    if (path.empty())
        return {};
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::runtime_error("cannot open family map " + path.string());
    const uint64_t expected = static_cast<uint64_t>(n_proteins) * sizeof(uint32_t);
    if (fs::file_size(path) != expected)
        throw std::runtime_error("unexpected family map size in " + path.string());
    std::vector<uint32_t> fam(n_proteins);
    in.read(reinterpret_cast<char*>(fam.data()), static_cast<std::streamsize>(expected));
    if (!in)
        throw std::runtime_error("truncated read in " + path.string());
    if (hash_out)
        *hash_out = fnv1a64_update(UINT64_C(14695981039346656037), fam.data(), expected);
    return fam;
}

class TargetSelection {
public:
    TargetSelection(const std::vector<uint16_t>& lengths, const std::vector<uint32_t>& family_of,
                    size_t top_k, unsigned max_per_family,
                    std::ostream& stream, TargetStats& stats)
        : lengths(lengths), family_of(family_of), top_k(top_k),
          max_per_family(max_per_family), stream(stream), stats(stats) {}

    void add(const Candidate& row)
    {
        if (seen && row.target != target)
            finish();
        target = row.target;
        ++seen;

        int source_len = lengths[row.edge.source_id], target_len = lengths[target];
        int span_bin = std::min(5, 3 * (row.edge.t_start + row.edge.t_end) / std::max(1, target_len));
        int role_bin = (4 * source_len < 3 * target_len) ? 0
                     : (100 * source_len > 135 * target_len) ? 1 : 2;
        int len_band = (row.edge.k < 80) ? 0 : (row.edge.k < 160) ? 1 : (row.edge.k < 320) ? 2 : 3;

        // Enforce per-source-family cap on placed families and a coarse span/extent
        // cap on unplaced sources so redundant fragments of one architecture cannot
        // crowd out distant superfamily or ancestral relatives.
        bool capped = false;
        uint32_t fam = family_of.empty() ? unplaced_family : family_of[row.edge.source_id];
        if (fam != unplaced_family) {
            unsigned& cnt = fam_seen[fam];
            if (cnt >= max_per_family)
                capped = true;
            else
                ++cnt;
        } else {
            uint32_t bucket = uint32_t((role_bin << 5) | (span_bin << 2) | len_band);
            unsigned& cnt = unplaced_seen[bucket];
            unsigned cap = (row.edge.k < 80) ? unplaced_tiny_cap : unplaced_bucket_cap;
            if (cnt >= cap)
                capped = true;
            else
                ++cnt;
        }
        if (capped) {
            if (relaxed_fallback.size() < top_k)
                relaxed_fallback.push_back(row);
            return;
        }
        if (fallback.size() < top_k)
            fallback.push_back(row);

        if (role_bin == 0) {
            reserve(span_bin, row);
            if (row.edge.k >= 220 && 5 * int(row.edge.k) >= 3 * source_len) {
                int half = (row.edge.t_start + row.edge.t_end >= target_len) ? 1 : 0;
                reserve(10 + half, row);
            }
        } else if (role_bin == 1) {
            reserve(6 + (2 * source_len > 5 * target_len), row);
        } else if (1000 * source_len <= 1333 * target_len) {
            if (!occupied[8]) reserve(8, row);
            else reserve(9, row);
        }
    }

    void finish()
    {
        if (!seen)
            return;
        ++stats.targets;
        stats.overflow += seen > top_k;
        uint32_t count = std::min(seen, top_k);
        uint32_t header[] = {target, count};
        stream.write(reinterpret_cast<const char*>(header), sizeof(header));

        // Relax family cap only if fewer than `count` family-diverse candidates existed.
        for (const auto& row : relaxed_fallback) {
            if (fallback.size() >= count)
                break;
            fallback.push_back(row);
        }

        std::array<Candidate, 12> selected;
        auto end = selected.begin();
        for (size_t i = 0; i < slots.size(); ++i)
            if (occupied[i])
                *end++ = slots[i];
        std::sort(selected.begin(), end, better);
        // Deduplicate slots that reserved the same source_id (e.g. span bin + substantial-domain slot).
        auto uniq_end = selected.begin();
        for (auto it = selected.begin(); it != end; ++it) {
            if (std::none_of(selected.begin(), uniq_end, [&](const Candidate& s) {
                return s.edge.source_id == it->edge.source_id;
            }))
                *uniq_end++ = *it;
        }
        end = selected.begin() + std::min<size_t>(uniq_end - selected.begin(), count);

        auto reserved = selected.begin();
        auto next = fallback.begin();
        size_t extra = count - (end - selected.begin());
        for (uint32_t written = 0; written < count; ++written) {
            if (extra) {
                while (std::any_of(selected.begin(), end, [&](const Candidate& slot) {
                    return slot.edge.source_id == next->edge.source_id;
                }))
                    ++next;
            }
            const Candidate* row;
            if (reserved != end && (!extra || better(*reserved, *next))) {
                row = &*reserved++;
            } else {
                row = &*next++;
                --extra;
            }
            stream.write(reinterpret_cast<const char*>(&row->edge), sizeof(row->edge));
            stats.incoming_only += !row->reciprocal;
        }
        seen = 0;
        occupied.fill(false);
        fallback.clear();
        relaxed_fallback.clear();
        fam_seen.clear();
        unplaced_seen.clear();
    }

private:
    void reserve(size_t slot, const Candidate& row)
    {
        if (!occupied[slot]) {
            slots[slot] = row;
            occupied[slot] = true;
        }
    }

    const std::vector<uint16_t>& lengths;
    const std::vector<uint32_t>& family_of;
    size_t top_k;
    unsigned max_per_family;
    std::ostream& stream;
    TargetStats& stats;
    uint32_t target = 0;
    size_t seen = 0;
    std::array<Candidate, 12> slots;
    std::array<bool, 12> occupied{};
    std::deque<Candidate> fallback;
    std::deque<Candidate> relaxed_fallback;
    std::unordered_map<uint32_t, unsigned> fam_seen;
    std::unordered_map<uint32_t, unsigned> unplaced_seen;
};

class HashedOutput {
public:
    explicit HashedOutput(const fs::path& path) : stream(output(path)) {}

    void write(const void* data, size_t size)
    {
        stream.write(static_cast<const char*>(data), size);
        hash = fnv1a64_update(hash, data, size);
        length += size;
    }

    std::ofstream stream;
    uint64_t length = 0;
    uint64_t hash = UINT64_C(14695981039346656037);
};

uint32_t assemble(const std::array<fs::path, partitions>& selections, size_t n,
                  HashedOutput& offsets, HashedOutput& edges)
{
    uint32_t count = 0;
    size_t next_target = 0;
    auto write_offset = [&] {
        auto value = little_endian(count);
        offsets.write(&value, sizeof(value));
    };

    write_offset();
    for (const auto& path : selections) {
        auto stream = input(path);
        uint32_t header[2];
        while (stream.read(reinterpret_cast<char*>(header), sizeof(header))) {
            uint32_t target = header[0], rows = header[1];
            if (target < next_target || target >= n)
                throw std::runtime_error("invalid target order in scratch index");
            while (next_target < target) {
                write_offset();
                ++next_target;
            }
            if (rows > std::numeric_limits<uint32_t>::max() - count)
                throw std::runtime_error("too many retained edges for uint32 CSR offsets");
            for (uint32_t i = 0; i < rows; ++i) {
                IncomingDomainEdge edge;
                read_exact(stream, &edge, sizeof(edge));
                edge.source_id = little_endian(edge.source_id);
                edge.q_start = little_endian(edge.q_start);
                edge.q_end = little_endian(edge.q_end);
                edge.t_start = little_endian(edge.t_start);
                edge.t_end = little_endian(edge.t_end);
                edge.k = little_endian(edge.k);
                edge.kh = little_endian(edge.kh);
                edges.write(&edge, sizeof(edge));
            }
            count += rows;
            write_offset();
            ++next_target;
        }
        if (stream.bad() || !stream.eof() || stream.gcount())
            throw std::runtime_error("cannot read selected scratch edges");
        fs::remove(path);
    }
    while (next_target < n) {
        write_offset();
        ++next_target;
    }
    offsets.stream.close();
    edges.stream.close();
    return count;
}

constexpr char offsets_name[] = "incoming_domain.offsets.u32";
constexpr char edges_name[] = "incoming_domain.edges.bin";
constexpr char manifest_name[] = "incoming_domain.json";

fs::path staged(const fs::path& dir, const char* name)
{
    return dir / (std::string(name) + ".tmp");
}

void file_entry(std::ostream& json, const char* name, const HashedOutput& file)
{
    json << "    \"" << name << "\": {\"bytes\": " << file.length
         << ", \"fnv1a64\": \"" << std::hex << std::setw(16) << std::setfill('0') << file.hash
         << std::dec << "\"}";
}

void write_manifest(const fs::path& path, const Options& opts, size_t n, uint32_t count,
                    bool family_map_used, uint64_t family_map_hash,
                    const ScanStats& scan, const PairStats& pairs, const TargetStats& selected,
                    double elapsed, const HashedOutput& offsets, const HashedOutput& edges)
{
    auto json = output(path);
    json.imbue(std::locale::classic());
    json << "{\n"
         << "  \"schema\": \"afdb_incoming_domain_v1\",\n"
         << "  \"n_proteins\": " << n << ",\n"
         << "  \"n_edges\": " << count << ",\n"
         << "  \"top_k\": " << opts.top_k << ",\n"
         << "  \"record_bytes\": " << sizeof(IncomingDomainEdge) << ",\n"
         << "  \"coord_convention\": \"0based_inclusive_source_to_target\",\n"
         << "  \"score_scale\": 255,\n"
         << "  \"selection\": {\n"
         << "    \"max_shards\": " << opts.max_shards << ",\n"
         << "    \"top_k\": " << opts.top_k << ",\n"
         << "    \"max_per_family\": " << opts.max_per_family << ",\n"
         << "    \"unplaced_bucket_cap\": " << unplaced_bucket_cap << ",\n"
         << "    \"unplaced_tiny_cap\": " << unplaced_tiny_cap << ",\n"
         << "    \"reserved_slots\": 12,\n"
         << "    \"family_map_used\": " << (family_map_used ? "true" : "false") << ",\n"
         << "    \"family_map_fnv1a64\": ";
    if (family_map_used) {
        json << '"' << std::hex << std::setw(16) << std::setfill('0') << family_map_hash
             << std::dec << '"';
    } else {
        json << "null";
    }
    json << "\n  },\n"
         << R"(  "thresholds": {
    "common": {"k_cap": 60, "k_fraction": 0.80, "kh_cap": 36, "kh_fraction": 0.60, "confidence_min": 0.50},
    "cross_architecture_length_ratio_max_exclusive": 0.75,
    "strong_embedded_domain": {"tm_min": 0.45, "lr_min": 0.35, "coverage_min": 0.50},
    "remote_domain_rescue": {"tm_min": 0.32, "lr_min": 0.50, "coverage_min": 0.40},
    "multidomain_remote": {"k_min": 220, "coverage_min": 0.60, "confidence_min": 0.60, "tm_min": 0.26, "lr_min": 0.23, "tm_plus_lr_min": 0.54},
    "twilight_zone_peer": {"tm_min": 0.30, "tm_max_exclusive": 0.55, "lr_min": 0.35, "coverage_min": 0.50},
    "rank_extent_cap_k": 100,
    "rank_extent_min_target_len": 300
  },
  "stats": {
)"
         << "    \"elapsed_s\": " << std::fixed << std::setprecision(6) << elapsed << ",\n"
         << "    \"eligible_edges\": " << scan.eligible << ",\n"
         << "    \"eligible_by_class_overlapping\": true,\n"
         << "    \"eligible_by_class\": {\"strong_embedded_domain\": " << scan.strong
         << ", \"remote_domain_rescue\": " << scan.rescue
         << ", \"multidomain_remote\": " << scan.multidomain
         << ", \"twilight_zone_peer\": " << scan.peer << "},\n"
         << "    \"unique_eligible_edges\": " << pairs.unique << ",\n"
         << "    \"reciprocal_frac\": " << (pairs.unique ? double(pairs.reciprocal) / pairs.unique : 0)
         << ",\n"
         << "    \"incoming_only_retained\": " << selected.incoming_only << ",\n"
         << "    \"n_targets_with_edges\": " << selected.targets << ",\n"
         << "    \"overflow_targets\": " << selected.overflow << "\n"
         << "  },\n"
         << "  \"files\": {\n";
    file_entry(json, offsets_name, offsets);
    json << ",\n";
    file_entry(json, edges_name, edges);
    json << "\n  }\n}\n";
    json.close();
}

void publish(const fs::path& stage, const fs::path& dir)
{
    // Serialize publication by concurrent builders without leaving a lock file.
    int fd = open(dir.c_str(), O_RDONLY | O_DIRECTORY);
    if (fd < 0)
        throw std::runtime_error("cannot open output directory " + dir.string());
    try {
        if (flock(fd, LOCK_EX) < 0)
            throw std::runtime_error("cannot lock output directory " + dir.string());
        fs::remove(dir / manifest_name);
        for (const char* name : {offsets_name, edges_name, manifest_name})
            fs::rename(staged(stage, name), dir / name);
    } catch (...) {
        close(fd);
        throw;
    }
    close(fd);
}

void build(const Options& opts)
{
    const auto started = std::chrono::steady_clock::now();
    auto lengths = read_lengths(opts.meta);
    uint64_t family_map_hash = 0;
    auto family_of = read_family_map(opts.family_map, lengths.size(), &family_map_hash);
    TemporaryDirectory scratch(opts.scratch);
    TemporaryDirectory stage(opts.out);
    PartitionFiles pairs(scratch.path, "pair"), targets(scratch.path, "target");
    std::vector<ScanStats> scan_stats(opts.max_shards);
    unsigned workers = std::min(32U, opts.threads);
    parallel_for(opts.max_shards, workers, [&](size_t i) {
        try {
            scan_shard(opts.shards, i, lengths, pairs, scan_stats[i]);
        } catch (const std::exception& error) {
            throw std::runtime_error("shard " + std::to_string(i) + ": " + error.what());
        }
    });

    std::array<PairStats, partitions> pair_stats{};
    parallel_for(partitions, workers, [&](size_t i) {
        reduce_pairs(pairs.paths[i], lengths.size(), targets, pair_stats[i]);
    });

    std::array<TargetStats, partitions> target_stats{};
    std::array<fs::path, partitions> selections;
    parallel_for(partitions, workers, [&](size_t i) {
        selections[i] = scratch.path / ("selected" + std::to_string(i));
        auto stream = output(selections[i]);
        TargetSelection selector(lengths, family_of, opts.top_k, opts.max_per_family, stream, target_stats[i]);
        sorted_partition(targets.paths[i], target_order, [&](const Candidate& row) { selector.add(row); });
        selector.finish();
        stream.close();
    });

    ScanStats scan;
    PairStats pair;
    TargetStats selected;
    for (const auto& s : scan_stats) {
        scan.eligible += s.eligible;
        scan.strong += s.strong;
        scan.rescue += s.rescue;
        scan.multidomain += s.multidomain;
        scan.peer += s.peer;
    }
    for (const auto& s : pair_stats) {
        pair.unique += s.unique;
        pair.reciprocal += s.reciprocal;
    }
    for (const auto& s : target_stats) {
        selected.incoming_only += s.incoming_only;
        selected.targets += s.targets;
        selected.overflow += s.overflow;
    }

    HashedOutput offsets(staged(stage.path, offsets_name)), edges(staged(stage.path, edges_name));
    uint32_t count = assemble(selections, lengths.size(), offsets, edges);
    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    write_manifest(staged(stage.path, manifest_name), opts, lengths.size(), count,
                   !family_of.empty(), family_map_hash, scan, pair,
                   selected, elapsed, offsets, edges);
    publish(stage.path, opts.out);
    std::cout << "Retained " << count << " incoming edges for " << selected.targets
              << " of " << lengths.size() << " targets (" << selected.incoming_only
              << " incoming-only)\n";
}

} // namespace

int main(int argc, char** argv)
{
    if (argc == 2 && std::string(argv[1]) == "--help") {
        std::cout << usage;
        return 0;
    }
    try {
        build(parse_args(argc, argv));
    } catch (const std::exception& error) {
        std::cerr << "build_incoming_domain_edges: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
