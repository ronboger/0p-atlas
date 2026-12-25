#include <algorithm>
#include <array>
#include <atomic>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#include <cerrno>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

namespace fs = std::filesystem;
namespace {
constexpr char browse_filename[] = "neighbor_browse.bin";
struct __attribute__((packed)) Header {
    char magic[8];
    uint64_t n_proteins, max_k, total_edges, stored_edges;
    uint64_t offsets_off, summary_off, edges_off;
};
struct __attribute__((packed)) Summary { uint32_t cnt, n_tm_ge_05; uint16_t profile[64]; };
struct __attribute__((packed)) Edge { uint32_t tid; float score; uint16_t tm_q, tm_t, ld_q, k; };
static_assert(sizeof(Header) == 64 && sizeof(Summary) == 136 && sizeof(Edge) == 16);
template<class T> T le(T value) {
    const uint16_t one = 1;
    if (*reinterpret_cast<const uint8_t*>(&one) != 1) {
        auto p = reinterpret_cast<uint8_t*>(&value); std::reverse(p, p + sizeof(T));
    }
    return value;
}
struct Options {
    fs::path shards, out, meta;
    uint32_t n = 0, max_k = 100, max_shards = 32, threads = 6;
    bool has_n = false, allow_missing_shards = false;
};
uint32_t number(const std::string& s, const std::string& name, bool zero = false) {
    uint32_t v = 0; auto r = std::from_chars(s.data(), s.data() + s.size(), v);
    if (r.ec != std::errc{} || r.ptr != s.data() + s.size() || (!zero && !v)) throw std::runtime_error("invalid value for " + name);
    return v;
}
Options parse(int argc, char** argv) {
    Options o;
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        if (k == "--allow-missing-shards") {
            o.allow_missing_shards = true;
            continue;
        }
        if (++i == argc) throw std::runtime_error("missing value for " + k);
        std::string v = argv[i];
        if (k == "--shards") o.shards = v;
        else if (k == "--out") o.out = v;
        else if (k == "--meta") o.meta = v;
        else if (k == "--n-proteins") {
            o.n = number(v, k, true);
            o.has_n = true;
        } else if (k == "--max-k") o.max_k = number(v, k, true);
        else if (k == "--max-shards") o.max_shards = number(v, k);
        else if (k == "--threads") o.threads = number(v, k);
        else throw std::runtime_error("unknown option " + k);
    }
    if (o.shards.empty() || o.out.empty() || (o.meta.empty() && !o.has_n)) throw std::runtime_error("--shards, --out and either --meta or --n-proteins are required");
    if (o.max_shards > 32) throw std::runtime_error("--max-shards must be at most 32");
    if (!o.meta.empty()) {
        std::ifstream f(o.meta, std::ios::binary); std::array<char,64> h{};
        if (!f.read(h.data(), h.size()) || std::memcmp(h.data(), "0PDBv4", 6)) throw std::runtime_error("invalid metadata header");
        uint32_t n; std::memcpy(&n, h.data()+8, 4); n = le(n);
        if (fs::file_size(o.meta) < 64 + uint64_t(n)*32) throw std::runtime_error("truncated metadata");
        if (o.has_n && o.n != n) throw std::runtime_error("--n-proteins disagrees with metadata");
        o.n = n;
    }
    return o;
}
class TemporaryBrowseFile {
    std::string path;

public:
    int fd;

    explicit TemporaryBrowseFile(const fs::path& parent)
        : path((parent / ".neighbor_browse.bin.XXXXXX").string()) {
        fs::create_directories(parent);
        fd = mkstemp(path.data());
        if (fd < 0) throw std::runtime_error("cannot create temporary browse file");
    }

    ~TemporaryBrowseFile() {
        if (fd >= 0) close(fd);
        if (!path.empty()) unlink(path.c_str());
    }
    TemporaryBrowseFile(const TemporaryBrowseFile&) = delete;
    TemporaryBrowseFile& operator=(const TemporaryBrowseFile&) = delete;

    void publish(const fs::path& destination) {
        // Give the published file the same permissions as a regular output file.
        const mode_t mask = umask(0);
        umask(mask);
        if (fchmod(fd, 0666 & ~mask)) throw std::runtime_error("cannot set browse file permissions");
        if (fsync(fd)) throw std::runtime_error("cannot sync browse file");
        const int result = close(fd);
        fd = -1;
        if (result) throw std::runtime_error("cannot close browse file");
        fs::rename(path, destination);
        path.clear();
    }
};
class File {
public:
    int fd;
    explicit File(const fs::path& p) : fd(open(p.c_str(), O_RDONLY)) { if (fd < 0) throw std::runtime_error("cannot open " + p.string()); }
    ~File() { close(fd); }
    File(const File&) = delete; File& operator=(const File&) = delete;
};
void transfer(int fd, void* data, size_t bytes, uint64_t offset, bool write) {
    auto p = static_cast<char*>(data);
    while (bytes) {
        ssize_t n = write ? pwrite(fd, p, bytes, offset) : pread(fd, p, bytes, offset);
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) throw std::runtime_error(write ? "output write failed" : "input read failed");
        p += n; bytes -= n; offset += n;
    }
}
template<class T> std::vector<T> read_all(const fs::path& p) {
    auto bytes = fs::file_size(p);
    if (bytes % sizeof(T)) throw std::runtime_error("invalid size: " + p.string());
    std::vector<T> v(bytes / sizeof(T));
    File f(p);
    transfer(f.fd, v.data(), bytes, 0, false);
    for (auto& x : v) x = le(x);
    return v;
}
template<class T> void read_at(int fd, std::vector<T>& v, uint64_t off, size_t n) {
    v.resize(n);
    transfer(fd, v.data(), n*sizeof(T), off*sizeof(T), false);
    for (auto& x : v) x = le(x);
}
uint16_t quantize(float x, double scale, float ceiling, uint16_t cap) {
    if (!std::isfinite(x) || x <= 0) return 0;
    if (x >= ceiling) return cap;
    return static_cast<uint16_t>(std::clamp<long long>(std::llround(double(x)*scale), 0, cap));
}
struct Query { uint64_t off = 0; uint32_t cnt = 0; bool seen = false; };
struct Shard { unsigned id; std::vector<uint32_t> qids; };
fs::path shard_path(const Options& o, unsigned id, const char* suffix) {
    return o.shards / ("shard_" + std::string(id < 10 ? "0" : "") + std::to_string(id) + "." + suffix);
}
void build(const Options& o) {
    // Query index files have no per-edge width.
    constexpr std::array<std::pair<const char*, unsigned>, 8> shard_files = {{
        {"qids.u32", 0}, {"offsets.u64", 0}, {"tids.u32", 4}, {"scores3d.f32", 4},
        {"tm.f32", 4}, {"tm_t.f32", 4}, {"lddt.f32", 4}, {"k.u16", 2},
    }};
    std::vector<Query> queries(o.n); std::vector<Shard> shards; uint64_t total = 0;
    for (unsigned id = 0; id < o.max_shards; ++id) {
        auto path = [&](const char* suffix) { return shard_path(o, id, suffix); };
        if (o.allow_missing_shards && std::none_of(shard_files.begin(), shard_files.end(),
                [&](const auto& file) { return fs::exists(path(file.first)); })) {
            continue;
        }
        for (const auto& [suffix, width] : shard_files) {
            auto file = path(suffix);
            if (!fs::is_regular_file(file)) {
                throw std::runtime_error("missing or non-regular shard file: " + file.string());
            }
        }
        auto qids = read_all<uint32_t>(path("qids.u32"));
        auto offs = read_all<uint64_t>(path("offsets.u64"));
        if (offs.size() != qids.size()+1 || offs[0] != 0) throw std::runtime_error("invalid shard offsets");
        for (size_t i=0; i<qids.size(); ++i) {
            auto q = qids[i];
            if (q >= o.n) throw std::runtime_error("query ID out of range");
            if (queries[q].seen) throw std::runtime_error("duplicate query ID");
            if (offs[i+1] < offs[i] || offs[i+1]-offs[i] > UINT32_MAX) throw std::runtime_error("invalid query count or offsets");
            queries[q] = {offs[i], static_cast<uint32_t>(offs[i+1]-offs[i]), true};
        }
        auto count = offs.back();
        for (const auto& [suffix, width] : shard_files) {
            if (width == 0) continue;
            auto file = path(suffix);
            if (count > UINT64_MAX / width || fs::file_size(file) != count * width) {
                throw std::runtime_error("invalid shard column size: " + file.string());
            }
        }
        if (total > UINT64_MAX-count) throw std::runtime_error("edge count overflow");
        total += count;
        shards.push_back({id, std::move(qids)});
    }
    if (shards.empty()) throw std::runtime_error("no shards found");
    std::vector<uint64_t> offsets(size_t(o.n)+1);
    for (size_t i=0; i<o.n; ++i) offsets[i+1] = offsets[i] + std::min(queries[i].cnt,o.max_k);
    const uint64_t stored = offsets.back();
    const uint64_t offsets_off = sizeof(Header);
    const uint64_t offsets_bytes = uint64_t(offsets.size()) * sizeof(uint64_t);
    const uint64_t summary_off = offsets_off + offsets_bytes;
    const uint64_t summary_bytes = uint64_t(o.n) * sizeof(Summary);
    const uint64_t edges_off = summary_off + summary_bytes;
    const uint64_t max_file_size = std::numeric_limits<off_t>::max();
    if (edges_off > max_file_size || stored > (max_file_size - edges_off) / sizeof(Edge)) {
        throw std::runtime_error("output too large");
    }
    TemporaryBrowseFile output(o.out);
    if (ftruncate(output.fd, edges_off + stored * sizeof(Edge))) throw std::runtime_error("cannot size browse output");
    std::vector<Summary> summaries(o.n); std::atomic<size_t> next{0}; std::atomic<bool> failed{false}; std::exception_ptr error; std::mutex mutex;
    auto worker = [&] { try {
        while (!failed.load()) {
            size_t index = next.fetch_add(1);
            if (index >= shards.size()) break;
            auto& shard = shards[index]; auto path = [&](const char* s){ return shard_path(o,shard.id,s); };
            File tm(path("tm.f32")), tid(path("tids.u32")), score(path("scores3d.f32")), target_tm(path("tm_t.f32")), lddt(path("lddt.f32")), k(path("k.u16"));
            std::vector<float> block, scores, tms, target_tms, lddts; std::vector<uint32_t> tids; std::vector<uint16_t> ks; std::vector<Edge> edges;
            for (auto q : shard.qids) {
                auto info = queries[q]; auto& sum = summaries[q]; sum.cnt = le(info.cnt); uint32_t strong = 0;
                size_t retained = std::min(info.cnt,o.max_k); tms.resize(retained);
                size_t sample = 0;
                for (uint64_t pos = 0; pos < info.cnt;) {
                    size_t size = std::min<uint64_t>(65536, uint64_t(info.cnt)-pos); read_at(tm.fd,block,info.off+pos,size);
                    for (size_t j=0; j<size; ++j) {
                        uint64_t at = pos+j;
                        float x = block[j];
                        if (x >= 0.5f) ++strong;
                        if (at < retained) tms[at] = x;
                        while (sample < 64 && sample < (info.cnt <= 64 ? info.cnt : 64) &&
                               (info.cnt <= 64 ? sample : uint64_t(std::floor(double(sample)*double(info.cnt-1)/63.0))) == at) {
                            sum.profile[sample++] = le(quantize(x,1000.0,1.0f,1000));
                        }
                    }
                    pos += size;
                }
                sum.n_tm_ge_05 = le(strong);
                read_at(tid.fd,tids,info.off,retained); read_at(score.fd,scores,info.off,retained);
                read_at(target_tm.fd,target_tms,info.off,retained); read_at(lddt.fd,lddts,info.off,retained); read_at(k.fd,ks,info.off,retained);
                edges.resize(retained);
                for (size_t i = 0; i < retained; ++i) {
                    if (tids[i] >= o.n) throw std::runtime_error("target ID out of range");
                    if (!std::isfinite(scores[i])) throw std::runtime_error("non-finite score");
                    edges[i] = {le(tids[i]), le(scores[i]), le(quantize(tms[i], 10000.0, 6.5535f, 65535)),
                                le(quantize(target_tms[i], 10000.0, 6.5535f, 65535)),
                                le(quantize(lddts[i], 10000.0, 6.5535f, 65535)), le(ks[i])};
                }
                transfer(output.fd, edges.data(), edges.size() * sizeof(Edge),
                         edges_off + offsets[q] * sizeof(Edge), true);
            }
        }
    } catch (...) {
        std::lock_guard<std::mutex> guard(mutex);
        if (!error) error = std::current_exception();
        failed = true;
    } };
    std::vector<std::thread> threads;
    try {
        for (size_t i = 1; i < std::min<size_t>(o.threads, shards.size()); ++i) threads.emplace_back(worker);
    } catch (...) {
        failed = true;
        for (auto& t : threads) t.join();
        throw;
    }
    worker();
    for (auto& t : threads) t.join();
    if (error) std::rethrow_exception(error);

    Header header{"0PNB01\0", le(uint64_t(o.n)), le(uint64_t(o.max_k)), le(total), le(stored),
                  le(offsets_off), le(summary_off), le(edges_off)};
    transfer(output.fd, &header, sizeof(header), 0, true);
    for (auto& offset : offsets) offset = le(offset);
    transfer(output.fd, offsets.data(), offsets_bytes, offsets_off, true);
    transfer(output.fd, summaries.data(), summary_bytes, summary_off, true);
    output.publish(o.out / browse_filename);
}
}
int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--help") {
        std::cout << "Usage: build_neighbor_browse --shards DIR --out DIR (--meta PATH | --n-proteins N)"
                     " [--max-k 100] [--max-shards 32] [--threads 6] [--allow-missing-shards]\n";
        return 0;
    }
    try {
        build(parse(argc, argv));
    } catch (const std::exception& e) {
        std::cerr << "build_neighbor_browse: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
