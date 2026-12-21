// scan_pdb_titles: fast inode-order scanner for AFDB PDB header titles + organisms.
//
// Walks the accession manifest in inode order (fast on ZFS), maps each accession to its
// dom_id through the open-addressing FNV-1a hash table embedded in the 0PDBv4 .meta file,
// reads ONLY the first 2048 bytes of <pdb_dir>/<ACC>.pdb and extracts
//   COMPND MOLECULE: ...;              (fallback: TITLE minus the AlphaFold boilerplate)
//   SOURCE ORGANISM_SCIENTIFIC: ...;
// Output: one line per accession, in manifest (inode) order:
//   dom_id \t uniprot \t title \t organism \n
// Titles and organisms are written raw (upper case as in the PDB); meta_index.py does casing.
//
// Build: g++ -O3 -std=c++17 -pthread -o bin/scan_pdb_titles build_pdb_titles.cpp
// Usage: scan_pdb_titles --out PATH [--limit N] [--threads N] [--meta PATH] [--manifest PATH]
//                        [--pdb-dir DIR] [--batch N]

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <sys/mman.h>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <vector>

namespace {

constexpr size_t HEADER_BYTES = 2048;
constexpr size_t DB_HEADER_SIZE = 64;
constexpr size_t DOMREC_SIZE = 32;
constexpr size_t HASH_SLOT_SIZE = 8;
constexpr uint32_t EMPTY = 0xffffffffu;

struct Config {
    std::string meta = "/data/ron/afdb_cluster_2m_0p_careflect/db/afdb_cluster_2m_0p_careflect.meta";
    std::string manifest = "/data/ron/afdb_cluster_2m_0p/manifest_inode_list.txt";
    std::string pdb_dir = "/data/ron/nsa_aligner/data/afdb_dalivec/pdb";
    std::string out;
    uint64_t limit = 0;
    int threads = 16;
    size_t batch = 32768;
};

[[noreturn]] void usage(const std::string& msg) {
    std::cerr << "scan_pdb_titles: " << msg << "\n"
              << "usage: scan_pdb_titles --out PATH [--limit N] [--threads N] [--meta PATH] "
                 "[--manifest PATH] [--pdb-dir DIR] [--batch N]\n";
    std::exit(2);
}

uint64_t parse_u64(const std::string& v, const std::string& name) {
    try {
        size_t pos = 0;
        uint64_t x = std::stoull(v, &pos, 10);
        if (pos != v.size()) throw std::invalid_argument(v);
        return x;
    } catch (...) {
        usage("invalid numeric value for " + name + ": " + v);
    }
}

Config parse_args(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto val = [&]() -> std::string {
            if (++i >= argc) usage("missing value for " + a);
            return argv[i];
        };
        if (a == "--out") c.out = val();
        else if (a == "--limit") c.limit = parse_u64(val(), a);
        else if (a == "--threads") c.threads = static_cast<int>(parse_u64(val(), a));
        else if (a == "--meta") c.meta = val();
        else if (a == "--manifest") c.manifest = val();
        else if (a == "--pdb-dir") c.pdb_dir = val();
        else if (a == "--batch") c.batch = static_cast<size_t>(parse_u64(val(), a));
        else if (a == "-h" || a == "--help") usage("help");
        else usage("unknown argument: " + a);
    }
    if (c.out.empty()) usage("--out is required");
    if (c.threads < 1) usage("--threads must be >= 1");
    if (c.batch < 1) usage("--batch must be >= 1");
    return c;
}

inline uint16_t le16(const uint8_t* p) { return uint16_t(p[0]) | uint16_t(p[1]) << 8; }
inline uint32_t le32(const uint8_t* p) {
    return uint32_t(p[0]) | uint32_t(p[1]) << 8 | uint32_t(p[2]) << 16 | uint32_t(p[3]) << 24;
}
inline uint64_t le64(const uint8_t* p) { return uint64_t(le32(p)) | uint64_t(le32(p + 4)) << 32; }

uint32_t fnv1a_32(const char* d, size_t n) {
    uint32_t h = 2166136261u;
    for (size_t i = 0; i < n; ++i) {
        h ^= static_cast<uint8_t>(d[i]);
        h *= 16777619u;
    }
    return h == 0 ? 1 : h;
}

struct Meta {
    const uint8_t* data = nullptr;
    size_t size = 0;
    uint32_t n = 0, cap = 0;
    uint64_t names_bytes = 0;
    const uint8_t *doms = nullptr, *htab = nullptr, *names = nullptr;

    explicit Meta(const std::string& path) {
        int fd = open(path.c_str(), O_RDONLY | O_CLOEXEC);
        if (fd < 0) throw std::runtime_error("cannot open " + path + ": " + std::strerror(errno));
        struct stat st {};
        if (fstat(fd, &st) != 0 || st.st_size < static_cast<off_t>(DB_HEADER_SIZE)) {
            close(fd);
            throw std::runtime_error("bad .meta file " + path);
        }
        size = static_cast<size_t>(st.st_size);
        void* m = mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
        close(fd);
        if (m == MAP_FAILED) throw std::runtime_error("mmap failed for " + path);
        data = static_cast<const uint8_t*>(m);
        if (std::memcmp(data, "0PDBv4", 6) != 0) throw std::runtime_error("bad .meta magic (want 0PDBv4)");
        n = le32(data + 8);
        cap = le32(data + 36);
        names_bytes = le64(data + 40);
        if (cap == 0 || (cap & (cap - 1)) != 0) throw std::runtime_error(".meta hash_cap not a power of two");
        doms = data + DB_HEADER_SIZE;
        htab = doms + size_t(n) * DOMREC_SIZE;
        names = htab + size_t(cap) * HASH_SLOT_SIZE;
        if (static_cast<uint64_t>(names - data) + names_bytes > size) throw std::runtime_error("truncated .meta");
    }
    ~Meta() {
        if (data) munmap(const_cast<uint8_t*>(data), size);
    }

    uint32_t lookup(std::string_view acc) const {
        if (acc.empty()) return EMPTY;
        const uint32_t h = fnv1a_32(acc.data(), acc.size());
        const uint32_t mask = cap - 1;
        for (uint32_t slot = h & mask, probes = 0; probes < cap; slot = (slot + 1) & mask, ++probes) {
            const uint8_t* row = htab + size_t(slot) * HASH_SLOT_SIZE;
            const uint32_t id = le32(row + 4);
            if (id == EMPTY) return EMPTY;
            if (le32(row) == h && id < n) {
                const uint8_t* rec = doms + size_t(id) * DOMREC_SIZE;
                const uint32_t off = le32(rec + 8);
                const uint16_t len = le16(rec + 12);
                if (len == acc.size() && uint64_t(off) + len <= names_bytes &&
                    std::memcmp(names + off, acc.data(), len) == 0)
                    return id;
            }
        }
        return EMPTY;
    }
};

inline bool is_ws(char c) { return c == ' ' || c == '\t' || c == '\r' || c == '\n' || c == '\v' || c == '\f'; }

std::string_view trim(std::string_view s) {
    while (!s.empty() && is_ws(s.front())) s.remove_prefix(1);
    while (!s.empty() && is_ws(s.back())) s.remove_suffix(1);
    return s;
}

// Append a continuation body; a line ending in '-' (hyphenated word wrap) joins without a space.
void append_body(std::string& acc, std::string_view body) {
    body = trim(body);
    if (body.empty()) return;
    if (!acc.empty() && acc.back() != '-') acc.push_back(' ');
    acc.append(body.data(), body.size());
}

// Value of "KEY: value;" inside a joined record ("" if absent). Stops at ';' or end of text.
std::string field_value(const std::string& text, std::string_view key) {
    size_t p = text.find(key);
    if (p == std::string::npos) return {};
    p += key.size();
    size_t e = text.find(';', p);
    if (e == std::string::npos) e = text.size();
    return std::string(trim(std::string_view(text).substr(p, e - p)));
}

void sanitize(std::string& s) {
    for (char& c : s)
        if (c == '\t' || c == '\n' || c == '\r' || static_cast<unsigned char>(c) < 0x20) c = ' ';
    // collapse runs of spaces
    std::string out;
    out.reserve(s.size());
    for (char c : s)
        if (!(c == ' ' && (out.empty() || out.back() == ' '))) out.push_back(c);
    while (!out.empty() && out.back() == ' ') out.pop_back();
    s.swap(out);
}

struct Parsed {
    std::string title, organism;
    bool ok = false;  // file opened
};

Parsed parse_header(const char* buf, size_t n, std::string_view acc) {
    Parsed r;
    std::string title, compnd, source;
    size_t pos = 0;
    while (pos < n) {
        size_t end = pos;
        while (end < n && buf[end] != '\n') ++end;
        std::string_view line(buf + pos, end - pos);
        if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
        if (line.size() >= 6) {
            std::string_view rec = line.substr(0, 6);
            std::string_view body = line.size() > 10 ? line.substr(10) : std::string_view();
            if (rec == "TITLE ") append_body(title, body);
            else if (rec == "COMPND") append_body(compnd, body);
            else if (rec == "SOURCE") append_body(source, body);
            else if (rec == "ATOM  " || rec == "HETATM" || rec == "MODEL ") break;
        }
        pos = end + 1;
    }
    std::string mol = field_value(compnd, "MOLECULE:");
    // TITLE fallback: strip "ALPHAFOLD MONOMER V2.0 PREDICTION FOR " and trailing "(ACC)".
    std::string t = title;
    const size_t pf = t.find("PREDICTION FOR ");
    if (t.rfind("ALPHAFOLD", 0) == 0 && pf != std::string::npos) t = t.substr(pf + 15);
    const std::string tail = "(" + std::string(acc) + ")";
    std::string_view tv = trim(t);
    if (tv.size() >= tail.size() && tv.substr(tv.size() - tail.size()) == tail) tv.remove_suffix(tail.size());
    t = std::string(trim(tv));
    r.title = mol.empty() ? t : mol;
    r.organism = field_value(source, "ORGANISM_SCIENTIFIC:");
    sanitize(r.title);
    sanitize(r.organism);
    return r;
}

Parsed scan_one(int dirfd, const std::string& acc, char* buf) {
    Parsed r;
    const std::string fn = acc + ".pdb";
    int fd = openat(dirfd, fn.c_str(), O_RDONLY | O_CLOEXEC | O_NOATIME);
    if (fd < 0 && errno == EPERM) fd = openat(dirfd, fn.c_str(), O_RDONLY | O_CLOEXEC);
    if (fd < 0) return r;
    (void)posix_fadvise(fd, 0, 0, POSIX_FADV_RANDOM);
    size_t got = 0;
    while (got < HEADER_BYTES) {
        ssize_t k = pread(fd, buf + got, HEADER_BYTES - got, static_cast<off_t>(got));
        if (k == 0) break;
        if (k < 0) {
            if (errno == EINTR) continue;
            break;
        }
        got += static_cast<size_t>(k);
    }
    close(fd);
    r = parse_header(buf, got, acc);
    r.ok = true;
    return r;
}

}  // namespace

int main(int argc, char** argv) {
    const Config cfg = parse_args(argc, argv);
    const auto t0 = std::chrono::steady_clock::now();
    try {
        Meta meta(cfg.meta);
        std::vector<std::string> accs;
        {
            std::ifstream mf(cfg.manifest);
            if (!mf) throw std::runtime_error("cannot open manifest " + cfg.manifest);
            std::string line;
            while (std::getline(mf, line)) {
                std::string_view s = trim(line);
                if (s.empty()) continue;
                accs.emplace_back(s);
                if (cfg.limit && accs.size() >= cfg.limit) break;
            }
        }
        const int dirfd = open(cfg.pdb_dir.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
        if (dirfd < 0) throw std::runtime_error("cannot open pdb dir " + cfg.pdb_dir);
        const std::string tmp = cfg.out + ".partial";
        FILE* out = std::fopen(tmp.c_str(), "w");
        if (!out) throw std::runtime_error("cannot write " + tmp);

        uint64_t n_done = 0, n_unmapped = 0, n_missing = 0, n_title = 0, n_org = 0;
        std::vector<std::string> lines;
        for (size_t b0 = 0; b0 < accs.size(); b0 += cfg.batch) {
            const size_t b1 = std::min(accs.size(), b0 + cfg.batch);
            lines.assign(b1 - b0, std::string());
            std::atomic<size_t> next{b0};
            std::atomic<uint64_t> unm{0}, miss{0}, ti{0}, og{0};
            auto worker = [&]() {
                std::vector<char> buf(HEADER_BYTES + 1);
                for (;;) {
                    const size_t i = next.fetch_add(64);
                    if (i >= b1) break;
                    for (size_t j = i; j < std::min(b1, i + 64); ++j) {
                        const uint32_t id = meta.lookup(accs[j]);
                        if (id == EMPTY) {
                            unm.fetch_add(1, std::memory_order_relaxed);
                            continue;
                        }
                        Parsed p = scan_one(dirfd, accs[j], buf.data());
                        if (!p.ok) miss.fetch_add(1, std::memory_order_relaxed);
                        if (!p.title.empty()) ti.fetch_add(1, std::memory_order_relaxed);
                        if (!p.organism.empty()) og.fetch_add(1, std::memory_order_relaxed);
                        std::string& L = lines[j - b0];
                        L.reserve(32 + p.title.size() + p.organism.size());
                        L += std::to_string(id);
                        L += '\t';
                        L += accs[j];
                        L += '\t';
                        L += p.title;
                        L += '\t';
                        L += p.organism;
                        L += '\n';
                    }
                }
            };
            std::vector<std::thread> pool;
            for (int t = 0; t < cfg.threads; ++t) pool.emplace_back(worker);
            for (auto& th : pool) th.join();
            for (const auto& L : lines)
                if (!L.empty()) std::fwrite(L.data(), 1, L.size(), out);
            n_done += b1 - b0;
            n_unmapped += unm;
            n_missing += miss;
            n_title += ti;
            n_org += og;
            const double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::fprintf(stderr, "[scan_pdb_titles] %llu/%zu files  %.1fs  %.0f files/s\n",
                         (unsigned long long)n_done, accs.size(), el, n_done / std::max(el, 1e-9));
        }
        std::fclose(out);
        close(dirfd);
        if (std::rename(tmp.c_str(), cfg.out.c_str()) != 0) throw std::runtime_error("rename failed");
        const double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("{\"out\": \"%s\", \"n_manifest\": %zu, \"n_written\": %llu, \"n_unmapped\": %llu, "
                    "\"n_missing_pdb\": %llu, \"n_with_title\": %llu, \"n_with_organism\": %llu, "
                    "\"header_bytes\": %zu, \"threads\": %d, \"elapsed_s\": %.2f}\n",
                    cfg.out.c_str(), accs.size(), (unsigned long long)(accs.size() - n_unmapped),
                    (unsigned long long)n_unmapped, (unsigned long long)n_missing, (unsigned long long)n_title,
                    (unsigned long long)n_org, HEADER_BYTES, cfg.threads, el);
    } catch (const std::exception& e) {
        std::cerr << "scan_pdb_titles: error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
