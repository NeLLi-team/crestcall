#include "common.hpp"

#include <algorithm>
#include <bit>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <tuple>

namespace crestcall {
namespace {

using Byte = uint8_t;
using File = std::unique_ptr<FILE, int (*)(FILE*)>;

File open_input(const std::string& path) {
    File f(std::fopen(path.c_str(), "rb"), std::fclose);
    if (!f) throw std::runtime_error("Cannot open " + path);
    return f;
}

template<class T>
T little(const Byte* p) {
    T value;
    std::memcpy(&value, p, sizeof value);
    if constexpr (std::endian::native == std::endian::big) return std::byteswap(value);
    return value;
}

[[noreturn]] void corrupt() {
    throw std::runtime_error("Invalid or truncated BAM/BGZF data");
}

// The raw bit stream is little-endian. Huffman codes arrive most significant bit first.
class Bits {
    const Byte* data;
    size_t pos = 0, limit;
public:
    Bits(const Byte* p, size_t n) : data(p), limit(n * 8) {}
    unsigned take(unsigned n) {
        if (pos + n > limit) corrupt();
        unsigned result = 0;
        for (unsigned i = 0; i < n; ++i, ++pos)
            result |= ((data[pos / 8] >> (pos % 8)) & 1u) << i;
        return result;
    }
    void align() { pos = (pos + 7) & ~size_t(7); }
    void copy(Byte* dest, size_t n) {
        if (pos + 8 * n > limit) corrupt();
        std::memcpy(dest, data + pos / 8, n);
        pos += 8 * n;
    }
};

struct Huffman {
    std::array<int, 16> count{};
    std::array<uint16_t, 288> symbols;

    Huffman(const Byte* lengths, int n) {
        for (int i = 0; i < n; ++i) ++count[lengths[i]];
        int base = 0, free = 1;
        int next[16]{};
        for (int bits = 1; bits <= 15; ++bits) {
            free = 2 * free - count[bits];
            if (free < 0) corrupt();
            next[bits] = base;
            base += count[bits];
        }
        for (int i = 0; i < n; ++i)
            if (lengths[i]) symbols[next[lengths[i]]++] = i;
    }
    int decode(Bits& input) const {
        int code = 0, first = 0;
        for (int n = 1; n <= 15; ++n) {
            code = code * 2 + input.take(1);
            if (code < count[n]) return symbols[first + code];
            code -= count[n];
            first += count[n];
        }
        corrupt();
    }
};

void portable_inflate(const Byte* data, size_t n, Byte* out, size_t size) {
    Bits input(data, n);
    size_t used = 0;
    bool final;
    do {
        final = input.take(1);
        const int type = input.take(2);
        if (type == 3) corrupt();
        if (type == 0) {
            input.align();
            unsigned len = input.take(16);
            if ((len ^ input.take(16)) != 65535 || used + len > size) corrupt();
            input.copy(out + used, len);
            used += len;
            continue;
        }
        int literals = 288, distances = 32;
        std::array<Byte, 320> lengths;
        if (type == 1) {
            std::fill_n(lengths.begin(), 144, 8);
            std::fill_n(lengths.begin() + 144, 112, 9);
            std::fill_n(lengths.begin() + 256, 24, 7);
            std::fill_n(lengths.begin() + 280, 8, 8);
            std::fill_n(lengths.begin() + 288, 32, 5);
        } else {
            literals = 257 + input.take(5);
            distances = 1 + input.take(5);
            if (literals > 286) corrupt();
            const int codes = 4 + input.take(4);
            constexpr int order[] = {16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15};
            Byte lens[19]{};
            for (int i = 0; i < codes; ++i) lens[order[i]] = input.take(3);
            Huffman table(lens, 19);
            for (int i = 0; i < literals + distances;) {
                int sym = table.decode(input);
                int repeat = 1;
                if (sym > 15) {
                    if (sym == 16 && !i) corrupt();
                    repeat = sym == 16 ? 3 + input.take(2) :
                             sym == 17 ? 3 + input.take(3) : 11 + input.take(7);
                    sym = sym == 16 ? lengths[i - 1] : 0;
                }
                if (i + repeat > literals + distances) corrupt();
                std::fill_n(lengths.begin() + i, repeat, sym);
                i += repeat;
            }
        }
        if (!lengths[256]) corrupt();
        Huffman lit(lengths.data(), literals);
        Huffman dist(lengths.data() + literals, distances);
        for (;;) {
            const int sym = lit.decode(input);
            if (sym == 256) break;
            if (sym < 256) {
                if (used == size) corrupt();
                out[used++] = sym;
                continue;
            }
            if (sym > 285) corrupt();
            constexpr int base[] = {3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,
                                    51,59,67,83,99,115,131,163,195,227,258};
            int k = sym - 257;
            int extra = k < 8 || k == 28 ? 0 : k / 4 - 1;
            unsigned len = base[k] + input.take(extra);
            int d = dist.decode(input);
            if (d >= 30) corrupt();
            int shift = d < 4 ? 0 : d / 2 - 1;
            unsigned back = d < 4 ? d + 1 : 1 + ((2 + (d & 1)) << shift) + input.take(shift);
            if (back > used || len > size - used) corrupt();
            while (len--) {
                out[used] = out[used - back];
                ++used;
            }
        }
    } while (!final);
    if (used != size) corrupt();
}

// Public z_stream ABI. Each worker owns its stream and library handle.
struct ZStream {
    Byte* next_in;
    unsigned avail_in;
    unsigned long total_in;
    Byte* next_out;
    unsigned avail_out;
    unsigned long total_out;
    char* msg;
    void* state;
    void* (*alloc)(void*, unsigned, unsigned);
    void (*free)(void*, void*);
    void* opaque;
    int data_type;
    unsigned long adler, reserved;
};

struct ZLibrary {
    void* handle = dlopen("libz.so.1", RTLD_LAZY);
    template<class T> T symbol(const char* name) const {
        return handle ? reinterpret_cast<T>(dlsym(handle, name)) : nullptr;
    }
    using Init = int (*)(ZStream*, int, const char*, int);
    using Inflate = int (*)(ZStream*, int);
    using StreamOp = int (*)(ZStream*);
    Init init = symbol<Init>("inflateInit2_");
    Inflate inflate = symbol<Inflate>("inflate");
    StreamOp end = symbol<StreamOp>("inflateEnd");
    StreamOp reset = symbol<StreamOp>("inflateReset");
    ZStream z{};
    ~ZLibrary() {
        if (z.state) end(&z);
        if (handle) dlclose(handle);
    }

    void decode(Byte* data, unsigned n, Byte* dest, unsigned size) {
        if (!init || !inflate || !end) return portable_inflate(data, n, dest, size);
        // Each block starts a new raw stream with no previous dictionary.
        if (z.state) {
            if (reset(&z) != 0) corrupt();
        } else if (init(&z, -15, "1", sizeof(z)) != 0) {
            corrupt();
        }
        z.next_in = data;
        z.avail_in = n;
        z.next_out = dest;
        z.avail_out = 65536;
        int rc = inflate(&z, 4);  // Z_FINISH
        bool valid = rc == 1 && z.total_out == size && z.total_in == n;
        if (!reset) {
            valid = end(&z) == 0 && valid;
            z = {};
        }
        if (!valid) corrupt();
    }
};

class Bgzf {
    File file;
    Byte encoded[65536], decoded[65536];
    uint64_t block = 0, next = 0;
    unsigned cursor = 0, size = 0;
    std::vector<Byte> scratch;

    void fill(Byte* dest, size_t n) {
        if (std::fread(dest, 1, n, file.get()) != n) corrupt();
    }
    bool next_block() {
        static thread_local ZLibrary z;
        do {
            block = next;
            size_t got = std::fread(encoded, 1, 12, file.get());
            if (!got && std::feof(file.get())) return false;
            if (got != 12 || std::memcmp(encoded, "\x1f\x8b\x08\x04", 4)) corrupt();
            const unsigned extra = little<uint16_t>(encoded + 10);
            if (extra > 65536 - 20) corrupt();
            fill(encoded, extra);
            unsigned bytes = 0;
            for (unsigned i = 0; i < extra;) {
                if (extra - i < 4) corrupt();
                unsigned len = little<uint16_t>(encoded + i + 2);
                if (len > extra - i - 4) corrupt();
                if (encoded[i] == 'B' && encoded[i + 1] == 'C' && len == 2)
                    bytes = 1u + little<uint16_t>(encoded + i + 4);
                i += 4 + len;
            }
            if (bytes <= 20 + extra) corrupt();
            unsigned compressed = bytes - 20 - extra;
            fill(encoded, compressed + 8);
            size = little<uint32_t>(encoded + compressed + 4);
            if (size > sizeof(decoded)) corrupt();
            z.decode(encoded, compressed, decoded, size);
            cursor = 0;
            next += bytes;
        } while (!size);
        return true;
    }

public:
    explicit Bgzf(const std::string& path) : file(open_input(path)) {}
    uint64_t tell() const {
        return cursor == size ? next << 16 : (block << 16) | cursor;
    }
    void seek(uint64_t offset) {
        if (offset == tell()) return;
        next = offset >> 16;
        if (fseeko(file.get(), next, SEEK_SET)) corrupt();
        cursor = size = 0;
        if (offset & 65535) {
            if (!next_block() || (offset & 65535) > size) corrupt();
            cursor = offset & 65535;
        }
    }
    // Contiguous records borrow the decompressed block. Only spanning records copy.
    const Byte* take(unsigned n, bool allow_eof = false) {
        if (cursor == size && !next_block()) {
            if (allow_eof) return nullptr;
            corrupt();
        }
        if (n <= size - cursor) {
            cursor += n;
            return decoded + cursor - n;
        }
        scratch.clear();
        while (n) {
            unsigned len = std::min(n, size - cursor);
            scratch.insert(scratch.end(), decoded + cursor, decoded + cursor + len);
            cursor += len;
            n -= len;
            if (n && !next_block()) corrupt();
        }
        return scratch.data();
    }
    int32_t count() {
        int32_t n = little<int32_t>(take(4));
        if (n < 0) corrupt();
        return n;
    }
};

bool platform_tag(std::string_view text, Platform& plat) {
    while (!text.empty()) {
        auto line = text.substr(0, text.find('\n'));
        text.remove_prefix(std::min(text.size(), line.size() + 1));
        if (!line.starts_with("@RG\t")) continue;
        line.remove_prefix(4);
        while (!line.empty()) {
            auto field = line.substr(0, line.find_first_of("\t\r"));
            if (field.size() > 3 && (field[0] == 'P' || field[0] == 'p') &&
                (field[1] == 'L' || field[1] == 'l') && field[2] == ':') {
                std::string name(field.substr(3));
                for (char& c : name) c = std::toupper(static_cast<unsigned char>(c));
                if (name == "ILLUMINA") {
                    plat = Platform::Illumina;
                    return true;
                }
                if (name == "PACBIO" || name == "CCS" || name == "HIFI") {
                    plat = Platform::HiFi;
                    return true;
                }
                if (name == "ONT" || name == "NANOPORE" || name == "OXFORD") {
                    plat = Platform::ONT;
                    return true;
                }
            }
            line.remove_prefix(std::min(line.size(), field.size() + 1));
        }
    }
    return false;
}

}  // namespace

RefContig load_reference(const std::string& ref_path, const std::string& target_contig) {
    auto file = open_input(ref_path);
    const std::string_view preferred = target_contig.empty() ? "chr20" : std::string_view(target_contig);
    RefContig result;
    bool collect = false;
    char* line = nullptr;
    size_t capacity = 0;
    while (true) {
        ssize_t n = ::getline(&line, &capacity, file.get());
        if (n < 0) break;
        if (line[0] == '>') {
            if (result.name == preferred) break;
            std::string_view name(line + 1, n - 1);
            name = name.substr(0, name.find_first_of(" \t\r\n"));
            collect = name == preferred || (target_contig.empty() && result.name.empty());
            if (collect) {
                result.name = name;
                result.seq.clear();
            }
        } else if (collect) {
            while (n > 0 && (line[n - 1] == '\r' || line[n - 1] == '\n')) --n;
            auto base = result.seq.size();
            result.seq.resize_and_overwrite(base + n, [&](char* dest, size_t) {
                size_t i = base;
                for (ssize_t j = 0; j < n; ++j) {
                    if (static_cast<unsigned char>(line[j]) > ' ')
                        dest[i++] = idx_to_base(base_to_idx(line[j]));
                }
                return i;
            });
        }
    }
    std::free(line);
    if (std::ferror(file.get())) throw std::runtime_error("Cannot read FASTA");
    if (result.name.empty()) throw std::out_of_range("Missing FASTA contig " + target_contig);
    if (result.seq.empty() || result.seq.size() > INT32_MAX)
        throw std::runtime_error("Invalid reference length");
    return result;
}

BamHeader read_bam_header(const std::string& bam_path) {
    Bgzf input(bam_path);
    if (std::memcmp(input.take(4), "BAM\1", 4)) corrupt();
    BamHeader hdr;
    int n = input.count();
    if (n) hdr.header_text.assign(reinterpret_cast<const char*>(input.take(n)), n);
    int refs = input.count();
    for (int i = 0; i < refs; ++i) {
        int len = input.count();
        if (len < 2) corrupt();
        const Byte* name = input.take(len);
        if (name[len - 1]) corrupt();
        std::string id(reinterpret_cast<const char*>(name), len - 1);
        hdr.contigs.push_back({std::move(id), input.count()});
    }
    hdr.first_record_voffset = input.tell();
    hdr.platform_from_header = platform_tag(hdr.header_text, hdr.header_platform);
    return hdr;
}

Platform infer_platform(const BamHeader& hdr, const std::vector<BamRecord>& sample_reads) {
    if (hdr.platform_from_header) return hdr.header_platform;
    if (sample_reads.empty()) return Platform::Illumina;
    std::vector<size_t> lengths;
    std::vector<double> error;
    lengths.reserve(sample_reads.size());
    error.reserve(sample_reads.size());
    for (const auto& r : sample_reads) {
        lengths.push_back(r.seq.size());
        int64_t changes = 0;
        for (uint32_t op : r.cigar) {
            switch (cigar_op(op)) {
                case CIGAR_I: case CIGAR_D: case CIGAR_X: case CIGAR_S: case CIGAR_H:
                    changes += cigar_len(op);
            }
        }
        error.push_back(static_cast<double>(changes) / std::max<size_t>(1, r.seq.size()));
    }
    auto median = [](auto& values) {
        auto mid = values.begin() + values.size() / 2;
        std::nth_element(values.begin(), mid, values.end());
        return *mid;
    };
    if (median(lengths) < 600) return Platform::Illumina;
    return median(error) < 0.008 ? Platform::HiFi : Platform::ONT;
}

namespace {

class IndexReader {
    FILE* file;
public:
    explicit IndexReader(FILE* f) : file(f) {}
    template<class T> T get() {
        Byte data[sizeof(T)];
        if (std::fread(data, 1, sizeof(T), file) != sizeof(T)) throw std::runtime_error("Short BAI");
        return little<T>(data);
    }
    int count() {
        int n = get<int32_t>();
        if (n < 0) throw std::runtime_error("Invalid BAI count");
        return n;
    }
    void skip(int64_t n) {
        if (fseeko(file, n, SEEK_CUR)) throw std::runtime_error("Invalid BAI offset");
    }
};

void merge_chunks(std::vector<BaiChunk>& chunks, bool nearby) {
    std::sort(chunks.begin(), chunks.end(), [](BaiChunk a, BaiChunk b) { return a.beg < b.beg; });
    size_t kept = 0;
    for (auto c : chunks) {
        if (c.end <= c.beg) continue;
        if (kept && (c.beg <= chunks[kept - 1].end ||
                     (nearby && (c.beg >> 16) <= (chunks[kept - 1].end >> 16) + 65536))) {
            chunks[kept - 1].end = std::max(chunks[kept - 1].end, c.end);
        } else {
            chunks[kept++] = c;
        }
    }
    chunks.resize(kept);
}

std::vector<BaiChunk> query(const BamIndex& idx, uint64_t first, int start, int end) {
    if (!idx.valid) return {{first, UINT64_MAX}};
    const auto& windows = idx.linear_ioffsets;
    size_t i = std::min<size_t>(windows.size(), (start >> 14) + 1);
    while (i && !windows[i - 1]) --i;
    if (i) first = std::max(first, windows[i - 1]);
    std::vector<BaiChunk> result;
    // BAI's six levels, each split into eight sub-bins at the next level.
    constexpr uint32_t base[] = {0, 1, 9, 73, 585, 4681};
    for (int level = 0; level < 6; ++level) {
        int shift = 29 - 3 * level;
        uint32_t lo = base[level] + (start >> shift);
        uint32_t hi = base[level] + ((end - 1) >> shift);
        auto it = std::lower_bound(idx.bins.begin(), idx.bins.end(), lo,
                                   [](const auto& b, uint32_t id) { return b.first < id; });
        for (; it != idx.bins.end() && it->first <= hi; ++it) {
            for (auto c : it->second) {
                if (c.end > first) result.push_back({std::max(c.beg, first), c.end});
            }
        }
    }
    merge_chunks(result, true);
    return result;
}

constexpr auto decoded_pairs = [] {
    constexpr char bases[] = "NACNGNNNTNNNNNNN";
    std::array<std::array<char, 2>, 256> pairs{};
    for (unsigned i = 0; i < 256; ++i) pairs[i] = {bases[i >> 4], bases[i & 15]};
    return pairs;
}();

bool decode_record(const Byte* data, unsigned size, int start, BamRecord& r) {
    r.flag = little<uint16_t>(data + 14);
    if (r.flag & 0xF04) return false;
    r.pos = little<int32_t>(data + 4);
    r.mapq = data[9];
    unsigned nc = little<uint16_t>(data + 12);
    unsigned len = little<uint32_t>(data + 16);
    if (!nc || !len || r.pos < 0) return false;
    unsigned offset = 32u + data[8];
    if (len > INT32_MAX || offset + nc * 4u + (len + 1) / 2 + len > size) corrupt();
    const Byte* ops = data + offset;
    const Byte* bases = ops + 4 * nc;
    const Byte* qual = bases + (len + 1) / 2;
    int64_t end = r.pos;
    uint64_t consumed = 0;
    r.cigar.resize(nc);
    for (unsigned i = 0; i < nc; ++i) {
        uint32_t op = little<uint32_t>(ops + 4 * i);
        r.cigar[i] = op;
        if (cigar_op(op) > CIGAR_X) corrupt();
        if (cigar_consumes_ref(cigar_op(op))) end += cigar_len(op);
        if (cigar_consumes_query(cigar_op(op))) consumed += cigar_len(op);
    }
    if (end > INT32_MAX || consumed != len) corrupt();
    r.ref_end = static_cast<int32_t>(end);
    if (r.ref_end <= start) return false;
    unsigned first = 0, last = nc;
    while (first < nc && cigar_op(r.cigar[first]) == CIGAR_H) ++first;
    while (last && cigar_op(r.cigar[last - 1]) == CIGAR_H) --last;
    if (first < nc && cigar_op(r.cigar[first]) == CIGAR_S) r.left_clip = cigar_len(r.cigar[first]);
    if (last && cigar_op(r.cigar[last - 1]) == CIGAR_S) r.right_clip = cigar_len(r.cigar[last - 1]);

    r.seq.resize_and_overwrite(len, [&](char* out, size_t) {
        for (unsigned j = 0; j < len / 2; ++j)
            std::memcpy(out + 2 * j, decoded_pairs[bases[j]].data(), 2);
        if (len & 1) out[len - 1] = decoded_pairs[bases[len / 2]][0];
        return len;
    });
    if (qual[0] != 255) r.qual.assign(qual, qual + len);
    return true;
}

void fill_missing_quality(BamRecord& r, Platform plat) {
    if (r.qual.empty())
        r.qual.assign(r.seq.size(), plat == Platform::HiFi ? 30 : plat == Platform::ONT ? 15 : 20);
}

template<class Accept>
void scan(Bgzf& input, BaiChunk range, bool indexed, int tid, int start, int end,
          Accept accept) {
    input.seek(range.beg);
    while (input.tell() < range.end) {
        const Byte* p = input.take(4, true);
        if (!p) break;
        int size = little<int32_t>(p);
        if (size < 32) corrupt();
        const Byte* data = input.take(size);
        int id = little<int32_t>(data);
        if (id != tid) {
            if (indexed || id > tid || id < 0) break;
            continue;
        }
        if (little<int32_t>(data + 4) >= end) break;
        BamRecord record;
        if (decode_record(data, size, start, record)) accept(std::move(record));
    }
}

void number_reads(TileReads& tile) {
    auto& rs = tile.reads;
    // Coordinate-sorted input only needs tie breaking within each position.
    auto less = [](const BamRecord& a, const BamRecord& b) {
        return std::tuple(a.pos, a.ref_end, a.flag, a.seq.size()) <
               std::tuple(b.pos, b.ref_end, b.flag, b.seq.size());
    };
    if (!std::is_sorted(rs.begin(), rs.end(), [](const auto& a, const auto& b) { return a.pos < b.pos; })) {
        std::stable_sort(rs.begin(), rs.end(), less);
    } else {
        for (auto first = rs.begin(); first != rs.end();) {
            auto last = first + 1;
            while (last != rs.end() && first->pos == last->pos) ++last;
            if (last - first > 1 && !std::is_sorted(first, last, less))
                std::stable_sort(first, last, less);
            first = last;
        }
    }
    for (size_t i = 0; i < rs.size(); ++i) rs[i].read_id = i;
}

}  // namespace

BamIndex load_bai(const std::string& bam_path, int target_tid) {
    if (target_tid < 0) return {};
    File file(std::fopen((bam_path + ".bai").c_str(), "rb"), std::fclose);
    if (!file && bam_path.ends_with(".bam"))
        file.reset(std::fopen((bam_path.substr(0, bam_path.size() - 4) + ".bai").c_str(), "rb"));
    if (!file) return {};
    BamIndex idx;
    try {
        IndexReader f(file.get());
        if (f.get<uint32_t>() != 0x01494142u || f.count() <= target_tid) return {};
        for (int tid = 0; tid <= target_tid; ++tid) {
            int bins = f.count();
            for (int b = 0; b < bins; ++b) {
                auto id = f.get<uint32_t>();
                int n = f.count();
                if (tid != target_tid || id == 37450) {
                    f.skip(16LL * n);
                    continue;
                }
                std::vector<BaiChunk> chunks;
                for (int j = 0; j < n; ++j)
                    chunks.push_back({f.get<uint64_t>(), f.get<uint64_t>()});
                merge_chunks(chunks, false);
                idx.bins.emplace_back(id, std::move(chunks));
            }
            int n = f.count();
            if (tid != target_tid) f.skip(8LL * n);
            else for (int j = 0; j < n; ++j) idx.linear_ioffsets.push_back(f.get<uint64_t>());
        }
    } catch (const std::runtime_error&) {
        return {};
    }
    std::sort(idx.bins.begin(), idx.bins.end(), [](const auto& a, const auto& b) {
        return a.first < b.first;
    });
    idx.valid = true;
    idx.target_tid = target_tid;
    return idx;
}

TileReads load_bam_tile(const std::string& bam_path, const BamHeader& hdr, const BamIndex& idx,
                        int target_tid, int32_t own_start, int32_t own_end,
                        int32_t fetch_start, int32_t fetch_end, Platform plat) {
    TileReads tile{own_start, own_end, fetch_start, fetch_end, {}};
    if (fetch_end <= fetch_start) return tile;
    if (idx.valid && idx.target_tid != target_tid) throw std::invalid_argument("BAI target mismatch");
    auto chunks = query(idx, hdr.first_record_voffset, std::max(0, fetch_start), fetch_end);
    if (chunks.empty()) return tile;
    Bgzf input(bam_path);
    for (auto c : chunks) {
        scan(input, c, idx.valid, target_tid, fetch_start, fetch_end, [&](BamRecord&& r) {
            fill_missing_quality(r, plat);
            tile.reads.push_back(std::move(r));
        });
    }
    number_reads(tile);
    return tile;
}

std::vector<TileReads> load_bam_all_tiles_streaming(
    const std::string& bam_path, const BamHeader& hdr, int target_tid,
    const std::vector<std::pair<int32_t, int32_t>>& tile_bounds, int32_t pad, Platform plat) {
    std::vector<TileReads> tiles;
    if (tile_bounds.empty()) return tiles;
    int length = hdr.contigs.at(target_tid).length;
    tiles.reserve(tile_bounds.size());
    for (auto [a, b] : tile_bounds) {
        int last = static_cast<int>(std::min<int64_t>(length, int64_t(b) + pad));
        tiles.push_back({a, b, std::max(0, a - pad), last, {}});
    }
    size_t first = 0;
    bool missing = false;
    Bgzf input(bam_path);
    scan(input, {hdr.first_record_voffset, UINT64_MAX}, false, target_tid,
         tiles.front().fetch_start, tiles.back().fetch_end, [&](BamRecord&& r) {
        missing |= r.qual.empty();
        while (first < tiles.size() && tiles[first].fetch_end <= r.pos) ++first;
        for (size_t i = first; i < tiles.size() && tiles[i].fetch_start < r.ref_end; ++i) {
            if (i + 1 < tiles.size() && tiles[i + 1].fetch_start < r.ref_end)
                tiles[i].reads.push_back(r);
            else tiles[i].reads.push_back(std::move(r));
        }
    });
    // If the caller supplied an unresolved header platform, wait until the
    // first nonempty sample is complete. Never overwrite observed qualities.
    bool infer = missing && !hdr.platform_from_header && plat == hdr.header_platform;
    for (auto& tile : tiles) {
        number_reads(tile);
        if (infer && !tile.reads.empty()) {
            plat = infer_platform(hdr, tile.reads);
            infer = false;
        }
        if (missing) for (auto& r : tile.reads) fill_missing_quality(r, plat);
    }
    return tiles;
}

}  // namespace crestcall
