#include "common.hpp"

#include <algorithm>
#include <cassert>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <dlfcn.h>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <string_view>
#include <tuple>

#ifndef _OPENMP
// The CLI uses its thread count only in the OpenMP loop directive.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunknown-pragmas"
#pragma GCC diagnostic ignored "-Wunused-parameter"
#endif
#define main crestcall_main
#include "main.cpp"
#undef main
#ifndef _OPENMP
#pragma GCC diagnostic pop
#endif

namespace fixture {
using namespace crestcall;
using namespace std::string_literals;

std::map<std::string, std::string> files;

// Seekable, independent streams for the CLI and each OpenMP worker.
FILE* open(const char* path, const char* mode) {
    if (*mode == 'w') {
        auto& data = files[path];
        data.assign(1 << 20, '\0');
        return fmemopen(data.data(), data.size(), mode);
    }
    auto it = std::as_const(files).find(path);
    if (it == files.end()) {
        errno = ENOENT;
        return nullptr;
    }
    return fmemopen(const_cast<char*>(it->second.data()), it->second.size(), mode);
}

void put(std::string& data, uint64_t n, int bytes = 4) {
    while (bytes--) {
        data.push_back(static_cast<char>(n));
        n >>= 8;
    }
}

std::string bgzf(std::string_view data, bool compress = false) {
    std::string raw;
    if (compress) {
        // Call through the real loader even in a --wrap=dlopen fallback test.
        auto loader = reinterpret_cast<decltype(&dlopen)>(dlsym(RTLD_DEFAULT, "dlopen"));
        if (void* lib = loader("libz.so.1", RTLD_LAZY)) {
            using Compress = int (*)(void*, unsigned long*, const void*, unsigned long, int);
            auto encode = reinterpret_cast<Compress>(dlsym(lib, "compress2"));
            unsigned long size = 2 * data.size() + 128;
            raw.resize(size);
            assert(encode && encode(raw.data(), &size, data.data(), data.size(), 6) == 0);
            raw = raw.substr(2, size - 6);  // strip wrapper and Adler-32
            dlclose(lib);
        }
    }
    if (raw.empty()) {
        raw.push_back(1);
        put(raw, data.size(), 2);
        put(raw, ~data.size(), 2);
        raw += data;
    }
    std::string b("\x1f\x8b\x08\x04\0\0\0\0\0\xff", 10);
    put(b, 11, 2);
    b += "XY\1\0zBC\2\0"s;  // optional subfield before BC
    assert(b.size() + 2 + raw.size() + 8 <= 65536);
    put(b, b.size() + 2 + raw.size() + 8 - 1, 2);
    b += raw;
    uint32_t crc = ~0u;
    for (unsigned char c : data) {
        crc ^= c;
        for (int i = 0; i < 8; ++i) crc = (crc >> 1) ^ (0xedb88320u & -(crc & 1));
    }
    put(b, ~crc);
    put(b, data.size());
    return b;
}

constexpr int length = 820000;

std::string header(const std::string& platform) {
    std::string h = "BAM\1";
    std::string text = "@HD\tVN:1.6\tSO:coordinate\n@RG\tID:sample";
    if (!platform.empty()) text += "\tPL:" + platform;
    text += "\tSM:T\n";
    put(h, text.size());
    h += text;
    put(h, 2);
    for (auto name : {"other"s, "chr20"s}) {
        put(h, name.size() + 1);
        h += name + '\0';
        put(h, length);
    }
    return h;
}

std::string encode(const BamRecord& r, int tid = 1) {
    std::string d;
    put(d, tid);
    put(d, r.pos);
    put(d, (r.mapq << 8) | 2);
    put(d, (uint32_t(r.flag) << 16) | r.cigar.size());
    put(d, r.seq.size());
    put(d, -1);
    put(d, -1);
    put(d, 0);
    d += "r\0"s;
    for (auto op : r.cigar) put(d, op);
    constexpr std::string_view codes = "=ACMGRSVTWYHKDBN";
    for (size_t i = 0; i < r.seq.size(); i += 2) {
        int b = codes.find(r.seq[i]) << 4;
        if (i + 1 < r.seq.size()) b |= codes.find(r.seq[i + 1]);
        d.push_back(static_cast<char>(b));
    }
    if (r.qual.empty()) d.append(r.seq.size(), '\xff');
    else d.append(reinterpret_cast<const char*>(r.qual.data()), r.qual.size());
    std::string out;
    put(out, d.size());
    return out + d;
}

std::string bai(const std::vector<std::pair<uint32_t, std::vector<BaiChunk>>>& bins,
                const std::vector<uint64_t>& offsets) {
    std::string idx = "BAI\1";
    put(idx, 2);
    put(idx, 1);
    put(idx, 0);
    put(idx, 1);
    put(idx, 5, 8);
    put(idx, 7, 8);
    put(idx, 1);
    put(idx, 3, 8);
    put(idx, bins.size() + 1);
    put(idx, 37450);
    put(idx, 2);
    idx.append(32, '\xff');
    for (const auto& [id, chunks] : bins) {
        put(idx, id);
        put(idx, chunks.size());
        for (const auto& c : chunks) {
            put(idx, c.beg, 8);
            put(idx, c.end, 8);
        }
    }
    put(idx, offsets.size());
    for (uint64_t off : offsets) put(idx, off, 8);
    return idx;
}

RefContig reference(int n = 1500) {
    std::mt19937 gen(745);
    RefContig ref{"chr20", {}};
    for (int i = 0; i < n; ++i) ref.seq += idx_to_base(gen() % 4);
    return ref;
}

BamRecord read(std::string seq, int start, int id = 0) {
    BamRecord r;
    r.seq = std::move(seq);
    r.qual.assign(r.seq.size(), 35);
    r.pos = start;
    r.ref_end = start + static_cast<int>(r.seq.size());
    r.flag = (id % 2) * 16;
    r.mapq = 60;
    r.cigar = {make_cigar(r.seq.size(), CIGAR_M)};
    r.read_id = id;
    return r;
}

char alt(char c, int offset = 1) {
    return idx_to_base((base_to_idx(c) + offset) % 4);
}

void test_io() {
    files["part1_ref"] = ">one comment\r\naCc gTRys\r\n>chr200\nca\n>chr20 info\nttc\nGnn\n";
    auto ref = load_reference("part1_ref");
    assert(ref.name == "chr20" && ref.seq == "TTCGNN");
    assert(load_reference("part1_ref", "one").seq == "ACCGTNNN");
    assert(load_reference("part1_ref", "chr200").seq == "CA");
    files["part1_ref"] = ">a\nAa\n>b\nTC\n";
    assert(load_reference("part1_ref").name == "a");
    bool missing = false;
    try { missing = load_reference("part1_ref", "absent").seq.empty(); }
    catch (const std::exception&) { missing = true; }
    assert(missing);

    for (auto [name, platform] : {std::pair{"Illumina", Platform::Illumina},
                                  {"paCbIO", Platform::HiFi}, {"CCS", Platform::HiFi},
                                  {"HIFI", Platform::HiFi}, {"ONT", Platform::ONT},
                                  {"Nanopore", Platform::ONT}, {"OXFORD", Platform::ONT}}) {
        auto h = bgzf(header(name), true);
        files["part1_b"] = h + bgzf("");
        const auto hdr = read_bam_header("part1_b");
        assert(hdr.contigs.size() == 2 && hdr.contigs[1].name == "chr20");
        assert(hdr.first_record_voffset == uint64_t(h.size()) << 16);
        assert(hdr.platform_from_header && infer_platform(hdr, {}) == platform);
    }
    auto r = read("=ACMGRSVTWYHKDBNACG", 16400);
    r.cigar = {make_cigar(3, CIGAR_H), make_cigar(2, CIGAR_S), make_cigar(5, CIGAR_EQ),
               make_cigar(2, CIGAR_I), make_cigar(4, CIGAR_D), make_cigar(3, CIGAR_N),
               make_cigar(1, CIGAR_X), make_cigar(8, CIGAR_M), make_cigar(1, CIGAR_S),
               make_cigar(2, CIGAR_H)};
    r.qual.clear();
    r.mapq = 0;
    auto h = header("");
    std::string initial = bgzf(h.substr(0, 12));
    std::string prior = h.substr(12) + encode(read("ACGT", 42), 0);
    auto second = read("TGCCA", 16400, 1);
    second.qual = {3, 18, 27, 31, 40};
    std::string stream = encode(r) + encode(second);
    for (int flag : {4, 256, 512, 1024, 2048}) {
        second.flag = flag;
        stream += encode(second);
    }
    stream += encode(read("TTAG", 16421));
    auto multi = read(std::string(65000, 'C'), 16440);
    stream += encode(multi);
    stream += encode(read("GACG", 83000));
    std::string b = initial + bgzf(prior + stream.substr(0, 2));
    const uint64_t first = (uint64_t(initial.size()) << 16) + prior.size();
    auto cut = stream.size() - encode(multi).size() - encode(read("GACG", 83000)).size();
    auto third = uint64_t(b.size()) << 16;
    b += bgzf(stream.substr(2, 65536), true);
    b += bgzf(stream.substr(65538), true);
    uint64_t end = uint64_t(b.size()) << 16;
    files["part1_io.bam"] = b + bgzf("");
    auto hdr = read_bam_header("part1_io.bam");
    assert(!hdr.platform_from_header && hdr.first_record_voffset == first - encode(read("ACGT", 42), 0).size());
    assert(!load_bai("part1_io.bam", 1).valid);
    // The first linear entry excludes the previous contig. Later windows are sparse.
    files["part1_io.bai"] = bai({{0, {{hdr.first_record_voffset, third + cut - 2}}},
                                 {585, {{first, end}}}, {4682, {{first, end}}}}, {first, 0, 0});
    auto idx = load_bai("part1_io.bam", 1);
    assert(idx.valid && idx.target_tid == 1 && idx.bins.size() == 3);
    assert(idx.linear_ioffsets.size() == 3 && idx.linear_ioffsets[0] == first);
    for (auto p : {Platform::Illumina, Platform::HiFi, Platform::ONT}) {
        auto all = load_bam_all_tiles_streaming("part1_io.bam", hdr, 1,
            {{16384, 16422}, {16422, 33000}, {33000, 60000}, {60000, 82000}}, 1, p);
        assert(all.size() == 4 && all[0].reads.size() == 3 && all[1].reads.size() == 2);
        assert(all[2].reads.size() == 1 && all[2].reads.front().seq == multi.seq);
        for ([[maybe_unused]] int threads : {1, 4}) {
#ifdef _OPENMP
            #pragma omp parallel for num_threads(threads)
#endif
            for (size_t j = 0; j < all.size(); ++j) {
                const auto& t = all[j];
                auto got = load_bam_tile("part1_io.bam", hdr, idx, 1,
                                         t.own_start, t.own_end, t.fetch_start, t.fetch_end, p);
                assert(got.reads.size() == t.reads.size());
                for (size_t i = 0; i < got.reads.size(); ++i) {
                    const auto& a = got.reads[i];
                    const auto& z = t.reads[i];
                    assert(a.pos == z.pos && a.ref_end == z.ref_end && a.qual == z.qual);
                    assert(a.seq == z.seq && a.cigar == z.cigar && a.mapq == z.mapq && a.flag == z.flag);
                    assert(a.left_clip == z.left_clip && a.right_clip == z.right_clip);
                    assert(i == a.read_id && i == z.read_id);
                }
            }
        }
        const auto& decoded = all[0].reads[1];
        assert(decoded.mapq == 0 && decoded.ref_end == 16421 && decoded.cigar == r.cigar);
        assert(decoded.left_clip == 2 && decoded.right_clip == 1);
        assert(decoded.seq == "NACNGNNNTNNNNNNNACG");
        int default_q = p == Platform::Illumina ? 20 : p == Platform::HiFi ? 30 : 15;
        assert(decoded.qual == std::vector<uint8_t>(r.seq.size(), default_q));
        assert(all[0].reads[0].qual == second.qual);
    }
    assert(infer_platform(hdr, {r, second, multi}) == Platform::Illumina);
    assert(infer_platform(hdr, {multi, multi, r}) == Platform::HiFi);
    multi.cigar = {make_cigar(1000, CIGAR_S), make_cigar(62000, CIGAR_M),
                   make_cigar(1000, CIGAR_X), make_cigar(1000, CIGAR_I)};
    assert(infer_platform(hdr, {multi, multi, r}) == Platform::ONT);
    for (size_t i : {0, 1, 2, 3, 12 + 5, 23}) {
        files["part1_bad"] = bgzf(h);
        // At offset 23, replace the first DEFLATE block type with the reserved type.
        files["part1_bad"][i] ^= i == 23 ? 6 : 1;
        bool rejected = false;
        try { (void)read_bam_header("part1_bad"); }
        catch (const std::exception&) { rejected = true; }
        assert(rejected);
    }
    // A rejected block must not poison the next stream on this worker.
    assert(read_bam_header("part1_io.bam").header_text == hdr.header_text);
}

TileReads reads_for(const RefContig& ref, int n = 24) {
    TileReads t{0, ref.length(), 0, ref.length(), {}};
    for (int i = 0; i < n; ++i) t.reads.push_back(read(ref.seq, 0, i));
    return t;
}

void mutate(TileReads& tile, int pos, int n, int first = 0, int offset = 1) {
    for (int i = first; i < first + n; ++i) {
        auto& base = tile.reads[i].seq[pos];
        base = alt(base, offset);
    }
}

void test_indel_window() {
    auto ref = reference(900);
    ref.seq.replace(98, 16, 16, 'A');
    ref.seq.replace(260, 20, 20, 'T');
    ref.seq.replace(600, 8, 8, 'C');
    auto t = reads_for(ref, 25);
    auto gap = [&](int id, int anchor, int len) {
        auto& r = t.reads[id];
        int cut = anchor + 1;
        if (len > 0) r.seq.insert(cut, len, r.seq[anchor]);
        else r.seq.erase(cut, -len);
        r.qual.resize(r.seq.size(), 35);
        r.cigar = {make_cigar(cut, CIGAR_M), make_cigar(std::abs(len), len > 0 ? CIGAR_I : CIGAR_D),
                   make_cigar(ref.length() - cut + std::min(len, 0), CIGAR_M)};
    };
    gap(0, 100, 1);
    gap(1, 102, 1);
    gap(2, 104, 1);   // Inclusive endpoints of a five-base homopolymer window.
    gap(3, 260, -12);
    gap(4, 262, -2);
    gap(5, 264, -2);  // Earlier deletion extends farther.
    for (int i = 6; i < 9; ++i) gap(i, 420, -1);
    gap(9, 600, 1);
    gap(10, 602, 1);
    gap(11, 605, 1);  // One base too far apart.
    auto& r = t.reads[12];
    r.seq.insert(731, "G");
    r.seq.erase(736, 1);
    r.cigar = {make_cigar(731, CIGAR_M), make_cigar(1, CIGAR_I), make_cigar(4, CIGAR_M),
               make_cigar(1, CIGAR_D), make_cigar(164, CIGAR_M)};
    for (auto p : {Platform::Illumina, Platform::HiFi, Platform::ONT}) {
        auto cfg = default_config(p);
        auto result = scan_tile_pileup(ref, t, p, cfg);
        const auto& a = result.active_regions;
        assert(a.size() == 3);
        assert(a[0].has_indel && a[0].has_homopolymer && a[0].core_start == 100 && a[0].core_end >= 105);
        assert(a[1].has_indel && a[1].core_start == 260 && a[1].core_end >= 273);
        assert(a[2].has_indel && a[2].core_start == 420 && a[2].core_end >= 422);
        cfg.min_indel_reads = 4;
        assert(scan_tile_pileup(ref, t, p, cfg).active_regions.empty());
    }
    t.reads.push_back(read(ref.seq, 0, 25));
    t.reads.push_back(read(ref.seq, 0, 26));
    auto ont = scan_tile_pileup(ref, t, Platform::ONT, default_config(Platform::ONT));
    for (const auto& region : ont.active_regions) assert(region.core_start != 100);
}

void test_isolated_high_af_snp() {
    auto ref = reference(150);
    ref.seq.replace(73, 5, "GTACG");
    auto t = reads_for(ref, 20);
    mutate(t, 75, 17);
    const auto p = Platform::Illumina;
    auto result = scan_tile_pileup(ref, t, p, default_config(p));
    assert(result.active_regions.empty() && result.fast_snp_calls.size() == 1);
    const auto& v = result.fast_snp_calls.front();
    assert(v.pos_1based == 76 && v.ad[0] == 3 && v.ad[1] == 17);
}

void test_snp_recovery() {
    auto ref = reference(300);
    ref.seq.replace(148, 5, "GTACG");
    auto t = reads_for(ref, 30);
    mutate(t, 150, 29);
    auto hom = scan_tile_pileup(ref, t, Platform::HiFi, default_config(Platform::HiFi));
    assert(hom.fast_snp_calls.size() == 1 && hom.active_regions.empty());
    const auto& v = hom.fast_snp_calls.front();
    assert(v.gt0 == 1 && v.gt1 == 1 && v.ad[0] == 1 && v.ad[1] == 29 && v.gq >= 25);

    // Only Illumina uses a nonzero error floor for 1/1.
    auto cfg = default_config(Platform::Illumina);
    auto marginal = reads_for(ref, 13);
    mutate(marginal, 150, 12);
    for (int i = 0; i < 12; ++i) marginal.reads[i].qual[150] = 12;
    auto floored = scan_tile_pileup(ref, marginal, Platform::Illumina, cfg);
    cfg.hom_error_floor = 0;
    auto no_floor = scan_tile_pileup(ref, marginal, Platform::Illumina, cfg);
    assert(floored.fast_snp_calls.size() == 1 && floored.fast_snp_calls.front().gt0 == 1);
    assert(no_floor.fast_snp_calls.size() == 1 && no_floor.fast_snp_calls.front().gt0 == 0);

    auto check_assembly = [&] {
        auto result = scan_tile_pileup(ref, t, Platform::Illumina, default_config(Platform::Illumina));
        assert(result.fast_snp_calls.empty() && result.active_regions.size() == 1);
        const auto& region = result.active_regions.front();
        assert(region.core_start == 150 && region.core_end == 151);
        assert(!region.has_indel && region.read_indices.size() == t.reads.size());
    };
    for (auto& r : t.reads) r.mapq = 17;
    check_assembly();
    t = reads_for(ref, 30);
    mutate(t, 150, 15);
    for (auto& r : t.reads) r.mapq = 12;
    check_assembly();
    for (auto& r : t.reads) r.mapq = 18;
    t.reads.back().mapq = 0;
    auto fast = scan_tile_pileup(ref, t, Platform::Illumina, default_config(Platform::Illumina));
    assert(fast.active_regions.empty() && fast.fast_snp_calls.size() == 1);
}

void test_pileup() {
    const auto p = Platform::Illumina;
    const auto cfg = default_config(p);
    auto ref = reference();
    for (int i : {150, 310, 480, 730, 900, 1100, 1400}) ref.seq.replace(i - 2, 5, "GTACG");
    auto t = reads_for(ref);
    auto scan = [&] { return scan_tile_pileup(ref, t, p, cfg); };
    auto hom_ref = scan();
    assert(hom_ref.fast_snp_calls.empty() && hom_ref.active_regions.empty());
    mutate(t, 150, 12);
    mutate(t, 310, 24);
    mutate(t, 480, 12);
    mutate(t, 480, 12, 12, 2);
    mutate(t, 730, 1);
    mutate(t, 900, 8);
    for (int i = 0; i < 8; ++i) t.reads[i].qual[900] = 3;
    mutate(t, 2, 8);
    auto result = scan();
    assert(result.active_regions.empty() && result.phase_hets.empty());
    const auto& v = result.fast_snp_calls;
    assert(v.size() == 3);
    assert(v[0].pos_1based == 151 && v[0].gt0 == 0 && v[0].gt1 == 1);
    assert(v[0].dp == 24 && v[0].ad[0] == 12 && v[0].ad[1] == 12);
    assert(v[0].ref == "A" && v[0].alts[0] == "C" && v[0].qual >= cfg.min_snp_qual);
    assert(v[1].pos_1based == 311 && v[1].gt0 == 1 && v[1].gt1 == 1);
    assert(v[2].pos_1based == 481 && v[2].gt0 == 1 && v[2].gt1 == 2);
    assert(v[2].alts.size() == 2 && v[2].ad[1] == 12 && v[2].ad[2] == 12);

    t = reads_for(ref);
    mutate(t, 150, 12);
    for (auto& r : t.reads) r.mapq = 5;
    assert(scan().fast_snp_calls.empty());
    for (auto& r : t.reads) r.mapq = r.read_id % 3 ? 0 : 60;
    assert(scan().fast_snp_calls.empty());
    t = reads_for(ref);
    for (auto& r : t.reads) if (!r.is_reverse()) r.seq[310] = 'C';
    assert(scan().fast_snp_calls.empty());

    ref.seq.replace(1100 - 32, 12, "AAAAAAAAAAAA");
    ref.seq.replace(1100 + 25, 18, "CATCATCATCATCATCAT");
    ref.seq.replace(1397, 8, "GGGGGGGG");
    t = reads_for(ref);
    mutate(t, 1400, 12);
    mutate(t, 480, 12);
    mutate(t, 515, 12);
    for (int i = 0; i < 5; ++i) {
        auto& r = t.reads[i];
        r.cigar = {make_cigar(151, CIGAR_M), make_cigar(2, CIGAR_I),
                   make_cigar(950, CIGAR_M), make_cigar(2, CIGAR_D),
                   make_cigar(397, CIGAR_M)};
        r.seq = ref.seq.substr(0, 151) + "GA" + ref.seq.substr(151, 950) + ref.seq.substr(1103);
    }
    for (int i = 5; i < 10; ++i) {
        auto& r = t.reads[i];
        r.cigar = {make_cigar(801, CIGAR_M), make_cigar(20, CIGAR_S)};
        r.seq.resize(821);
        r.qual.resize(821);
        r.right_clip = 20;
        r.ref_end = 801;
    }
    auto regions = scan();
    assert(regions.fast_snp_calls.empty() && regions.active_regions.size() == 5);
    const auto& a = regions.active_regions;
    assert(a[0].has_indel && a[0].start <= 120 && a[0].end >= 181);
    assert(a[1].core_start == 480 && a[1].core_end == 516);
    assert(a[2].has_softclip && a[2].start <= 800 && a[2].end > 800);
    assert(a[3].has_indel && a[3].start <= 1068 && a[3].end >= 1143);
    assert(a[3].read_indices.size() == 19 && a[4].has_homopolymer);
    for (const auto& region : a) {
        assert(std::is_sorted(region.read_indices.begin(), region.read_indices.end()));
        for (auto i : region.read_indices) {
            assert(t.reads[i].ref_end > region.start && t.reads[i].pos < region.end);
        }
    }
    t.own_start = 950;
    t.own_end = 1160;
    assert(scan().active_regions.size() == 1);

    t = reads_for(ref);
    for (int i = 200; i < 925; i += 25) mutate(t, i, 12);
    auto split = scan();
    assert(split.active_regions.size() >= 3 && split.fast_snp_calls.empty());
    int prev_end = -1;
    for (const auto& region : split.active_regions) {
        assert(region.end - region.start <= cfg.max_active_len && region.start < region.end);
        assert(region.start <= region.core_start && region.core_end <= region.end);
        assert(prev_end == -1 || region.start == prev_end);
        prev_end = region.end;
    }

    t = reads_for(ref);
    t.own_start = 400;
    t.own_end = 1000;
    mutate(t, 150, 12);
    mutate(t, 480, 12);
    mutate(t, 730, 7);
    mutate(t, 900, 17);
    for (int i = 0; i < 1; ++i) {
        auto& r = t.reads[i];
        r.cigar = {make_cigar(488, CIGAR_M), make_cigar(1, CIGAR_I), make_cigar(1012, CIGAR_M)};
        r.seq.insert(488, "G");
        r.qual.push_back(35);
    }
    auto lr = scan_tile_pileup(ref, t, Platform::HiFi, default_config(Platform::HiFi));
    assert(lr.phase_hets.size() == 3 && lr.phase_hets.front().pos == 150);
    assert(lr.active_regions.size() == 3 && lr.fast_snp_calls.empty());

    // A SNP outside the tile is usable for phasing but cannot be emitted.
    t = reads_for(ref, 16);
    t.own_start = 400;
    mutate(t, 150, 8);
    mutate(t, 480, 8);
    auto inside = scan_tile_pileup(ref, t, Platform::HiFi, default_config(Platform::HiFi));
    assert(inside.phase_hets.size() == 2 && inside.fast_snp_calls.size() == 1);
    assert(inside.fast_snp_calls.front().pos_1based == 481);
    auto strict = cfg;
    strict.min_snp_qual = 1000;
    assert(scan_tile_pileup(ref, t, p, strict).fast_snp_calls.empty());
}

void test_phase_window() {
    const auto cfg = default_config(Platform::HiFi);
    const auto ref = reference(600000);
    TileReads t{50000, 550000, 25000, 575000, {}};
    auto marker = [&](int pos, int depth, int n, int mq, bool both_strands = true) {
        for (int i = 0; i < depth; ++i) {
            auto r = read(ref.seq.substr(pos - 20, 41), pos - 20, t.reads.size());
            r.mapq = mq;
            if (pos == t.fetch_start && i % 2) r.seq[19] = alt(r.seq[19]);
            if (pos == t.fetch_end - 1 && i % 2) r.seq[21] = alt(r.seq[21]);
            if (i < n) {
                r.seq[20] = alt(r.seq[20]);
                if (!both_strands) r.flag = 0;
            }
            t.reads.push_back(std::move(r));
        }
    };
    marker(t.fetch_start, 50, 11, 15);
    marker(30000, 7, 4, 60, false);
    marker(34000, 4, 2, 60);  // Insufficient depth despite high-quality bases.
    marker(35000, 5, 3, 22);  // GQ between 18 and 20.
    marker(36000, 5, 3, 21);  // GQ below 18.
    marker(40000, 20, 10, 12);
    marker(41000, 20, 10, 11);
    marker(560000, 10, 6, 60, false);
    marker(t.fetch_end - 1, 50, 39, 15);
    auto scan = scan_tile_pileup(ref, t, Platform::HiFi, cfg);
    assert(scan.phase_hets.size() == 5 && scan.active_regions.empty() && scan.fast_snp_calls.empty());
    assert(scan.phase_hets[0].pos == t.fetch_start && scan.phase_hets[1].pos == 30000);
    assert(scan.phase_hets[2].pos == 35000 && scan.phase_hets[2].qual >= 18 && scan.phase_hets[2].qual < 20);
    assert(scan.phase_hets[3].pos == 40000 && scan.phase_hets[4].pos == t.fetch_end - 1);

    // Time only phasing on a full padded tile with 30x coverage and one marker per kb.
    t.reads.clear();
    std::vector<PhaseHet> hets;
    for (int pos = t.fetch_start + 500; pos < t.fetch_end; pos += 1000) {
        hets.push_back({pos, static_cast<uint8_t>(base_to_idx(ref.seq[pos])),
                        static_cast<uint8_t>(base_to_idx(alt(ref.seq[pos]))), 60});
    }
    for (int start = t.fetch_start; start < t.fetch_end; start += 500) {
        auto r = read(ref.seq.substr(start, 15000), start, t.reads.size());
        if (r.read_id % 2) {
            for (int pos = start; pos < r.ref_end; pos += 1000)
                r.seq[pos - start] = alt(r.seq[pos - start]);
        }
        t.reads.push_back(std::move(r));
    }
    auto start = std::chrono::steady_clock::now();
    phase_long_reads(ref, t, hets, Platform::HiFi, cfg);
    auto elapsed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start);
    assert(t.reads.front().hap_tag != 0 && t.reads[1].hap_tag != 0);
    assert(t.reads.front().hap_tag != t.reads[1].hap_tag);
    for (const auto& r : t.reads) assert(r.hap_tag == t.reads[r.read_id % 2].hap_tag);
    std::cout << "500 kb tile phasing, " << hets.size() << " markers, " << elapsed.count() << " ms\n";
}

void test_single_het_tag() {
    auto ref = reference(15000);
    ref.seq[7500] = 'A';
    for (auto p : {Platform::HiFi, Platform::ONT}) {
        auto t = reads_for(ref, 1);
        t.reads.front().qual[7500] = 18;
        phase_long_reads(ref, t, {{7500, 0, 1, 40}}, p, default_config(p));
        assert(t.reads.front().hap_tag != 0);
    }
}

void test_phasing() {
    constexpr int n = 15000;
    auto ref = reference(n);
    std::vector<PhaseHet> hets;
    for (int i = 0; i < 20; ++i) {
        int pos = 350 + i * 730;
        uint8_t base = base_to_idx(ref.seq[pos]);
        hets.push_back({pos, base, static_cast<uint8_t>((base + 1) % 4), 55.0f});
    }
    for (auto p : {Platform::HiFi, Platform::ONT}) {
        std::mt19937 gen(119);
        auto t = reads_for(ref, 200);
        for (auto& r : t.reads) {
            for (size_t j = 0; j < hets.size(); ++j) {
                if ((j % 3 == 0) != (r.read_id % 2 == 0)) {
                    r.seq[hets[j].pos] = idx_to_base(hets[j].alt_idx);
                }
            }
            for (char& base : r.seq) if (gen() % 100 < 3) base = alt(base, 1 + gen() % 3);
            if (r.read_id % 4 < 2) {
                r.seq.insert(2000, "TCA");
                r.seq.erase(9003, 3);
                r.cigar = {make_cigar(2000, CIGAR_M), make_cigar(3, CIGAR_I),
                           make_cigar(7000, CIGAR_M), make_cigar(3, CIGAR_D),
                           make_cigar(5997, CIGAR_M)};
            }
        }
        phase_long_reads(ref, t, hets, Platform::Illumina, default_config(Platform::Illumina));
        assert(!t.reads[0].hap_tag);
        auto start = std::chrono::steady_clock::now();
        phase_long_reads(ref, t, hets, p, default_config(p));
        auto elapsed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start);
        int matching = 0, flipped = 0;
        for (const auto& r : t.reads) {
            matching += r.hap_tag == 1 + r.read_id % 2;
            flipped += r.hap_tag == 2 - r.read_id % 2;
            assert(!r.hap_tag || r.hap_conf >= 0.50f);
        }
        int correct = std::max(matching, flipped);
        assert(correct >= 196);
        std::cout << (p == Platform::HiFi ? "HiFi" : "ONT") << " phasing " << correct
                  << "/200, " << elapsed.count() << " ms\n";
        for (auto& r : t.reads) r.mapq = 0;
        phase_long_reads(ref, t, hets, p, default_config(p));
        for (const auto& r : t.reads) assert(!r.hap_tag);
    }

    // Two disjoint components. A single high-weight vote cannot override a
    // conflict, but two agreeing votes can. A deletion skips the middle site.
    std::vector<PhaseHet> markers{{5,0,1,40}, {15,0,1,40}, {25,0,1,40}, {55,0,1,40}};
    TileReads blocks{0, 70, 0, 70, {}};
    for (int i = 0; i < 10; ++i) {
        auto r = read(std::string(30, i % 2 ? 'C' : 'A'), 0, i);
        if (i == 7 || i == 8) {
            r.seq[15] = i == 7 ? 'A' : 'C';
            r.qual[15] = 10;
            if (i == 7) r.qual[25] = 0;
        }
        if (i == 9) {
            r.cigar = {make_cigar(10, CIGAR_M), make_cigar(8, CIGAR_D), make_cigar(12, CIGAR_M)};
            r.seq.resize(22);
            r.qual.resize(22);
        }
        blocks.reads.push_back(std::move(r));
    }
    blocks.reads.push_back(read(std::string(15, 'A'), 50, 10));
    blocks.reads.push_back(read(std::string(15, 'C'), 50, 11));
    blocks.reads.push_back(read(std::string(15, 'C'), 50, 12));
    blocks.reads[10].mapq = 15;
    blocks.reads[12].mapq = 14;
    blocks.reads[8].qual[5] = blocks.reads[8].qual[25] = 15;
    phase_long_reads(ref, blocks, markers, Platform::HiFi, default_config(Platform::HiFi));
    const auto& tagged = blocks.reads;
    assert(!tagged[7].hap_tag && tagged[8].hap_tag == tagged[0].hap_tag);
    assert(tagged[8].hap_tag && tagged[8].hap_conf == 0.50f);
    assert(tagged[9].hap_tag && tagged[9].hap_tag == tagged[1].hap_tag);
    assert(tagged[10].hap_tag && tagged[11].hap_tag && tagged[10].hap_tag != tagged[11].hap_tag);
    assert(!tagged[12].hap_tag && tagged[12].hap_conf == 0);
    auto prior = tagged[10].hap_tag;
    phase_long_reads(ref, blocks, {}, Platform::HiFi, default_config(Platform::HiFi));
    assert(tagged[10].hap_tag == prior);
}

std::vector<std::string> fields(const std::string& s, char delim) {
    std::istringstream in(s);
    std::vector<std::string> v;
    for (std::string item; std::getline(in, item, delim);) v.push_back(item);
    return v;
}

std::string run_cli(std::string threads) {
    std::string name = "crestcall", bam = "part1_cli.bam", fa = "part1_fa", out = "part1_out";
    char* argv[]{name.data(), bam.data(), fa.data(), out.data(), threads.data(), nullptr};
    assert(crestcall_main(5, argv) == 0);
    return files.at(out).c_str();
}

void test_main() {
    auto ref = reference(length);
    const std::vector<int> positions = {5000, 249999, 250000, 400000, 510000, 755000};
    for (int pos : positions) ref.seq.replace(pos - 2, 5, "GTACG");
    files["part1_fa"] = ">other\nGTTT\n>chr20\n" + ref.seq + "\n";
    std::string bam = header("");
    uint64_t first = bam.size();
    for (int pos : positions) {
        if (pos == 250000) continue;
        for (int i = 0; i < 20; ++i) {
            auto r = read(ref.seq.substr(pos - 70, 150), pos - 70, i);
            if (i < 10) {
                r.seq[70] = 'C';
                if (pos == 249999) r.seq[71] = 'T';
            }
            bam += encode(r);
        }
    }
    std::string blocks;
    for (size_t i = 0; i < bam.size(); i += 4096)
        blocks += bgzf(std::string_view(bam).substr(i, 4096), true);
    files["part1_cli.bam"] = blocks + bgzf("");
    files["part1_cli.bam.bai"] = bai({{0, {{first, uint64_t(blocks.size()) << 16}}}}, {first});
    const auto single = run_cli("1");
    assert(single == run_cli("4"));
    files.erase("part1_cli.bam.bai");
    assert(single == run_cli("4"));
    assert(single.starts_with("##fileformat=VCFv4.2\n"));
    assert(single.contains("##contig=<ID=chr20,length=820000>\n"));
    assert(single.contains("##FILTER=<ID=PASS,Description="));
    for (auto f : {"GT,Number=1,Type=String", "GQ,Number=1,Type=Integer",
                   "DP,Number=1,Type=Integer", "AD,Number=R,Type=Integer"}) {
        assert(single.contains("##FORMAT=<ID="s + f + ",Description=\""));
    }
    bool columns = false;
    size_t n = 0;
    for (const auto& line : fields(single, '\n')) {
        if (line.starts_with("##")) continue;
        if (!columns) {
            assert(line == "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE");
            columns = true;
            continue;
        }
        auto f = fields(line, '\t');
        assert(f.size() == 10 && f[0] == "chr20" && f[2] == "." && f[7] == ".");
        int pos = std::stoi(f[1]) - 1;
        assert(pos == positions.at(n++) && f[3] == ref.seq.substr(pos, 1));
        assert(f[6] == "PASS" && f[8] == "GT:GQ:DP:AD" && std::stod(f[5]) > 0);
        auto sample = fields(f[9], ':');
        assert(sample.size() == 4 && std::stoi(sample[1]) > 0 && sample[2] == "20");
        if (pos == 250000) {
            assert(sample[0] == "1|2" && sample[3] == "0,10,10" && f[4] == "T,G");
        } else {
            assert(sample[0] == "0/1" && sample[3] == "10,10" && f[4] == "C");
        }
        if (pos == 249999 || pos == 250000) assert(std::stod(f[5]) == 71.5);
    }
    assert(columns && n == positions.size());
    files["part1_fa"] = ">unshared\nAA\n>other\nAGCT\n";
    assert(run_cli("1").contains("##contig=<ID=other,length=4>"));
    std::cout << "VCF 4.2, " << n << " calls, indexed 1/4 threads and streaming identical\n";

    // With no PL or qualities, the first nonempty tile determines the fill
    // quality. Real measurements that happen to equal the default survive.
    files["part1_fa"] = ">chr20\n" + ref.seq + "\n";
    bam = header("");
    for (int i = 0; i < 12; ++i) {
        auto r = read(ref.seq.substr(399500, 2000), 399500, i);
        if (i < 6) {
            r.seq[500] = 'C';
            r.seq[800] = alt(r.seq[800]);
            r.seq[820] = alt(r.seq[820]);
        }
        if (i % 3 == 0) r.qual.assign(2000, 20);
        else r.qual.clear();
        bam += encode(r);
    }
    files["part1_cli.bam"] = bgzf(bam, true) + bgzf("");
    files["part1_cli.bam.bai"] = bai({{0, {{first, bam.size()}}}}, {first});
    auto inferred = run_cli("4");
    assert(inferred.contains("chr20\t400001\t.\tA\tC\t"));
    files.erase("part1_cli.bam.bai");
    assert(inferred == run_cli("1"));
}
}  // namespace fixture

extern "C" FILE* fopen(const char* path, const char* mode) {
    if (std::strncmp(path, "part1_", 6) == 0) return fixture::open(path, mode);
    return fopen64(path, mode);
}

// Optional linker flag -Wl,--wrap=dlopen exercises the portable decoder.
extern "C" void* __wrap_dlopen(const char*, int) { return nullptr; }

namespace crestcall {
HaplotypeEval evaluate_active_region(const RefContig&, const TileReads& tile,
                                     const ActiveRegion& region, Platform plat, const CallConfig& cfg) {
    if (plat == Platform::HiFi) {
        assert(tile.own_start == 0 && tile.own_end == cfg.tile_size);
        assert(tile.fetch_start == 0 && tile.fetch_end == cfg.tile_size + cfg.tile_pad);
    }
    HaplotypeEval e;
    e.total_depth = static_cast<int>(region.read_indices.size());
    e.mq0_count = tile.own_start;
    return e;
}

std::vector<VariantRecord> call_region_variants(const RefContig& ref, const ActiveRegion& region,
                                               const HaplotypeEval& e, Platform plat, const CallConfig&) {
    if (plat == Platform::HiFi) return {};
    assert(region.start < 249999 && region.end > 250000 && e.total_depth == 20);
    std::vector<VariantRecord> out;
    for (int pos : {250000, 249999}) {
        VariantRecord v;
        v.pos_1based = pos + 1;
        v.ref = ref.seq.substr(pos, 1);
        v.alts = {"C"};
        v.qual = 41;
        v.dp = 20;
        v.gq = 55;
        v.ad = {10, 10, 0};
        if (pos == 250000) {
            v.alts = {"T", "G"};
            v.gt0 = 1;
            v.gt1 = 2;
            v.phased = true;
            v.ad = {0, 10, 10};
        }
        out.push_back(v);
        v.qual = (pos < 250000) == (e.mq0_count == 0) ? 71.5 : 95;
        out.push_back(v);
    }
    for (int i = 0; i < 10; ++i) {
        VariantRecord v;
        v.pos_1based = 249980 + i;
        v.ref = ref.seq.substr(v.pos_1based - 1, 1);
        v.alts = {"AA"};
        v.qual = 99;
        switch (i) {
            case 0: v.pos_1based = 0; break;
            case 1: v.ref = "N"; break;
            case 2: v.alts.clear(); break;
            case 3: v.alts = {""}; break;
            case 4: v.alts = {v.ref}; break;
            case 5: v.alts = {"A?"}; break;
            case 6: v.gt1 = 2; break;
            case 7: v.is_pass = false; break;
            case 8: v.alts = {"AA", "AA"}; break;
            case 9: v.qual = NAN; break;
        }
        out.push_back(v);
    }
    return out;
}
}  // namespace crestcall

int main() {
    fixture::test_io();
    fixture::test_pileup();
    fixture::test_indel_window();
    fixture::test_isolated_high_af_snp();
    fixture::test_snp_recovery();
    fixture::test_phase_window();
    fixture::test_single_het_tag();
    fixture::test_phasing();
    fixture::test_main();
    std::cout << "Part 1 tests passed\n";
}
