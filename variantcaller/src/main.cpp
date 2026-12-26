#include "common.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <tuple>

namespace crestcall {
namespace {

std::pair<RefContig, int> match_reference(const std::string& path, const BamHeader& hdr) {
    auto ref = load_reference(path);
    for (size_t i = 0; i < hdr.contigs.size(); ++i)
        if (hdr.contigs[i].name == ref.name) return {std::move(ref), static_cast<int>(i)};

    // The preferred FASTA contig was absent from the alignment dictionary.
    // Search FASTA order once, even if the dictionary contains many decoys.
    std::unique_ptr<FILE, int (*)(FILE*)> input(std::fopen(path.c_str(), "rb"), std::fclose);
    if (!input) throw std::runtime_error("Cannot reopen FASTA");
    char* line = nullptr;
    size_t capacity = 0;
    int tid = -1;
    while (tid < 0 && ::getline(&line, &capacity, input.get()) >= 0) {
        if (line[0] != '>') continue;
        std::string_view name(line + 1);
        name = name.substr(0, name.find_first_of(" \t\r\n"));
        for (size_t i = 0; i < hdr.contigs.size(); ++i) {
            if (name == hdr.contigs[i].name) {
                tid = static_cast<int>(i);
                break;
            }
        }
    }
    std::free(line);
    if (tid < 0) throw std::runtime_error("No shared FASTA and BAM contig");
    return {load_reference(path, hdr.contigs[tid].name), tid};
}

bool valid_call(const RefContig& ref, const VariantRecord& v) {
    if (!v.is_pass || v.pos_1based < 1 || v.pos_1based > ref.length() || v.ref.empty() ||
        v.ref.size() > ref.seq.size() - (v.pos_1based - 1) ||
        ref.seq.compare(v.pos_1based - 1, v.ref.size(), v.ref) != 0 ||
        v.alts.empty() || v.alts.size() > 2 || v.gt0 > v.alts.size() || v.gt1 > v.alts.size() ||
        (!v.gt0 && !v.gt1) || !std::isfinite(v.qual) || v.qual < 0 || v.dp < 0 || v.gq < 0 ||
        v.ad[0] < 0) return false;
    for (size_t i = 0; i < v.alts.size(); ++i) {
        const auto& a = v.alts[i];
        if (a.empty() || a == v.ref || (i && a == v.alts[0]) ||
            a.find_first_not_of("ACGTN") != std::string::npos || v.ad[i + 1] < 0) return false;
    }
    return true;
}

std::vector<VariantRecord> process_tile(const RefContig& ref, TileReads& tile, Platform plat,
                                        const CallConfig& cfg) {
    auto scan = scan_tile_pileup(ref, tile, plat, cfg);
    phase_long_reads(ref, tile, scan.phase_hets, plat, cfg);
    auto calls = std::move(scan.fast_snp_calls);
    for (const auto& region : scan.active_regions) {
        auto eval = evaluate_active_region(ref, tile, region, plat, cfg);
        auto variants = call_region_variants(ref, region, eval, plat, cfg);
        for (auto& v : variants) calls.push_back(std::move(v));
    }
    std::erase_if(calls, [&](const VariantRecord& v) {
        return v.pos_1based <= tile.own_start || v.pos_1based > tile.own_end || !valid_call(ref, v);
    });
    return calls;
}

void write_vcf(const std::string& path, const RefContig& ref,
               std::vector<std::vector<VariantRecord>>& tiles) {
    std::vector<VariantRecord> calls;
    size_t size = 0;
    for (const auto& tile : tiles) size += tile.size();
    calls.reserve(size);
    for (auto& tile : tiles)
        std::move(tile.begin(), tile.end(), std::back_inserter(calls));
    std::stable_sort(calls.begin(), calls.end(), [](const auto& a, const auto& b) {
        auto x = std::tie(a.pos_1based, a.ref);
        auto y = std::tie(b.pos_1based, b.ref);
        return x == y ? a.qual > b.qual : x < y;
    });
    calls.erase(std::unique(calls.begin(), calls.end(), [](const auto& a, const auto& b) {
        return a.pos_1based == b.pos_1based && a.ref == b.ref;
    }), calls.end());

    std::unique_ptr<FILE, int (*)(FILE*)> file(std::fopen(path.c_str(), "wb"), std::fclose);
    if (!file) throw std::runtime_error("Cannot open VCF output");
    FILE* out = file.get();
    std::fprintf(out,
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=%s,length=%d>\n"
        "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n"
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n"
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths in REF,ALT order\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n",
        ref.name.c_str(), ref.length());
    for (const auto& v : calls) {
        std::fprintf(out, "%s\t%d\t.\t%s\t%s", ref.name.c_str(), v.pos_1based,
                     v.ref.c_str(), v.alts[0].c_str());
        if (v.alts.size() == 2) std::fprintf(out, ",%s", v.alts[1].c_str());
        std::fprintf(out, "\t%.2f\tPASS\t.\tGT:GQ:DP:AD\t%d%c%d:%d:%d:%d,%d",
                     v.qual, v.gt0, v.phased ? '|' : '/', v.gt1, v.gq, v.dp, v.ad[0], v.ad[1]);
        if (v.alts.size() == 2) std::fprintf(out, ",%d", v.ad[2]);
        std::fputc('\n', out);
    }
    if (std::ferror(out) || std::fclose(file.release()) != 0)
        throw std::runtime_error("Failed to write VCF");
}

void run(const std::string& bam, const std::string& fasta, const std::string& out, int threads) {
    auto hdr = read_bam_header(bam);
    auto [ref, tid] = match_reference(fasta, hdr);
    const auto index = load_bai(bam, tid);
    Platform plat = hdr.header_platform;
    auto cfg = default_config(plat);
    auto tile_bounds = [&] {
        std::vector<std::pair<int32_t, int32_t>> bounds;
        for (int64_t start = 0; start < ref.length(); start += cfg.tile_size)
            bounds.emplace_back(start, std::min<int64_t>(ref.length(), start + cfg.tile_size));
        return bounds;
    };
    auto bounds = tile_bounds();

    auto fetch = [&](int i) {
        auto [start, end] = bounds[i];
        return load_bam_tile(bam, hdr, index, tid, start, end, std::max(0, start - cfg.tile_pad),
                             std::min<int64_t>(ref.length(), int64_t(end) + cfg.tile_pad), plat);
    };
    int sample_idx = -1;
    TileReads sample;
    std::vector<TileReads> streamed;
    if (!hdr.platform_from_header) {
        if (!index.valid)
            streamed = load_bam_all_tiles_streaming(bam, hdr, tid, bounds, cfg.tile_pad, plat);
        for (size_t i = 0; i < bounds.size(); ++i) {
            if (index.valid) sample = fetch(i);
            const auto& reads = index.valid ? sample.reads : streamed[i].reads;
            if (reads.empty()) continue;
            auto inferred = infer_platform(hdr, reads);
            if (inferred == plat) {
                if (index.valid) sample_idx = i;
            } else {
                // The provisional tiles have the wrong ownership and phasing margins.
                plat = inferred;
                cfg = default_config(plat);
                bounds = tile_bounds();
                streamed.clear();
            }
            break;
        }
    }
    if (!index.valid && streamed.empty())
        streamed = load_bam_all_tiles_streaming(bam, hdr, tid, bounds, cfg.tile_pad, plat);

    const int count = static_cast<int>(bounds.size());
    std::vector<std::vector<VariantRecord>> results(count);
    std::vector<std::exception_ptr> failures(count);
    #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int i = 0; i < count; ++i) {
        try {
            TileReads tile;
            if (!index.valid) tile = std::move(streamed[i]);
            else if (i == sample_idx) tile = std::move(sample);
            else tile = fetch(i);
            results[i] = process_tile(ref, tile, plat, cfg);
        } catch (...) {
            failures[i] = std::current_exception();
        }
    }
    for (const auto& error : failures) if (error) std::rethrow_exception(error);
    write_vcf(out, ref, results);
}

}  // namespace
}  // namespace crestcall

int main(int argc, char** argv) {
    if (argc != 5) {
        std::fprintf(stderr, "Usage: crestcall <reads.bam> <ref.fa> <out.vcf> <threads>\n");
        return 2;
    }
    int threads = 0;
    std::string_view value(argv[4]);
    const char* end = value.data() + value.size();
    auto parsed = std::from_chars(value.data(), end, threads);
    if (parsed.ec != std::errc{} || parsed.ptr != end || threads <= 0) {
        std::fprintf(stderr, "Thread count must be a positive integer\n");
        return 2;
    }
    try {
        crestcall::run(argv[1], argv[2], argv[3], threads);
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "crestcall: %s\n", e.what());
        return 1;
    }
}
