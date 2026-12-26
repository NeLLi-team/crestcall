#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace crestcall {

enum class Platform : uint8_t {
    Illumina = 0,
    HiFi = 1,
    ONT = 2,
};

// Standard BAM CIGAR operation codes (op = (len << 4) | code).
constexpr uint32_t CIGAR_M = 0;
constexpr uint32_t CIGAR_I = 1;
constexpr uint32_t CIGAR_D = 2;
constexpr uint32_t CIGAR_N = 3;
constexpr uint32_t CIGAR_S = 4;
constexpr uint32_t CIGAR_H = 5;
constexpr uint32_t CIGAR_P = 6;
constexpr uint32_t CIGAR_EQ = 7;
constexpr uint32_t CIGAR_X = 8;

inline constexpr uint32_t cigar_len(uint32_t op) noexcept { return op >> 4; }
inline constexpr uint32_t cigar_op(uint32_t op) noexcept { return op & 0xFu; }
inline constexpr uint32_t make_cigar(uint32_t len, uint32_t op) noexcept {
    return (len << 4) | (op & 0xFu);
}

inline constexpr bool cigar_consumes_query(uint32_t op_code) noexcept {
    return op_code == CIGAR_M || op_code == CIGAR_I || op_code == CIGAR_S ||
           op_code == CIGAR_EQ || op_code == CIGAR_X;
}
inline constexpr bool cigar_consumes_ref(uint32_t op_code) noexcept {
    return op_code == CIGAR_M || op_code == CIGAR_D || op_code == CIGAR_N ||
           op_code == CIGAR_EQ || op_code == CIGAR_X;
}

// Base encoding: A=0, C=1, G=2, T=3, N/other=4.
inline constexpr int8_t base_to_idx(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

inline constexpr char idx_to_base(int idx) noexcept {
    constexpr char kBases[5] = {'A', 'C', 'G', 'T', 'N'};
    return (idx >= 0 && idx < 4) ? kBases[idx] : 'N';
}

struct RefContig {
    std::string name;
    std::string seq;  // Uppercase A/C/G/T/N
    int32_t length() const noexcept { return static_cast<int32_t>(seq.size()); }
};

struct BamContig {
    std::string name;
    int32_t length = 0;
};

struct BamHeader {
    std::string header_text;
    std::vector<BamContig> contigs;
    Platform header_platform = Platform::Illumina;
    bool platform_from_header = false;
    uint64_t first_record_voffset = 0;  // BGZF virtual file offset of first BAM record
};

struct BaiChunk {
    uint64_t beg = 0;  // BGZF virtual file offset
    uint64_t end = 0;
};

struct BamIndex {
    bool valid = false;
    int target_tid = -1;
    std::vector<uint64_t> linear_ioffsets;  // 16384-bp windows
    // Minimal bin map: bin_id -> sorted non-overlapping BGZF chunks
    std::vector<std::pair<uint32_t, std::vector<BaiChunk>>> bins;
};

struct BamRecord {
    int32_t pos = 0;          // 0-based leftmost mapped reference coordinate
    int32_t ref_end = 0;      // 0-based exclusive mapped reference end
    uint32_t read_id = 0;     // Deterministic per-tile ordinal
    uint16_t flag = 0;
    uint8_t mapq = 0;
    uint8_t hap_tag = 0;      // 0 = unphased, 1 = HP1, 2 = HP2
    float hap_conf = 0.0f;    // Phasing confidence in [0, 1]
    int32_t left_clip = 0;    // Leading soft-clip bases
    int32_t right_clip = 0;   // Trailing soft-clip bases
    std::string seq;          // Uppercase A/C/G/T/N
    std::vector<uint8_t> qual;// Raw Phred scores [0..93], same length as seq
    std::vector<uint32_t> cigar;

    bool is_reverse() const noexcept { return (flag & 0x10u) != 0; }
    bool is_paired() const noexcept { return (flag & 0x1u) != 0; }
    bool is_proper_pair() const noexcept { return (flag & 0x2u) != 0; }
};

struct TileReads {
    int32_t own_start = 0;    // 0-based inclusive tile ownership start
    int32_t own_end = 0;      // 0-based exclusive tile ownership end
    int32_t fetch_start = 0;  // Padded fetch start
    int32_t fetch_end = 0;    // Padded fetch end
    std::vector<BamRecord> reads;
};

struct PhaseHet {
    int32_t pos = 0;          // 0-based reference position
    uint8_t ref_idx = 4;      // 0..3
    uint8_t alt_idx = 4;      // 0..3
    float qual = 0.0f;
};

struct ActiveRegion {
    int32_t start = 0;        // 0-based inclusive padded region start
    int32_t end = 0;          // 0-based exclusive padded region end
    int32_t core_start = 0;   // 0-based unpadded trigger start
    int32_t core_end = 0;     // 0-based unpadded trigger end
    bool has_indel = false;
    bool has_softclip = false;
    bool has_homopolymer = false;
    std::vector<uint32_t> read_indices;  // Indices into TileReads::reads
};

struct VariantRecord {
    int32_t pos_1based = 1;
    std::string ref;
    std::vector<std::string> alts;  // 1 or 2 uppercase alleles, distinct from ref
    uint8_t gt0 = 0;                // 0=ref, 1=alt0, 2=alt1 (gt0 <= gt1 when unphased)
    uint8_t gt1 = 1;
    bool phased = false;
    double qual = 0.0;
    int32_t gq = 0;
    int32_t dp = 0;
    std::array<int32_t, 3> ad{0, 0, 0};  // ref, alt0, alt1 depths
    bool is_pass = true;
};

struct TilePileupResult {
    std::vector<VariantRecord> fast_snp_calls;
    std::vector<ActiveRegion> active_regions;
    std::vector<PhaseHet> phase_hets;
};

struct ReadEvalMeta {
    uint32_t tile_read_idx = 0;
    uint8_t mapq = 0;
    uint8_t hap_tag = 0;      // 0, 1, or 2
    float hap_conf = 0.0f;
    float weight = 1.0f;      // MAPQ/quality-derived likelihood weight
    bool is_reverse = false;
    bool spans_region = false;
};

struct HaplotypeEval {
    std::vector<std::string> haplotypes;  // haplotypes[0] is ALWAYS ref[region.start..region.end)
    std::vector<ReadEvalMeta> reads;      // Subsampled/selected reads evaluated in this region
    // Row-major natural log-likelihoods: ll[r * haplotypes.size() + h] = log P(read_r | hap_h)
    std::vector<double> log_liks;
    int32_t total_depth = 0;
    int32_t mq0_count = 0;
};

struct CallConfig {
    int32_t tile_size = 250000;
    int32_t tile_pad = 1000;
    int min_mapq = 1;
    int min_baseq = 10;
    int min_alt_reads = 2;
    int min_indel_reads = 2;
    double min_snp_af = 0.14;
    double min_indel_af = 0.12;
    int max_region_depth = 80;
    int max_haplotypes = 8;
    int active_pad = 30;
    int max_active_len = 360;
    double snp_prior = 1e-3;
    double indel_prior = 1.2e-4;
    double switch_error = 0.025;
    double min_snp_qual = 12.0;
    double min_indel_qual = 12.0;
    double overdispersion = 0.85;  // Likelihood damping factor for correlated errors
    double hom_error_floor = 0.015;  // Per-read stutter/contamination floor for homozygous genotypes
    double hp_gap_open_base = 1e-4;
    double hp_gap_open_slope = 1e-3;
    double gap_extend = 0.12;
};

inline CallConfig default_config(Platform plat) noexcept {
    CallConfig c;
    if (plat == Platform::Illumina) {
        c.tile_size = 250000;
        c.tile_pad = 1000;
        c.min_mapq = 1;
        c.min_baseq = 12;
        c.min_alt_reads = 2;
        c.min_indel_reads = 2;
        c.min_snp_af = 0.13;
        c.min_indel_af = 0.11;
        c.active_pad = 30;
        c.max_region_depth = 90;
        c.max_haplotypes = 8;
        c.overdispersion = 0.90;
        c.hom_error_floor = 0.012;
        c.hp_gap_open_base = 1.5e-4;
        c.hp_gap_open_slope = 8.0e-4;
        c.gap_extend = 0.15;
        c.min_snp_qual = 13.0;
        c.min_indel_qual = 12.0;
    } else if (plat == Platform::HiFi) {
        c.tile_size = 500000;
        c.tile_pad = 25000;
        c.min_mapq = 1;
        c.min_baseq = 10;
        c.min_alt_reads = 2;
        c.min_indel_reads = 2;
        c.min_snp_af = 0.14;
        c.min_indel_af = 0.14;
        c.active_pad = 35;
        c.max_region_depth = 72;
        c.max_haplotypes = 10;
        c.overdispersion = 0.84;
        c.hom_error_floor = 0.025;
        c.hp_gap_open_base = 4.0e-4;
        c.hp_gap_open_slope = 4.5e-3;
        c.gap_extend = 0.20;
        c.min_snp_qual = 13.0;
        c.min_indel_qual = 13.0;
    } else {  // ONT R10.4.1 SUP
        c.tile_size = 500000;
        c.tile_pad = 25000;
        c.min_mapq = 1;
        c.min_baseq = 8;
        c.min_alt_reads = 2;
        c.min_indel_reads = 2;
        c.min_snp_af = 0.15;
        c.min_indel_af = 0.14;
        c.active_pad = 40;
        c.max_region_depth = 72;
        c.max_haplotypes = 10;
        c.overdispersion = 0.78;
        c.hom_error_floor = 0.030;
        c.hp_gap_open_base = 1.0e-3;
        c.hp_gap_open_slope = 4.5e-3;
        c.gap_extend = 0.22;
        c.min_snp_qual = 13.0;
        c.min_indel_qual = 10.0;
    }
    return c;
}

// ---- Part 1: bam_io.cpp (Codex) ----
RefContig load_reference(const std::string& ref_path, const std::string& target_contig = "");
BamHeader read_bam_header(const std::string& bam_path);
Platform infer_platform(const BamHeader& hdr, const std::vector<BamRecord>& sample_reads);
BamIndex load_bai(const std::string& bam_path, int target_tid);
TileReads load_bam_tile(const std::string& bam_path, const BamHeader& hdr, const BamIndex& idx,
                        int target_tid, int32_t own_start, int32_t own_end,
                        int32_t fetch_start, int32_t fetch_end, Platform plat);
std::vector<TileReads> load_bam_all_tiles_streaming(
    const std::string& bam_path, const BamHeader& hdr, int target_tid,
    const std::vector<std::pair<int32_t, int32_t>>& tile_bounds, int32_t pad, Platform plat);

// ---- Part 1: pileup_phase.cpp (Codex) ----
TilePileupResult scan_tile_pileup(const RefContig& ref, const TileReads& tile,
                                  Platform plat, const CallConfig& cfg);
void phase_long_reads(const RefContig& ref, TileReads& tile,
                      const std::vector<PhaseHet>& hets, Platform plat, const CallConfig& cfg);

// ---- Part 2: haplotype_hmm.cpp (Claude) ----
HaplotypeEval evaluate_active_region(const RefContig& ref, const TileReads& tile,
                                     const ActiveRegion& region, Platform plat,
                                     const CallConfig& cfg);

// ---- Part 2: genotype_vcf.cpp (Claude) ----
void normalize_variant(const RefContig& ref, VariantRecord& v);
std::vector<VariantRecord> call_region_variants(const RefContig& ref, const ActiveRegion& region,
                                                const HaplotypeEval& eval, Platform plat,
                                                const CallConfig& cfg);

}  // namespace crestcall
