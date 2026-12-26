// Active-region evaluation: read slicing, candidate haplotype generation, pair-HMM likelihoods.
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <queue>
#include <string_view>
#include <tuple>

namespace crestcall {
namespace {

constexpr int kEvalClip = 25;       // Soft-clip overhang scored by the pair-HMM
constexpr int kAssemblyClip = 100;  // Soft-clip overhang fed to the assembler
constexpr int kFlank = 20;          // Extra reference on each side for assembly (< smallest k)
constexpr int kMaxHapGrowth = 300;
constexpr double kFragmentWeight = 0.2;  // Ranking weight of evidence for part of a haplotype
constexpr float kNegInf = -1e30f;

// ---------------------------------------------------------------------------------------------
// Read slicing
// ---------------------------------------------------------------------------------------------

struct Slice {
    uint32_t tile_idx = 0;
    int32_t qbeg = 0;    // Query slice [qbeg, qend), including retained clip bases
    int32_t qend = 0;
    int32_t diag_l = 0;  // (window-relative ref position) - (slice position) at the slice start
    int32_t diag_r = 0;  // Same quantity at the slice end
    bool span_l = false;
    bool span_r = false;
    // First CIGAR op that overlaps the window, for resuming the walk.
    uint32_t op = 0;
    int32_t op_rpos = 0;
    int32_t op_qpos = 0;

    bool spans() const noexcept { return span_l && span_r; }
    int32_t len() const noexcept { return qend - qbeg; }
};

// Locate the part of `rec` aligned to [lo, hi). Insertions exactly on a window edge are excluded.
// With `cap_to_window`, clip overhang never extends past the window edge implied by the alignment.
bool locate_slice(const BamRecord& rec, int32_t lo, int32_t hi, int32_t max_clip,
                  bool cap_to_window, Slice& s) {
    constexpr uint32_t kRefMask = 0x18Du;    // M D N = X
    constexpr uint32_t kQueryMask = 0x193u;  // M I S = X
    const auto n = static_cast<uint32_t>(rec.cigar.size());
    if (rec.pos >= hi) return false;
    int32_t rp = rec.pos, qp = 0;
    uint32_t i = 0;
    for (; i < n; ++i) {
        const uint32_t op = cigar_op(rec.cigar[i]);
        const auto len = static_cast<int32_t>(cigar_len(rec.cigar[i]));
        const int32_t rinc = len & -static_cast<int32_t>((kRefMask >> op) & 1u);
        if (rinc > 0 && rp + rinc > lo) break;
        rp += rinc;
        qp += len & -static_cast<int32_t>((kQueryMask >> op) & 1u);
    }
    if (i == n || rp >= hi) return false;
    s.op = i;
    s.op_rpos = rp;
    s.op_qpos = qp;
    s.span_l = rec.pos <= lo;
    if (s.span_l) {
        s.qbeg = cigar_consumes_query(cigar_op(rec.cigar[i])) ? qp + (lo - rp) : qp;
        s.diag_l = 0;
    } else {
        int32_t clip = std::min(max_clip, qp);
        if (cap_to_window) clip = std::min(clip, rec.pos - lo);
        s.qbeg = qp - clip;
        s.diag_l = rec.pos - lo - clip;
    }
    s.span_r = false;
    int32_t tail_clip = 0;
    for (; i < n; ++i) {
        const uint32_t op = cigar_op(rec.cigar[i]);
        const auto len = static_cast<int32_t>(cigar_len(rec.cigar[i]));
        const bool cr = cigar_consumes_ref(op), cq = cigar_consumes_query(op);
        if (cr && rp + len >= hi) {
            s.qend = cq ? qp + (hi - rp) : qp;
            s.span_r = true;
            break;
        }
        if (op == CIGAR_S) {
            tail_clip = len;
            break;
        }
        if (cr) rp += len;
        if (cq) qp += len;
    }
    if (s.span_r) {
        s.diag_r = (hi - lo) - (s.qend - s.qbeg);
    } else {
        int32_t clip = std::min(max_clip, tail_clip);
        if (cap_to_window) clip = std::min(clip, hi - rp);
        s.qend = qp + clip;
        s.diag_r = (rp - lo) - (qp - s.qbeg);
    }
    return s.qend > s.qbeg;
}

// Deterministic stratified sampling. Candidates are ordered by (HP, strand) and picked with an even
// stride, so every stratum keeps its proportion. Partial reads get at most a quarter of the budget
// when spanning reads can fill the rest.
std::vector<Slice> select_reads(const TileReads& tile, const ActiveRegion& region,
                                const CallConfig& cfg) {
    std::vector<Slice> span, partial;
    span.reserve(region.read_indices.size());
    for (const uint32_t idx : region.read_indices) {
        const BamRecord& rec = tile.reads[idx];
        if (rec.mapq < cfg.min_mapq) continue;
        Slice s;
        s.tile_idx = idx;
        if (!locate_slice(rec, region.start, region.end, kEvalClip, true, s)) continue;
        (s.spans() ? span : partial).push_back(s);
    }
    const auto budget = static_cast<size_t>(std::max(1, cfg.max_region_depth));
    if (span.size() + partial.size() > budget) {
        const auto key = [&](const Slice& s) {
            const BamRecord& r = tile.reads[s.tile_idx];
            return r.hap_tag * 2 + (r.is_reverse() ? 1 : 0);
        };
        const auto thin = [&](std::vector<Slice>& v, size_t keep) {
            if (v.size() <= keep) return;
            std::stable_sort(v.begin(), v.end(),
                             [&](const Slice& a, const Slice& b) { return key(a) < key(b); });
            std::vector<Slice> out;
            out.reserve(keep);
            for (size_t k = 0; k < keep; ++k) out.push_back(v[(2 * k + 1) * v.size() / (2 * keep)]);
            v.swap(out);
        };
        const size_t partial_keep =
            std::min(partial.size(), std::max(budget / 4, budget - std::min(budget, span.size())));
        thin(partial, partial_keep);
        thin(span, budget - partial_keep);
    }
    span.insert(span.end(), partial.begin(), partial.end());
    std::sort(span.begin(), span.end(),
              [](const Slice& a, const Slice& b) { return a.tile_idx < b.tile_idx; });
    return span;
}

// ---------------------------------------------------------------------------------------------
// Candidate haplotypes
// ---------------------------------------------------------------------------------------------

struct Candidate {
    std::string seq;
    double score = 0.0;
};

class CandidatePool {
public:
    explicit CandidatePool(std::string_view ref_win) : ref_(ref_win) {}

    void add(std::string_view seq, double score) {
        if (seq == ref_ || seq.size() < 5 || seq.find('N') != std::string_view::npos) return;
        for (Candidate& c : items_) {
            if (c.seq == seq) {
                c.score += score;
                return;
            }
        }
        items_.push_back({std::string(seq), score});
    }

    bool empty() const noexcept { return items_.empty(); }

    // Best-scoring candidates first; ties broken by sequence so the order is deterministic.
    std::vector<Candidate> take(size_t n) {
        std::sort(items_.begin(), items_.end(), [](const Candidate& a, const Candidate& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.seq.size() != b.seq.size()) return a.seq.size() < b.seq.size();
            return a.seq < b.seq;
        });
        if (items_.size() > n) items_.resize(n);
        return std::move(items_);
    }

private:
    std::string_view ref_;
    std::vector<Candidate> items_;
};

// Source A: exact spanning slices.
void add_exact_slices(const TileReads& tile, const std::vector<Slice>& slices, CandidatePool& pool) {
    struct Group {
        std::string_view seq;
        int total = 0;
        std::array<int, 3> hp{0, 0, 0};
        std::array<int, 2> strand{0, 0};
    };
    std::vector<Group> groups;
    std::array<int, 3> hp_total{0, 0, 0};
    for (const Slice& s : slices) {
        if (!s.spans()) continue;
        const BamRecord& r = tile.reads[s.tile_idx];
        const std::string_view seq(r.seq.data() + s.qbeg, static_cast<size_t>(s.len()));
        auto it = std::find_if(groups.begin(), groups.end(),
                               [&](const Group& g) { return g.seq == seq; });
        if (it == groups.end()) it = groups.insert(groups.end(), Group{seq, 0, {}, {}});
        const int hp = r.hap_tag <= 2 ? r.hap_tag : 0;
        ++it->total;
        ++it->hp[static_cast<size_t>(hp)];
        ++it->strand[r.is_reverse() ? 1 : 0];
        ++hp_total[static_cast<size_t>(hp)];
    }
    for (const Group& g : groups) {
        if (g.total < 2) continue;
        double score = g.total;
        if (g.strand[0] > 0 && g.strand[1] > 0) score += 1.0;
        pool.add(g.seq, score);
    }
    // Phase-group mode: the most frequent slice of each haplotype.
    for (size_t hp = 1; hp <= 2; ++hp) {
        if (hp_total[hp] < 3) continue;
        const Group* mode = nullptr;
        for (const Group& g : groups) {
            if (g.hp[hp] >= 2 && (mode == nullptr || g.hp[hp] > mode->hp[hp])) mode = &g;
        }
        if (mode != nullptr) pool.add(mode->seq, mode->hp[hp]);
    }
}

// Source D: per phase group (0 = unphased, 3 = all reads), the columnwise consensus of the spanning
// slices that share a modal or the median length. The median stays on the true length when stutter
// spreads the reads over many lengths. Slices of equal length line up apart from substitutions, so
// the vote removes random base errors and does not depend on how the aligner split an indel.
void add_length_consensus(const TileReads& tile, const std::vector<Slice>& slices, std::string_view ref_win,
                          CandidatePool& pool) {
    struct LengthCount {
        int32_t len;
        int count;
    };
    std::vector<LengthCount> lengths;
    std::vector<std::array<int, 4>> votes;
    std::string consensus;
    for (int group = 0; group < 4; ++group) {
        const auto member = [&](const Slice& s) {
            const int hp = tile.reads[s.tile_idx].hap_tag;
            return s.spans() && (group == 3 || (hp <= 2 ? hp : 0) == group);
        };
        lengths.clear();
        int total = 0;
        for (const Slice& s : slices) {
            if (!member(s)) continue;
            ++total;
            const auto it = std::find_if(lengths.begin(), lengths.end(), [&](const LengthCount& c) { return c.len == s.len(); });
            if (it == lengths.end()) {
                lengths.push_back({s.len(), 1});
            } else {
                ++it->count;
            }
        }
        std::sort(lengths.begin(), lengths.end(), [](const LengthCount& a, const LengthCount& b) {
            return a.count != b.count ? a.count > b.count : a.len < b.len;
        });
        const auto emit = [&](int32_t len, double score) {
            votes.assign(static_cast<size_t>(len), {0, 0, 0, 0});
            for (const Slice& s : slices) {
                if (!member(s) || s.len() != len) continue;
                const BamRecord& r = tile.reads[s.tile_idx];
                for (size_t i = 0; i < votes.size(); ++i) {
                    const size_t q = static_cast<size_t>(s.qbeg) + i;
                    const int b = base_to_idx(r.seq[q]);
                    if (b < 4) votes[i][static_cast<size_t>(b)] += r.qual[q] + 1;
                }
            }
            consensus.resize(votes.size());
            for (size_t i = 0; i < votes.size(); ++i) {
                const auto top = std::max_element(votes[i].begin(), votes[i].end());
                consensus[i] = *top > 0 ? idx_to_base(static_cast<int>(top - votes[i].begin())) : 'N';
                // Columns match reference positions only when the length is unchanged.
                if (votes.size() != ref_win.size()) continue;
                const int rb = base_to_idx(ref_win[i]);
                if (rb < 4 && votes[i][static_cast<size_t>(rb)] == *top) consensus[i] = ref_win[i];
            }
            pool.add(consensus, score);
        };
        size_t emitted = 0;
        for (; emitted < std::min<size_t>(2, lengths.size()); ++emitted) {
            const auto [len, count] = lengths[emitted];
            if (count < 2 || (emitted == 1 && group != 0 && count < 0.25 * total)) break;
            emit(len, count + 2.0);
        }
        if (total < 4) continue;
        std::vector<LengthCount> by_len = lengths;
        std::sort(by_len.begin(), by_len.end(), [](const LengthCount& a, const LengthCount& b) { return a.len < b.len; });
        size_t mid = 0;
        for (int seen = by_len[0].count; seen < (total + 1) / 2; seen += by_len[mid].count) ++mid;
        const auto [median, count] = by_len[mid];
        const auto done = lengths.begin() + static_cast<std::ptrdiff_t>(emitted);
        const bool is_new = std::none_of(lengths.begin(), done, [&](const LengthCount& c) { return c.len == median; });
        if (is_new && count >= 2) emit(median, count + 1.5);
    }
}

// Source C: alleles read off the CIGARs, left-aligned within the window.
enum AlleleType : uint8_t { kIns = 0, kDel = 1, kSnp = 2 };

struct Allele {
    int32_t pos = 0;  // Window-relative; an insertion goes before this base
    AlleleType type = kSnp;
    int32_t len = 1;
    std::string seq;  // SNP base or inserted sequence
    int count = 0;
    std::array<int, 3> hp{0, 0, 0};
    int next = -1;  // Next allele at the same position
    bool strong = false;
};

class AlleleTable {
public:
    AlleleTable(const TileReads& tile, const ActiveRegion& region, std::string_view ref_win,
                const std::vector<Slice>& slices, const CallConfig& cfg)
        : ref_(ref_win), head_(ref_win.size() + 1, -1), read_begin_{0} {
        const auto width = ref_win.size() + 1;
        for (auto& c : cover_) c.assign(width, 0);
        for (const Slice& s : slices) {
            collect(tile.reads[s.tile_idx], s, region.start, region.end, cfg);
            read_begin_.push_back(static_cast<uint32_t>(read_alleles_.size()));
        }
        for (auto& c : cover_) {
            for (size_t j = 1; j < width; ++j) c[j] += c[j - 1];
        }
        for (Allele& a : alleles_) {
            const auto p = static_cast<size_t>(a.pos);
            const int depth = cover_[0][p] + cover_[1][p] + cover_[2][p];
            a.strong = a.count >= 2 && a.count >= 0.08 * depth;
            for (size_t h = 1; h <= 2; ++h) a.strong |= a.hp[h] >= 2 && a.hp[h] >= 0.20 * cover_[h][p];
        }
    }

    void add_candidates(const std::vector<Slice>& slices, CandidatePool& pool) const {
        std::vector<int> strong;
        for (size_t i = 0; i < alleles_.size(); ++i) {
            if (alleles_[i].strong) strong.push_back(static_cast<int>(i));
        }
        if (strong.empty()) return;

        // Denoised read haplotypes: each read's strong alleles only. This covers co-occurring
        // pairs and larger linked groups with their true joint support.
        // A partial read shows only a fragment of its haplotype, so it ranks well below a full one.
        struct AlleleSet {
            std::vector<int> ids;
            int reads = 0;
            double score = 0.0;
        };
        std::vector<AlleleSet> sets;
        std::vector<int> cur;
        for (size_t r = 0; r < slices.size(); ++r) {
            cur.clear();
            for (uint32_t k = read_begin_[r]; k < read_begin_[r + 1]; ++k) {
                if (alleles_[static_cast<size_t>(read_alleles_[k])].strong) cur.push_back(read_alleles_[k]);
            }
            if (cur.empty()) continue;
            auto it = std::find_if(sets.begin(), sets.end(), [&](const AlleleSet& a) { return a.ids == cur; });
            if (it == sets.end()) it = sets.insert(sets.end(), AlleleSet{cur, 0, 0.0});
            ++it->reads;
            it->score += slices[r].spans() ? 1.0 : kFragmentWeight;
        }
        for (const AlleleSet& a : sets) {
            if (a.reads >= 2) pool.add(splice(a.ids), a.score);
        }

        // Consensus per phase group, and over all reads. Within a phase group, a third of the reads is
        // enough for the leading allele at a position, because stutter splits the support of a real indel.
        for (size_t group = 0; group < 3; ++group) {
            cur.clear();
            int best_cover = 0;
            for (const int id : strong) {
                const Allele& a = alleles_[static_cast<size_t>(id)];
                const auto p = static_cast<size_t>(a.pos);
                const int n = group == 0 ? a.count : a.hp[group];
                const int d = group == 0 ? cover_[0][p] + cover_[1][p] + cover_[2][p] : cover_[group][p];
                if (d >= 3 && (2 * n > d || (group > 0 && 3 * n >= d && leads(id, group)))) {
                    cur.push_back(id);
                    best_cover = std::max(best_cover, d);
                }
            }
            if (!cur.empty()) pool.add(splice(cur), best_cover);
        }

        for (const int id : strong) pool.add(splice({id}), kFragmentWeight * alleles_[static_cast<size_t>(id)].count);
    }

private:
    // True when no other allele at the same position has more support in the phase group. Ties go to
    // the allele seen first, so that two competing alleles are never spliced together.
    bool leads(int id, size_t group) const {
        const Allele& a = alleles_[static_cast<size_t>(id)];
        for (int o = head_[static_cast<size_t>(a.pos)]; o >= 0; o = alleles_[static_cast<size_t>(o)].next) {
            const int n = alleles_[static_cast<size_t>(o)].hp[group];
            if (n > a.hp[group] || (n == a.hp[group] && o < id)) return false;
        }
        return true;
    }

    void record(Allele a, size_t hp) {
        int id = head_[static_cast<size_t>(a.pos)];
        while (id >= 0) {
            const Allele& b = alleles_[static_cast<size_t>(id)];
            if (b.type == a.type && b.len == a.len && b.seq == a.seq) break;
            id = b.next;
        }
        if (id < 0) {
            id = static_cast<int>(alleles_.size());
            a.next = head_[static_cast<size_t>(a.pos)];
            head_[static_cast<size_t>(a.pos)] = id;
            alleles_.push_back(std::move(a));
        }
        Allele& b = alleles_[static_cast<size_t>(id)];
        ++b.count;
        ++b.hp[hp];
        read_alleles_.push_back(id);
    }

    void collect(const BamRecord& rec, const Slice& s, int32_t lo, int32_t hi, const CallConfig& cfg) {
        const size_t hp = rec.hap_tag <= 2 ? rec.hap_tag : 0;
        const int32_t cov_lo = std::max(rec.pos, lo) - lo;
        const int32_t cov_hi = (s.span_r ? hi : std::min(hi, rec.ref_end)) - lo;
        if (cov_hi > cov_lo) {
            ++cover_[hp][static_cast<size_t>(cov_lo)];
            --cover_[hp][static_cast<size_t>(cov_hi)];
        }
        int32_t rp = s.op_rpos, qp = s.op_qpos;
        for (uint32_t i = s.op; i < rec.cigar.size() && rp < hi; ++i) {
            const uint32_t op = cigar_op(rec.cigar[i]);
            const auto len = static_cast<int32_t>(cigar_len(rec.cigar[i]));
            const bool cr = cigar_consumes_ref(op), cq = cigar_consumes_query(op);
            if (cr && cq) {
                const int32_t from = std::max(rp, lo), to = std::min(rp + len, hi);
                const char* q = rec.seq.data() + qp - rp;
                const char* t = ref_.data() - lo;
                for (int32_t p = from; op != CIGAR_EQ && p < to; ++p) {
                    if (q[p] == t[p] || q[p] == 'N' || rec.qual[static_cast<size_t>(qp + p - rp)] < cfg.min_baseq) continue;
                    record({p - lo, kSnp, 1, std::string(1, q[p])}, hp);
                }
            } else if (op == CIGAR_I && rp > lo) {
                Allele a{rp - lo, kIns, len, rec.seq.substr(static_cast<size_t>(qp), static_cast<size_t>(len))};
                while (a.pos > 0 && a.seq.back() == ref_[static_cast<size_t>(a.pos - 1)]) {
                    std::rotate(a.seq.begin(), a.seq.end() - 1, a.seq.end());
                    --a.pos;
                }
                record(std::move(a), hp);
            } else if (op == CIGAR_D && rp >= lo && rp + len <= hi) {
                int32_t p = rp - lo;
                while (p > 0 && ref_[static_cast<size_t>(p - 1)] == ref_[static_cast<size_t>(p + len - 1)]) --p;
                record({p, kDel, len, {}}, hp);
            }
            if (cr) rp += len;
            if (cq) qp += len;
        }
        // Left-alignment can reorder alleles, so restore canonical order for set comparison.
        std::sort(read_alleles_.begin() + read_begin_.back(), read_alleles_.end());
    }

    std::string splice(std::vector<int> ids) const {
        std::sort(ids.begin(), ids.end(), [&](int a, int b) {
            const Allele &x = alleles_[static_cast<size_t>(a)], &y = alleles_[static_cast<size_t>(b)];
            return std::pair(x.pos, x.type) < std::pair(y.pos, y.type);
        });
        std::string out;
        out.reserve(ref_.size() + 32);
        int32_t cur = 0, last_ins = -1;
        for (const int id : ids) {
            const Allele& a = alleles_[static_cast<size_t>(id)];
            if (a.pos < cur || (a.type == kIns && a.pos == last_ins)) continue;  // Conflicting allele
            out.append(ref_, static_cast<size_t>(cur), static_cast<size_t>(a.pos - cur));
            cur = a.pos;
            if (a.type == kIns) {
                out += a.seq;
                last_ins = a.pos;
            } else {
                out += a.seq;
                cur += a.len;
            }
        }
        out.append(ref_, static_cast<size_t>(cur), std::string_view::npos);
        return out;
    }

    std::string_view ref_;
    std::vector<int> head_;
    std::vector<Allele> alleles_;
    std::vector<int> read_alleles_;     // Flat allele-id lists
    std::vector<uint32_t> read_begin_;  // Offsets into read_alleles_ per slice
    std::array<std::vector<int>, 3> cover_;
};

// Source B: local De Bruijn graph.
class DeBruijnGraph {
public:
    using Kmer = unsigned __int128;

    explicit DeBruijnGraph(int k) : k_(k), mask_((Kmer{1} << (2 * k)) - 1), slots_(8192, -1) {}

    // Returns false when the reference window itself repeats a k-mer.
    bool add_reference(std::string_view ref) {
        if (static_cast<int>(ref.size()) <= k_) return false;
        Kmer km = 0;
        int prev = -1;
        for (size_t i = 0; i < ref.size(); ++i) {
            const int b = base_to_idx(ref[i]);
            if (b > 3) return false;
            km = ((km << 2) | static_cast<Kmer>(b)) & mask_;
            if (static_cast<int>(i) + 1 < k_) continue;
            const size_t before = nodes_.size();
            const int node = find_or_add(km);
            if (nodes_.size() == before) return false;
            if (prev >= 0) nodes_[static_cast<size_t>(prev)].ref_out = static_cast<int8_t>(b);
            prev = node;
        }
        sink_ = prev;
        return true;
    }

    void add_read(const char* seq, const uint8_t* qual, int len, int min_q) {
        Kmer km = 0;
        int run = 0, prev = -1;
        for (int i = 0; i < len; ++i) {
            const int b = base_to_idx(seq[i]);
            if (b > 3 || qual[i] < min_q) {
                run = 0;
                prev = -1;
                continue;
            }
            km = ((km << 2) | static_cast<Kmer>(b)) & mask_;
            if (++run < k_) continue;
            int node = -1;
            if (prev >= 0) {
                Node& p = nodes_[static_cast<size_t>(prev)];
                ++p.out[static_cast<size_t>(b)];
                node = p.to[static_cast<size_t>(b)];
            }
            if (node < 0) {
                node = find_or_add(km);
                if (prev >= 0) nodes_[static_cast<size_t>(prev)].to[static_cast<size_t>(b)] = node;
            }
            prev = node;
        }
    }

    bool has_cycle(int min_support) const {
        std::vector<uint8_t> state(nodes_.size(), 0);
        std::vector<std::pair<int, int>> stack{{0, 0}};
        state[0] = 1;
        while (!stack.empty()) {
            auto& [node, b] = stack.back();
            if (b == 4 || node == sink_) {
                state[static_cast<size_t>(node)] = 2;
                stack.pop_back();
                continue;
            }
            const int next = edge(node, b++, min_support);
            if (next < 0) continue;
            if (state[static_cast<size_t>(next)] == 1) return true;
            if (state[static_cast<size_t>(next)] == 0) {
                state[static_cast<size_t>(next)] = 1;
                stack.emplace_back(next, 0);
            }
        }
        return false;
    }

    // Best-first enumeration of source-to-sink paths. Emits (path sequence, weakest alt edge).
    template <class Emit>
    void enumerate(std::string_view ref, int min_support, size_t max_paths, Emit&& emit) const {
        struct Partial {
            double logp;
            uint32_t order;
            int node;
            int support;
            std::string seq;
            bool operator<(const Partial& o) const {
                return logp != o.logp ? logp < o.logp : order > o.order;
            }
        };
        const size_t max_len = ref.size() + kMaxHapGrowth;
        std::priority_queue<Partial> heap;
        uint32_t order = 0;
        size_t paths = 0;
        heap.push({0.0, order++, 0, 1 << 20, std::string(ref.substr(0, static_cast<size_t>(k_)))});
        for (int expansions = 0; !heap.empty() && expansions < 400 && paths < max_paths; ++expansions) {
            Partial p = heap.top();
            heap.pop();
            while (p.node != sink_ && p.seq.size() < max_len) {
                const Node& nd = nodes_[static_cast<size_t>(p.node)];
                std::array<int, 4> bases{};
                int n = 0;
                double total = 0.0;
                for (int b = 0; b < 4; ++b) {
                    if (edge(p.node, b, min_support) < 0) continue;
                    bases[static_cast<size_t>(n++)] = b;
                    total += nd.out[static_cast<size_t>(b)] + 0.5;
                }
                if (n == 0) break;
                for (int x = 1; x < n; ++x) {
                    const int b = bases[static_cast<size_t>(x)];
                    Partial q{p.logp + std::log((nd.out[static_cast<size_t>(b)] + 0.5) / total), order++,
                              edge(p.node, b, min_support), alt_support(nd, b, p.support), p.seq};
                    q.seq.push_back(idx_to_base(b));
                    heap.push(std::move(q));
                }
                const int b = bases[0];
                if (n > 1) {
                    // Re-queue so the globally best partial path is always expanded first.
                    p.logp += std::log((nd.out[static_cast<size_t>(b)] + 0.5) / total);
                }
                p.support = alt_support(nd, b, p.support);
                p.node = edge(p.node, b, min_support);
                p.seq.push_back(idx_to_base(b));
                if (n > 1) {
                    p.order = order++;
                    heap.push(std::move(p));
                    p.node = -1;
                    break;
                }
            }
            if (p.node == sink_) {
                ++paths;
                emit(std::string_view(p.seq), p.support);
            }
        }
    }

private:
    struct Node {
        Kmer key = 0;
        std::array<int, 4> to{-1, -1, -1, -1};
        std::array<int, 4> out{0, 0, 0, 0};
        int8_t ref_out = -1;
    };

    static int alt_support(const Node& nd, int b, int cur) {
        return b == nd.ref_out ? cur : std::min(cur, nd.out[static_cast<size_t>(b)]);
    }

    int edge(int node, int b, int min_support) const {
        const Node& nd = nodes_[static_cast<size_t>(node)];
        // Reference nodes are created first and in order, so the reference successor is node + 1.
        if (b == nd.ref_out) return node + 1;
        return nd.out[static_cast<size_t>(b)] >= min_support ? nd.to[static_cast<size_t>(b)] : -1;
    }

    static size_t hash(Kmer k) {
        uint64_t x = static_cast<uint64_t>(k) ^ (static_cast<uint64_t>(k >> 64) * 0x9E3779B97F4A7C15ull);
        x = (x ^ (x >> 31)) * 0xBF58476D1CE4E5B9ull;
        return static_cast<size_t>(x ^ (x >> 29));
    }

    int find_or_add(Kmer km) {
        if (2 * (nodes_.size() + 1) > slots_.size()) {
            slots_.assign(slots_.size() * 2, -1);
            for (size_t i = 0; i < nodes_.size(); ++i) slots_[probe(nodes_[i].key)] = static_cast<int>(i);
        }
        const size_t slot = probe(km);
        if (slots_[slot] < 0) {
            slots_[slot] = static_cast<int>(nodes_.size());
            nodes_.emplace_back().key = km;
        }
        return slots_[slot];
    }

    size_t probe(Kmer km) const {
        const size_t m = slots_.size() - 1;
        size_t i = hash(km) & m;
        while (slots_[i] >= 0 && nodes_[static_cast<size_t>(slots_[i])].key != km) i = (i + 1) & m;
        return i;
    }

    int k_;
    Kmer mask_;
    std::vector<int> slots_;
    std::vector<Node> nodes_;
    int sink_ = -1;
};

void add_assembled(const RefContig& ref, const TileReads& tile, const ActiveRegion& region,
                   const std::vector<Slice>& slices, const CallConfig& cfg, CandidatePool& pool) {
    const int32_t lo = std::max(0, region.start - kFlank);
    const int32_t hi = std::min(ref.length(), region.end + kFlank);
    const auto lead = static_cast<size_t>(region.start - lo);
    const auto trail = static_cast<size_t>(hi - region.end);
    const std::string_view win(ref.seq.data() + lo, static_cast<size_t>(hi - lo));
    const auto depth = static_cast<int>(slices.size());
    const int min_support = depth < 6 ? 1 : std::max(2, depth / 25);
    for (const int k : {21, 31, 41}) {
        DeBruijnGraph graph(k);
        if (!graph.add_reference(win)) continue;
        for (const Slice& s : slices) {
            const BamRecord& r = tile.reads[s.tile_idx];
            Slice w;
            if (!locate_slice(r, lo, hi, kAssemblyClip, false, w)) continue;
            graph.add_read(r.seq.data() + w.qbeg, r.qual.data() + w.qbeg, w.len(), cfg.min_baseq);
        }
        if (k < 41 && graph.has_cycle(min_support)) continue;
        graph.enumerate(win, min_support, static_cast<size_t>(2 * cfg.max_haplotypes),
                        [&](std::string_view path, int support) {
                            if (path.size() > lead + trail) {
                                pool.add(path.substr(lead, path.size() - lead - trail), support);
                            }
                        });
        return;
    }
}

// ---------------------------------------------------------------------------------------------
// Pair-HMM
// ---------------------------------------------------------------------------------------------

// log(1 + exp(-d)) sampled on [0, 16); the last entry is 0 and catches everything beyond.
struct LogAddTable {
    static constexpr int kSize = 2048;
    static constexpr float kScale = 128.0f;
    std::array<float, kSize> v{};
    LogAddTable() {
        for (int i = 0; i < kSize - 1; ++i) {
            v[static_cast<size_t>(i)] = static_cast<float>(std::log1p(std::exp(-i / static_cast<double>(kScale))));
        }
    }
};
const LogAddTable kLogAdd;

inline float log_add(float a, float b) noexcept {
    const float d = std::abs(a - b) * LogAddTable::kScale + 0.5f;
    const int i = static_cast<int>(std::min(d, static_cast<float>(LogAddTable::kSize - 1)));
    return std::max(a, b) + kLogAdd.v[static_cast<size_t>(i)];
}

struct HapModel {
    std::string_view seq;
    // Index j describes hap base j - 1; index 0 is the state before the first base.
    std::vector<float> open_ins;  // log P(M -> I): the read gains a base after this one
    std::vector<float> open_del;  // log P(M -> D): the read lacks this base
    std::vector<float> match;     // log P(no gap at the base)
    std::vector<float> stutter;   // log P(inserted base | it repeats this base), else log 0.25
    std::vector<double> cum_match;
    float max_open = kNegInf;     // Cheapest gap anywhere on the haplotype
};

// The configured gap-open rate describes a whole repeat tract. It is spread over the tract's bases,
// because the forward sum adds up every equivalent gap placement inside it. Nanopore basecalls
// shorten long homopolymers more often than they lengthen them, and more so with length.
HapModel build_hap_model(std::string_view hap, Platform plat, const CallConfig& cfg) {
    const auto n = static_cast<int>(hap.size());
    std::vector<int> hp(hap.size()), di(hap.size(), 1);
    for (int i = 0; i < n;) {
        int e = i + 1;
        while (e < n && hap[static_cast<size_t>(e)] == hap[static_cast<size_t>(i)]) ++e;
        for (int j = i; j < e; ++j) hp[static_cast<size_t>(j)] = e - i;
        i = e;
    }
    for (int i = 0; i + 1 < n;) {
        int e = i + 2;
        while (e < n && hap[static_cast<size_t>(e)] == hap[static_cast<size_t>(e - 2)]) ++e;
        if (hap[static_cast<size_t>(i)] != hap[static_cast<size_t>(i + 1)]) {
            for (int j = i; j < e; ++j) di[static_cast<size_t>(j)] = std::max(di[static_cast<size_t>(j)], (e - i) / 2);
        }
        i = e - 1;
    }
    HapModel m;
    m.seq = hap;
    const auto rate = [](double p) { return std::clamp(p, 1e-5, 0.25); };
    const double base = rate(cfg.hp_gap_open_base);
    const size_t width = hap.size() + 1;
    m.open_ins.assign(width, static_cast<float>(std::log(base)));
    m.open_del = m.open_ins;
    m.match.assign(width, static_cast<float>(std::log1p(-2.0 * base)));
    m.stutter.assign(width, static_cast<float>(std::log(0.25)));
    m.cum_match.assign(width, 0.0);
    for (int j = 1; j <= n; ++j) {
        const auto x = static_cast<size_t>(j);
        const int h = hp[x - 1], d = di[x - 1];
        double p_ins = base, p_del = base;
        if (h > 2) {
            const double p_tract = cfg.hp_gap_open_base + cfg.hp_gap_open_slope * (h - 2);
            const double asym = plat == Platform::ONT && h >= 5 ? std::min(1.85, 1.0 + 0.14 * (h - 4)) : 1.0;
            p_ins = std::max(base, rate(p_tract / std::sqrt(asym)) / h);
            p_del = std::max(base, rate(p_tract * asym) / h);
        }
        if (d >= 4) {
            const double p = rate(cfg.hp_gap_open_base + cfg.hp_gap_open_slope * 0.5) / 2.0 / d;
            p_ins = std::max(p_ins, p);
            p_del = std::max(p_del, p);
        }
        if (p_ins != base || p_del != base) {
            m.open_ins[x] = static_cast<float>(std::log(p_ins));
            m.open_del[x] = static_cast<float>(std::log(p_del));
            m.match[x] = static_cast<float>(std::log1p(-(p_ins + p_del)));
        }
        if (h >= 3) m.stutter[x] = static_cast<float>(std::log(0.9));
        m.cum_match[x] = m.cum_match[x - 1] + m.match[x];
    }
    m.max_open = std::max(*std::max_element(m.open_ins.begin(), m.open_ins.end()),
                          *std::max_element(m.open_del.begin(), m.open_del.end()));
    return m;
}

struct ReadModel {
    std::string_view seq;
    std::vector<float> hit, miss;   // Emission log-probabilities per base
    std::vector<double> cum_hit;
};

class PairHmm {
public:
    PairHmm(Platform plat, const CallConfig& cfg) {
        const double ext = std::clamp(cfg.gap_extend, 0.05, 0.60);
        ext_ = static_cast<float>(std::log(ext));
        close_ = static_cast<float>(std::log1p(-ext));
        const int max_q = plat == Platform::ONT ? 30 : 40;
        for (int q = 0; q < 256; ++q) {
            const double eps = std::clamp(std::pow(10.0, -std::min(q, max_q) / 10.0), 1e-4, 0.35);
            hit_[static_cast<size_t>(q)] = static_cast<float>(std::log1p(-eps));
            miss_[static_cast<size_t>(q)] = static_cast<float>(std::log(eps / 3.0));
        }
    }

    void load_read(const BamRecord& rec, const Slice& s, ReadModel& rm) const {
        const auto n = static_cast<size_t>(s.len());
        rm.seq = std::string_view(rec.seq.data() + s.qbeg, n);
        rm.hit.resize(n);
        rm.miss.resize(n);
        rm.cum_hit.resize(n + 1);
        rm.cum_hit[0] = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const size_t q = rec.qual[static_cast<size_t>(s.qbeg) + i];
            const bool is_n = rm.seq[i] == 'N';
            rm.hit[i] = is_n ? kLogQuarter : hit_[q];
            rm.miss[i] = is_n ? kLogQuarter : miss_[q];
            rm.cum_hit[i + 1] = rm.cum_hit[i] + rm.hit[i];
        }
    }

    // log P(read | hap). `ref_len` is the window length on the reference. `best` is the read's best
    // score so far: once a haplotype trails it by more than kPrune, the DP stops and returns an
    // upper bound, which the genotyper's evidence cap treats the same as the exact value.
    double score(const ReadModel& rm, const Slice& s, const HapModel& hm, int ref_len, double best) {
        const auto n = static_cast<int>(rm.seq.size());
        const auto h = static_cast<int>(hm.seq.size());
        const int shift = h - ref_len;

        // Anchor each end: spanning reads at the hap edge, partial reads by a unique exact seed.
        int jl = s.span_l ? 0 : seed(rm.seq.substr(0, std::min<size_t>(kSeed, rm.seq.size())), hm.seq);
        int jr = h;
        if (!s.span_r) {
            const int at = n >= kSeed ? seed(rm.seq.substr(static_cast<size_t>(n - kSeed)), hm.seq) : -1;
            jr = at < 0 ? -1 : at + kSeed;
        }
        if (jl >= 0 && jr >= 0 && jr - jl < std::min(n, kSeed)) {  // Seeds disagree on order
            if (!s.span_l) jl = -1;
            if (!s.span_r) jr = -1;
        }

        // Trim both ends on their anchor diagonal. An isolated mismatch is absorbed when a clean run
        // follows it and no insertion-deletion pair could avoid it more cheaply. Only the part that
        // needs a gap, plus a margin, goes through the DP.
        int head = 0, tail = 0;
        const char* q = rm.seq.data();
        const char* t = hm.seq.data();
        const double max_penalty = -2.0 * hm.max_open - 3.0;
        const auto penalty_at = [&](int i) {
            return static_cast<double>(rm.hit[static_cast<size_t>(i)] - rm.miss[static_cast<size_t>(i)]);
        };
        absorbed_.clear();
        // `match(k)` compares the k-th base from the end being extended; `read_pos(k)` maps it back.
        const auto extend = [&](int lim, auto&& match, auto&& read_pos) {
            int k = 0;
            while (true) {
                while (k < lim && match(k)) ++k;
                if (k + kCleanRun >= lim || penalty_at(read_pos(k)) >= max_penalty) return k;
                for (int x = 1; x <= kCleanRun; ++x) {
                    if (!match(k + x)) return k;
                }
                absorbed_.push_back(read_pos(k));
                k += kCleanRun + 1;
            }
        };
        const auto ungapped = [&](int j) {
            double ll = exact(rm, hm, j, n);
            for (const int i : absorbed_) ll -= penalty_at(i);
            return ll;
        };
        size_t head_absorbed = 0;
        if (jl >= 0) {
            head = extend(std::min(n, h - jl), [&](int k) { return q[k] == t[jl + k]; }, [](int k) { return k; });
            if (head == n && (jr < 0 || jl + n == jr)) return ungapped(jl);
            head_absorbed = absorbed_.size();
        }
        if (jr >= 0) {
            tail = extend(std::min(n, jr), [&](int k) { return q[n - 1 - k] == t[jr - 1 - k]; }, [n](int k) { return n - 1 - k; });
            if (tail == n && jl < 0) return ungapped(jr - n);
        }
        int cut_l = 0, cut_r = 0;
        if (jl >= 0 && jr >= 0) {
            const int span = jr - jl;
            cut_l = std::min({head, n - tail, span - tail}) - kMargin;
            cut_r = std::min(n - std::max(head, n - tail), span - std::max(head, span - tail)) - kMargin;
        } else if (jl >= 0) {
            cut_l = head - kMargin;
            while (cut_l > 0 && q[cut_l] == q[cut_l - 1]) --cut_l;
        } else if (jr >= 0) {
            cut_r = tail - kMargin;
            while (cut_r > 0 && q[n - cut_r] == q[n - cut_r - 1]) --cut_r;
        }
        cut_l = std::max(0, cut_l);
        cut_r = std::max(0, cut_r);

        const int h_beg = jl >= 0 ? jl + cut_l : 0;
        const int h_end = jr >= 0 ? jr - cut_r : h;
        const int rows = n - cut_l - cut_r;
        const int cols = h_end - h_beg;

        // Diagonal band that always contains every diagonal the anchors or the alignment imply.
        const int net = s.diag_r - s.diag_l;
        int d_lo, d_hi;
        if (jl >= 0 && jr >= 0) {
            std::tie(d_lo, d_hi) = std::minmax({0, cols - rows});
        } else if (jl >= 0) {
            std::tie(d_lo, d_hi) = std::minmax({0, shift, net});
        } else if (jr >= 0) {
            std::tie(d_lo, d_hi) = std::minmax({cols - rows, cols - rows - shift, cols - rows - net});
        } else {
            std::tie(d_lo, d_hi) = std::minmax({s.diag_l, s.diag_l + shift, s.diag_r, s.diag_r + shift});
        }
        double ll = rm.cum_hit[static_cast<size_t>(cut_l)] +
                    (rm.cum_hit[static_cast<size_t>(n)] - rm.cum_hit[static_cast<size_t>(n - cut_r)]);
        for (size_t k = 0; k < absorbed_.size(); ++k) {
            const int i = absorbed_[k];
            if (k < head_absorbed ? i < cut_l : i >= n - cut_r) ll -= penalty_at(i);
        }
        if (cut_l > 0) ll += hm.cum_match[static_cast<size_t>(h_beg)] - hm.cum_match[static_cast<size_t>(jl)];
        if (cut_r > 0) ll += hm.cum_match[static_cast<size_t>(jr)] - hm.cum_match[static_cast<size_t>(h_end)];
        return ll + forward(rm, cut_l, rows, hm, h_beg, cols, d_lo - kBand, d_hi + kBand, jl >= 0, jr >= 0,
                            static_cast<float>(best - ll) - kPrune);
    }

private:
    static constexpr int kSeed = 16;
    static constexpr int kMargin = 6;
    static constexpr int kCleanRun = 12;
    static constexpr int kBand = 12;
    static constexpr float kPrune = 16.0f;
    static constexpr double kUnreachable = -1e4;  // No alignment within the pruning limit
    static constexpr float kLogQuarter = -1.3862944f;

    struct Cell {
        float m, i, d;
    };

    static double exact(const ReadModel& rm, const HapModel& hm, int j, int n) {
        return rm.cum_hit[static_cast<size_t>(n)] + hm.cum_match[static_cast<size_t>(j + n)] -
               hm.cum_match[static_cast<size_t>(j)];
    }

    // Position of a unique exact occurrence, or -1.
    static int seed(std::string_view s, std::string_view hap) {
        if (static_cast<int>(s.size()) < kSeed) return -1;
        const size_t at = hap.find(s);
        if (at == std::string_view::npos || hap.find(s, at + 1) != std::string_view::npos) return -1;
        return static_cast<int>(at);
    }

    // Banded 3-state forward pass over read [q0, q0 + n) and hap [h0, h0 + m). Diagonals are
    // (hap - read) offsets. Unanchored ends are free on the haplotype. Within the static band the
    // live column range [lo, hi] adapts: edge cells more than kPrune below the row maximum are
    // dropped. kPrune exceeds the genotyper's 12-nat cap on one read's evidence.
    // Gap states take the better of "open" and "extend" instead of their sum: the two arrive from
    // different diagonals, so one always dominates. Equivalent gap placements merge, and are
    // summed, in the match state. That is too coarse where deletions have a raised rate, so the
    // deletion state is summed there.
    double forward(const ReadModel& rm, int q0, int n, const HapModel& hm, int h0, int m, int d_lo,
                   int d_hi, bool anchor_l, bool anchor_r, float stop_below) {
        const auto width = static_cast<size_t>(m) + 3;
        if (cells_.size() < 2 * width) cells_.resize(2 * width);
        // Column j lives at index j + 1, which leaves a dead guard cell on both sides.
        Cell* prev = cells_.data() + 1;
        Cell* cur = prev + width;
        constexpr Cell kDead{kNegInf, kNegInf, kNegInf};
        const char* t = hm.seq.data() + h0 - 1;
        const float* open_ins = hm.open_ins.data() + h0;
        const float* open_del = hm.open_del.data() + h0;
        const float* stay = hm.match.data() + h0;
        const float* stut = hm.stutter.data() + h0;
        const auto enter_del = [&](const Cell& from, int j) {
            const float opened = from.m + open_del[j], extended = from.d + ext_;
            return open_del[j] > open_ins[j] ? log_add(opened, extended) : std::max(opened, extended);
        };

        int lo = 0, hi = 0;
        if (anchor_l) {
            prev[0] = {0.0f, kNegInf, kNegInf};
            for (const int lim = std::min(m, d_hi); hi < lim; ++hi) {
                const float d = enter_del(prev[hi], hi + 1);
                if (d < -kPrune) break;
                prev[hi + 1] = {kNegInf, kNegInf, d};
            }
        } else {
            lo = std::max(0, d_lo);
            hi = std::min(m, d_hi);
            if (lo > hi) return kUnreachable;
            for (int j = lo; j <= hi; ++j) prev[j] = {0.0f, kNegInf, kNegInf};
        }
        prev[lo - 1] = prev[hi + 1] = kDead;

        for (int i = 1; i <= n; ++i) {
            lo = std::max(lo, i + d_lo);
            const int lim = std::min(m, i + d_hi);
            const int last = std::min(hi + 1, lim);
            if (lo > last) return kUnreachable;
            const auto x = static_cast<size_t>(q0 + i - 1);
            const char c = rm.seq[x];
            const float hit = rm.hit[x], miss = rm.miss[x];
            float top = kNegInf;
            cur[lo - 1] = kDead;
            int j = lo;
            if (j == 0) {
                cur[0] = {kNegInf, std::max(prev[0].m + open_ins[0], prev[0].i + ext_) + kLogQuarter, kNegInf};
                top = cur[0].i;
                ++j;
            }
            for (; j <= last; ++j) {
                const Cell &diag = prev[j - 1], &up = prev[j], &left = cur[j - 1];
                const bool same = t[j] == c;
                const float e = same ? hit : (t[j] == 'N' ? kLogQuarter : miss);
                Cell& z = cur[j];
                z.m = e + log_add(diag.m + stay[j], std::max(diag.i, diag.d) + close_);
                z.i = (same ? stut[j] : kLogQuarter) + std::max(up.m + open_ins[j], up.i + ext_);
                z.d = enter_del(left, j);
                top = std::max(top, std::max(z.m, z.i));
            }
            if (top < stop_below) return top;
            const float floor = top - kPrune;
            for (hi = last; hi < lim; ++hi) {  // Deletions may run past the diagonal frontier
                const float d = enter_del(cur[hi], hi + 1);
                if (d < floor) break;
                cur[hi + 1] = {kNegInf, kNegInf, d};
            }
            const auto dead = [floor](const Cell& z) { return std::max({z.m, z.i, z.d}) < floor; };
            while (lo < hi && dead(cur[lo])) ++lo;
            while (hi > lo && dead(cur[hi])) --hi;
            cur[lo - 1] = cur[hi + 1] = kDead;
            std::swap(prev, cur);
        }
        if (anchor_r) {
            if (hi < m) return kUnreachable;
            return log_add(log_add(prev[m].m, prev[m].i), prev[m].d);
        }
        float total = kNegInf;
        for (int j = lo; j <= hi; ++j) total = log_add(total, log_add(prev[j].m, prev[j].i));
        return total;
    }

    float ext_ = 0.0f;
    float close_ = 0.0f;
    std::array<float, 256> hit_{}, miss_{};
    std::vector<Cell> cells_;
    std::vector<int> absorbed_;  // Read positions of mismatches inside the trimmed ends
};

}  // namespace

HaplotypeEval evaluate_active_region(const RefContig& ref, const TileReads& tile,
                                     const ActiveRegion& region, Platform plat, const CallConfig& cfg) {
    HaplotypeEval eval;
    eval.haplotypes.push_back(ref.seq.substr(static_cast<size_t>(region.start),
                                             static_cast<size_t>(region.end - region.start)));
    const std::string ref_win = eval.haplotypes[0];
    for (const uint32_t idx : region.read_indices) {
        ++eval.total_depth;
        if (tile.reads[idx].mapq == 0) ++eval.mq0_count;
    }
    const std::vector<Slice> slices = select_reads(tile, region, cfg);
    if (slices.empty()) return eval;

    CandidatePool pool(ref_win);
    add_exact_slices(tile, slices, pool);
    if (plat != Platform::Illumina) add_length_consensus(tile, slices, ref_win, pool);
    AlleleTable(tile, region, ref_win, slices, cfg).add_candidates(slices, pool);
    // Long reads span the window, so the graph only adds value for clipped or unexplained evidence.
    if (plat == Platform::Illumina || region.has_softclip || pool.empty()) {
        add_assembled(ref, tile, region, slices, cfg, pool);
    }
    if (pool.empty()) return eval;
    for (Candidate& c : pool.take(static_cast<size_t>(std::max(1, cfg.max_haplotypes - 1)))) {
        eval.haplotypes.push_back(std::move(c.seq));
    }

    std::vector<HapModel> haps;
    haps.reserve(eval.haplotypes.size());
    for (const std::string& h : eval.haplotypes) haps.push_back(build_hap_model(h, plat, cfg));

    PairHmm hmm(plat, cfg);
    ReadModel rm;
    const auto ref_len = static_cast<int>(ref_win.size());
    eval.reads.reserve(slices.size());
    eval.log_liks.reserve(slices.size() * haps.size());
    for (const Slice& s : slices) {
        const BamRecord& rec = tile.reads[s.tile_idx];
        const double w = std::clamp(1.0 - std::pow(10.0, -rec.mapq / 10.0), 0.10, 1.0);
        eval.reads.push_back({s.tile_idx, rec.mapq, rec.hap_tag, rec.hap_conf, static_cast<float>(w),
                              rec.is_reverse(), s.spans()});
        hmm.load_read(rec, s, rm);
        double best = -1e9;
        for (const HapModel& h : haps) {
            eval.log_liks.push_back(hmm.score(rm, s, h, ref_len, best));
            best = std::max(best, eval.log_liks.back());
        }
    }
    return eval;
}

}  // namespace crestcall
