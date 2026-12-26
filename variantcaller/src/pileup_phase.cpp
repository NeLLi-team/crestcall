#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <queue>
#include <tuple>

namespace crestcall {
namespace {

// Reference matches update one dense array. Only mismatches and breakpoints
// allocate the per-allele counters in the second array.
struct Coverage {
    uint16_t depth = 0, mq0 = 0, fwd = 0, rev = 0;
    uint32_t mq_sum = 0, ref_qsum = 0, extra = 0;
};

struct Evidence {
    uint16_t fwd[4]{}, rev[4]{}, near_end[4]{};
    uint32_t qsum[4]{};
    uint32_t ins = 0, del = 0, soft = 0;
    int deletion_span = 0;
    const BamRecord* sole_indel_read = nullptr;  // Null once two reads support the anchor.
    int count(int i) const { return fwd[i] + rev[i]; }
};

struct Pileup {
    const int begin, end;
    std::vector<Coverage> sites;
    std::vector<Evidence> details{1};
    std::vector<uint8_t> near_indel;

    Pileup(int from, int to)
        : begin(from), end(to), sites(to - from), near_indel(to - from) {
        details.reserve((to - from) / 16 + 1);
    }
    Evidence& detail(Coverage& c) {
        if (!c.extra) {
            c.extra = details.size();
            details.emplace_back();
        }
        return details[c.extra];
    }
    void add(const RefContig& ref, const BamRecord& r, bool short_reads, const CallConfig& cfg) {
        bool usable = r.mapq >= cfg.min_mapq;
        if ((!usable && r.mapq) || r.ref_end <= begin || r.pos >= end) return;
        const bool rev = r.is_reverse();
        int pos = r.pos, q = 0;
        for (auto op : r.cigar) {
            int len = cigar_len(op);
            auto code = cigar_op(op);
            if (code == CIGAR_M || code == CIGAR_EQ || code == CIGAR_X) {
                int left = std::max(pos, begin), right = std::min(pos + len, end);
                if (r.mapq == 0) {
                    for (int i = left; i < right; ++i) {
                        auto& mq0 = sites[i - begin].mq0;
                        if (mq0 != UINT16_MAX) ++mq0;
                    }
                }
                if (usable) {
                    int j = q + (left - pos);
                    for (int i = left; i < right; ++i, ++j) {
                        auto& c = sites[i - begin];
                        if (c.depth == UINT16_MAX) continue;
                        ++c.depth;
                        c.mq_sum += r.mapq;
                        const int bq = r.qual[j];
                        if (bq < cfg.min_baseq) continue;
                        char base = r.seq[j];
                        if (base == ref.seq[i]) {
                            ++(rev ? c.rev : c.fwd);
                            c.ref_qsum += bq;
                        } else {
                            int b = base_to_idx(base);
                            if (b >= 4) continue;
                            auto& e = detail(c);
                            ++(rev ? e.rev[b] : e.fwd[b]);
                            e.qsum[b] += bq;
                            if (short_reads && (j < 5 || j + 5 >= static_cast<int>(r.seq.size())))
                                ++e.near_end[b];
                        }
                    }
                }
            } else if (usable && (code == CIGAR_I || code == CIGAR_D || code == CIGAR_S)) {
                // Indels and trailing clips are supported at the preceding anchor.
                int anchor = pos == r.pos ? pos : pos - 1;
                if (anchor >= begin && anchor < end) {
                    auto& e = detail(sites[anchor - begin]);
                    if (code == CIGAR_S) {
                        ++e.soft;
                    } else {
                        if (!e.ins && !e.del) e.sole_indel_read = &r;
                        else if (e.sole_indel_read != &r) e.sole_indel_read = nullptr;
                        if (code == CIGAR_I) ++e.ins;
                        else {
                            ++e.del;
                            e.deletion_span = std::max(e.deletion_span, len);
                        }
                    }
                }
                if (code != CIGAR_S) {
                    int last = anchor + (code == CIGAR_D ? len : 0);
                    int stop = std::min<int64_t>(end, int64_t(last) + 13);
                    for (int i = std::max(begin, anchor - 12); i < stop; ++i) {
                        auto& flag = near_indel[i - begin];
                        int dist = std::max(anchor - i, i - last);
                        flag = std::max<uint8_t>(flag, dist <= 8 ? 2 : 1);
                    }
                }
            }
            if (cigar_consumes_ref(code)) pos += len;
            if (cigar_consumes_query(code)) q += len;
            if (pos > end) break;
        }
    }
};

struct Snp {
    int pos, alt, second;
    double af;
};

struct Genotype {
    int best;
    double qual, gq;
};

// Scores are in 10 log10 units. Each observed allele uses its own mean
// Phred error, with a platform floor and a common mapping error term.
Genotype genotype(const Coverage& c, const Evidence& e, const Snp& snp, Platform plat,
                  const CallConfig& cfg) {
    const int a = snp.alt, b = snp.second;
    const int counts[] = {c.fwd + c.rev, e.count(a), b < 0 ? 0 : e.count(b)};
    const uint32_t qsum[] = {c.ref_qsum, e.qsum[a], b < 0 ? 0u : e.qsum[b]};
    const double prior = std::clamp(cfg.snp_prior, 1e-12, 0.49);
    double scores[] = {10 * std::log10(1 - prior), 10 * std::log10(2 * prior / 3),
                       10 * std::log10(prior / 3), 20 * std::log10(prior)};
    const int models = b >= 0 ? 4 : 3;
    double floor = plat == Platform::ONT ? 0.002 : plat == Platform::HiFi ? 0.0005 : 0.00075;
    double map_error = std::pow(10.0, -0.1 * c.mq_sum / c.depth);
    double damping = cfg.overdispersion * std::min(1.0, 100.0 / c.depth);
    for (int i = 0; i < 3; ++i) {
        if (!counts[i]) continue;
        double err = std::clamp(std::pow(10.0, -0.1 * qsum[i] / counts[i]) + map_error,
                                floor, 0.3);
        const double hom_err = std::max(err, cfg.hom_error_floor);
        const double scale = 10 * damping * counts[i];
        const double ref_match = scale * std::log10(1 - err);
        const double ref_mismatch = scale * std::log10(err / 3);
        const double hom_match = scale * std::log10(1 - hom_err);
        const double hom_mismatch = scale * std::log10(hom_err / 3);
        const double het = scale * std::log10(0.5 - err / 3);
        scores[0] += i == 0 ? ref_match : ref_mismatch;  // 0/0
        scores[2] += i == 1 ? hom_match : hom_mismatch;  // 1/1
        if (b < 0) {
            scores[1] += het;
        } else {
            const double absent = scale * std::log10(err / 3);
            scores[1] += i == 2 ? absent : het;  // 0/1
            scores[3] += i == 0 ? absent : het;  // 1/2
        }
    }
    int best = std::max_element(scores, scores + models) - scores;
    double other = 0;
    for (int g = 0; g < models; ++g)
        if (g != best) other += std::pow(10, (scores[g] - scores[best]) / 10);
    double total = 10 * std::log10(1 + other);
    return {best, std::min(999.0, scores[best] - scores[0] + total),
            std::min(999.0, total - 10 * std::log10(std::max(1e-100, other)))};
}

bool biased(const Coverage& c, const Evidence& e, int a, Platform plat) {
    int n = e.count(a);
    if (plat == Platform::Illumina && 5 * e.near_end[a] >= 4 * n) return true;
    // Conditional probability of seeing all supporting reads on this strand
    // given the strand balance of the reads at the site.
    if (!e.fwd[a] || !e.rev[a]) {
        int same = n + (e.fwd[a] ? c.fwd : c.rev);
        int total = n + c.fwd + c.rev;
        double probability = 1.0;
        for (int i = 0; i < n && same < total; ++i) {
            probability *= double(same - i) / (total - i);
            if (probability < 0.001) return true;
        }
    }
    return false;
}

void call_snp(const RefContig& ref, const Pileup& pile, const Snp& snp, Platform plat,
              const CallConfig& cfg, TilePileupResult& result) {
    const auto& c = pile.sites[snp.pos - pile.begin];
    const auto& e = pile.details[c.extra];
    if (snp.af < cfg.min_snp_af || c.mq0 >= c.depth || c.mq_sum < 9u * c.depth ||
        biased(c, e, snp.alt, plat)) return;
    auto gt = genotype(c, e, snp, plat, cfg);
    if (!gt.best || gt.qual < cfg.min_snp_qual) return;
    if (gt.best == 3 && biased(c, e, snp.second, plat)) return;
    VariantRecord v;
    v.pos_1based = snp.pos + 1;
    v.ref = ref.seq[snp.pos];
    v.alts.emplace_back(1, idx_to_base(snp.alt));
    v.gt0 = gt.best == 1 ? 0 : 1;
    v.gt1 = gt.best == 3 ? 2 : 1;
    v.qual = gt.qual;
    v.gq = std::min(99, static_cast<int>(std::round(gt.gq)));
    v.dp = c.depth;
    v.ad = {c.fwd + c.rev, e.count(snp.alt), 0};
    if (gt.best == 3) {
        v.alts.emplace_back(1, idx_to_base(snp.second));
        v.ad[2] = e.count(snp.second);
    }
    result.fast_snp_calls.push_back(std::move(v));
}

bool homopolymer(const RefContig& ref, int pos, int minimum) {
    char base = ref.seq[pos];
    if (base == 'N') return false;
    int left = pos, right = pos + 1;
    while (left > 0 && pos - left + 1 < minimum && ref.seq[left - 1] == base) --left;
    while (right < ref.length() && right - left < minimum && ref.seq[right] == base) ++right;
    return right - left >= minimum;
}

// A cut inside a repeat crosses at least one complete pair of equal units
// (three equal bases for a mononucleotide run).
int repeat_at_cut(const RefContig& ref, int cut, int period) {
    int window = period == 1 ? 3 : 2 * period;
    int first = std::max(0, cut - window + 1);
    int last = std::min(cut - 1, ref.length() - window);
    for (int i = first; i <= last; ++i) {
        int j = i;
        while (j < i + window - period && ref.seq[j] != 'N' &&
               ref.seq[j] == ref.seq[j + period]) ++j;
        if (j == i + window - period) return i;
    }
    return -1;
}

int extend_cut(const RefContig& ref, int cut, bool left) {
    for (;;) {
        int old = cut;
        for (int period = 1; period <= 4; ++period) {
            int start = repeat_at_cut(ref, cut, period);
            if (start < 0) continue;
            if (left) {
                cut = start;
                while (cut && ref.seq[cut - 1] == ref.seq[cut - 1 + period]) --cut;
            } else {
                cut = start + (period == 1 ? 3 : 2 * period);
                while (cut < ref.length() && ref.seq[cut] == ref.seq[cut - period]) ++cut;
            }
        }
        if (old == cut) return cut;
    }
}

void trigger(std::vector<ActiveRegion>& regions, const RefContig& ref, const CallConfig& cfg,
             int pos, int end, bool indel = false, bool clip = false) {
    int start = std::max(0, pos - cfg.active_pad);
    int stop = std::min<int64_t>(ref.length(), int64_t(end) + cfg.active_pad);
    if (!regions.empty() && start - regions.back().end <= 15) {
        auto& prev = regions.back();
        prev.start = std::min(prev.start, start);
        prev.end = std::max(prev.end, stop);
        prev.core_start = std::min(prev.core_start, pos);
        prev.core_end = std::max(prev.core_end, end);
        prev.has_indel |= indel;
        prev.has_softclip |= clip;
    } else {
        regions.push_back({start, stop, pos, end, indel, clip, false, {}});
    }
}

int quiet_cut(const RefContig& ref, const Pileup& pile, int start, int end, int limit) {
    int pieces = 1 + (end - start - 1) / limit;
    int ideal = start + (end - start) / pieces;
    int best = ideal;
    int64_t lowest = INT64_MAX;
    int low = start + std::max(1, limit / 3);
    int high = std::min(start + limit, end - std::max(1, limit / 4));
    for (int cut = low; cut <= high; ++cut) {
        int64_t cost = std::abs(cut - ideal);
        for (int p = 1; p <= 4; ++p) {
            if (repeat_at_cut(ref, cut, p) >= 0) {
                cost += p == 1 ? 40000000 : 20000000;
                break;
            }
        }
        for (int i = std::max(pile.begin, cut - 4); i < std::min(pile.end, cut + 4); ++i) {
            const auto& c = pile.sites[i - pile.begin];
            if (pile.near_indel[i - pile.begin]) cost += 1000000;
            if (!c.extra) continue;
            const auto& e = pile.details[c.extra];
            cost += 10000LL * (e.ins + e.del + e.soft);
            for (int a = 0; a < 4; ++a) cost += 100 * e.count(a);
        }
        if (cost < lowest) {
            lowest = cost;
            best = cut;
        }
    }
    return best;
}

std::vector<ActiveRegion> build_regions(const RefContig& ref, const TileReads& tile,
                                        const Pileup& pile, const CallConfig& cfg,
                                        std::vector<ActiveRegion>& raw) {
    std::vector<ActiveRegion> merged, regions;
    for (auto& r : raw) {
        if (!merged.empty() && r.end <= merged.back().end) {
            r.start = merged.back().start;
            r.end = merged.back().end;
        } else {
            r.start = extend_cut(ref, r.start, true);
            r.end = extend_cut(ref, r.end, false);
        }
        while (!merged.empty() && r.start - merged.back().end <= 15) {
            const auto& prev = merged.back();
            r.start = std::min(r.start, prev.start);
            r.end = std::max(r.end, prev.end);
            r.core_start = std::min(r.core_start, prev.core_start);
            r.core_end = std::max(r.core_end, prev.core_end);
            r.has_indel |= prev.has_indel;
            r.has_softclip |= prev.has_softclip;
            merged.pop_back();
        }
        merged.push_back(std::move(r));
    }
    int limit = std::max(1, cfg.max_active_len);
    for (const auto& r : merged) {
        int start = r.start;
        while (start < r.end && start < tile.own_end) {
            int end = r.end - start > limit ? quiet_cut(ref, pile, start, r.end, limit) : r.end;
            if (end > tile.own_start) {
                auto& piece = regions.emplace_back(r);
                piece.start = start;
                piece.end = end;
                piece.core_start = std::clamp(r.core_start, start, end - 1);
                piece.core_end = std::clamp(r.core_end, piece.core_start + 1, end);
                for (int i = start; i < end; ++i) {
                    if (homopolymer(ref, i, 3)) {
                        piece.has_homopolymer = true;
                        break;
                    }
                }
            }
            start = end;
        }
    }
    // Keep the active read set in input order even for nested alignments.
    std::vector<uint32_t> covering;
    size_t next = 0;
    for (auto& region : regions) {
        std::erase_if(covering, [&](uint32_t i) { return tile.reads[i].ref_end <= region.start; });
        while (next < tile.reads.size() && tile.reads[next].pos < region.end) {
            if (tile.reads[next].ref_end > region.start) covering.push_back(next);
            ++next;
        }
        region.read_indices = covering;
    }
    return regions;
}
}  // namespace

TilePileupResult scan_tile_pileup(const RefContig& ref, const TileReads& tile,
                                  Platform plat, const CallConfig& cfg) {
    TilePileupResult result;
    const bool short_reads = plat == Platform::Illumina;
    int from = std::max(0, tile.own_start - 200);
    int to = std::min<int64_t>(ref.length(), int64_t(tile.own_end) + 200);
    if (from >= to || tile.reads.empty()) return result;
    Pileup pile(short_reads ? from : std::max(0, std::min(from, tile.fetch_start)),
                short_reads ? to : std::min(ref.length(), std::max(to, tile.fetch_end)));
    for (const auto& read : tile.reads) pile.add(ref, read, short_reads, cfg);

    std::vector<Snp> candidates;
    std::vector<ActiveRegion> triggers;
    int previous_anchor = from - 1;
    for (int pos = pile.begin; pos < pile.end; ++pos) {
        const auto& c = pile.sites[pos - pile.begin];
        if (!c.extra) continue;
        const auto& e = pile.details[c.extra];
        bool in_scan = from <= pos && pos < to;
        if (in_scan && (e.ins || e.del)) {
            const double single_min = std::max<double>(cfg.min_indel_reads, 0.65 * cfg.min_indel_af * c.depth);
            bool fired = (e.ins >= single_min || e.del >= single_min);
            int first = pos;
            int64_t last = int64_t(pos) + 1 + e.deletion_span;
            if (!fired && homopolymer(ref, pos, 4)) {
                uint64_t support = e.ins + e.del;
                bool multiple_reads = !e.sole_indel_read;
                for (int i = previous_anchor; i >= std::max(from, pos - 4); --i) {
                    const auto& prev = pile.details[pile.sites[i - pile.begin].extra];
                    if (!prev.ins && !prev.del) continue;
                    support += prev.ins + prev.del;
                    multiple_reads |= prev.sole_indel_read != e.sole_indel_read;
                    first = i;
                    last = std::max(last, int64_t(i) + 1 + prev.deletion_span);
                }
                const double win_min = std::max<double>(std::max(3, cfg.min_indel_reads), 0.70 * cfg.min_indel_af * c.depth);
                fired = multiple_reads && support >= win_min;
            }
            previous_anchor = pos;
            if (fired)
                trigger(triggers, ref, cfg, first, std::min<int64_t>(ref.length(), last), true);
        }
        if (in_scan && e.soft >= 3 && e.soft >= 0.12 * c.depth)
            trigger(triggers, ref, cfg, pos, pos + 1, false, true);
        if (!c.depth || ref.seq[pos] == 'N') continue;
        int a = 0, b = -1;
        for (int i = 1; i < 4; ++i) {
            if (e.count(i) > e.count(a)) {
                b = a;
                a = i;
            } else if (b < 0 || e.count(i) > e.count(b)) {
                b = i;
            }
        }
        int n = e.count(a);
        if (!n) continue;
        double af = double(n) / c.depth;
        bool second = e.count(b) >= cfg.min_alt_reads && e.count(b) >= c.depth * cfg.min_snp_af * 0.75;
        Snp snp{pos, a, second ? b : -1, af};
        int near = pile.near_indel[pos - pile.begin];
        if (!short_reads && pos >= tile.fetch_start && pos < tile.fetch_end && c.depth >= 6 &&
            af >= 0.22 && af <= 0.78 && !second && c.fwd + c.rev >= 2 &&
            (c.depth < 10 || (e.fwd[a] && e.rev[a])) && c.mq_sum >= 15u * c.depth && near < 2) {
            auto gt = genotype(c, e, snp, plat, cfg);
            if (gt.best == 1 && gt.gq >= 20) {
                result.phase_hets.push_back({pos, static_cast<uint8_t>(base_to_idx(ref.seq[pos])),
                                             static_cast<uint8_t>(a), static_cast<float>(gt.gq)});
            }
        }
        if (!in_scan || n < cfg.min_alt_reads || af < 0.75 * cfg.min_snp_af) continue;
        if (!candidates.empty() && pos - candidates.back().pos <= 35) {
            trigger(triggers, ref, cfg, candidates.back().pos, pos + 1);
        } else if (near || homopolymer(ref, pos, 5) ||
                   (short_reads && (c.mq_sum < 18u * c.depth || (af >= 0.72 && af <= 0.94))) ||
                   (!short_reads && ((af >= 0.14 && af <= 0.35) || (af >= 0.65 && af <= 0.85)))) {
            trigger(triggers, ref, cfg, pos, pos + 1);
        }
        candidates.push_back(snp);
    }

    result.active_regions = build_regions(ref, tile, pile, cfg, triggers);
    auto region = result.active_regions.begin();
    for (const auto& snp : candidates) {
        if (snp.pos < tile.own_start || snp.pos >= tile.own_end) continue;
        while (region != result.active_regions.end() && region->end <= snp.pos) ++region;
        if (region == result.active_regions.end() || region->start > snp.pos)
            call_snp(ref, pile, snp, plat, cfg, result);
    }
    return result;
}

namespace {
struct Observation {
    int site, allele, weight;
};

struct Link {
    int net = 0;
    bool seen = false;
};

// The upper triangle is banded by the span of the reads, so disconnected
// components and short reads never require a dense tile-wide matrix.
std::vector<int> initial_phase(const std::vector<Observation>& obs,
                               const std::vector<size_t>& offsets, int sites) {
    std::vector<std::vector<Link>> links(sites);
    for (size_t r = 1; r < offsets.size(); ++r) {
        for (size_t i = offsets[r - 1]; i + 1 < offsets[r]; ++i) {
            const auto& x = obs[i];
            auto& row = links[x.site];
            size_t width = obs[offsets[r] - 1].site - x.site;
            if (row.size() < width) row.resize(width);
            for (size_t j = i + 1; j < offsets[r]; ++j) {
                const auto& y = obs[j];
                auto& link = row[y.site - x.site - 1];
                int w = std::min(x.weight, y.weight);
                link.net += x.allele == y.allele ? w : -w;
                link.seen = true;
            }
        }
    }
    std::vector<std::vector<std::pair<int, int>>> graph(sites);
    for (int i = 0; i < sites; ++i) {
        int j = i;
        for (auto link : links[i]) {
            ++j;
            if (!link.seen) continue;
            graph[i].emplace_back(j, link.net);
            graph[j].emplace_back(i, link.net);
        }
    }
    std::vector<int> order(sites), phase(sites, -1);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int i, int j) {
        return graph[i].size() > graph[j].size();
    });
    // Each Prim traversal exhausts one connected component before the next root.
    std::priority_queue<std::tuple<int, int, int>> edges;
    for (int root : order) {
        if (phase[root] >= 0) continue;
        edges.emplace(0, root, 0);
        while (!edges.empty()) {
            const auto [strength, site, bit] = edges.top();
            edges.pop();
            if (phase[site] >= 0) continue;
            phase[site] = bit;
            for (auto [next, net] : graph[site]) {
                if (phase[next] < 0) edges.emplace(std::abs(net), next, bit ^ (net < 0));
            }
        }
    }
    return phase;
}
}  // namespace

void phase_long_reads(const RefContig&, TileReads& tile, const std::vector<PhaseHet>& hets,
                      Platform plat, const CallConfig& cfg) {
    if (plat == Platform::Illumina || hets.empty()) return;
    std::vector<Observation> obs;
    std::vector<size_t> offsets;
    offsets.reserve(tile.reads.size() + 1);
    size_t first = 0;
    for (auto& r : tile.reads) {
        offsets.push_back(obs.size());
        r.hap_tag = 0;
        r.hap_conf = 0;
        if (r.mapq < cfg.min_mapq) continue;
        while (first < hets.size() && hets[first].pos < r.pos) ++first;
        size_t k = first;
        int pos = r.pos, q = 0;
        for (auto op : r.cigar) {
            if (k == hets.size() || hets[k].pos >= r.ref_end) break;
            int len = cigar_len(op);
            auto code = cigar_op(op);
            bool query = cigar_consumes_query(code);
            if (cigar_consumes_ref(code)) {
                while (k < hets.size() && hets[k].pos < pos + len) {
                    const auto& h = hets[k++];
                    if (!query) continue;
                    int j = q + (h.pos - pos);
                    if (r.qual[j] < cfg.min_baseq) continue;
                    int base = base_to_idx(r.seq[j]);
                    if (base != h.ref_idx && base != h.alt_idx) continue;
                    int weight = std::min({40, int(r.qual[j]), int(r.mapq)});
                    obs.push_back({static_cast<int>(k - 1), base == h.alt_idx, weight});
                }
                pos += len;
            }
            if (query) q += len;
        }
    }
    offsets.push_back(obs.size());
    if (obs.empty()) return;
    auto phase = initial_phase(obs, offsets, hets.size());
    std::vector<int64_t> votes(hets.size());
    // Alternate optimal read assignments and site flips, then tag once using
    // the final set of phases. Ties keep their previous site orientation.
    bool settled = false;
    for (int pass = 0; pass <= 6; ++pass) {
        const bool tag = settled || pass == 6;
        std::fill(votes.begin(), votes.end(), 0);
        for (size_t r = 0; r < tile.reads.size(); ++r) {
            if (offsets[r] == offsets[r + 1]) continue;
            int64_t score[2]{};
            int count[2]{};
            for (size_t j = offsets[r]; j < offsets[r + 1]; ++j) {
                const auto& o = obs[j];
                int hap = phase[o.site] ^ o.allele;
                score[hap] += o.weight;
                ++count[hap];
            }
            int best = score[1] > score[0];
            if (tag) {
                if (!score[best]) continue;
                double conf = double(score[best] - score[1 - best]) / (score[0] + score[1]);
                bool strong_single = count[best] == 1 && !count[1 - best] && score[best] >= 25;
                if ((count[best] >= 2 && conf >= 0.50) || strong_single) {
                    tile.reads[r].hap_tag = 1 + best;
                    tile.reads[r].hap_conf = static_cast<float>(conf);
                }
            } else {
                for (size_t j = offsets[r]; j < offsets[r + 1]; ++j) {
                    const auto& o = obs[j];
                    votes[o.site] += o.allele == best ? o.weight : -o.weight;
                }
            }
        }
        if (tag) break;
        settled = true;
        for (size_t i = 0; i < votes.size(); ++i) {
            if (votes[i] && phase[i] != (votes[i] < 0)) {
                phase[i] = votes[i] < 0;
                settled = false;
            }
        }
    }
}

}  // namespace crestcall
