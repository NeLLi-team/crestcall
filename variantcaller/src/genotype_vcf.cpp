// Joint diploid genotyping, haplotype decomposition, allele normalization, and site filters.
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string_view>
#include <tuple>

namespace crestcall {
namespace {

constexpr double kLn10Over10 = 0.23025850929940457;
constexpr double kMinHapConf = 0.55;
constexpr double kMaxReadLogRatio = 12.0;  // Cap on one read's evidence, in nats
constexpr double kInformative = 0.15;      // Minimum log ratio for a read to support an allele
constexpr double kMinMeanAltMapq = 8.0;
constexpr int kMinGq = 8;
constexpr int kMinGqEnriched = 5;  // For indels concentrated on one haplotype

inline double phred(double nats) noexcept { return nats / kLn10Over10; }

// A normalized single-allele difference from the reference (VCF-style anchored alleles).
struct Event {
    int32_t pos = 1;  // 1-based
    std::string ref;
    std::string alt;

    bool is_snp() const noexcept { return ref.size() == 1 && alt.size() == 1; }
    int32_t end() const noexcept { return pos + static_cast<int32_t>(ref.size()); }
    bool operator==(const Event&) const = default;
    auto key() const { return std::tie(pos, ref, alt); }
};

// ---------------------------------------------------------------------------------------------
// Haplotype-to-reference alignment and decomposition
// ---------------------------------------------------------------------------------------------

// Affine-gap global alignment with left-aligned gaps. Returns one op per column: M, I, or D.
std::string align_left(std::string_view ref, std::string_view hap) {
    constexpr int kMatch = 2, kMismatch = -4, kOpen = -6, kExt = -1;
    constexpr int kNeg = std::numeric_limits<int>::min() / 4;
    const size_t n = ref.size(), m = hap.size(), w = m + 1;
    std::vector<int> mm((n + 1) * w, kNeg), ins((n + 1) * w, kNeg), del((n + 1) * w, kNeg);
    mm[0] = 0;
    for (size_t j = 1; j <= m; ++j) ins[j] = kOpen + kExt * static_cast<int>(j);
    for (size_t i = 1; i <= n; ++i) {
        del[i * w] = kOpen + kExt * static_cast<int>(i);
        for (size_t j = 1; j <= m; ++j) {
            const size_t c = i * w + j;
            const int s = ref[i - 1] == hap[j - 1] ? kMatch : kMismatch;
            mm[c] = s + std::max({mm[c - w - 1], ins[c - w - 1], del[c - w - 1]});
            ins[c] = kExt + std::max(mm[c - 1] + kOpen, ins[c - 1]);
            del[c] = kExt + std::max(mm[c - w] + kOpen, del[c - w]);
        }
    }
    // Trace back from the right and prefer the diagonal on ties. This pushes gaps to the left.
    std::string ops;
    size_t i = n, j = m;
    const auto best_state = [&](size_t c) {
        const int top = std::max({mm[c], del[c], ins[c]});
        return mm[c] == top ? 'M' : (del[c] == top ? 'D' : 'I');
    };
    char state = best_state(i * w + j);
    while (i > 0 || j > 0) {
        const size_t c = i * w + j;
        ops.push_back(state);
        if (state == 'M') {
            --i;
            --j;
            state = best_state(i * w + j);
        } else if (state == 'D') {
            state = del[c] == kExt + del[c - w] ? 'D' : 'M';
            --i;
        } else {
            state = ins[c] == kExt + ins[c - 1] ? 'I' : 'M';
            --j;
        }
    }
    std::reverse(ops.begin(), ops.end());
    return ops;
}

// Rebuild a haplotype window [lo, hi) (0-based) from sorted events; empty when events conflict.
std::string apply_events(const RefContig& ref, int32_t lo, int32_t hi, const std::vector<const Event*>& events) {
    std::string out;
    int32_t cur = lo;
    for (const Event* e : events) {
        // The anchor base of an indel is shared, so it may coincide with a preceding SNP.
        const size_t skip = e->is_snp() || e->ref[0] != e->alt[0] ? 0 : 1;
        const int32_t from = e->pos - 1 + static_cast<int32_t>(skip);
        if (from < cur || e->end() - 1 > hi) return {};
        out.append(ref.seq, static_cast<size_t>(cur), static_cast<size_t>(from - cur));
        out.append(e->alt, skip);
        cur = e->end() - 1;
    }
    out.append(ref.seq, static_cast<size_t>(cur), static_cast<size_t>(hi - cur));
    return out;
}

void sort_events(std::vector<Event>& ev) {
    std::sort(ev.begin(), ev.end(), [](const Event& a, const Event& b) {
        // An SNP at an indel's anchor base precedes the indel.
        return std::tuple(a.pos, !a.is_snp(), std::cref(a.ref).get(), std::cref(a.alt).get()) <
               std::tuple(b.pos, !b.is_snp(), std::cref(b.ref).get(), std::cref(b.alt).get());
    });
}

std::vector<const Event*> pointers(const std::vector<Event>& ev) {
    std::vector<const Event*> out;
    for (const Event& e : ev) out.push_back(&e);
    return out;
}

std::vector<Event> decompose(const RefContig& ref, int32_t start, std::string_view ref_win, std::string_view hap) {
    if (hap == ref_win) return {};
    // Align only the differing core plus a margin; the flanks match exactly.
    constexpr size_t kMargin = 16;
    const size_t lim = std::min(ref_win.size(), hap.size());
    size_t head = 0, tail = 0;
    while (head < lim && ref_win[head] == hap[head]) ++head;
    while (tail < lim - head && ref_win[ref_win.size() - 1 - tail] == hap[hap.size() - 1 - tail]) ++tail;
    head = head > kMargin ? head - kMargin : 0;
    tail = tail > kMargin ? tail - kMargin : 0;
    const std::string_view r = ref_win.substr(head, ref_win.size() - head - tail);
    const std::string_view h = hap.substr(head, hap.size() - head - tail);
    const std::string ops = align_left(r, h);

    std::vector<Event> raw;
    const int32_t base = start + static_cast<int32_t>(head);  // 0-based position of r[0]
    size_t i = 0, j = 0;
    for (size_t c = 0; c < ops.size();) {
        if (ops[c] == 'M') {
            if (r[i] != h[j]) raw.push_back({base + static_cast<int32_t>(i) + 1, std::string(1, r[i]), std::string(1, h[j])});
            ++i;
            ++j;
            ++c;
            continue;
        }
        size_t e = c;
        while (e < ops.size() && ops[e] == ops[c]) ++e;
        const size_t len = e - c;
        const int32_t at = base + static_cast<int32_t>(i);  // First base after the gap's anchor
        const std::string gone(ops[c] == 'D' ? r.substr(i, len) : std::string_view{});
        const std::string added(ops[c] == 'I' ? h.substr(j, len) : std::string_view{});
        if (at > 0) {
            const char anchor = ref.seq[static_cast<size_t>(at - 1)];
            raw.push_back({at, anchor + gone, anchor + added});
        } else {  // Contig start: anchor on the following base
            const char anchor = ref.seq[static_cast<size_t>(at) + gone.size()];
            raw.push_back({1, gone + anchor, added + anchor});
        }
        i += gone.size();
        j += added.size();
        c = e;
    }
    sort_events(raw);

    std::vector<Event> norm;
    for (const Event& e : raw) {
        VariantRecord v;
        v.pos_1based = e.pos;
        v.ref = e.ref;
        v.alts = {e.alt};
        normalize_variant(ref, v);
        norm.push_back({v.pos_1based, v.ref, v.alts[0]});
    }
    sort_events(norm);
    // Shifting an indel past a neighbouring event would change the haplotype. Keep the aligned
    // placement in that case.
    const int32_t lo = std::min(start, norm.front().pos - 1);
    const int32_t hi = start + static_cast<int32_t>(ref_win.size());
    const std::string expect = ref.seq.substr(static_cast<size_t>(lo), static_cast<size_t>(start - lo)) + std::string(hap);
    return apply_events(ref, lo, hi, pointers(norm)) == expect ? norm : raw;
}

// ---------------------------------------------------------------------------------------------
// Genotype model
// ---------------------------------------------------------------------------------------------

struct Genotype {
    int a = 0;
    int b = 0;
    double post = 0.0;
};

// Per-read haplotype likelihoods relative to the read's best haplotype, damped and linear.
struct ReadLikelihoods {
    size_t haps = 0;
    std::vector<double> log_ratio;  // Undamped log P(r|h) - max_h, floored
    std::vector<double> prob;       // exp(weight * overdispersion * log_ratio)
};

ReadLikelihoods prepare(const HaplotypeEval& eval, const CallConfig& cfg) {
    ReadLikelihoods out;
    const size_t H = eval.haplotypes.size();
    out.haps = H;
    out.log_ratio.resize(eval.log_liks.size());
    out.prob.resize(eval.log_liks.size());
    for (size_t r = 0; r < eval.reads.size(); ++r) {
        const double* ll = &eval.log_liks[r * H];
        const double top = *std::max_element(ll, ll + H);
        // A read cannot argue more strongly than the chance that it is mismapped.
        const double floor = -std::clamp(eval.reads[r].mapq * kLn10Over10, 1.0, kMaxReadLogRatio);
        const double scale = eval.reads[r].weight * cfg.overdispersion;
        for (size_t h = 0; h < H; ++h) {
            const double x = std::max(floor, ll[h] - top);
            out.log_ratio[r * H + h] = x;
            out.prob[r * H + h] = std::exp(scale * x);
        }
    }
    return out;
}

// Accumulates log(prod x_i) with one log() per batch. Factors are >= exp(-kMaxReadLogRatio).
class LogProduct {
public:
    void mul(double x) noexcept {
        prod_ *= x;
        if (++n_ == 32) flush();
    }
    double value() noexcept {
        flush();
        return sum_;
    }

private:
    void flush() noexcept {
        sum_ += std::log(prod_);
        prod_ = 1.0;
        n_ = 0;
    }
    double prod_ = 1.0, sum_ = 0.0;
    int n_ = 0;
};

// `hom_eps` is the chance that a read from a homozygous site shows some other allele (stutter or
// contamination). Read likelihoods are relative to the read's best haplotype, so such a read scores 1.
// The pair-HMM already discounts gaps in repeats. A higher rate there would count stutter twice and
// lose unphased hets. Used where too few reads are phased for phased_genotype_log_lik().
double genotype_log_lik(const HaplotypeEval& eval, const ReadLikelihoods& lk, size_t a, size_t b,
                        bool use_phase, const std::vector<double>& flip, double hom_eps) {
    const size_t H = lk.haps, R = eval.reads.size();
    LogProduct shared, o1, o2;
    for (size_t r = 0; r < R; ++r) {
        const double pa = lk.prob[r * H + a], pb = lk.prob[r * H + b];
        if (a == b) {
            shared.mul(a > 0 && hom_eps > 0.0 ? (1.0 - hom_eps) * pa + hom_eps : pa);
        } else if (use_phase && flip[r] > 0.0) {
            const double e = flip[r];
            const double same = (1.0 - e) * pa + e * pb, swapped = e * pa + (1.0 - e) * pb;
            const bool hp1 = eval.reads[r].hap_tag == 1;
            o1.mul(hp1 ? same : swapped);
            o2.mul(hp1 ? swapped : same);
        } else {
            shared.mul(0.5 * (pa + pb));
        }
    }
    const double x = o1.value(), y = o2.value();
    return shared.value() + std::max(x, y) + std::log1p(std::exp(-std::abs(x - y))) - std::log(2.0);
}

// Haploid log-likelihood of each haplotype within each phase group. Every read has the same error
// floor under every haplotype, so stutter costs a homozygous pair no more than a heterozygous one.
struct PhasedLikelihoods {
    std::array<std::vector<double>, 2> hap;  // hap[HP - 1][h]
    double unphased_weight = 0.0;
};

PhasedLikelihoods phase_factored(const HaplotypeEval& eval, const ReadLikelihoods& lk, const std::vector<double>& flip,
                                 const std::array<int, 3>& hp_reads) {
    const size_t H = lk.haps, R = eval.reads.size();
    PhasedLikelihoods out;
    // With few phased reads, the unphased ones carry more of the evidence.
    out.unphased_weight = hp_reads[1] >= 6 && hp_reads[2] >= 6 ? 0.25 : 0.60;
    for (auto& v : out.hap) v.assign(H, 0.0);
    for (size_t r = 0; r < R; ++r) {
        if (flip[r] <= 0.0) continue;
        const size_t hp = eval.reads[r].hap_tag - 1u;
        // Symmetric across all haplotypes; small enough to preserve low-depth SNP/indel recall
        // while keeping homozygous and heterozygous pairs balanced.
        const double eps = std::clamp(0.05 * flip[r], 0.001, 0.01);
        for (size_t h = 0; h < H; ++h) out.hap[hp][h] += std::log((1.0 - eps) * lk.prob[r * H + h] + eps);
    }
    return out;
}

double phased_genotype_log_lik(const ReadLikelihoods& lk, const PhasedLikelihoods& pl, size_t a, size_t b,
                               const std::vector<double>& flip) {
    constexpr double kUnphasedEps = 0.002;
    const auto& [h1, h2] = pl.hap;
    double phased = h1[a] + h2[b];
    if (a != b) {
        const double swapped = h1[b] + h2[a];
        phased = std::max(phased, swapped) + std::log1p(std::exp(-std::abs(phased - swapped))) - std::log(2.0);
    }
    LogProduct unphased;
    for (size_t r = 0; r < flip.size(); ++r) {
        if (flip[r] > 0.0) continue;
        const double p = 0.5 * (lk.prob[r * lk.haps + a] + lk.prob[r * lk.haps + b]);
        unphased.mul((1.0 - kUnphasedEps) * p + kUnphasedEps);
    }
    return phased + pl.unphased_weight * unphased.value();
}

// ---------------------------------------------------------------------------------------------
// Evidence and filters
// ---------------------------------------------------------------------------------------------

struct AlleleEvidence {
    int count = 0;
    std::array<int, 2> strand{0, 0};
    std::array<int, 3> hp{0, 0, 0};
    double mapq_sum = 0.0;
};

// Two-sided Fisher exact test on [[a, b], [c, d]].
double fisher_two_sided(int a, int b, int c, int d) {
    const auto lf = [](int n) {
        static const std::vector<double> table = [] {
            std::vector<double> t(4096, 0.0);
            for (size_t i = 1; i < t.size(); ++i) t[i] = t[i - 1] + std::log(static_cast<double>(i));
            return t;
        }();
        return table[static_cast<size_t>(std::min(n, 4095))];
    };
    const int r1 = a + b, r2 = c + d, c1 = a + c, n = r1 + r2;
    const double fixed = lf(r1) + lf(r2) + lf(c1) + lf(n - c1) - lf(n);
    const auto prob = [&](int x) { return std::exp(fixed - lf(x) - lf(r1 - x) - lf(c1 - x) - lf(r2 - c1 + x)); };
    const double observed = prob(a) * (1.0 + 1e-9);
    double p = 0.0;
    for (int x = std::max(0, c1 - r2); x <= std::min(r1, c1); ++x) {
        const double px = prob(x);
        if (px <= observed) p += px;
    }
    return std::min(1.0, p);
}

// Pore kinetics can skew strands at a real indel, so one that is `enriched` on a haplotype is only
// rejected for extreme bias.
bool strand_biased(const AlleleEvidence& alt, const AlleleEvidence& other, bool is_indel, bool enriched, Platform plat) {
    const double p = fisher_two_sided(alt.strand[0], alt.strand[1], other.strand[0], other.strand[1]);
    for (size_t s = 0; s < 2 && !(is_indel && enriched); ++s) {
        // No alt on this strand although it is well covered by other alleles.
        if (alt.strand[s] == 0 && other.strand[s] >= 6) {
            return p < (plat == Platform::ONT && is_indel ? 0.01 : 0.002);
        }
    }
    return p < 1e-6;
}

// Longest homopolymer touching the bases an indel changes.
int homopolymer_context(const RefContig& ref, int32_t pos_1based, size_t ref_len) {
    const int32_t n = ref.length();
    int best = 0;
    const int32_t from = pos_1based;  // 0-based index of the base after the anchor
    for (int32_t p : {from, from + static_cast<int32_t>(ref_len) - 1}) {
        if (p < 0 || p >= n) continue;
        const char c = ref.seq[static_cast<size_t>(p)];
        int32_t l = p, r = p + 1;
        while (l > 0 && ref.seq[static_cast<size_t>(l - 1)] == c) --l;
        while (r < n && ref.seq[static_cast<size_t>(r)] == c) ++r;
        best = std::max(best, r - l);
    }
    return best;
}

// Length in bp of the longest dinucleotide repeat (3 or more units) touching the bases an indel
// changes, or 0. Homopolymers do not count.
int di_repeat_context(const RefContig& ref, int32_t pos_1based, size_t ref_len) {
    const int32_t n = ref.length();
    const auto at = [&](int32_t i) { return ref.seq[static_cast<size_t>(i)]; };
    int best = 0;
    const int32_t from = pos_1based;  // 0-based index of the base after the anchor
    for (const int32_t p : {from, from + static_cast<int32_t>(ref_len) - 1}) {
        for (int32_t l : {p - 1, p}) {  // Both pairs that contain p
            if (l < 0 || l + 1 >= n || at(l) == at(l + 1)) continue;
            int32_t r = l + 2;
            while (l > 0 && at(l - 1) == at(l + 1)) --l;
            while (r < n && at(r) == at(r - 2)) ++r;
            best = std::max(best, (r - l) / 2 * 2);
        }
    }
    return best >= 6 ? best : 0;
}

// One output site: the events that make up each alt allele.
struct Site {
    VariantRecord rec;
    std::vector<std::vector<int>> alt_events;
};

}  // namespace

void normalize_variant(const RefContig& ref, VariantRecord& v) {
    const auto upper = [](std::string& s) {
        for (char& c : s) c = (c >= 'a' && c <= 'z') ? static_cast<char>(c - 'a' + 'A') : c;
    };
    upper(v.ref);
    for (std::string& a : v.alts) upper(a);

    const auto valid = [&] {
        const auto bases_ok = [](const std::string& s) {
            return !s.empty() && s.find_first_not_of("ACGTN") == std::string::npos;
        };
        if (v.pos_1based < 1 || v.alts.empty() || !bases_ok(v.ref) ||
            static_cast<size_t>(v.pos_1based) - 1 + v.ref.size() > ref.seq.size() ||
            ref.seq.compare(static_cast<size_t>(v.pos_1based) - 1, v.ref.size(), v.ref) != 0) {
            return false;
        }
        for (size_t i = 0; i < v.alts.size(); ++i) {
            if (!bases_ok(v.alts[i]) || v.alts[i] == v.ref) return false;
            for (size_t j = 0; j < i; ++j) {
                if (v.alts[i] == v.alts[j]) return false;
            }
        }
        return true;
    };
    if (!valid()) {
        v.is_pass = false;
        return;
    }
    const auto every = [&](auto&& pred) { return pred(v.ref) && std::all_of(v.alts.begin(), v.alts.end(), pred); };

    // Right-trim, extending to the left whenever an allele would become empty.
    while (every([&](const std::string& s) { return s.back() == v.ref.back(); })) {
        if (!every([](const std::string& s) { return s.size() > 1; })) {
            if (v.pos_1based == 1) break;
            --v.pos_1based;
            const char c = ref.seq[static_cast<size_t>(v.pos_1based) - 1];
            v.ref.insert(v.ref.begin(), c);
            for (std::string& a : v.alts) a.insert(a.begin(), c);
        }
        v.ref.pop_back();
        for (std::string& a : v.alts) a.pop_back();
    }
    // Left-trim.
    while (every([&](const std::string& s) { return s.size() > 1 && s.front() == v.ref.front(); })) {
        v.ref.erase(0, 1);
        for (std::string& a : v.alts) a.erase(0, 1);
        ++v.pos_1based;
    }
    // An assembly gap has no known sequence to differ from. Tested last, because a shift can add an N.
    if (v.ref.find('N') != std::string::npos) v.is_pass = false;
}

std::vector<VariantRecord> call_region_variants(const RefContig& ref, const ActiveRegion& region,
                                                const HaplotypeEval& eval, Platform plat, const CallConfig& cfg) {
    const size_t H = eval.haplotypes.size(), R = eval.reads.size();
    if (H < 2 || R == 0) return {};

    // Decompose every haplotype into shared, normalized events.
    std::vector<Event> events;
    std::vector<std::vector<int>> hap_events(H);
    for (size_t h = 1; h < H; ++h) {
        for (Event& e : decompose(ref, region.start, eval.haplotypes[0], eval.haplotypes[h])) {
            auto it = std::find(events.begin(), events.end(), e);
            if (it == events.end()) it = events.insert(events.end(), std::move(e));
            hap_events[h].push_back(static_cast<int>(it - events.begin()));
        }
    }
    const auto has = [&](size_t h, int e) {
        return std::find(hap_events[h].begin(), hap_events[h].end(), e) != hap_events[h].end();
    };
    // Each event costs its prior once: p when heterozygous, p/2 when carried by both haplotypes.
    const auto log_prior = [&](size_t a, size_t b) {
        double lp = 0.0;
        const auto cost = [&](int e) {
            return std::log(events[static_cast<size_t>(e)].is_snp() ? cfg.snp_prior : cfg.indel_prior);
        };
        for (const int e : hap_events[a]) lp += cost(e) - (has(b, e) ? std::log(2.0) : 0.0);
        for (const int e : hap_events[b]) lp += has(a, e) ? 0.0 : cost(e);
        return lp;
    };

    const ReadLikelihoods lk = prepare(eval, cfg);
    const bool use_phase = plat != Platform::Illumina;
    std::vector<double> flip(R, 0.0);  // Phase error per read; 0 marks an unphased read
    std::array<int, 3> hp_reads{0, 0, 0};
    for (size_t r = 0; r < R; ++r) {
        const ReadEvalMeta& m = eval.reads[r];
        if (!use_phase || (m.hap_tag != 1 && m.hap_tag != 2) || m.hap_conf < kMinHapConf) continue;
        flip[r] = std::clamp(cfg.switch_error + 0.5 * (1.0 - m.hap_conf), std::max(1e-6, cfg.switch_error), 0.45);
        ++hp_reads[m.hap_tag];
    }

    const bool phased_region = use_phase && hp_reads[1] >= 4 && hp_reads[2] >= 4;
    PhasedLikelihoods phased;
    if (phased_region) phased = phase_factored(eval, lk, flip, hp_reads);
    const double hom_alt_eps = use_phase && region.has_homopolymer ? 0.01 : cfg.hom_error_floor;

    std::vector<Genotype> gts;
    gts.reserve(H * (H + 1) / 2);
    for (size_t a = 0; a < H; ++a) {
        for (size_t b = a; b < H; ++b) {
            const double ll = phased_region ? phased_genotype_log_lik(lk, phased, a, b, flip)
                                            : genotype_log_lik(eval, lk, a, b, use_phase, flip, hom_alt_eps);
            gts.push_back({static_cast<int>(a), static_cast<int>(b), ll + log_prior(a, b)});
        }
    }
    const Genotype best = *std::max_element(gts.begin(), gts.end(), [](const Genotype& x, const Genotype& y) {
        return x.post < y.post;
    });
    if (best.b == 0) return {};
    if (phred(best.post - gts[0].post) < 0.7 * std::min(cfg.min_snp_qual, cfg.min_indel_qual)) return {};
    const auto A = static_cast<size_t>(best.a), B = static_cast<size_t>(best.b);

    // Turn the winning pair into sites.
    std::vector<Site> sites;
    const auto add_site = [&](int32_t pos, std::string r, std::vector<std::string> alts, uint8_t gt0, uint8_t gt1,
                              std::vector<std::vector<int>> alt_events) {
        Site s;
        s.rec.pos_1based = pos;
        s.rec.ref = std::move(r);
        s.rec.alts = std::move(alts);
        s.rec.gt0 = gt0;
        s.rec.gt1 = gt1;
        s.alt_events = std::move(alt_events);
        sites.push_back(std::move(s));
    };
    const auto add_single = [&](int e, uint8_t gt0) {
        const Event& ev = events[static_cast<size_t>(e)];
        add_site(ev.pos, ev.ref, {ev.alt}, gt0, 1, {{e}});
    };
    struct Private {
        int event;
        bool on_b;
    };
    std::vector<Private> priv;
    for (const int e : hap_events[A]) {
        if (has(B, e)) {
            add_single(e, 1);
        } else {
            priv.push_back({e, false});
        }
    }
    for (const int e : hap_events[B]) {
        if (!has(A, e)) priv.push_back({e, true});
    }
    const auto ev_of = [&](const Private& p) -> const Event& { return events[static_cast<size_t>(p.event)]; };
    std::sort(priv.begin(), priv.end(), [&](const Private& x, const Private& y) { return ev_of(x).key() < ev_of(y).key(); });
    for (size_t i = 0; i < priv.size();) {
        size_t j = i + 1;
        int32_t end = ev_of(priv[i]).end();
        while (j < priv.size() && ev_of(priv[j]).pos < end) end = std::max(end, ev_of(priv[j++]).end());
        std::array<std::vector<int>, 2> ids;
        for (size_t k = i; k < j; ++k) ids[priv[k].on_b ? 1 : 0].push_back(priv[k].event);
        std::array<std::string, 2> alt;
        const int32_t lo = ev_of(priv[i]).pos - 1;
        if (!ids[0].empty() && !ids[1].empty()) {
            for (size_t side = 0; side < 2; ++side) {
                std::vector<Event> own;
                for (const int e : ids[side]) own.push_back(events[static_cast<size_t>(e)]);
                sort_events(own);
                alt[side] = apply_events(ref, lo, end - 1, pointers(own));
            }
        }
        if (alt[0].empty() || alt[1].empty()) {
            for (size_t k = i; k < j; ++k) add_single(priv[k].event, 0);
        } else {
            std::string r = ref.seq.substr(static_cast<size_t>(lo), static_cast<size_t>(end - 1 - lo));
            add_site(lo + 1, std::move(r), {alt[0], alt[1]}, 1, 2, {ids[0], ids[1]});
        }
        i = j;
    }

    const double mq0_frac = eval.total_depth > 0 ? static_cast<double>(eval.mq0_count) / eval.total_depth : 0.0;
    if (mq0_frac >= 0.55) return {};

    std::vector<VariantRecord> out;
    std::vector<int> allele(H);  // Per haplotype: 0 = reference, k = alt k, -1 = some other alt at the site
    for (Site& site : sites) {
        VariantRecord& v = site.rec;
        const size_t n_alt = v.alts.size();
        const int32_t site_pos = v.pos_1based, site_end = v.pos_1based + static_cast<int32_t>(v.ref.size());
        const bool is_indel = std::any_of(v.alts.begin(), v.alts.end(), [&](const std::string& a) { return a.size() != v.ref.size(); });
        const auto competes = [&](int e) {
            const Event& x = events[static_cast<size_t>(e)];
            return (x.pos < site_end && x.end() > site_pos) ||
                   (is_indel && !x.is_snp() && x.pos <= site_end && x.end() >= site_pos);
        };
        for (size_t h = 0; h < H; ++h) {
            allele[h] = 0;
            for (size_t k = 0; k < n_alt; ++k) {
                const auto& need = site.alt_events[k];
                if (std::all_of(need.begin(), need.end(), [&](int e) { return has(h, e); })) allele[h] = static_cast<int>(k) + 1;
            }
            if (allele[h] == 0 && std::any_of(hap_events[h].begin(), hap_events[h].end(), competes)) allele[h] = -1;
        }

        // Site-level QUAL and GQ, so a weak event cannot borrow confidence from a strong neighbour.
        double best_absent = -std::numeric_limits<double>::infinity(), best_other = best_absent;
        double best_other_zyg = best_absent;  // Best genotype with at least one reference allele
        const auto called = std::minmax(allele[A], allele[B]);
        for (const Genotype& g : gts) {
            const int ga = allele[static_cast<size_t>(g.a)], gb = allele[static_cast<size_t>(g.b)];
            if (ga == 0 && gb == 0) best_absent = std::max(best_absent, g.post);
            if (std::minmax(ga, gb) == called) continue;
            best_other = std::max(best_other, g.post);
            if (ga == 0 || gb == 0) best_other_zyg = std::max(best_other_zyg, g.post);
        }
        const auto gq_against = [&](double other) {
            return static_cast<int32_t>(std::clamp(std::round(phred(best.post - other)), 0.0, 99.0));
        };
        v.qual = phred(best.post - best_absent);
        v.gq = gq_against(best_other);

        // Assign each informative read to the allele it fits best.
        std::array<AlleleEvidence, 3> ev;
        for (size_t r = 0; r < R; ++r) {
            std::array<double, 3> top{-1e9, -1e9, -1e9};
            for (size_t h = 0; h < H; ++h) {
                if (allele[h] < 0) continue;
                double& t = top[static_cast<size_t>(allele[h])];
                t = std::max(t, lk.log_ratio[r * H + h]);
            }
            size_t win = 0;
            for (size_t k = 1; k <= n_alt; ++k) {
                if (top[k] > top[win]) win = k;
            }
            double second = -1e9;
            for (size_t k = 0; k <= n_alt; ++k) {
                if (k != win) second = std::max(second, top[k]);
            }
            if (top[win] - second < kInformative) continue;
            const ReadEvalMeta& m = eval.reads[r];
            ++ev[win].count;
            ++ev[win].strand[m.is_reverse ? 1 : 0];
            if (flip[r] > 0.0) ++ev[win].hp[m.hap_tag];
            ev[win].mapq_sum += m.mapq;
        }
        v.dp = ev[0].count + ev[1].count + ev[2].count;
        v.ad = {ev[0].count, ev[1].count, ev[2].count};
        const bool hom_alt = v.gt0 == 1 && v.gt1 == 1;
        // Doubt about the length of a certain homozygous variant lowers the reported GQ but must not
        // drop the site.
        const bool certain_hom = hom_alt && v.qual >= 25.0 && ev[0].count * 5 <= v.dp;
        const int32_t filter_gq = certain_hom ? gq_against(best_other_zyg) : v.gq;

        bool keep = true;
        for (size_t k = 1; keep && k <= n_alt; ++k) {
            const AlleleEvidence& alt = ev[k];
            AlleleEvidence other;
            for (size_t x = 0; x <= n_alt; ++x) {
                if (x == k) continue;
                other.count += ev[x].count;
                for (size_t s = 0; s < 2; ++s) other.strand[s] += ev[x].strand[s];
                for (size_t h = 1; h <= 2; ++h) other.hp[h] += ev[x].hp[h];
            }
            const auto hp_frac = [&](size_t h) {
                const int n = alt.hp[h] + other.hp[h];
                return n > 0 ? static_cast<double>(alt.hp[h]) / n : 0.0;
            };
            const double f1 = hp_frac(1), f2 = hp_frac(2);
            const bool enriched = phased_region && std::max(f1, f2) >= 0.55 && std::abs(f1 - f2) >= 0.35;
            const double af = static_cast<double>(alt.count) / std::max(1, v.dp);
            const double min_af = (is_indel ? cfg.min_indel_af : cfg.min_snp_af) * (enriched ? 0.65 : 1.0);
            const double min_qual = (is_indel ? cfg.min_indel_qual : cfg.min_snp_qual) * (enriched ? 0.70 : 1.0);
            // Two reads are enough for an indel when both come from the same haplotype.
            const int min_indel_reads = enriched ? std::min(2, cfg.min_indel_reads) : cfg.min_indel_reads;
            keep = v.qual >= min_qual && filter_gq >= (is_indel && enriched ? kMinGqEnriched : kMinGq) &&
                   alt.count >= (is_indel ? min_indel_reads : cfg.min_alt_reads) && af >= min_af &&
                   alt.mapq_sum >= kMinMeanAltMapq * alt.count && !strand_biased(alt, other, is_indel, enriched, plat);
            // Stutter in a homopolymer hits both haplotypes alike; a real het indel does not.
            if (keep && is_indel && phased_region && std::max(f1, f2) < 0.45 && std::abs(f1 - f2) < 0.25 &&
                homopolymer_context(ref, v.pos_1based, v.ref.size()) >= 5) {
                keep = false;
            }
            // The same holds for a het call at any stutter rate in any short repeat.
            if (keep && is_indel && phased_region && v.gt0 == 0 && v.gt1 == 1 && std::abs(f1 - f2) < 0.22 &&
                (homopolymer_context(ref, v.pos_1based, v.ref.size()) >= 4 ||
                 di_repeat_context(ref, v.pos_1based, v.ref.size()) >= 6)) {
                keep = false;
            }
            // Many reference reads on both haplotypes of a long homopolymer mean stutter, not 1/1.
            if (keep && is_indel && phased_region && hom_alt && af < 0.65 && std::abs(f1 - f2) < 0.25 &&
                homopolymer_context(ref, v.pos_1based, v.ref.size()) >= 7) {
                keep = false;
            }
        }
        if (!keep) continue;
        normalize_variant(ref, v);
        if (v.is_pass) out.push_back(std::move(v));
    }
    std::stable_sort(out.begin(), out.end(), [](const VariantRecord& a, const VariantRecord& b) {
        return std::tie(a.pos_1based, a.ref, a.alts) < std::tie(b.pos_1based, b.ref, b.alts);
    });
    return out;
}

}  // namespace crestcall
