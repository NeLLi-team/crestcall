// Behavioral tests for active-region evaluation, genotyping, and variant normalization.
#include "common.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <tuple>
#include <vector>

using namespace crestcall;

namespace {

int g_checks = 0;
int g_failures = 0;

void check(bool ok, const std::string& what) {
    ++g_checks;
    if (!ok) {
        ++g_failures;
        std::printf("  FAIL: %s\n", what.c_str());
    }
}

struct Rng {
    uint64_t s;
    uint64_t next() {
        s += 0x9E3779B97F4A7C15ull;
        uint64_t z = s;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        return z ^ (z >> 31);
    }
    double uniform() { return static_cast<double>(next() >> 11) * 0x1.0p-53; }
    int below(int n) { return static_cast<int>(next() % static_cast<uint64_t>(n)); }
};

// Random sequence without homopolymers longer than 2, so planted repeats are the only ones.
std::string random_seq(Rng& rng, int n) {
    std::string s;
    while (static_cast<int>(s.size()) < n) {
        const char c = "ACGT"[rng.below(4)];
        if (s.size() >= 2 && s[s.size() - 1] == c && s[s.size() - 2] == c) continue;
        s.push_back(c);
    }
    return s;
}

// Replace ref[pos, pos + del) by `ins` (0-based, not anchored).
struct Edit {
    int pos;
    int del;
    std::string ins;
};

// Haplotype sequence plus, for each base, its reference position (-1 when inserted).
struct Hap {
    std::string seq;
    std::vector<int> rpos;
};

Hap make_hap(const std::string& ref, const std::vector<Edit>& edits) {
    Hap h;
    int cur = 0;
    const auto copy_to = [&](int end) {
        for (; cur < end; ++cur) {
            h.seq.push_back(ref[static_cast<size_t>(cur)]);
            h.rpos.push_back(cur);
        }
    };
    for (const Edit& e : edits) {
        copy_to(e.pos);
        const bool mnp = static_cast<int>(e.ins.size()) == e.del;
        for (size_t i = 0; i < e.ins.size(); ++i) {
            h.seq.push_back(e.ins[i]);
            h.rpos.push_back(mnp ? cur + static_cast<int>(i) : -1);
        }
        cur += e.del;
    }
    copy_to(static_cast<int>(ref.size()));
    return h;
}

struct ReadSpec {
    int start = 0;  // On the haplotype
    int len = 150;
    bool reverse = false;
    uint8_t hp = 0;
    int clip_near = 0;  // Soft-clip an end whose indel lies within this many bases of it
    double sub_rate = 0.0;
    uint8_t qual = 37;
};

BamRecord make_read(const Hap& hap, const ReadSpec& spec, Rng& rng) {
    BamRecord r;
    const int n = std::min(spec.len, static_cast<int>(hap.seq.size()) - spec.start);
    r.seq = hap.seq.substr(static_cast<size_t>(spec.start), static_cast<size_t>(n));
    r.qual.assign(static_cast<size_t>(n), spec.qual);
    r.mapq = 60;
    r.flag = spec.reverse ? 0x10 : 0;
    r.hap_tag = spec.hp;
    r.hap_conf = spec.hp ? 0.95f : 0.0f;
    std::vector<int> rp(hap.rpos.begin() + spec.start, hap.rpos.begin() + spec.start + n);

    // Emulate an aligner: the outermost bases before a nearby indel are clipped.
    int lo = 0, hi = n;
    while (rp[static_cast<size_t>(lo)] < 0) ++lo;
    while (rp[static_cast<size_t>(hi - 1)] < 0) --hi;
    for (int i = lo + 1; i < hi; ++i) {
        const auto x = static_cast<size_t>(i);
        const bool indel = rp[x] < 0 || rp[x - 1] < 0 || rp[x] != rp[x - 1] + 1;
        if (indel && i < spec.clip_near && rp[x] >= 0) lo = i;
    }
    for (int i = hi - 1; i > lo; --i) {
        const auto x = static_cast<size_t>(i);
        const bool indel = rp[x] < 0 || rp[x - 1] < 0 || rp[x] != rp[x - 1] + 1;
        if (indel && n - i < spec.clip_near && rp[x - 1] >= 0) hi = i;
    }
    r.left_clip = lo;
    r.right_clip = n - hi;
    r.pos = rp[static_cast<size_t>(lo)];
    const auto push = [&](int len, uint32_t op) {
        if (len <= 0) return;
        if (!r.cigar.empty() && cigar_op(r.cigar.back()) == op) {
            r.cigar.back() += static_cast<uint32_t>(len) << 4;
        } else {
            r.cigar.push_back(make_cigar(static_cast<uint32_t>(len), op));
        }
    };
    push(lo, CIGAR_S);
    int prev = r.pos - 1;
    for (int i = lo; i < hi; ++i) {
        const int p = rp[static_cast<size_t>(i)];
        if (p < 0) {
            push(1, CIGAR_I);
            continue;
        }
        push(p - prev - 1, CIGAR_D);
        push(1, CIGAR_M);
        prev = p;
    }
    push(n - hi, CIGAR_S);
    r.ref_end = prev + 1;
    for (size_t i = 0; i < r.seq.size(); ++i) {
        if (rng.uniform() < spec.sub_rate) {
            r.seq[i] = "ACGT"[(base_to_idx(r.seq[i]) + 1 + rng.below(3)) % 4];
            r.qual[i] = 15;
        }
    }
    return r;
}

struct Scene {
    RefContig ref;
    TileReads tile;
    ActiveRegion region;

    void add(BamRecord r) {
        r.read_id = static_cast<uint32_t>(tile.reads.size());
        tile.reads.push_back(std::move(r));
    }
    void finish(int start, int end) {
        region.start = start;
        region.end = end;
        region.core_start = start + 30;
        region.core_end = end - 30;
        region.read_indices.clear();
        for (uint32_t i = 0; i < tile.reads.size(); ++i) {
            const BamRecord& r = tile.reads[i];
            region.has_softclip |= r.left_clip > 0 || r.right_clip > 0;
            if (r.pos < end && r.ref_end > start) region.read_indices.push_back(i);
        }
    }
    HaplotypeEval evaluate(Platform p) const { return evaluate_active_region(ref, tile, region, p, default_config(p)); }
    std::vector<VariantRecord> call(Platform p) const {
        return call_region_variants(ref, region, evaluate(p), p, default_config(p));
    }
};

// Shotgun short reads at ~`depth` from two haplotypes.
void add_illumina(Scene& sc, const Hap& a, const Hap& b, int lo, int hi, int depth, Rng& rng) {
    const int n = depth * (hi - lo + 150) / 150;
    for (int i = 0; i < n; ++i) {
        const Hap& h = (i & 1) ? a : b;
        ReadSpec s;
        s.start = std::max(0, lo - 150 + rng.below(hi - lo + 150));
        s.reverse = (i >> 1) & 1;
        s.clip_near = 30;
        s.sub_rate = 0.003;
        sc.add(make_read(h, s, rng));
    }
}

std::string show(const std::vector<VariantRecord>& v) {
    std::string s = "[";
    for (const VariantRecord& r : v) {
        s += std::to_string(r.pos_1based) + " " + r.ref + ">" + r.alts[0] + (r.alts.size() > 1 ? "," + r.alts[1] : "") +
             " " + std::to_string(r.gt0) + "/" + std::to_string(r.gt1) + " q" + std::to_string(static_cast<int>(r.qual)) +
             " gq" + std::to_string(r.gq) + " ad" + std::to_string(r.ad[0]) + "," + std::to_string(r.ad[1]) + "," +
             std::to_string(r.ad[2]) + "; ";
    }
    return s + "]";
}

struct Expected {
    int pos;
    std::string ref;
    std::vector<std::string> alts;
    int gt0, gt1;
};

void expect_calls(const std::string& name, const std::vector<VariantRecord>& got, std::vector<Expected> want) {
    bool ok = got.size() == want.size();
    for (size_t i = 0; ok && i < got.size(); ++i) {
        const Expected& w = want[i];
        ok = got[i].pos_1based == w.pos && got[i].ref == w.ref && got[i].alts == w.alts && got[i].gt0 == w.gt0 &&
             got[i].gt1 == w.gt1 && got[i].is_pass && got[i].dp == got[i].ad[0] + got[i].ad[1] + got[i].ad[2];
    }
    check(ok, name + " got " + show(got));
}

// Expected normalized record for one edit, derived independently: try every placement of the
// anchored alleles and keep the leftmost that yields the same haplotype.
Expected leftmost(const std::string& ref, const Edit& e, int gt0, int gt1) {
    if (e.del == static_cast<int>(e.ins.size())) return {e.pos + 1, ref.substr(static_cast<size_t>(e.pos), static_cast<size_t>(e.del)), {e.ins}, gt0, gt1};
    const std::string target = make_hap(ref, {e}).seq;
    const int grow = static_cast<int>(target.size()) - static_cast<int>(ref.size());
    for (int p = std::max(1, e.pos - 60); p <= e.pos; ++p) {
        const auto x = static_cast<size_t>(p);
        const std::string ins = grow > 0 ? target.substr(x, static_cast<size_t>(grow)) : "";
        const auto del = static_cast<size_t>(grow < 0 ? -grow : 0);
        if (ref.substr(0, x) + ins + ref.substr(x + del) == target) {
            return {p, ref.substr(x - 1, del + 1), {ref[x - 1] + ins}, gt0, gt1};
        }
    }
    return {0, "", {}, 0, 0};
}

void test_illumina() {
    std::puts("illumina");
    for (uint64_t seed = 1; seed <= 12; ++seed) {
        Rng rng{seed};
        const std::string ref = random_seq(rng, 1000);
        const int p = 500;
        const auto x = static_cast<size_t>(p);
        const std::string snp(1, "CGTA"[base_to_idx(ref[x])]);
        const std::vector<std::pair<std::string, Edit>> cases = {
            {"snp", {p, 1, snp}},
            {"ins1", {p, 0, random_seq(rng, 1)}},
            {"del1", {p, 1, ""}},
            {"ins10", {p, 0, random_seq(rng, 10)}},
            {"del10", {p, 10, ""}},
            {"ins25", {p, 0, random_seq(rng, 25)}},
            {"del25", {p, 25, ""}},
            {"ins45", {p, 0, random_seq(rng, 45)}},
            {"del45", {p, 45, ""}},
        };
        for (const auto& [name, edit] : cases) {
            for (const bool hom : {false, true}) {
                Scene sc;
                sc.ref = {"chr20", ref};
                const Hap alt = make_hap(ref, {edit}), wt = make_hap(ref, {});
                const int end = p + std::max(edit.del, 1) + 40;
                add_illumina(sc, alt, hom ? alt : wt, p - 40, end + static_cast<int>(edit.ins.size()), 36, rng);
                sc.finish(p - 40, end);
                expect_calls(name + (hom ? " hom" : " het") + " seed " + std::to_string(seed), sc.call(Platform::Illumina),
                             {leftmost(ref, edit, hom ? 1 : 0, 1)});
            }
        }
        // Clean reference: no calls.
        Scene sc;
        sc.ref = {"chr20", ref};
        const Hap wt = make_hap(ref, {});
        add_illumina(sc, wt, wt, p - 40, p + 60, 36, rng);
        sc.finish(p - 40, p + 60);
        expect_calls("hom-ref seed " + std::to_string(seed), sc.call(Platform::Illumina), {});
    }
}

void test_illumina_complex() {
    std::puts("illumina complex");
    // Linked MNP + SNP + deletion on one haplotype.
    Rng rng{77};
    std::string ref = random_seq(rng, 1000);
    ref.replace(495, 30, "GATCCATGCAGTCTGACTTGCATCAGGTAC");
    const std::vector<Edit> edits = {{498, 2, "TG"}, {506, 7, ""}, {520, 1, "C"}};
    const Hap alt = make_hap(ref, edits), wt = make_hap(ref, {});
    std::vector<Expected> want = {{499, ref.substr(498, 1), {"T"}, 0, 1},
                                  {500, ref.substr(499, 1), {"G"}, 0, 1},
                                  leftmost(ref, edits[1], 0, 1),
                                  {521, ref.substr(520, 1), {"C"}, 0, 1}};
    Scene sc;
    sc.ref = {"chr20", ref};
    add_illumina(sc, alt, wt, 455, 560, 40, rng);
    sc.finish(455, 560);
    expect_calls("mnp+del het", sc.call(Platform::Illumina), want);

    for (Expected& w : want) w.gt0 = 1;
    Scene hom;
    hom.ref = sc.ref;
    add_illumina(hom, alt, alt, 455, 560, 40, rng);
    hom.finish(455, 560);
    expect_calls("mnp+del hom", hom.call(Platform::Illumina), want);

    // Two SNPs in trans must come out as two separate hets.
    Scene trans;
    trans.ref = sc.ref;
    add_illumina(trans, make_hap(ref, {{498, 1, "T"}}), make_hap(ref, {{520, 1, "C"}}), 455, 560, 40, rng);
    trans.finish(455, 560);
    expect_calls("snps in trans", trans.call(Platform::Illumina),
                 {{499, ref.substr(498, 1), {"T"}, 0, 1}, {521, ref.substr(520, 1), {"C"}, 0, 1}});

    // A wide region that no 150 bp read spans.
    Scene wide;
    wide.ref = sc.ref;
    add_illumina(wide, make_hap(ref, {{420, 1, std::string(1, "CGTA"[base_to_idx(ref[420])])}, {580, 12, ""}}), wt, 380, 640, 40, rng);
    wide.finish(380, 640);
    expect_calls("wide region snp+del12", wide.call(Platform::Illumina),
                 {{421, ref.substr(420, 1), {std::string(1, "CGTA"[base_to_idx(ref[420])])}, 0, 1}, leftmost(ref, {580, 12, ""}, 0, 1)});
}

// Long reads over an A10 tract. del1/del2: number of reads per 20 on HP1/HP2 with one A missing.
Scene homopolymer_scene(Platform plat, const std::vector<int>& deleted_per_hp, bool phased, uint64_t seed) {
    Rng rng{seed};
    Scene sc;
    std::string ref = random_seq(rng, 1200);
    ref.replace(598, 14, "GCAAAAAAAAAACG");
    sc.ref = {"chr20", ref};
    const Hap wt = make_hap(ref, {}), del = make_hap(ref, {{600, 1, ""}});
    for (size_t hp = 0; hp < 2; ++hp) {
        for (int i = 0; i < 20; ++i) {
            ReadSpec s;
            s.start = 50 + rng.below(200);
            s.len = 850;
            s.reverse = i & 1;
            s.hp = phased ? static_cast<uint8_t>(hp + 1) : 0;
            s.sub_rate = plat == Platform::ONT ? 0.008 : 0.001;
            s.qual = plat == Platform::ONT ? 25 : 35;
            // Spread the deletions evenly over reads and strands.
            const bool gone = (i * 7) % 20 < deleted_per_hp[hp];
            sc.add(make_read(gone ? del : wt, s, rng));
        }
    }
    sc.finish(560, 650);
    return sc;
}

void test_homopolymer() {
    std::puts("homopolymer");
    for (const Platform plat : {Platform::HiFi, Platform::ONT}) {
        const std::string tag = plat == Platform::HiFi ? "hifi" : "ont";
        for (uint64_t seed = 1; seed <= 10; ++seed) {
            const std::string at = " seed " + std::to_string(seed);
            expect_calls(tag + " A10 25% stutter", homopolymer_scene(plat, {5, 5}, true, seed).call(plat), {});
            expect_calls(tag + " A10 25% stutter unphased", homopolymer_scene(plat, {5, 5}, false, seed).call(plat), {});
            expect_calls(tag + " A10 uneven stutter" + at, homopolymer_scene(plat, {7, 4}, true, seed).call(plat), {});
            expect_calls(tag + " A10 het del" + at, homopolymer_scene(plat, {16, 3}, true, seed).call(plat), {{600, "CA", {"C"}, 0, 1}});
            expect_calls(tag + " A10 het del, HP swapped" + at, homopolymer_scene(plat, {3, 16}, true, seed).call(plat), {{600, "CA", {"C"}, 0, 1}});
            expect_calls(tag + " A10 hom del" + at, homopolymer_scene(plat, {18, 17}, true, seed).call(plat), {{600, "CA", {"C"}, 1, 1}});
        }
    }
}

// `n_alt` of 30 unphased reads carry a 1 bp deletion; the others carry `rest`.
std::vector<VariantRecord> mixture_calls(Platform plat, bool repeat, int n_alt, const std::vector<Edit>& rest, uint64_t seed) {
    Rng rng{seed};
    Scene sc;
    std::string ref = random_seq(rng, 1200);
    ref.replace(596, 14, repeat ? "TGCAAAAAAAAGCT" : "TGCATGACTGAGCT");
    sc.ref = {"chr20", ref};
    const Hap alt = make_hap(ref, {{599, 1, ""}}), other = make_hap(ref, rest);
    for (int i = 0; i < 30; ++i) {
        ReadSpec s;
        s.start = plat == Platform::Illumina ? 505 + rng.below(50) : 50 + rng.below(200);
        s.len = plat == Platform::Illumina ? 150 : 850;
        s.reverse = i & 1;
        s.qual = plat == Platform::ONT ? 25 : 35;
        sc.add(make_read((i * 7) % 30 < n_alt ? alt : other, s, rng));
    }
    sc.finish(560, 650);
    sc.region.has_homopolymer = repeat;
    return sc.call(plat);
}

void test_homozygous_floor() {
    std::puts("homozygous floor");
    for (const Platform plat : {Platform::Illumina, Platform::HiFi, Platform::ONT}) {
        for (const bool repeat : {false, true}) {
            for (uint64_t seed = 1; seed <= 4; ++seed) {
                const std::string tag = " platform " + std::to_string(static_cast<int>(plat)) + (repeat ? " A8" : " unique") + " seed " + std::to_string(seed);
                const std::vector<Expected> hom = {{599, "CA", {"C"}, 1, 1}}, het = {{599, "CA", {"C"}, 0, 1}};
                expect_calls("28 del + 2 ref stays hom" + tag, mixture_calls(plat, repeat, 28, {}, seed), hom);
                expect_calls("28 del + 2 longer del stays hom" + tag, mixture_calls(plat, repeat, 28, {{599, 2, ""}}, seed), hom);
                // ONT reads often lose a base of an A8, so an unphased het needs more than half of them.
                const int half = plat == Platform::ONT && repeat ? 17 : 15;
                expect_calls("about half del is het" + tag, mixture_calls(plat, repeat, half, {}, seed), het);
                expect_calls("22 del + 8 ref is het" + tag, mixture_calls(plat, repeat, 22, {}, seed), het);
            }
        }
    }
}

// Every ONT read has two random errors in a 120 bp window, so no two slices match. The aligner
// splits the 2 bp deletion into 1D 2M 1D, so no CIGAR shows it either.
void test_length_consensus() {
    std::puts("length-mode consensus");
    for (uint64_t seed = 1; seed <= 10; ++seed) {
        for (const bool phased : {true, false}) {
            Rng rng{seed + 300};
            std::string ref = random_seq(rng, 1200);
            ref.replace(598, 12, "GCAAAAAAAAGC");
            Scene sc;
            sc.ref = {"chr20", ref};
            const Hap wt = make_hap(ref, {});
            for (int i = 0; i < 30; ++i) {
                const int at = 600 + rng.below(5);
                const bool alt = i & 1;
                const Hap hap = alt ? make_hap(ref, {{at, 1, ""}, {at + 3, 1, ""}}) : wt;
                ReadSpec s;
                s.start = rng.below(200);
                s.len = 900;
                s.reverse = (i >> 1) & 1;
                s.hp = phased ? static_cast<uint8_t>(1 + (i & 1)) : 0;
                s.qual = 25;
                BamRecord r = make_read(hap, s, rng);
                for (const int lo : {542, 612}) {  // One error on each side of the repeat
                    const int p = lo + rng.below(46);
                    const auto q = static_cast<size_t>(p - r.pos - (alt && p > 610 ? 2 : 0));
                    r.seq[q] = "ACGT"[(base_to_idx(r.seq[q]) + 1 + rng.below(3)) % 4];
                    r.qual[q] = 15;
                }
                sc.add(std::move(r));
            }
            sc.finish(540, 660);
            sc.region.has_homopolymer = true;
            expect_calls(std::string("split 2 bp deletion ") + (phased ? "phased" : "unphased") + " seed " + std::to_string(seed),
                         sc.call(Platform::ONT), {{600, "CAA", {"C"}, 0, 1}});
        }
    }
}

// 20 reads per haplotype over a repeat, `n1` and `n2` of them with one unit missing. With
// `one_strand`, every read that shows the deletion is a forward read.
std::vector<VariantRecord> phased_repeat_calls(Platform plat, bool dinucleotide, int n1, int n2, bool one_strand, uint64_t seed) {
    Rng rng{seed + 500};
    Scene sc;
    std::string ref = random_seq(rng, 1200);
    ref.replace(597, 14, dinucleotide ? "GTCACACACACAGT" : "TGCAAAAAAAAGCT");
    sc.ref = {"chr20", ref};
    const Hap wt = make_hap(ref, {}), del = make_hap(ref, {{dinucleotide ? 599 : 600, dinucleotide ? 2 : 1, ""}});
    for (int i = 0; i < 40; ++i) {
        const int k = i / 2;
        const bool gone = (k * 7) % 20 < (i & 1 ? n2 : n1);
        ReadSpec s;
        s.start = 50 + rng.below(200);
        s.len = 850;
        s.reverse = (k & 1) && !(one_strand && gone);
        s.hp = static_cast<uint8_t>(1 + (i & 1));
        s.qual = plat == Platform::ONT ? 25 : 35;
        sc.add(make_read(gone ? del : wt, s, rng));
    }
    sc.finish(560, 650);
    sc.region.has_homopolymer = !dinucleotide;
    return sc.call(plat);
}

void test_phase_concordance() {
    std::puts("phase concordance");
    for (const Platform plat : {Platform::HiFi, Platform::ONT}) {
        for (const bool di : {false, true}) {
            const std::vector<Expected> het = {di ? Expected{599, "TCA", {"T"}, 0, 1} : Expected{600, "CA", {"C"}, 0, 1}};
            for (uint64_t seed = 1; seed <= 4; ++seed) {
                const std::string tag = " platform " + std::to_string(static_cast<int>(plat)) + (di ? " (CA)5" : " A8") + " seed " + std::to_string(seed);
                expect_calls("0.35 / 0.40 on both haplotypes rejected" + tag, phased_repeat_calls(plat, di, 7, 8, false, seed), {});
                expect_calls("0.50 / 0.55 on both haplotypes rejected" + tag, phased_repeat_calls(plat, di, 10, 11, false, seed), {});
                expect_calls("0.80 / 0.10 kept" + tag, phased_repeat_calls(plat, di, 16, 2, false, seed), het);
                expect_calls("0.80 / 0.10 on one strand kept" + tag, phased_repeat_calls(plat, di, 16, 2, true, seed), het);
            }
        }
    }
}

// Reads over an A14 tract. Each entry is {bases missing from the tract, number of reads}.
using TractCounts = std::vector<std::pair<int, int>>;

// `hidden` adds one error on each side of the tract and splits every deletion in two, so that
// neither identical slices nor CIGAR alleles show the true haplotype.
Scene tract_scene(Platform plat, const std::array<TractCounts, 3>& per_hp, bool hidden, uint64_t seed) {
    Rng rng{seed + 700};
    Scene sc;
    std::string ref = random_seq(rng, 1200);
    ref.replace(598, 18, "GC" + std::string(14, 'A') + "CG");
    sc.ref = {"chr20", ref};
    for (size_t hp = 0; hp < 3; ++hp) {
        int n = 0;
        for (const auto& [gone, reads] : per_hp[hp]) {
            const std::vector<Edit> split = {{601, 1, ""}, {604, gone - 1, ""}}, whole = {{600, gone, ""}};
            const Hap hap = make_hap(ref, gone == 0 ? std::vector<Edit>{} : (hidden ? split : whole));
            for (int i = 0; i < reads; ++i) {
                ReadSpec s;
                s.start = 50 + rng.below(200);
                s.len = 850;
                s.reverse = n++ & 1;
                s.hp = static_cast<uint8_t>(hp);
                s.qual = plat == Platform::ONT ? 25 : 35;
                BamRecord r = make_read(hap, s, rng);
                for (const int lo : {562, 618}) {
                    if (!hidden) break;
                    const int p = lo + rng.below(34);
                    const auto q = static_cast<size_t>(p - r.pos - (p > 614 ? gone : 0));
                    r.seq[q] = "ACGT"[(base_to_idx(r.seq[q]) + 1 + rng.below(3)) % 4];
                    r.qual[q] = 15;
                }
                sc.add(std::move(r));
            }
        }
    }
    sc.finish(560, 660);
    sc.region.has_homopolymer = true;
    return sc;
}

// Log-likelihood of an A12 read with one base gone, minus that of a read with one base extra, both
// against the A12 reference haplotype.
double shortening_preference(Platform plat) {
    Rng rng{91};
    Scene sc;
    std::string ref = random_seq(rng, 1200);
    ref.replace(598, 16, "GC" + std::string(12, 'A') + "CG");
    sc.ref = {"chr20", ref};
    const std::array<Hap, 3> haps = {make_hap(ref, {}), make_hap(ref, {{600, 1, ""}}), make_hap(ref, {{600, 0, "A"}})};
    for (int i = 0; i < 30; ++i) {
        ReadSpec s;
        s.start = 50 + rng.below(200);
        s.len = 850;
        s.reverse = i & 1;
        s.qual = 25;
        sc.add(make_read(haps[static_cast<size_t>(i % 3)], s, rng));
    }
    sc.finish(560, 660);
    sc.region.has_homopolymer = true;
    const HaplotypeEval ev = sc.evaluate(plat);
    std::array<double, 3> ll{0.0, 0.0, 0.0};
    for (size_t r = 0; r < ev.reads.size(); ++r) ll[ev.reads[r].tile_read_idx % 3] = ev.log_liks[r * ev.haplotypes.size()];
    check(ev.reads.size() == 30 && ll[1] < ll[0] && ll[2] < ll[0], "both length errors cost likelihood");
    return ll[1] - ll[2];
}

void test_homopolymer_gap_asymmetry() {
    std::puts("homopolymer gap asymmetry");
    const double ont = shortening_preference(Platform::ONT);
    std::printf("  log P(-1 read) - log P(+1 read): ont %.3f", ont);
    // At 12 bases the open rates differ by 1.65^1.5, or 0.75 nats. The inserted base's own emission
    // probability of 0.9 adds 0.1 nats on every platform.
    check(std::abs(ont - 0.87) < 0.1, "ONT prefers a shortened A12, got " + std::to_string(ont));
    for (const Platform plat : {Platform::Illumina, Platform::HiFi}) {
        const double x = shortening_preference(plat);
        std::printf(", platform %d %.3f", static_cast<int>(plat), x);
        check(std::abs(x - 0.105) < 0.1, "A12 gaps are symmetric on platform " + std::to_string(static_cast<int>(plat)) + ", got " + std::to_string(x));
    }
    std::puts("");
}

// Reads that share a haplotype tag and their log-likelihood under each haplotype.
struct ReadGroup {
    uint8_t hp;
    int count;
    std::vector<double> ll;
};

// Calls on hand-made likelihoods. Haplotype h has h bases missing from an A8 tract.
std::vector<VariantRecord> calls_from_likelihoods(Platform plat, const std::vector<ReadGroup>& groups) {
    Rng rng{17};
    Scene sc;
    std::string ref = random_seq(rng, 400);
    ref.replace(198, 12, "GCAAAAAAAACG");
    sc.ref = {"chr20", ref};
    sc.finish(160, 250);
    sc.region.has_homopolymer = true;
    HaplotypeEval ev;
    for (size_t h = 0; h < groups[0].ll.size(); ++h) {
        ev.haplotypes.push_back(ref.substr(160, 40) + std::string(8 - h, 'A') + ref.substr(208, 42));
    }
    for (const ReadGroup& g : groups) {
        for (int i = 0; i < g.count; ++i) {
            ReadEvalMeta m;
            m.tile_read_idx = static_cast<uint32_t>(ev.reads.size());
            m.mapq = 60;
            m.hap_tag = g.hp;
            m.hap_conf = 0.95f;
            m.is_reverse = i & 1;
            m.spans_region = true;
            ev.reads.push_back(m);
            ev.log_liks.insert(ev.log_liks.end(), g.ll.begin(), g.ll.end());
        }
    }
    ev.total_depth = static_cast<int32_t>(ev.reads.size());
    return call_region_variants(sc.ref, sc.region, ev, plat, default_config(plat));
}

void test_phase_loopholes() {
    std::puts("phase loopholes");
    for (const Platform plat : {Platform::HiFi, Platform::ONT}) {
        const std::string tag = " platform " + std::to_string(static_cast<int>(plat));
        // HP2's deletion reads are weak, so the best genotype is 0/1 although both haplotypes show
        // the deletion equally often.
        expect_calls("0.75 / 0.70 het rejected" + tag,
                     calls_from_likelihoods(plat, {{1, 15, {-6, 0}}, {1, 5, {0, -6}}, {2, 14, {-0.2, 0}}, {2, 6, {0, -6}}}), {});
        expect_calls("0.75 / 0.10 het kept" + tag,
                     calls_from_likelihoods(plat, {{1, 15, {-6, 0}}, {1, 5, {0, -6}}, {2, 2, {-0.2, 0}}, {2, 18, {0, -6}}}),
                     {{200, "CA", {"C"}, 0, 1}});
        for (uint64_t seed = 1; seed <= 4; ++seed) {
            const std::string at = tag + " seed " + std::to_string(seed);
            expect_calls("0.60 / 0.60 hom rejected" + at, phased_repeat_calls(plat, false, 12, 12, false, seed), {});
            expect_calls("0.90 / 0.85 hom kept" + at, phased_repeat_calls(plat, false, 18, 17, false, seed), {{600, "CA", {"C"}, 1, 1}});
            expect_calls("-9 against -8 without reference reads stays hom" + at,
                         tract_scene(plat, {{{}, {{9, 8}, {8, 5}}, {{9, 8}, {8, 5}}}}, false, seed).call(plat),
                         {{600, "C" + std::string(9, 'A'), {"C"}, 1, 1}});
        }
    }
}

// Doubt between two deletion lengths is only forgiven at a homozygous site with few reference reads.
void test_genotype_quality_filter() {
    std::puts("genotype quality filter");
    for (const Platform plat : {Platform::HiFi, Platform::ONT}) {
        const std::string tag = " platform " + std::to_string(static_cast<int>(plat));
        const std::vector<double> ref{0, -8, -8}, either{-8, 0, -0.05};
        expect_calls("het of unclear length rejected" + tag, calls_from_likelihoods(plat, {{1, 12, either}, {2, 12, ref}}), {});
        expect_calls("hom of unclear length kept" + tag, calls_from_likelihoods(plat, {{1, 12, either}, {2, 12, either}}),
                     {{200, "CA", {"C"}, 1, 1}});
        expect_calls("hom of unclear length with 25% reference reads rejected" + tag,
                     calls_from_likelihoods(plat, {{1, 9, either}, {1, 3, ref}, {2, 9, either}, {2, 3, ref}}), {});
    }
}

void test_phased_haploid_genotypes() {
    std::puts("phased haploid genotypes");
    const std::string a9(9, 'A');
    const std::vector<Expected> hom9 = {{600, "C" + a9, {"C"}, 1, 1}}, het9 = {{600, "C" + a9, {"C"}, 0, 1}};
    for (const Platform plat : {Platform::HiFi, Platform::ONT}) {
        for (uint64_t seed = 1; seed <= 6; ++seed) {
            const std::string tag = " platform " + std::to_string(static_cast<int>(plat)) + " seed " + std::to_string(seed);
            const auto calls = [&](const std::array<TractCounts, 3>& per_hp) { return tract_scene(plat, per_hp, false, seed).call(plat); };
            const TractCounts stutter = {{9, 9}, {8, 5}};
            expect_calls("same -9/-8 stutter on both haplotypes is hom" + tag, calls({{{{9, 5}, {8, 4}}, stutter, stutter}}), hom9);
            // An even split leaves the length open, but it must never turn into two alleles.
            const TractCounts even = {{9, 7}, {8, 7}};
            const auto got = calls({{{{9, 5}, {8, 5}}, even, even}});
            check(std::none_of(got.begin(), got.end(), [](const VariantRecord& v) { return v.gt0 != v.gt1; }),
                  "even -9/-8 stutter is never het" + tag + " got " + show(got));
            const TractCounts noisy_ref = {{0, 12}, {1, 4}};
            expect_calls("25% stutter on both haplotypes is hom-ref" + tag, calls({{{{0, 6}, {1, 2}}, noisy_ref, noisy_ref}}), {});
            expect_calls("-9 on one haplotype is het" + tag, calls({{{}, {{9, 10}, {8, 2}}, {{0, 11}, {1, 1}}}}), het9);
            auto both = calls({{{}, {{9, 11}, {8, 1}}, {{8, 11}, {9, 1}}}});
            for (VariantRecord& v : both) {  // Allele order carries no meaning
                if (v.alts.size() == 2 && v.alts[0].size() > v.alts[1].size()) {
                    std::swap(v.alts[0], v.alts[1]);
                    std::swap(v.ad[1], v.ad[2]);
                }
            }
            expect_calls("-9 and -8 on separate haplotypes is 1/2" + tag, both, {{600, "C" + a9, {"C", "CA"}, 1, 2}});
        }
    }
}

// Both haplotypes show the same -9/-8 mix and no read supports the reference, so doubt about the
// length must not drop the site. Without phase, this mix would be a plausible 1/2.
void test_competing_homopolymer_lengths() {
    std::puts("competing homopolymer lengths");
    for (const Platform plat : {Platform::HiFi, Platform::ONT}) {
        for (uint64_t seed = 1; seed <= 6; ++seed) {
            const std::string tag = " platform " + std::to_string(static_cast<int>(plat)) + " seed " + std::to_string(seed);
            // Slightly shorter homopolymer haplotypes incur slightly more match-stay cost per base,
            // so a 13 vs 11 majority cleanly resolves -9 over -8 on both HiFi and ONT.
            const auto got = tract_scene(plat, {{{}, {{9, 7}, {8, 6}}, {{9, 6}, {8, 5}}}}, false, seed).call(plat);
            expect_calls("a narrow majority of -9 over -8 is hom -9" + tag, got, {{600, "C" + std::string(9, 'A'), {"C"}, 1, 1}});
            check(got.size() == 1 && got[0].qual >= 100.0 && got[0].gq < 20 && got[0].ad[0] == 0,
                  "high QUAL, honest low GQ, no reference reads" + tag + " got " + show(got));
        }
    }
}

void test_median_and_pooled_consensus() {
    std::puts("median and pooled consensus");
    for (const Platform plat : {Platform::HiFi, Platform::ONT}) {
        for (uint64_t seed = 1; seed <= 6; ++seed) {
            const std::string tag = " platform " + std::to_string(static_cast<int>(plat)) + " seed " + std::to_string(seed);
            const auto finds_del5 = [&](const std::string& name, const std::array<TractCounts, 3>& per_hp) {
                const Scene sc = tract_scene(plat, per_hp, true, seed);
                const HaplotypeEval ev = sc.evaluate(plat), again = sc.evaluate(plat);
                const std::string want = make_hap(sc.ref.seq, {{600, 5, ""}}).seq.substr(560, 95);
                check(std::find(ev.haplotypes.begin(), ev.haplotypes.end(), want) != ev.haplotypes.end(), name + tag);
                check(ev.haplotypes == again.haplotypes, name + " is deterministic" + tag);
            };
            // -5 is the median of HP1 but only its third most frequent length.
            finds_del5("median length of one haplotype", {{{}, {{8, 5}, {5, 3}, {2, 5}}, {{0, 8}}}});
            // -5 occurs once per phase group, so only the pooled reads show it.
            finds_del5("modal length of all reads", {{{{2, 1}, {5, 1}, {8, 1}}, {{3, 1}, {5, 1}, {7, 1}}, {{4, 1}, {5, 1}, {6, 1}}}});
        }
    }
}

void test_long_read_variants() {
    std::puts("long reads");
    for (const Platform plat : {Platform::HiFi, Platform::ONT}) {
        for (uint64_t seed = 1; seed <= 6; ++seed) {
            Rng rng{seed + 100};
            const std::string ref = random_seq(rng, 1200);
            const std::string snp(1, "CGTA"[base_to_idx(ref[590])]);
            const std::vector<Edit> edits = {{590, 1, snp}, {610, 0, random_seq(rng, 30)}};
            const Hap alt = make_hap(ref, edits), wt = make_hap(ref, {});
            Scene sc;
            sc.ref = {"chr20", ref};
            for (int i = 0; i < 30; ++i) {
                ReadSpec s;
                s.start = rng.below(200);
                s.len = 900;
                s.reverse = (i >> 1) & 1;
                s.hp = static_cast<uint8_t>(1 + (i & 1));
                s.sub_rate = plat == Platform::ONT ? 0.01 : 0.001;
                s.qual = plat == Platform::ONT ? 25 : 35;
                sc.add(make_read((i & 1) ? alt : wt, s, rng));
            }
            sc.finish(550, 650);
            expect_calls("long-read snp+ins30 seed " + std::to_string(seed), sc.call(plat),
                         {{591, ref.substr(590, 1), {snp}, 0, 1}, leftmost(ref, edits[1], 0, 1)});
        }
    }
}

void test_compound_het() {
    std::puts("compound het");
    Rng rng{5};
    std::string ref = random_seq(rng, 1000);
    ref.replace(495, 14, "GATCGTACCTGAGC");  // Base 499 = 'G', deleted bases start at 500
    const Hap del = make_hap(ref, {{500, 3, ""}}), ins = make_hap(ref, {{500, 0, "CC"}});
    const std::vector<Expected> want = {{500, "GTAC", {"G", "GCCTAC"}, 1, 2}};
    for (const Platform plat : {Platform::Illumina, Platform::HiFi, Platform::ONT}) {
        Scene sc;
        sc.ref = {"chr20", ref};
        if (plat == Platform::Illumina) {
            add_illumina(sc, del, ins, 460, 545, 40, rng);
        } else {
            for (int i = 0; i < 36; ++i) {
                ReadSpec s;
                s.start = rng.below(150);
                s.len = 750;
                s.reverse = (i >> 1) & 1;
                s.hp = static_cast<uint8_t>(1 + (i & 1));
                s.sub_rate = 0.002;
                s.qual = 28;
                sc.add(make_read((i & 1) ? ins : del, s, rng));
            }
        }
        sc.finish(460, 545);
        auto got = sc.call(plat);
        // Allele order within a multiallelic record carries no meaning.
        for (VariantRecord& v : got) {
            if (v.alts.size() == 2 && v.alts[0].size() > v.alts[1].size()) {
                std::swap(v.alts[0], v.alts[1]);
                std::swap(v.ad[1], v.ad[2]);
            }
        }
        expect_calls("compound del3/ins2 platform " + std::to_string(static_cast<int>(plat)), got, want);
    }
}

void test_strand_bias() {
    std::puts("strand bias");
    Rng rng{9};
    const std::string ref = random_seq(rng, 1000);
    const Hap wt = make_hap(ref, {});
    const std::string snp(1, "CGTA"[base_to_idx(ref[500])]);
    for (const Edit& edit : {Edit{500, 1, snp}, Edit{500, 2, ""}}) {
        const Hap alt = make_hap(ref, {edit});
        for (const Platform plat : {Platform::Illumina, Platform::HiFi, Platform::ONT}) {
            for (const bool biased : {true, false}) {
                Scene sc;
                sc.ref = {"chr20", ref};
                for (int i = 0; i < 25; ++i) {
                    ReadSpec s;
                    s.start = 390 + rng.below(60);
                    s.reverse = biased ? i >= 10 : (i & 1) != 0;
                    s.qual = 30;
                    sc.add(make_read(i < 10 ? alt : wt, s, rng));
                }
                sc.finish(460, 541);
                std::vector<Expected> want;
                if (!biased) want.push_back(leftmost(ref, edit, 0, 1));
                expect_calls(std::string(biased ? "one-strand alt rejected" : "balanced alt kept") + " platform " +
                                 std::to_string(static_cast<int>(plat)),
                             sc.call(plat), want);
            }
        }
    }
}

void test_evaluation_contract() {
    std::puts("evaluation contract");
    Rng rng{21};
    const std::string ref = random_seq(rng, 1000);
    const std::string snp(1, "CGTA"[base_to_idx(ref[500])]);
    const Hap wt = make_hap(ref, {}), alt = make_hap(ref, {{500, 1, snp}});
    Scene sc;
    sc.ref = {"chr20", ref};
    for (int i = 0; i < 400; ++i) {
        ReadSpec s;
        s.start = 100 + rng.below(80);
        s.len = 700;
        s.reverse = i % 4 == 0;
        s.hp = static_cast<uint8_t>(1 + (i & 1));
        BamRecord r = make_read((i & 1) ? alt : wt, s, rng);
        if (i % 10 == 9) r.mapq = 0;
        sc.add(std::move(r));
    }
    sc.finish(460, 541);
    const CallConfig cfg = default_config(Platform::HiFi);
    const HaplotypeEval ev = sc.evaluate(Platform::HiFi);
    check(ev.haplotypes[0] == ref.substr(460, 81), "haplotype 0 is the reference window");
    check(ev.total_depth == 400 && ev.mq0_count == 40, "depth and MQ0 counts");
    check(static_cast<int>(ev.reads.size()) == cfg.max_region_depth, "downsampled to the depth cap");
    check(ev.log_liks.size() == ev.reads.size() * ev.haplotypes.size(), "likelihood matrix shape");
    int rev = 0, hp1 = 0;
    for (const ReadEvalMeta& m : ev.reads) {
        rev += m.is_reverse;
        hp1 += m.hap_tag == 1;
        check(m.mapq >= cfg.min_mapq && m.weight > 0.99f && m.spans_region, "sampled read metadata");
    }
    // Among usable reads, 5/9 are HP1 and 5/18 are reverse: 31 and 16 of the 56 kept.
    check(cfg.max_region_depth == 56 && std::abs(hp1 - 31) <= 2 && std::abs(rev - 16) <= 3, "HP and strand proportions preserved");
    check(sc.evaluate(Platform::HiFi).log_liks == ev.log_liks, "evaluation is deterministic");
}

// Length of the longest stretch around base `i` that repeats with the given period (1 or 2).
int tract(const std::string& s, size_t i, size_t period) {
    int best = 1;
    for (size_t b = i + 1 - std::min(i + 1, period); b <= i; ++b) {
        if (b + period > s.size() || (period == 2 && s[b] == s[b + 1])) continue;
        size_t l = b, r = b + period;
        while (l > 0 && s[l - 1] == s[l - 1 + period]) --l;
        while (r < s.size() && s[r] == s[r - period]) ++r;
        best = std::max(best, static_cast<int>(r - l));
    }
    return best;
}

// The banded, trimmed forward pass must agree with a plain full-matrix forward in double precision.
// Once a haplotype trails the read's best by 16 nats, the fast pass may stop at an upper bound, so
// scores are compared at that limit.
void test_likelihoods_match_reference_forward(Platform plat, bool repeats) {
    std::printf("likelihood oracle platform %d%s\n", static_cast<int>(plat), repeats ? " in repeats" : "");
    constexpr double kLimit = 16.0;
    Rng rng{33};
    std::string ref = random_seq(rng, 600);
    if (repeats) ref.replace(280, 40, "GTCACACACACAGTCTGCAAAAAAAAGCTGATTTTCGTAC");  // (CA)5, A8 with the deletion, T4
    const Hap alt = make_hap(ref, {{300, 4, ""}}), wt = make_hap(ref, {});
    Scene sc;
    sc.ref = {"chr20", ref};
    for (int i = 0; i < 24; ++i) {
        ReadSpec s;
        s.start = 10 + rng.below(100);
        s.len = 450;
        s.reverse = i & 1;
        s.sub_rate = 0.01;
        s.qual = 25;
        sc.add(make_read((i & 2) ? alt : wt, s, rng));
    }
    sc.finish(260, 345);
    const CallConfig cfg = default_config(plat);
    const HaplotypeEval ev = sc.evaluate(plat);
    check(ev.haplotypes.size() >= 2, "alternative haplotype found");
    double worst = 0.0;
    for (size_t r = 0; r < ev.reads.size(); ++r) {
        // Re-derive the spanning slice: reads carry at most the one 4 bp deletion.
        const BamRecord& rec = sc.tile.reads[ev.reads[r].tile_read_idx];
        const bool has_del = rec.cigar.size() > 1;
        const auto beg = static_cast<size_t>(260 - rec.pos);
        const size_t len = has_del ? 81 : 85;
        std::vector<double> full;
        for (size_t h = 0; h < ev.haplotypes.size(); ++h) {
            const std::string& hap = ev.haplotypes[h];
            const size_t m = hap.size();
            const double x = cfg.gap_extend;
            // Gap-open rates and same-base insertion rate per hap base; index 0 is before the first base.
            std::vector<double> ins(m + 1, cfg.hp_gap_open_base), del = ins, same(m + 1, 0.25);
            for (size_t j = 1; j <= m; ++j) {
                const int run = tract(hap, j - 1, 1), units = tract(hap, j - 1, 2) / 2;
                // Nanopore reads shorten long homopolymers more often than they lengthen them.
                const double asym = plat == Platform::ONT && run >= 5 ? std::min(1.85, 1.0 + 0.14 * (run - 4)) : 1.0;
                const double tract_rate = cfg.hp_gap_open_base + cfg.hp_gap_open_slope * (run - 2);
                if (run > 2) ins[j] = std::max(ins[j], tract_rate / std::sqrt(asym) / run);
                if (run > 2) del[j] = std::max(del[j], tract_rate * asym / run);
                if (run > 2) same[j] = 0.9;
                const double di_rate = units >= 4 ? (cfg.hp_gap_open_base + cfg.hp_gap_open_slope * 0.5) / 2.0 / units : 0.0;
                ins[j] = std::max(ins[j], di_rate);
                del[j] = std::max(del[j], di_rate);
            }
            std::vector<std::vector<double>> M(len + 1, std::vector<double>(m + 1, 0.0)), I = M, D = M;
            M[0][0] = 1.0;
            for (size_t j = 1; j <= m; ++j) D[0][j] = M[0][j - 1] * del[j] + D[0][j - 1] * x;
            for (size_t i = 1; i <= len; ++i) {
                const double eps = std::max(1e-4, std::pow(10.0, -std::min<int>(rec.qual[beg + i - 1], 40) / 10.0));
                I[i][0] = 0.25 * (M[i - 1][0] * ins[0] + I[i - 1][0] * x);
                for (size_t j = 1; j <= m; ++j) {
                    const bool hit = rec.seq[beg + i - 1] == hap[j - 1];
                    const double e = hit ? 1.0 - eps : eps / 3.0;
                    M[i][j] = e * (M[i - 1][j - 1] * (1.0 - ins[j] - del[j]) + (I[i - 1][j - 1] + D[i - 1][j - 1]) * (1.0 - x));
                    I[i][j] = (hit ? same[j] : 0.25) * (M[i - 1][j] * ins[j] + I[i - 1][j] * x);
                    D[i][j] = M[i][j - 1] * del[j] + D[i][j - 1] * x;
                }
            }
            full.push_back(std::log(M[len][m] + I[len][m] + D[len][m]));
        }
        const double limit = *std::max_element(full.begin(), full.end()) - kLimit;
        for (size_t h = 0; h < full.size(); ++h) {
            const double fast = ev.log_liks[r * full.size() + h];
            worst = std::max(worst, std::abs(std::max(full[h], limit) - std::max(fast, limit)));
        }
    }
    std::printf("  max |fast - full| = %.4f nats\n", worst);
    // The fast pass takes the better of opening and extending a gap instead of their sum. The error
    // grows in proportion to the gap-open slope, so only repeats need the wider bound.
    check(worst < (repeats ? 0.32 : 0.1), "max |fast - full| = " + std::to_string(worst) + " nats");
}

void test_normalize() {
    std::puts("normalize_variant");
    const RefContig ref{"c", "GGCAAAAATTCACACACAGTGCTTTT"};
    //                        1234567890123456789012345 6
    const auto run = [&](int pos, std::string r, std::vector<std::string> alts) {
        VariantRecord v;
        v.pos_1based = pos;
        v.ref = std::move(r);
        v.alts = std::move(alts);
        normalize_variant(ref, v);
        return v;
    };
    const auto is = [&](const std::string& name, const VariantRecord& v, int pos, const std::string& r,
                        const std::vector<std::string>& alts) {
        check(v.is_pass && v.pos_1based == pos && v.ref == r && v.alts == alts,
              name + " got " + std::to_string(v.pos_1based) + " " + v.ref + ">" + v.alts[0]);
    };
    is("homopolymer deletion", run(7, "AA", {"A"}), 3, "CA", {"C"});
    is("homopolymer insertion", run(8, "A", {"AAA"}), 3, "C", {"CAA"});
    is("dinucleotide deletion", run(17, "CAG", {"G"}), 10, "TCA", {"T"});
    is("dinucleotide insertion", run(18, "A", {"ACA"}), 10, "T", {"TCA"});
    is("lowercase input", run(7, "aa", {"a"}), 3, "CA", {"C"});
    is("padded snp", run(10, "TCA", {"TGA"}), 11, "C", {"G"});
    is("multiallelic trims shared flanks", run(9, "TTCA", {"TTGA", "TTTA"}), 11, "C", {"G", "T"});
    is("multiallelic indel", run(6, "AAA", {"AA", "AAAA"}), 3, "CA", {"C", "CAA"});
    is("multiallelic keeps needed context", run(10, "TCA", {"T", "TCG"}), 10, "TCA", {"T", "TCG"});
    is("deletion at contig start", run(1, "GG", {"G"}), 1, "GG", {"G"});
    is("shift stops at contig start", run(2, "GC", {"C"}), 1, "GG", {"G"});
    is("insertion at contig start", run(1, "G", {"GG"}), 1, "G", {"GG"});
    check(!run(5, "C", {"G"}).is_pass, "reference mismatch flagged");
    check(!run(3, "C", {"C"}).is_pass, "alt equal to ref flagged");
    check(!run(3, "C", {"G", "G"}).is_pass, "duplicate alts flagged");
    check(!run(26, "TT", {"T"}).is_pass, "allele past the contig end flagged");

    const RefContig gap{"g", "ACGTNNNNNNAACGT"};
    const auto passes = [&](int pos, std::string r, std::string alt) {
        VariantRecord v;
        v.pos_1based = pos;
        v.ref = std::move(r);
        v.alts = {std::move(alt)};
        normalize_variant(gap, v);
        return v.is_pass;
    };
    check(!passes(5, "NNNNNN", "N"), "pure-N deletion flagged");
    check(!passes(4, "TNNNNNN", "T"), "anchored N-run deletion flagged");
    check(!passes(11, "AA", "A"), "deletion that shifts onto an N anchor flagged");
    check(passes(13, "CG", "C"), "deletion of known bases next to a gap kept");
}

void test_edges() {
    std::puts("edges");
    Rng rng{55};
    const std::string ref = random_seq(rng, 400);
    const auto swap_base = [&](int p) { return std::string(1, "CGTA"[base_to_idx(ref[static_cast<size_t>(p)])]); };
    const Hap wt = make_hap(ref, {});
    // Windows that touch both contig ends, with a variant close to each edge.
    for (const auto& [lo, hi, edit] : {std::tuple{0, 90, Edit{8, 1, swap_base(8)}}, std::tuple{0, 90, Edit{12, 2, ""}},
                                       std::tuple{310, 400, Edit{391, 1, swap_base(391)}}, std::tuple{310, 400, Edit{386, 2, ""}}}) {
        const Hap alt = make_hap(ref, {edit});
        for (const Platform plat : {Platform::Illumina, Platform::HiFi, Platform::ONT}) {
            Scene sc;
            sc.ref = {"chr20", ref};
            for (int i = 0; i < 40; ++i) {
                const Hap& h = (i & 1) ? alt : wt;
                ReadSpec s;
                s.start = lo == 0 ? 0 : static_cast<int>(h.seq.size()) - 150;
                s.reverse = (i >> 1) & 1;
                sc.add(make_read(h, s, rng));
            }
            sc.finish(lo, hi);
            expect_calls("contig edge " + std::to_string(edit.pos), sc.call(plat), {leftmost(ref, edit, 0, 1)});
        }
    }
    // No usable reads, and MQ0-only reads.
    Scene empty;
    empty.ref = {"chr20", ref};
    empty.finish(100, 200);
    expect_calls("no reads", empty.call(Platform::Illumina), {});
    const Hap alt = make_hap(ref, {{150, 1, swap_base(150)}});
    for (int i = 0; i < 30; ++i) {
        ReadSpec s;
        s.start = 40 + i;
        BamRecord r = make_read(alt, s, rng);
        r.mapq = 0;
        empty.add(std::move(r));
    }
    empty.finish(100, 200);
    expect_calls("MQ0-only reads", empty.call(Platform::Illumina), {});
    // Mostly MQ0 depth vetoes the site even when a few unique reads support it.
    for (size_t i = 0; i < 12; ++i) empty.tile.reads[i].mapq = 60;
    expect_calls("60% MQ0", empty.call(Platform::Illumina), {});
    for (BamRecord& r : empty.tile.reads) r.mapq = 60;
    expect_calls("same reads, unique", empty.call(Platform::Illumina), {leftmost(ref, {150, 1, swap_base(150)}, 1, 1)});
}

void benchmark() {
    std::puts("benchmark");
    Rng rng{1234};
    for (const Platform plat : {Platform::Illumina, Platform::HiFi, Platform::ONT}) {
        std::vector<Scene> scenes(200);
        for (size_t i = 0; i < scenes.size(); ++i) {
            Scene& sc = scenes[i];
            const std::string ref = random_seq(rng, 1000);
            sc.ref = {"chr20", ref};
            const auto snp = [&](int p) { return Edit{p, 1, std::string(1, "CGTA"[base_to_idx(ref[static_cast<size_t>(p)])])}; };
            const Hap a = make_hap(ref, {snp(483), {506, i % 2 ? 6 : 0, i % 2 ? "" : "GATTC"}});
            const Hap b = make_hap(ref, {snp(494), snp(518)});
            if (plat == Platform::Illumina) {
                add_illumina(sc, a, b, 450, 550, 40, rng);
            } else {
                for (int r = 0; r < 40; ++r) {
                    ReadSpec s;
                    s.start = rng.below(150);
                    s.len = 800;
                    s.reverse = (r >> 1) & 1;
                    s.hp = static_cast<uint8_t>(1 + (r & 1));
                    s.sub_rate = plat == Platform::ONT ? 0.01 : 0.001;
                    s.qual = plat == Platform::ONT ? 25 : 35;
                    sc.add(make_read((r & 1) ? a : b, s, rng));
                }
            }
            sc.finish(450, 550);
        }
        CallConfig cfg = default_config(plat);
        cfg.max_haplotypes = 6;
        size_t calls = 0, haps = 0;
        double best = 1e9, eval_ms = 0.0;
        for (int rep = 0; rep < 5; ++rep) {
            calls = haps = 0;
            double ms_eval = 0.0;
            const auto t0 = std::chrono::steady_clock::now();
            for (const Scene& sc : scenes) {
                const auto t1 = std::chrono::steady_clock::now();
                const HaplotypeEval ev = evaluate_active_region(sc.ref, sc.tile, sc.region, plat, cfg);
                ms_eval += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t1).count();
                haps += ev.haplotypes.size();
                calls += call_region_variants(sc.ref, sc.region, ev, plat, cfg).size();
            }
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            if (ms < best) {
                best = ms;
                eval_ms = ms_eval;
            }
        }
        std::printf("  platform %d: 200 regions in %.1f ms (evaluate %.1f, genotype %.1f), %.1f haplotypes/region, %zu calls\n",
                    static_cast<int>(plat), best, eval_ms, best - eval_ms, static_cast<double>(haps) / 200.0, calls);
        check(calls == 800, "four calls per region");
        check(haps == 1200, "six haplotypes per region");
        check(best < 100.0, "200 regions under 100 ms");
    }
}

}  // namespace

int main() {
    test_normalize();
    test_evaluation_contract();
    for (const Platform plat : {Platform::HiFi, Platform::ONT}) {
        test_likelihoods_match_reference_forward(plat, false);
        test_likelihoods_match_reference_forward(plat, true);
    }
    test_homopolymer_gap_asymmetry();
    test_illumina();
    test_illumina_complex();
    test_homopolymer();
    test_homozygous_floor();
    test_length_consensus();
    test_phase_concordance();
    test_phase_loopholes();
    test_genotype_quality_filter();
    test_phased_haploid_genotypes();
    test_competing_homopolymer_lengths();
    test_median_and_pooled_consensus();
    test_long_read_variants();
    test_compound_het();
    test_strand_bias();
    test_edges();
    benchmark();
    std::printf("%d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
