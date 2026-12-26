# CrestCall

CrestCall is a deterministic, multithreaded C++23/OpenMP germline diploid variant caller supporting Illumina short reads, PacBio HiFi, and Oxford Nanopore R10.4.1 long reads.

## Algorithm

CrestCall processes the reference genome in independent overlapping tiles across OpenMP threads in five stages:

1. **Parallel indexed BAM/BGZF I/O (`bam_io.cpp`)**: Loads each reference contig, infers sequencing platform from BAM `@RG PL` metadata (with read-length and error-profile fallback), parses the `.bai` linear/bin index, and decompresses per-tile BGZF streams in parallel via dynamic `libz.so.1` loading (with pure-C++ DEFLATE and streaming fallbacks).
2. **Fast pileup scan and long-read haplotagging (`pileup_phase.cpp`)**: Sweeps each tile once to collect strand-, base-quality-, and mapping-quality-aware pileup evidence. Isolated clean SNP loci are called directly via an overdispersed Bayesian diploid model, while loci with indels, homopolymer-gated indel clusters, nearby substitutions, soft-clip breakpoints, or repeat instability trigger homopolymer- and STR-padded active regions. For long-read platforms (HiFi and ONT), high-confidence heterozygous SNPs partition reads into local phase blocks (`HP=1` and `HP=2`) by weighted allele-agreement bipartitioning.
3. **Multi-source local haplotype assembly and branchless Pair-HMM (`haplotype_hmm.cpp`)**: Within each active region, CrestCall builds deduplicated candidate haplotypes from exact spanning slices, per-haplotype and pooled base-quality-weighted modal/median length consensus, a local multi-`k` De Bruijn graph (`k = 21, 31, 41`), and CIGAR-spliced candidate alleles alongside the reference haplotype. Each read is scored against candidate haplotypes using an exact-match shortcut and a banded, branchless 3-state Pair-HMM with homopolymer- and dinucleotide-scaled gap open transitions and asymmetric deletion/insertion homopolymer transitions for ONT.
4. **Symmetric phase-factored diploid genotyping and left-normalization (`genotype_vcf.cpp`)**: On phased long-read regions, CrestCall evaluates per-haplotype haploid log-likelihoods with a symmetric error floor across all haplotypes (preventing stutter-induced homozygous-to-heterozygous bias) combined with downweighted unphased reads; unphased and short-read regions use standard diploid mixtures. Winning haplotypes are aligned to the reference with left-aligned affine-gap dynamic programming, decomposed and normalized (Tan et al. 2015), merged into biallelic or multiallelic (`1/2`) sites, scored with competing-allele-aware reference likelihoods, and filtered by site `QUAL`, `GQ`, mapping quality, strand bias, and phased repeat concordance.
5. **Deterministic VCF assembly (`main.cpp`)**: Deduplicates tile-boundary variants strictly by tile ownership, verifies every `REF` span against `ref.fa`, excludes assembly-gap `N` spans, sorts nondecreasingly by position, and emits plain VCF 4.2 output.

## Workflow

1. Build offline with `variantcaller/build.sh` (`g++ -O3 -std=c++23 -fopenmp -march=native -ldl`), producing `variantcaller/bin/crestcall`.
2. Run `variantcaller/run.sh <reads.bam> <ref.fa> <out.vcf> <threads>`.
3. OpenMP threads process genomic tiles in deterministic tile order and emit one single-sample VCF 4.2 file.

## References

- Durbin R, Eddy S, Krogh A, Mitchison G (1998). *Biological Sequence Analysis: Probabilistic Models of Proteins and Nucleic Acids*. Cambridge University Press.
- Li H (2011). A statistical framework for SNP calling, mutation discovery, association mapping and population genetical parameter estimation from sequencing data. *Bioinformatics* 27:2987-2993.
- Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer N, Marth G, Abecasis G, Durbin R (2009). The Sequence Alignment/Map format and SAMtools. *Bioinformatics* 25:2078-2079.
- Patterson M, Marschall T, Pisanti N, van Iersel L, Stougie L, Klau GW, Schonhuth A (2015). Weighted haplotype assembly for future-generation sequencing reads. *Journal of Computational Biology* 22:498-509.
- Tan A, Abecasis GR, Kang HM (2015). Unified representation of genetic variants. *Bioinformatics* 31:2202-2204.

## Development results

- Unit and integration suites (`tests/test_part1.cpp` and `tests/test_part2.cpp`, 846 checks, zero sanitizer errors under ASan/UBSan) verify BGZF/BAM/BAI parsing, platform inference, 1-thread vs 4-thread determinism, long-read `HP=1/2` phasing, active-region STR padding, local assembly, modal/median/pooled consensus, Pair-HMM accuracy and throughput, ONT homopolymer deletion asymmetry, symmetric phase-factored genotyping, competing-allele site scoring, compound-het (`1/2`) calling, and VCF 4.2 normalization.
- Local 9/9 BioCode Arena core benchmark (`8c-64g`, cgroup v2 + Bubblewrap caps enforced): weighted Quality `95.5` in `62.2 s` total wall time (`<= 0.9 GB` peak RAM), with Illumina (`0.9980 / 0.9863 / 0.9688` in `3.7–3.8 s` each), PacBio HiFi (`0.9932 / 0.9645 / 0.9779` in `6.3–9.1 s`), and ONT R10.4.1 (`0.9964 / 0.9595 / 0.8745` in `8.8–9.8 s`).

## Limits

- Targets germline diploid small variants (SNPs and indels up to ~50 bp); structural variants, somatic mosaicism, and non-diploid ploidies are out of scope.
- Pure CPU probabilistic model without neural network weights; extreme long homopolymers (>15 bp on ONT) and very low-mappability segmental duplications remain bounded by alignment mappability and single-molecule homopolymer length noise.
