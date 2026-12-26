# CrestCall

CrestCall is a deterministic, multithreaded C++23/OpenMP multi-platform germline diploid variant caller supporting Illumina short reads, PacBio HiFi, and Oxford Nanopore R10.4.1 long reads.

## Algorithm

CrestCall processes the reference genome in independent overlapping tiles across OpenMP threads using five stages:

1. **Parallel indexed BAM/BGZF I/O (`bam_io.cpp`)**: Loads the reference contig, detects sequencing platform from BAM `@RG PL` metadata (with read-length and error-profile fallback), parses the `.bai` linear/bin index, and decompresses per-tile BGZF streams in parallel via dynamic `libz.so.1` loading (with pure-C++ DEFLATE and streaming fallbacks).
2. **Fast pileup scan and long-read haplotagging (`pileup_phase.cpp`)**: Sweeps each tile once to compute strand-, base-quality-, and mapping-quality-aware pileup evidence. Isolated clean SNP loci are called via an overdispersed Bayesian diploid model, while loci with indels, clustered substitutions, soft-clip breakpoints, or tandem-repeat instability trigger homopolymer- and STR-padded active regions. For long-read technologies (HiFi and ONT), high-confidence heterozygous SNPs partition reads into local phase blocks (`HP=1` and `HP=2`) by weighted allele-agreement bipartitioning.
3. **Multi-source local haplotype assembly and banded Pair-HMM (`haplotype_hmm.cpp`)**: Within each active region, CrestCall builds deduplicated candidate haplotypes from spanning reads, a local multi-`k` De Bruijn graph (`k = 21, 31, 41`), and CIGAR-spliced candidate alleles alongside the reference haplotype. Each read is scored against each candidate haplotype using an exact-match shortcut and a banded, homopolymer-length-aware Pair-HMM forward recurrence.
4. **Phase-informed diploid genotyping and left-normalization (`genotype_vcf.cpp`)**: Evaluates diploid haplotype pairs using unphased mixtures or phase-coupled mixtures (`HP=1/2` with switch error) with MAPQ weighting and overdispersion damping, aligns winning haplotypes to the reference with affine-gap dynamic programming, left-aligns and normalizes variants (Tan et al. 2015), merges compound heterozygous sites into biallelic or multiallelic VCF records, and applies platform-calibrated strand-bias, homopolymer, mapping-quality, and genotype-quality filters.
5. **Deterministic VCF assembly (`main.cpp`)**: Deduplicates tile-boundary variants strictly by tile ownership, verifies every `REF` span against `ref.fa`, sorts nondecreasingly by position, and emits plain VCF 4.2 output.

## Workflow

1. Build offline with `variantcaller/build.sh` (`g++ -O3 -std=c++23 -fopenmp -march=native -ldl`), producing `variantcaller/bin/crestcall`.
2. Run `variantcaller/run.sh <reads.bam> <ref.fa> <out.vcf> <threads>`.
3. OpenMP threads process genomic tiles in deterministic tile order and write one single-sample VCF 4.2 file.

## References

- Durbin R, Eddy S, Krogh A, Mitchison G (1998). *Biological Sequence Analysis: Probabilistic Models of Proteins and Nucleic Acids*. Cambridge University Press.
- Li H (2011). A statistical framework for SNP calling, mutation discovery, association mapping and population genetical parameter estimation from sequencing data. *Bioinformatics* 27:2987-2993.
- Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer N, Marth G, Abecasis G, Durbin R (2009). The Sequence Alignment/Map format and SAMtools. *Bioinformatics* 25:2078-2079.
- Patterson M, Marschall T, Pisanti N, van Iersel L, Stougie L, Klau GW, Schonhuth A (2015). WhatsHap: Weighted haplotype assembly for future-generation sequencing reads. *Journal of Computational Biology* 22:498-509.
- Tan A, Abecasis GR, Kang HM (2015). Unified representation of genetic variants. *Bioinformatics* 31:2202-2204.

## Development results

- Unit and integration tests (`tests/test_part1.cpp` and `tests/test_part2.cpp`) verify BGZF/BAM/BAI parsing, platform inference, 1-thread vs 4-thread determinism, long-read `HP=1/2` phasing accuracy, active-region STR padding, local haplotype assembly, banded Pair-HMM accuracy and throughput, phased homopolymer indel filtering, compound-het (`1/2`) genotyping, and VCF 4.2 left-normalization invariants.

## Limits

- Targets germline diploid small variants (SNPs and indels up to ~50 bp); structural variants, somatic mosaicism, and non-diploid ploidies are outside scope.
- Pure CPU heuristic and probabilistic modeling without neural network weights; ultra-long low-mappability segmental duplications and extreme homopolymers (>15 bp) remain bounded by read length and alignment mappability.
