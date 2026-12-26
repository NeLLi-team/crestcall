# CrestCall

CrestCall is a deterministic, multithreaded C++23/OpenMP multi-platform germline diploid variant caller supporting Illumina short reads, PacBio HiFi, and Oxford Nanopore R10.4.1 long reads, built collaboratively by an agent team (`gpt-6.3-astra:max` + `claude-opus-5-6:high`) for the BioCode Arena `variantcalling` benchmark.

## Build and Run

```bash
bash variantcaller/build.sh
bash variantcaller/run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
```

Requirements: `g++` with C++23 and OpenMP support, `libz.so.1` (optional; falls back to built-in C++ DEFLATE). No external bioinformatics binaries or pretrained weights are used.

## Architecture

- [`variantcaller/src/bam_io.cpp`](variantcaller/src/bam_io.cpp): Parallel `.bai`-indexed BGZF/BAM decoding with platform inference (`@RG PL` + read-profile fallback) and streaming fallback.
- [`variantcaller/src/pileup_phase.cpp`](variantcaller/src/pileup_phase.cpp): Single-pass pileup scanner, fast isolated SNP caller, STR/homopolymer-padded active-region builder, and local long-read `HP=1/2` MEC haplotagger.
- [`variantcaller/src/haplotype_hmm.cpp`](variantcaller/src/haplotype_hmm.cpp): Local haplotype assembly (exact slices, per-HP & pooled modal/median length consensus, multi-`k` De Bruijn graph, CIGAR allele splicing) and branchless homopolymer-aware 3-state Pair-HMM with ONT homopolymer deletion asymmetry.
- [`variantcaller/src/genotype_vcf.cpp`](variantcaller/src/genotype_vcf.cpp): Symmetric phase-factored diploid genotyping, competing-allele-aware site `QUAL`/`GQ`/evidence scoring, left-aligned affine-gap decomposition, Tan et al. (2015) variant normalization, multiallelic `1/2` merging, and repeat phase-concordance filtering.
- [`variantcaller/src/main.cpp`](variantcaller/src/main.cpp): OpenMP tile scheduler, deterministic tile-ownership deduplication, and VCF 4.2 output writer.

## Local BioCode Arena Core Results (`8c-64g`, caps enforced)

- **Weighted Quality:** `95.5` across all 9/9 core datasets
- **Total Wall Time:** `~62 s` (`<= 0.9 GB` peak RAM)
- **Illumina:** `chr20-illumina-hg001-easy` `0.9980` (`3.7 s`), `chr20-illumina-hg002-medium` `0.9863` (`3.8 s`), `chr20-illumina-hg005-hard` `0.9688` (`3.7 s`)
- **PacBio HiFi:** `chr20-hifi-hg005-easy` `0.9932` (`7.5 s`), `chr20-hifi-hg001-medium` `0.9645` (`9.1 s`), `chr20-hifi-hg002-hard` `0.9779` (`6.3 s`)
- **ONT R10.4.1:** `chr20-ont-hg002-easy` `0.9964` (`9.8 s`), `chr20-ont-hg005-medium` `0.9595` (`8.8 s`), `chr20-ont-hg001-hard` `0.8745` (`9.4 s`)

See [`variantcaller/NOTES.md`](variantcaller/NOTES.md) for algorithm details and [`biocode-arena.json`](biocode-arena.json) for the full self-test report.

## License

MIT — see [`LICENSE`](LICENSE).
